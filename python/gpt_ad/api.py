"""High-level forward / symplectic-check / reverse-adjoint workflow."""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Sequence

from .deck import ConvertedDeck, convert_deck, DeckConversionError
from .io import (
    Trajectory, read_gradient, read_state_jacobian, read_trajectory, write_seed,
)
from .metrics import apply_alive_mask, callable_seed, terminal_gradient
from .runner import RunResult, run_gpt_ad
from .symplectic import SymplecticReport, check_jacobian_file, check_matrices


class GptRunError(RuntimeError):
    pass


@dataclass
class ForwardResult:
    deck: Path
    workdir: Path
    converted: ConvertedDeck
    traj_name: str
    state_name: str
    run: RunResult
    trajectory: Trajectory
    state_jac: dict
    final_states: list[list[float]]
    final_alive: list[bool]
    T: float

    def symplectic(self, *, tol: float = 1e-5) -> SymplecticReport:
        mats = [m for m, a in zip(self.state_jac["matrices"], self.final_alive)
                if a]
        if not mats:
            raise ValueError("no alive particles at the final time")
        return check_matrices(mats,
                              T=self.state_jac["T"], tol=tol)


@dataclass
class AdjointResult:
    available: bool
    reason: str | None
    param_names: list[str]
    gradients: dict[str, float] | None = None
    vector: list[float] | None = None
    symplectic: SymplecticReport | None = None
    forward: ForwardResult | None = None
    adjoint_run: RunResult | None = None
    T: float | None = None
    metric: str | None = None

    def as_dict(self) -> dict:
        return {
            "available": self.available,
            "reason": self.reason,
            "param_names": self.param_names,
            "gradients": self.gradients,
            "vector": self.vector,
            "symplectic": self.symplectic.as_dict() if self.symplectic else None,
            "T": self.T,
            "metric": self.metric,
            "forward_runs": 1 if self.forward else 0,
            "adjoint_runs": 1 if self.adjoint_run else 0,
        }


def _check_run(run: RunResult, what: str) -> None:
    text = run.stderr + "\n" + run.stdout
    if run.returncode != 0 or "Error:" in text:
        tail = "\n".join(text.strip().splitlines()[-12:])
        raise GptRunError(f"{what} failed (exit {run.returncode}):\n{tail}")


def run_forward(
    deck: str | Path,
    workdir: str | Path,
    *,
    selectors: Sequence[str] | None = None,
    exe: str | Path | None = None,
    timeout: float | None = None,
    output: str = "ad_forward.gdf",
    traj_name: str = "ad_traj.bin",
    state_name: str = "ad_state.bin",
    reuse: bool = False,
) -> ForwardResult:
    """Run the forward base + canonical state-tangent solve."""
    deck = Path(deck).resolve()
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    converted = convert_deck(
        deck, mode="forward", traj=traj_name, state=state_name,
        selectors=selectors, output_deck=workdir / "ad_forward.in")
    (workdir / "ad_manifest.json").write_text(
        json.dumps({
            "source_deck": str(deck),
            "mode": "forward",
            "selectors": converted.selectors,
            "elements": converted.elements,
            "traj": traj_name,
            "state": state_name,
        }, indent=2), encoding="utf-8")
    traj_path = workdir / traj_name
    state_path = workdir / state_name
    if reuse and traj_path.exists() and state_path.exists():
        run = RunResult(0, "", "", workdir / output)
    else:
        run = run_gpt_ad(workdir / "ad_forward.in", workdir,
                         output=output, exe=exe, timeout=timeout)
        _check_run(run, "forward GPT run")
    trajectory = read_trajectory(traj_path)
    state_jac = read_state_jacobian(state_path)
    final_states, final_alive, T = trajectory.final()
    return ForwardResult(
        deck=deck, workdir=workdir, converted=converted,
        traj_name=traj_name, state_name=state_name, run=run,
        trajectory=trajectory, state_jac=state_jac,
        final_states=final_states, final_alive=final_alive, T=T,
    )


def check_symplectic(
    deck: str | Path,
    workdir: str | Path,
    *,
    tol: float = 1e-5,
    exe: str | Path | None = None,
    timeout: float | None = None,
) -> SymplecticReport:
    """Standalone canonical symplecticity check for an AD-supported deck."""
    deck = Path(deck).resolve()
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    convert_deck(
        deck, mode="forward", traj="ad_check_traj.bin",
        state="ad_check_state.bin", selectors=[], output_deck=workdir / "ad_check.in")
    run = run_gpt_ad(workdir / "ad_check.in", workdir,
                     output="ad_check.gdf", exe=exe, timeout=timeout)
    _check_run(run, "symplectic-check GPT run")
    from .io import read_trajectory
    traj = read_trajectory(workdir / "ad_check_traj.bin")
    data = read_state_jacobian(workdir / "ad_check_state.bin")
    mats = [m for m, a in zip(data["matrices"], traj.alive[-1]) if a]
    if not mats:
        raise ValueError("no alive particles at the final time")
    return check_matrices(mats, T=data["T"], tol=tol)


def gradient(
    deck: str | Path,
    workdir: str | Path,
    metric: str | Callable,
    *,
    selectors: Sequence[str] | None = None,
    symplectic_tol: float = 1e-5,
    exe: str | Path | None = None,
    timeout: float | None = None,
    forward: ForwardResult | None = None,
) -> AdjointResult:
    """One forward solve + one continuous-adjoint solve.

    The number of selected parameters does not increase the number of GPT
    solves: every parameter gradient is accumulated during the single
    backwards costate solve.  If the canonical transport map is not symplectic
    within *symplectic_tol*, no adjoint solve is launched and
    ``available=False`` is returned.
    """
    if forward is None:
        forward = run_forward(deck, workdir, selectors=selectors,
                              exe=exe, timeout=timeout)
    deck = forward.deck
    workdir = forward.workdir

    sym = forward.symplectic(tol=symplectic_tol)
    names = list(forward.converted.selectors)
    if not sym.ok:
        return AdjointResult(
            available=False,
            reason=(
                "particle transport is not symplectic within tolerance: "
                f"max relative canonical error {sym.relative:.3e} > {symplectic_tol:.3e}; "
                "increase GPT accuracy or relax symplectic_tol"),
            param_names=names,
            symplectic=sym,
            forward=forward,
            T=forward.T,
            metric=metric if isinstance(metric, str) else getattr(metric, "__name__", "callable"),
        )

    states = forward.final_states
    alive = forward.final_alive
    if isinstance(metric, str):
        seed = terminal_gradient(metric, states, alive)
        metric_name = metric
    else:
        seed = callable_seed(metric, states, alive)
        metric_name = getattr(metric, "__name__", "callable")
    seed = apply_alive_mask(seed, alive)
    seed_path = workdir / "ad_seed.bin"
    write_seed(seed_path, seed)

    convert_deck(
        deck, mode="adjoint", traj=forward.traj_name,
        seed=seed_path.name, grad="ad_grad.txt",
        selectors=names, T=forward.T,
        output_deck=workdir / "ad_adjoint.in")

    run = run_gpt_ad(workdir / "ad_adjoint.in", workdir,
                     output="ad_adjoint.gdf", exe=exe, timeout=timeout)
    try:
        _check_run(run, "adjoint GPT run")
    except GptRunError as exc:
        return AdjointResult(
            available=False, reason=str(exc), param_names=names,
            symplectic=sym, forward=forward, adjoint_run=run,
            T=forward.T, metric=metric_name,
        )
    grad = read_gradient(workdir / "ad_grad.txt")
    vals = grad["values"]
    if set(vals) != set(names):
        return AdjointResult(
            available=False,
            reason="gradient file does not match the selected parameter list",
            param_names=names, gradients=vals, symplectic=sym,
            forward=forward, adjoint_run=run, T=forward.T, metric=metric_name,
        )
    return AdjointResult(
        available=True, reason=None, param_names=names,
        gradients=vals, vector=[vals[n] for n in names],
        symplectic=sym, forward=forward, adjoint_run=run,
        T=forward.T, metric=metric_name,
    )
