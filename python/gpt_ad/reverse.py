"""Nonlinear reverse-perturbation gradients (small-seed time reversal).

This is the continuous-adjoint structure implemented without a linearized
state Jacobian or costate ODE.  A base forward run is followed by a nonlinear
*reverse* run whose initial (i.e. base final) state is displaced by a small
canonical metric seed.  For a Hamiltonian transport the resulting trajectory
difference is the adjoint perturbation.  The method therefore needs only
parameter derivatives of the supported field elements, not derivatives of the
other forces (space-charge tree/mesh algorithms) entering the dynamics.

Static magnetic fields are integrated backwards using p -> -p and B -> -B;
electric fields and the stock space-charge model are left unchanged.  Only
static external field elements are differentiated.
"""
from __future__ import annotations

import json
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Sequence

from .api import _check_run, _copy_map_assets
from .config import Config
from .deck import _iter_calls, convert_deck
from .io import read_base_canonical, read_gradient, read_trajectory
from .metrics import apply_alive_mask, callable_seed, terminal_gradient
from .runner import RunResult, run_gpt_ad


@dataclass
class ReverseResult:
    available: bool
    reason: str | None
    param_names: list[str]
    gradients: dict[str, float] | None = None
    vector: list[float] | None = None
    epsilon: float | None = None
    T: float | None = None
    metric: str | None = None
    base_run: RunResult | None = None
    reverse_run: RunResult | None = None
    base_seconds: float | None = None
    reverse_seconds: float | None = None

    def as_dict(self) -> dict:
        return {
            "available": self.available,
            "reason": self.reason,
            "param_names": self.param_names,
            "gradients": self.gradients,
            "vector": self.vector,
            "epsilon": self.epsilon,
            "T": self.T,
            "metric": self.metric,
            "method": "reverse_perturbation",
            "base_runs": 1 if self.base_run else 0,
            "reverse_runs": 1 if self.reverse_run else 0,
            "base_seconds": self.base_seconds,
            "reverse_seconds": self.reverse_seconds,
            "total_seconds": (
                None if self.base_seconds is None or self.reverse_seconds is None
                else self.base_seconds + self.reverse_seconds
            ),
        }


def _split_call_args(inner: str) -> list[str]:
    """Split a call argument list at top-level commas."""
    args: list[str] = []
    start = 0
    depth = 0
    i = 0
    while i < len(inner):
        c = inner[i]
        if c in "\"'":
            q = c
            i += 1
            while i < len(inner):
                if inner[i] == "\\":
                    i += 2
                elif inner[i] == q:
                    i += 1
                    break
                else:
                    i += 1
            continue
        if c == "(":
            depth += 1
        elif c == ")":
            depth -= 1
        elif c == "," and depth == 0:
            args.append(inner[start:i])
            start = i + 1
        i += 1
    args.append(inner[start:])
    return args


def _replace_setstartpar(text: str, states: Sequence[Sequence[float]]) -> str:
    """Replace the six state arguments of every ``setstartpar`` call.

    The optional mass, charge, and macro-weight arguments are preserved.  The
    number of ``setstartpar`` calls must equal the number of base particles.
    """
    calls = [(ks, ke, op, cp) for kw, ks, ke, op, cp in _iter_calls(text)
             if kw.lower() == "setstartpar"]
    if len(calls) != len(states):
        raise ValueError(
            f"reverse perturbation supports explicit setstartpar particles; "
            f"found {len(calls)} calls for {len(states)} base particles")
    edits: list[tuple[int, int, str]] = []
    for (ks, ke, op, cp), state in zip(calls, states):
        args = _split_call_args(text[op + 1:cp])
        if len(args) < 7:
            raise ValueError("setstartpar must contain ECS name and six state values")
        repl = ", ".join(
            [args[0].strip()] + [f"{float(v):.17g}" for v in state[:6]]
            + [a.strip() for a in args[7:]])
        edits.append((op + 1, cp, " " + repl + " "))
    for start, end, repl in sorted(edits, reverse=True):
        text = text[:start] + repl + text[end:]
    return text


def _canonical_seed_to_reverse_state(seed: list[float],
                                     K: list[list[float]]) -> tuple[list[float], list[float]]:
    """Convert dM/du at the final mechanical state to a mechanical perturbation.

    For canonical z=(r,p+kA) and mechanical u=(r,p), DC=[[I,0],[K,I]]
    with K=(q/mc) dA/dr.  The canonical adjoint seed gives the mechanical
    reverse perturbation
      w_r = g_p,   w_p = (K^T-K) g_p - g_r,
    and the calibrated reverse initial state is (r+eps*w_r, -p-eps*w_p).
    """
    g_r = seed[0:3]
    g_p = seed[3:6]
    w_r = list(g_p)
    w_p = [0.0, 0.0, 0.0]
    for a in range(3):
        val = -g_r[a]
        for b in range(3):
            val += (K[b][a] - K[a][b]) * g_p[b]
        w_p[a] = val
    return w_r, w_p


def gradient_reverse(
    deck: str | Path,
    workdir: str | Path,
    metric: str | Callable,
    *,
    selectors: Sequence[str] | None = None,
    epsilon: float = 1e-5,
    max_step: float | None = None,
    exe: str | Path | None = None,
    timeout: float | None = None,
    config: Config | None = None,
) -> ReverseResult:
    """One nonlinear base run + one nonlinear reverse-perturbed run.

    The supported field elements provide parameter derivatives; the state
    dynamics may additionally contain static stock ``spacecharge3Dclassic``,
    ``spacecharge3D`` or ``spacecharge3Dtree`` (the latter has no ordinary
    adjoint in this package).  RF, time-dependent fields and unknown elements
    are rejected.
    """
    if config is None:
        config = Config()
    if config.enable_rf:
        raise ValueError("reverse perturbation supports static fields only; RF is not supported")
    if selectors is None and config.default_selectors:
        selectors = list(config.default_selectors)
    if exe is None:
        exe = config.exe
    if timeout is None and config.timeout not in (None, 0):
        timeout = config.timeout
    if epsilon <= 0.0:
        raise ValueError("epsilon must be positive")
    if max_step is not None and max_step <= 0.0:
        raise ValueError("max_step must be positive")

    deck = Path(deck).resolve()
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    base_deck = workdir / "ad_reverse_base.in"
    rev_deck = workdir / "ad_reverse_run.in"
    base_traj = "ad_reverse_base_traj.bin"
    base_k = "ad_reverse_base_k.txt"
    rev_grad = "ad_reverse_grad.txt"

    common = dict(
        selectors=selectors,
        enable_space_charge=config.enable_space_charge,
        enable_weak_space_charge=config.enable_weak_space_charge,
        enable_field_maps=config.enable_field_maps,
        enable_rf=False,
    )
    converted = convert_deck(
        deck, mode="base", traj=base_traj, state=base_k,
        output_deck=base_deck, **common)
    if max_step is not None:
        base_deck.write_text(
            base_deck.read_text(encoding="utf-8")
            + f"\ndtmax = {float(max_step):.17g};\n", encoding="utf-8")
    if not converted.selectors:
        raise ValueError("reverse perturbation requires at least one selected differentiable field parameter")
    _copy_map_assets(converted, deck.parent, workdir)

    t0 = time.perf_counter()
    base_run = run_gpt_ad(base_deck, workdir, output="ad_reverse_base.gdf",
                          exe=exe, timeout=timeout, threads=config.threads,
                          env=config.gauge_env())
    base_seconds = time.perf_counter() - t0
    _check_run(base_run, "reverse-perturbation base GPT run")
    base_traj_path = workdir / base_traj
    traj = read_trajectory(base_traj_path, final_only=True)
    final_states, final_alive, T = traj.final()
    if any(abs(ts) > 1e-30 for ts in traj.tstart):
        raise ValueError(
            "reverse perturbation requires all particles to start at t=0; "
            "time-dependent release is not supported")
    if not all(final_alive):
        raise ValueError(
            "reverse perturbation requires all particles alive at the final time")
    canon = read_base_canonical(workdir / base_k)
    if canon["npar"] != traj.npar:
        raise ValueError("base canonical-transform particle count does not match trajectory")

    if callable(metric):
        seed = callable_seed(metric, final_states, final_alive)
        metric_name = getattr(metric, "__name__", "callable")
    else:
        seed = terminal_gradient(metric, final_states, final_alive)
        metric_name = metric
    seed = apply_alive_mask(seed, final_alive)

    rev_states: list[list[float]] = []
    for z, g, K in zip(final_states, seed, canon["matrices"]):
        # Formula directly produces mechanical w; reverse primed p is
        # -(p + eps*w_p).  State in GPT reverse deck is (r_v, p_v).
        w_r, w_p = _canonical_seed_to_reverse_state(g, K)
        rv = [z[0] + epsilon * w_r[0],
              z[1] + epsilon * w_r[1],
              z[2] + epsilon * w_r[2]]
        pv = [-z[3] - epsilon * w_p[0],
              -z[4] - epsilon * w_p[1],
              -z[5] - epsilon * w_p[2]]
        rev_states.append(rv + pv)

    converted_rev = convert_deck(
        deck, mode="reverse", traj=base_traj, grad=rev_grad,
        T=T, reverse_eps=epsilon, **common)
    _copy_map_assets(converted_rev, deck.parent, workdir)
    reversed_text = _replace_setstartpar(converted_rev.text, rev_states)
    if max_step is not None:
        reversed_text += f"\ndtmax = {float(max_step):.17g};\n"
    rev_deck.write_text(reversed_text, encoding="utf-8")

    (workdir / "ad_reverse_manifest.json").write_text(
        json.dumps({
            "source_deck": str(deck),
            "method": "reverse_perturbation",
            "epsilon": epsilon,
            "max_step": max_step,
            "selectors": converted.selectors,
            "elements": converted.elements,
            "base_traj": base_traj,
            "base_k": base_k,
            "T": T,
            "metric": metric_name,
        }, indent=2), encoding="utf-8")

    t1 = time.perf_counter()
    rev_run = run_gpt_ad(rev_deck, workdir, output="ad_reverse_out.gdf",
                         exe=exe, timeout=timeout, threads=config.threads,
                         env=config.gauge_env())
    reverse_seconds = time.perf_counter() - t1
    _check_run(rev_run, "reverse-perturbation reverse GPT run")
    grad = read_gradient(workdir / rev_grad)
    vals = grad["values"]
    names = list(converted.selectors)
    if set(vals) != set(names):
        return ReverseResult(
            available=False,
            reason="gradient file does not match the selected parameter list",
            param_names=names, gradients=vals, epsilon=epsilon, T=T,
            metric=metric_name, base_run=base_run, reverse_run=rev_run,
            base_seconds=base_seconds, reverse_seconds=reverse_seconds)
    return ReverseResult(
        available=True, reason=None, param_names=names, gradients=vals,
        vector=[vals[n] for n in names], epsilon=epsilon, T=T,
        metric=metric_name, base_run=base_run, reverse_run=rev_run,
        base_seconds=base_seconds, reverse_seconds=reverse_seconds)
