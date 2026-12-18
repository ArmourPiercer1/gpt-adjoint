#!/usr/bin/env python3
"""Benchmark base, forward-AD, adjoint, and full-gradient runs.

Usage:
    python3 tests/benchmark.py --repeats 3

GPT process time is measured with time.perf_counter() around run_gpt_ad().
The end-to-end time is measured around gpt_ad.gradient() (which also performs
conversion, trajectory I/O, the symplectic check, and seed construction).
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad import (  # noqa: E402
    Config, gradient, read_state_jacobian, read_trajectory, write_seed,
)
from gpt_ad.deck import convert_deck  # noqa: E402
from gpt_ad.metrics import terminal_gradient  # noqa: E402
from gpt_ad.runner import run_gpt_ad  # noqa: E402
from gpt_ad.symplectic import check_matrices  # noqa: E402


WORK = ROOT / "tests" / "_bench"


def _timed_run(deck: Path, work: Path, *, output: str, repeats: int,
               threads: int = 0):
    times = []
    last = None
    for _ in range(repeats):
        t0 = time.perf_counter()
        last = run_gpt_ad(deck, work, output=output, threads=threads)
        times.append(time.perf_counter() - t0)
        if last.returncode != 0:
            raise RuntimeError(f"GPT failed for {deck}: {last.stderr[-500:]}")
    return sorted(times)[len(times) // 2], times, last


def _case(name, deck_text, metric, selectors, repeats, threads=0):
    work = WORK / name
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    deck = work / "source.in"
    deck.write_text(deck_text)

    # Base: ordinary GPT elements, no AD controller.
    base_med, base_all, _ = _timed_run(
        deck, work, output="base.gdf", repeats=repeats, threads=threads)

    converted = convert_deck(
        deck, mode="forward", selectors=selectors, output_deck=work / "forward.in")
    forward_med, forward_all, _ = _timed_run(
        work / "forward.in", work, output="forward.gdf", repeats=repeats,
        threads=threads)

    traj = read_trajectory(work / "ad_traj.bin")
    jac = read_state_jacobian(work / "ad_state.bin")
    states, alive, T = traj.final()
    if jac.get("coupled"):
        sym = check_matrices([jac["global_matrix"]], T=T, tol=1e-5)
    else:
        sym = check_matrices(jac["matrices"], T=T, tol=1e-5)
    seed = terminal_gradient(metric, states, alive)
    write_seed(work / "ad_seed.bin", seed)
    convert_deck(
        deck, mode="adjoint", traj="ad_traj.bin", seed="ad_seed.bin",
        grad="ad_grad.txt", selectors=converted.selectors, T=T,
        output_deck=work / "adjoint.in")
    adj_med, adj_all, _ = _timed_run(
        work / "adjoint.in", work, output="adjoint.gdf", repeats=repeats,
        threads=threads)

    # End-to-end convenience API (includes conversion, I/O, gate, seed, etc.).
    e2e_work = WORK / (name + "_e2e")
    if e2e_work.exists():
        shutil.rmtree(e2e_work)
    t0 = time.perf_counter()
    grad_result = gradient(
        deck, e2e_work, metric, selectors=list(converted.selectors),
        symplectic_tol=1e-5, config=Config(threads=threads))
    e2e = time.perf_counter() - t0

    nrec = len(traj.times)
    result = {
        "case": name,
        "npar": traj.npar,
        "nparams": len(converted.selectors),
        "metric": metric,
        "repeats": repeats,
        "base_s": base_med,
        "forward_s": forward_med,
        "adjoint_s": adj_med,
        "base_all_s": base_all,
        "forward_all_s": forward_all,
        "adjoint_all_s": adj_all,
        "e2e_gradient_s": e2e,
        "forward_over_base": forward_med / base_med,
        "adjoint_over_base": adj_med / base_med,
        "gradient_solves_over_base": (forward_med + adj_med) / base_med,
        "trajectory_records": nrec,
        "trajectory_bytes": (work / "ad_traj.bin").stat().st_size,
        "state_bytes": (work / "ad_state.bin").stat().st_size,
        "symplectic_relative": sym.relative,
        "available": grad_result.available,
        "gradients": grad_result.gradients,
    }
    print(json.dumps(result, indent=2))
    return result


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--threads", type=int, default=0,
                    help="0 lets GPT/OpenMP choose; positive caps both")
    ap.add_argument("--out", default=str(WORK / "results.json"))
    args = ap.parse_args()
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)

    beams = {
        "quad_single": (
            (ROOT / "examples" / "quadrupole.in").read_text(),
            "mean_x", ["quad1.L", "quad1.G", "quad1.b1"],
        ),
        "quad_beam20": (
            (ROOT / "examples" / "quad_beam.in").read_text(),
            "emittance_x", ["quad1.L", "quad1.G", "quad1.b1"],
        ),
        "quad_beam200": (
            (ROOT / "examples" / "quad_beam.in").read_text().replace(
                "nps = 20 ;", "nps = 200 ;"),
            "emittance_x", ["quad1.L", "quad1.G", "quad1.b1"],
        ),
        "solenoid_single": (
            (ROOT / "examples" / "solenoid.in").read_text(),
            "mean_x", ["solenoid1.R", "solenoid1.I"],
        ),
    }
    results = []
    for name, (text, metric, selectors) in beams.items():
        results.append(_case(name, text, metric, selectors, args.repeats,
                             threads=args.threads))
    Path(args.out).write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
