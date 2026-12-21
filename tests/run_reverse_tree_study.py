#!/usr/bin/env python3
"""Multi-scenario spacecharge3Dtree study for the reverse-perturbation path.

This is a heavier tree study (not part of the default validation suite).  Each
case compares ``gradient_reverse`` with a stock-GPT central difference of the
same deck.  The reverse path uses the stock tree dynamics and differentiates
only the selected external quadrupole parameter; no tree derivative is used.

Run from the project root, for example::

    PYTHONPATH=python python3 tests/run_reverse_tree_study.py \
        --out tests/_work_reverse_tree --only baseline highdensity

Requires the stock GPT executable (``GPT_STOCK`` or --stock) and the built
``gpt_ad.exe``.  The ``complex`` and ``fodo4`` cases use explicit strong-
focusing precision settings.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "tests"))

from gpt_ad import Config, gradient_reverse  # noqa: E402
from run_spacecharge3d_tree_error import make_deck, run_stock  # noqa: E402

DEFAULT_STOCK = Path(os.environ.get(
    "GPT_STOCK", "/mnt/c/Program Files/General Particle Tracer/bin/gpt.exe"))
if not DEFAULT_STOCK.is_file():
    _alt = Path(os.environ.get("GPT_STOCK", "gpt.exe"))
    if _alt.is_file():
        DEFAULT_STOCK = _alt
CASES = ["baseline", "highdensity", "largeN", "long", "spread0",
         "spread30", "complex", "fodo4"]


def case_config(name: str) -> dict:
    D = dict(N=64, dp=0.1, n=0.02, T=1e-9,
             sc="spacecharge3Dtree(0.5);", accuracy=14, dtmax=1e-11,
             h=0.005, eps=1e-5)
    if name == "highdensity":
        D["n"] = 10.0
    elif name == "largeN":
        D.update(N=256, n=64 * 0.02 / 256)
    elif name == "long":
        D["T"] = 16e-9
    elif name == "spread0":
        D["dp"] = 0.0
    elif name == "spread30":
        D["dp"] = 0.3
    elif name == "complex":
        D.update(T=2.5e-9, accuracy=14, dtmax=1e-12, h=0.00125)
    elif name == "fodo4":
        D.update(T=3.2e-9, accuracy=14, dtmax=1e-12, h=0.0005)
    return D


def elements_for(name: str, G: float) -> list[str]:
    if name == "complex":
        # quadrupole + finite solenoid (same order as the tree error study)
        return [f'quadrupole("wcs","z",0.05,0.1,{G:.12g},0.5);',
                'solenoid("wcs","z",0.15,0.05,4000);']
    if name == "fodo4":
        out = []
        for i in range(4):
            g = (G if i == 0 else 0.05) * ((-1) ** i)
            out.append(f'quadrupole("wcs","z",{0.05 + 0.1*i:.12g},0.04,'
                       f'{g:.12g},500);')
        return out
    return [f'quadrupole("wcs","z",0.05,0.1,{G:.12g},0.5);']


def make_case_deck(D: dict, name: str, G: float) -> str:
    return make_deck(
        D["N"], D["dp"], D["n"], elements_for(name, G), D["T"], D["sc"],
        accuracy=D["accuracy"], dtmax=D["dtmax"])


def run_case(name: str, out: Path, stock: Path, epsilon: float,
             timeout: float) -> dict:
    D = case_config(name)
    work = out / name
    work.mkdir(parents=True, exist_ok=True)
    deck = work / "deck.in"
    deck.write_text(make_case_deck(D, name, 5.0))
    row = {"name": name, "settings": D, "epsilon": epsilon}
    t0 = time.perf_counter()
    try:
        r = gradient_reverse(
            deck, work / "reverse", "rms_x", selectors=["quad1.G"],
            epsilon=epsilon, config=Config(symplectic_enabled=False),
            timeout=timeout)
    except Exception as exc:  # keep the rest of a study running
        row["reverse_error"] = repr(exc)
        print(f"{name}: REVERSE ERROR {exc}", flush=True)
        return row
    wall = time.perf_counter() - t0
    if not r.available:
        row["reverse_error"] = r.reason
        print(f"{name}: unavailable: {r.reason}", flush=True)
        return row
    row["reverse"] = {
        "gradient": r.gradients["quad1.G"],
        "base_seconds": r.base_seconds,
        "reverse_seconds": r.reverse_seconds,
        "wall_seconds": wall,
    }
    print(f"{name}: reverse={r.gradients['quad1.G']:.12g} "
          f"time={r.base_seconds + r.reverse_seconds:.3f}s", flush=True)

    # Stock central difference on the same deck settings.
    vals = []
    fd_work = work / "fd"
    fd_work.mkdir(exist_ok=True)
    t1 = time.perf_counter()
    try:
        for sign in (-1, 1):
            text = make_case_deck(D, name, 5.0 + sign * D["h"])
            vals.append(run_stock(fd_work, text, f"fd_{sign:+d}", stock,
                                  timeout))
    except Exception as exc:
        row["fd_error"] = repr(exc)
        print(f"{name}: FD ERROR {exc}", flush=True)
        return row
    ref = (vals[1] - vals[0]) / (2.0 * D["h"])
    row["fd"] = ref
    row["fd_seconds"] = time.perf_counter() - t1
    row["relative_error"] = (row["reverse"]["gradient"] - ref) / max(abs(ref), 1e-300)
    print(f"{name}: fd={ref:.12g} rel_err={row['relative_error']:.3e} "
          f"fd_time={row['fd_seconds']:.3f}s", flush=True)
    return row


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default=str(ROOT / "tests" / "_work_reverse_tree"))
    p.add_argument("--only", nargs="*", choices=CASES, default=None)
    p.add_argument("--stock", default=str(DEFAULT_STOCK))
    p.add_argument("--epsilon", type=float, default=1e-5)
    p.add_argument("--timeout", type=float, default=1800.0)
    args = p.parse_args()
    names = args.only or CASES
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    stock = Path(args.stock)
    rows = []
    for name in names:
        rows.append(run_case(name, out, stock, args.epsilon, args.timeout))
        (out / "results.json").write_text(json.dumps(rows, indent=2))
    print("wrote", out / "results.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
