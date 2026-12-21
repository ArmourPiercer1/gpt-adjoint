#!/usr/bin/env python3
"""Validation of the nonlinear small-peak reverse-perturbation gradient.

Requires the built ``gpt-ad/build/bin/gpt_ad.exe`` plus stock ``gpt.exe``,
``numpy`` and ``easygdf`` (for the stock-space-charge FD reference).  Run::

    PYTHONPATH=python python3 tests/run_reverse_validation.py

The electric and quadrupole cases compare with the production continuous
adjoint references.  The tree case runs a small ``spacecharge3Dtree`` deck and
compares with a stock-GPT central difference; the reverse method never asks
for a true tree derivative.
"""
from __future__ import annotations

import json
import math
import os
import re
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "tests"))

from gpt_ad import Config, gradient_reverse  # noqa: E402
from gpt_ad.runner import run_gpt_ad  # noqa: E402
from run_spacecharge3d_tree_error import make_deck, run_stock, read_rms_x  # noqa: E402

WORK = ROOT / "tests" / "_work_reverse_validation"
STOCK = Path(os.environ.get(
    "GPT_STOCK", "/mnt/c/Program Files/General Particle Tracer/bin/gpt.exe"))
if not STOCK.is_file() and Path(os.environ.get("GPT_STOCK", "gpt.exe")).is_file():
    STOCK = Path(os.environ.get("GPT_STOCK", "gpt.exe"))


def relerr(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def deck_with_accuracy(src: Path, dst: Path, accuracy: int = 14) -> Path:
    text = src.read_text()
    text = re.sub(r"accuracy\([^;]*\);", "", text)
    dst.write_text(f"accuracy({accuracy},{accuracy});\n" + text)
    return dst


def run_reverse(deck: Path, name: str, metric: str, *,
                epsilon: float = 1e-5, max_step: float | None = None,
                selectors=None):
    return gradient_reverse(
        deck, WORK / name, metric, selectors=selectors,
        epsilon=epsilon, max_step=max_step,
        config=Config(symplectic_enabled=False))


def tree_deck(path: Path, G: float) -> Path:
    text = make_deck(
        32, 0.1, 0.02,
        [f'quadrupole("wcs","z",0.05, 0.1, {G:.12g}, 0.5);'],
        1e-9, "spacecharge3Dtree(0.5);", accuracy=14, dtmax=1e-11)
    path.write_text(text)
    return path


def tree_fd() -> float:
    vals = []
    for sign in (-1, 1):
        deck = tree_deck(WORK / f"tree_fd_{sign:+d}.in", 5.0 + sign * 0.005)
        vals.append(run_stock(WORK, deck.read_text(),
                              f"tree_fd_{sign:+d}", STOCK, 900))
    return (vals[1] - vals[0]) / 0.01


def main() -> int:
    WORK.mkdir(parents=True, exist_ok=True)
    failures = []
    rows = []

    def check(name, cond, detail=""):
        print(("PASS " if cond else "FAIL ") + name +
              (("  " + detail) if detail else ""))
        if not cond:
            failures.append(name)

    # Uniform electric field (no magnetic canonical transform).
    uniform = deck_with_accuracy(
        ROOT / "examples" / "uniform_field.in", WORK / "uniform.in")
    t0 = time.time()
    r = run_reverse(uniform, "uniform", "mean_z", max_step=1e-11)
    check("uniform reverse available", r.available, r.reason or "")
    known_uniform = -8.536856841052174e-8
    if r.gradients:
        got = r.gradients["erect1.E"]
        check("uniform reverse dmean_z/dE",
              relerr(got, known_uniform) < 1e-4, f"got {got:.12g}")
        rows.append({"case": "uniform", "gradient": got,
                     "reference": known_uniform,
                     "rel_err": relerr(got, known_uniform),
                     "seconds": time.time() - t0,
                     "base_s": r.base_seconds, "reverse_s": r.reverse_seconds})

    # Fringe quadrupole (static magnetic canonical transform).
    quad = deck_with_accuracy(
        ROOT / "examples" / "quadrupole.in", WORK / "quad.in")
    t0 = time.time()
    r = run_reverse(quad, "quad", "mean_x", max_step=1e-11)
    check("quad reverse available", r.available, r.reason or "")
    known_quad = 1.5237940446403977e-4
    if r.gradients:
        got = r.gradients["quad1.G"]
        check("quad reverse dmean_x/dG",
              relerr(got, known_quad) < 5e-4, f"got {got:.12g}")
        rows.append({"case": "quad", "gradient": got,
                     "reference": known_quad,
                     "rel_err": relerr(got, known_quad),
                     "seconds": time.time() - t0,
                     "base_s": r.base_seconds, "reverse_s": r.reverse_seconds})

    # Stock treecode: reverse method must work without a tree derivative.
    deck = tree_deck(WORK / "tree.in", 5.0)
    t0 = time.time()
    r = run_reverse(deck, "tree", "rms_x", max_step=None,
                    selectors=["quad1.G"])
    check("tree reverse available", r.available, r.reason or "")
    if r.gradients:
        fd = tree_fd()
        got = r.gradients["quad1.G"]
        check("tree reverse d rms_x/dG",
              relerr(got, fd) < 5e-3, f"got {got:.12g}, FD {fd:.12g}")
        rows.append({"case": "tree", "gradient": got, "reference": fd,
                     "rel_err": relerr(got, fd),
                     "seconds": time.time() - t0,
                     "base_s": r.base_seconds, "reverse_s": r.reverse_seconds})

    (WORK / "results.json").write_text(json.dumps(rows, indent=2))
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all reverse-perturbation validation checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
