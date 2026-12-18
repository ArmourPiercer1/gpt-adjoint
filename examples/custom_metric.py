#!/usr/bin/env python3
"""Example of the caller-owned data-processing layer.

The metric is M = <x^2 + y^2> over the live final particles.  The function
returns its terminal derivative dM/dz_i; the GPT adjoint turns that seed into
dM/dtheta for every selected field-element parameter in one backwards solve.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad import gradient  # noqa: E402


def mean_radius_squared(states, alive):
    idx = [i for i, a in enumerate(alive) if a]
    n = len(idx)
    if n == 0:
        raise ValueError("no live particles")
    grad = [[0.0] * 6 for _ in states]
    for i in idx:
        x, y = states[i][0], states[i][1]
        grad[i][0] = 2.0 * x / n
        grad[i][1] = 2.0 * y / n
    return grad


if __name__ == "__main__":
    result = gradient(
        ROOT / "examples" / "quad_beam.in",
        ROOT / "examples" / "work_custom_metric",
        mean_radius_squared,
        selectors=["quad1.G"],
        symplectic_tol=1e-5,
    )
    print("available:", result.available)
    print("reason:", result.reason)
    print("gradients:", result.gradients)
