"""Built-in terminal gradients (adjoint seeds) for common beam statistics.

Each function returns dM/dz_i for every final particle state z_i =
(x,y,z,GBx,GBy,GBz).  The adjoint pass then turns these seeds into dM/dtheta
for every selected GPT field-element parameter in one backwards solve.
"""
from __future__ import annotations

import inspect
import math
from typing import Callable, Sequence

COORD = {
    "x": 0, "y": 1, "z": 2,
    "px": 3, "py": 4, "pz": 5,
    "GBx": 3, "GBy": 4, "GBz": 5,
}


def _alive_indices(alive: Sequence[bool]) -> list[int]:
    return [i for i, a in enumerate(alive) if a]


def terminal_gradient(name: str,
                      states: Sequence[Sequence[float]],
                      alive: Sequence[bool]) -> list[list[float]]:
    """Return the adjoint seed matrix for a named statistic."""
    if len(states) != len(alive):
        raise ValueError("states and alive must have the same length")
    idx = _alive_indices(alive)
    if not idx:
        raise ValueError("no alive particles at the final time")
    N = len(idx)
    grad = [[0.0] * 6 for _ in states]
    n = name.strip()

    if n.startswith("mean_"):
        c = COORD[n[5:]]
        for i in idx:
            grad[i][c] = 1.0 / N
        return grad

    if n.startswith("rms_") or n.startswith("std_"):
        c = COORD[n[4:]]
        mean = sum(states[i][c] for i in idx) / N
        var = sum((states[i][c] - mean) ** 2 for i in idx) / N
        rms = math.sqrt(var)
        if rms <= 0.0:
            raise ValueError(f"{n}: RMS is zero; the derivative is not defined")
        for i in idx:
            grad[i][c] = (states[i][c] - mean) / (N * rms)
        return grad

    if n.startswith("emittance_"):
        plane = n[len("emittance_"):]
        if plane in {"x", "y", "z"}:
            cz = {"x": 0, "y": 1, "z": 2}[plane]
            cp = {"x": 3, "y": 4, "z": 5}[plane]
        else:
            raise ValueError("emittance_<plane> must use plane x, y or z")
        z = [states[i][cz] for i in idx]
        p = [states[i][cp] for i in idx]
        A = sum(v * v for v in z) / N
        B = sum(v * v for v in p) / N
        C = sum(z[i] * p[i] for i in idx) / N
        eps2 = A * B - C * C
        if eps2 <= 0.0:
            raise ValueError(f"{n}: emittance is zero or negative; derivative undefined")
        eps = math.sqrt(eps2)
        for k, i in enumerate(idx):
            grad[i][cz] = (B * z[k] - C * p[k]) / (N * eps)
            grad[i][cp] = (A * p[k] - C * z[k]) / (N * eps)
        return grad

    raise ValueError(
        f"unknown metric '{name}'; use mean_<coord>, rms_<coord>, std_<coord> "
        "or emittance_<x|y|z>, or pass a callable to gradient()")


def callable_seed(fn: Callable,
                  states: Sequence[Sequence[float]],
                  alive: Sequence[bool]) -> list[list[float]]:
    """Invoke a user metric callback and return its terminal-gradient matrix.

    The callback may accept (states, alive) or (states).  It may return either
    just the gradient matrix, or (metric_value, gradient_matrix).
    """
    try:
        sig = inspect.signature(fn)
        positional = [p for p in sig.parameters.values()
                      if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)]
    except (TypeError, ValueError):
        positional = [None, None]
    result = fn(states, alive) if len(positional) >= 2 else fn(states)
    if isinstance(result, tuple) and len(result) == 2:
        result = result[1]
    grad = [[float(x) for x in row] for row in result]
    if len(grad) != len(states) or any(len(row) != 6 for row in grad):
        raise ValueError("metric callback must return an N x 6 terminal-gradient matrix")
    return grad


def apply_alive_mask(grad: Sequence[Sequence[float]],
                     alive: Sequence[bool]) -> list[list[float]]:
    return [[x if alive[i] else 0.0 for x in grad[i]]
            for i in range(len(grad))]
