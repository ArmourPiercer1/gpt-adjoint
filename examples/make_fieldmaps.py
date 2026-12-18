#!/usr/bin/env python3
"""Regenerate the small GDF test maps used by the field-map examples/tests.

Requires ``easygdf`` and ``numpy``.  The generated files are committed so the
runtime and validation do not depend on those optional packages.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

try:
    import easygdf
except ImportError as exc:  # pragma: no cover - developer utility
    raise SystemExit("install easygdf and numpy to regenerate the maps") from exc


def blocks(columns):
    return [
        {"name": name, "value": np.ascontiguousarray(value.ravel()),
         "children": []}
        for name, value in columns
    ]


def main() -> None:
    out = Path(__file__).resolve().parent / "fieldmaps"
    out.mkdir(exist_ok=True)
    xs = np.linspace(-0.1, 0.1, 11)
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    easygdf.save(
        str(out / "b3d_quad.gdf"),
        blocks=blocks([("x", X), ("y", Y), ("z", Z),
                       ("Bx", Y), ("By", X), ("Bz", np.zeros_like(X))]),
    )
    xs = np.linspace(-0.2, 0.2, 5)
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    easygdf.save(
        str(out / "e3d_uniform.gdf"),
        blocks=blocks([("x", X), ("y", Y), ("z", Z),
                       ("Ex", np.zeros_like(X)), ("Ey", np.zeros_like(X)),
                       ("Ez", np.full_like(X, 1000.0))]),
    )
    r = np.linspace(0, 0.02, 11)
    z = np.linspace(-0.1, 0.1, 21)
    R, Z = np.meshgrid(r, z, indexing="ij")
    easygdf.save(
        str(out / "b2d_linear.gdf"),
        blocks=blocks([("r", R), ("z", Z),
                       ("Br", -0.25 * R), ("Bz", 0.1 + 0.5 * Z)]),
    )
    easygdf.save(
        str(out / "e2d_linear.gdf"),
        blocks=blocks([("r", R), ("z", Z),
                       ("Er", -500.0 * R), ("Ez", 1000.0 + 1000.0 * Z)]),
    )


if __name__ == "__main__":
    main()
