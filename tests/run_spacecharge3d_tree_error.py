#!/usr/bin/env python3
"""Stock-GPT finite-difference scans for the spacecharge3Dtree error report.

This is a heavy study script, not part of the default validation suite.  It
reproduces the tree-vs-spacecharge3D finite-difference model-gap tables in
``docs/spacecharge3d-tree-error.md``.  The weak-adjoint columns in the
committed report CSVs were measured separately with the API; the tree
gradient itself must be referenced to stock GPT central differences.

The complex-solenoid and localized-FODO scans use an explicit
``dtmax = 1e-12`` and ``accuracy(14,14)``.  GPT's ``tmax`` is a stop time, not
a maximum timestep; copy the precision protocol from the report when
retesting strong-focusing decks.

Requirements: stock ``gpt.exe``, ``numpy`` and ``easygdf``::

    PYTHONPATH=python python3 tests/run_spacecharge3d_tree_error.py \
        --out tests/_work_sc3d_tree_error
    PYTHONPATH=python python3 tests/run_spacecharge3d_tree_error.py \
        --only complex --out tests/_work_sc3d_tree_error

Use ``--gpt-exe`` if GPT is installed elsewhere.  Multi-quadrupole cases use
localized ``b1=500`` quadrupoles with support +/-0.04 m so local elements do
not overlap; ``b1=0.5`` supports +/-20 m and must not be repeated.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad.runner import run_gpt_ad  # noqa: E402

DEFAULT_STOCK = Path(
    "/mnt/c/Program Files/General Particle Tracer/bin/gpt.exe")
P0 = math.sqrt(1.1 * 1.1 - 1.0)


def q(z, L, G, b1):
    return (f'quadrupole("wcs","z",{z:.12g}, {L:.12g}, '
            f'{G:.12g}, {b1:.12g});')


def sol(z, L, I):
    return f'solenoid("wcs","z",{z:.12g}, {L:.12g}, {I:.12g});'


def energy_spread(dp, G0=1.1):
    p0 = math.sqrt(G0 * G0 - 1.0)
    hi = math.sqrt(1.0 + (p0 + dp) ** 2)
    lo = math.sqrt(1.0 + (p0 - dp) ** 2)
    return (hi - lo) / (hi + lo)


def grid_shape(N):
    return {
        32: (4, 4, 2),
        64: (4, 4, 4),
        128: (4, 4, 8),
        256: (4, 8, 8),
        512: (8, 8, 8),
    }.get(N, (4, 4, max(N // 16, 1)))


def make_deck(N, dp, n, elements, T, sc, size_xy=4e-6, size_z=4e-6,
              accuracy=12, dtmax=None):
    nx, ny, nz = grid_shape(N)
    lines = [
        f"accuracy({accuracy},{accuracy});",
        "G0 = 1.1;",
        "p0 = sqrt(G0^2-1);",
    ]
    if dtmax is not None:
        lines.append(f"dtmax = {dtmax:.17g};")
    for i in range(N):
        ix = i % nx
        iy = (i // nx) % ny
        iz = i // (nx * ny)
        x = (ix - (nx - 1) / 2) * (size_xy / max(nx - 1, 1))
        y = (iy - (ny - 1) / 2) * (size_xy / max(ny - 1, 1))
        z = -0.05 + (iz - (nz - 1) / 2) * (size_z / max(nz - 1, 1))
        pz = P0 + (dp if i % 2 == 0 else -dp)
        lines.append(
            f'setstartpar("beam", {x:.17g}, {y:.17g}, {z:.17g}, '
            f'0, 0, {pz:.17g}, me, qe, {n:.17g});')
    lines.append('setrmacrodist("beam", "u", 1e-12, 0);')
    lines.extend(elements)
    if sc:
        lines.append(sc)
    lines.append(f'tout({T:.17g});')
    return "\n".join(lines) + "\n"


def read_rms_x(path):
    import easygdf
    data = easygdf.load(str(path))
    block = [b for b in data["blocks"] if b["name"] == "time"][-1]
    cols = {c["name"]: np.asarray(c["value"]) for c in block["children"]}
    x = cols["x"]
    return float(np.sqrt(np.mean((x - x.mean()) ** 2)))


def run_stock(work, text, name, stock, timeout):
    out = work / (name + ".gdf")
    err = None
    for attempt in range(4):
        (work / "deck.in").write_text(text)
        run = run_gpt_ad(work / "deck.in", work, output=name + ".gdf",
                         exe=stock, timeout=timeout)
        err = run
        if run.returncode == 0 and out.exists() and out.stat().st_size > 0:
            return read_rms_x(out)
        time.sleep(0.4)
    raise RuntimeError(f"{name}: stock GPT failed: "
                       f"{(err.stderr + err.stdout)[-600:]}")


def fd_grad(work, stock, label, build_elements, T, sc, step,
            dp=0.1, n=0.02, N=64, timeout=300, accuracy=12, dtmax=None):
    vals = []
    for sign in (-1, 1):
        elements = build_elements(sign * step)
        text = make_deck(N, dp, n, elements, T, sc,
                         accuracy=accuracy, dtmax=dtmax)
        vals.append(run_stock(work, text, f"{label}_{sign:+d}", stock, timeout))
    return (vals[1] - vals[0]) / (2.0 * step)


def scan_energy(work, stock, timeout):
    rows = []
    for dp in [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.26, 0.265,
               0.268, 0.27, 0.28, 0.29, 0.3, 0.35, 0.4, 0.44]:
        build = lambda d: [
            f'quadrupole("wcs","z",0.05, 0.1, {5.0 + d:.12g}, 0.5);']
        gt = fd_grad(work, stock, f"energy_tree_{dp}", build, 1e-9,
                     "spacecharge3Dtree(0.5);", 0.005, dp=dp, timeout=timeout)
        g3 = fd_grad(work, stock, f"energy_3d_{dp}", build, 1e-9,
                     "spacecharge3D();", 0.005, dp=dp, timeout=timeout)
        rows.append({"study": "energy", "dp": dp,
                     "energy_spread": energy_spread(dp),
                     "g_tree": gt, "g_3d": g3,
                     "rel_err_model_vs_tree": abs(g3 - gt) / abs(gt)})
        print(f"energy dp={dp}: err={rows[-1]['rel_err_model_vs_tree']:.4e}",
              flush=True)
    return rows


def scan_long(work, stock, timeout):
    rows = []
    for T in [1e-9, 2e-9, 4e-9, 8e-9, 16e-9]:
        build = lambda d: [
            f'quadrupole("wcs","z",0.05, 0.1, {5.0 + d:.12g}, 0.5);']
        gt = fd_grad(work, stock, f"long_tree_{T}", build, T,
                     "spacecharge3Dtree(0.5);", 0.005, timeout=timeout)
        g3 = fd_grad(work, stock, f"long_3d_{T}", build, T,
                     "spacecharge3D();", 0.005, timeout=timeout)
        rows.append({"study": "long_single", "T": T, "g_tree": gt,
                     "g_3d": g3,
                     "rel_err_model_vs_tree": abs(g3 - gt) / abs(gt)})
        print(f"long T={T}: err={rows[-1]['rel_err_model_vs_tree']:.4e}",
              flush=True)
    for k in [1, 2, 3, 4, 6, 8]:
        T = 0.8e-9 * k
        G = 0.05
        build = lambda d, k=k, G=G: [
            q(0.05 + 0.1 * i, 0.04,
              (G + d if i == 0 else G) * ((-1) ** i), 500.0)
            for i in range(k)]
        gt = fd_grad(work, stock, f"fodo_tree_{k}", build, T,
                     "spacecharge3Dtree(0.5);", 0.0005, timeout=timeout,
                     accuracy=14, dtmax=1e-12)
        g3 = fd_grad(work, stock, f"fodo_3d_{k}", build, T,
                     "spacecharge3D();", 0.0005, timeout=timeout,
                     accuracy=14, dtmax=1e-12)
        rows.append({"study": "localized_fodo", "k": k, "T": T, "G": G,
                     "g_tree": gt, "g_3d": g3,
                     "rel_err_model_vs_tree": abs(g3 - gt) / abs(gt)})
        print(f"fodo k={k}: err={rows[-1]['rel_err_model_vs_tree']:.4e}",
              flush=True)
    return rows


def scan_complex(work, stock, timeout):
    """Precision retest: fixed-total-charge N=256 map.

    The original N=64 h=0.005 scan was finite-N/FD-step sensitive and is
    retained only in the report as a warning.  This scan uses the settings
    that reproduce the stable N=256 rows of the complex table.
    """
    rows = []
    dp = 0.1
    N = 256
    n = 64.0 * 0.02 / N
    for I in [0, 3000, 3500, 4000, 5000, 7500, 10000, 15000, 20000]:
        build = lambda d, I=I: [
            q(0.05, 0.1, 5.0 + d, 0.5),
            sol(0.15, 0.05, I)]
        gt = fd_grad(work, stock, f"complex_tree_{I}", build,
                     2.5e-9, "spacecharge3Dtree(0.5);", 0.00125,
                     dp=dp, n=n, N=N, timeout=timeout,
                     accuracy=14, dtmax=1e-12)
        g3 = fd_grad(work, stock, f"complex_3d_{I}", build,
                     2.5e-9, "spacecharge3D();", 0.00125,
                     dp=dp, n=n, N=N, timeout=timeout,
                     accuracy=14, dtmax=1e-12)
        rows.append({"study": "complex_N256", "dp": dp, "I": I,
                     "N": N, "n": n, "dtmax": 1e-12, "accuracy": 14,
                     "g_tree": gt, "g_3d": g3,
                     "rel_err_model_vs_tree": abs(g3 - gt) / abs(gt)})
        print(f"complex N={N} I={I}: "
              f"err={rows[-1]['rel_err_model_vs_tree']:.4e}", flush=True)
    return rows


def scan_density(work, stock, timeout):
    rows = []
    for dp, ns in [(0.1, [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]),
                   (0.0, [0.02, 0.2, 0.5, 1.0, 2.0, 5.0])]:
        for n in ns:
            build = lambda d: [
                f'quadrupole("wcs","z",0.05, 0.1, {5.0 + d:.12g}, 0.5);']
            gt = fd_grad(work, stock, f"density_tree_{dp}_{n}", build,
                         1e-9, "spacecharge3Dtree(0.5);", 0.005,
                         dp=dp, n=n, timeout=timeout)
            g3 = fd_grad(work, stock, f"density_3d_{dp}_{n}", build,
                         1e-9, "spacecharge3D();", 0.005,
                         dp=dp, n=n, timeout=timeout)
            rows.append({"study": "density", "dp": dp, "n": n, "N": 64,
                         "g_tree": gt, "g_3d": g3,
                         "rel_err_model_vs_tree": abs(g3 - gt) / abs(gt)})
            print(f"density dp={dp} n={n}: "
                  f"err={rows[-1]['rel_err_model_vs_tree']:.4e}", flush=True)
    return rows


def scan_large_N(work, stock, timeout):
    rows = []
    for dp in [0.1, 0.3]:
        for N in [64, 128, 256, 512]:
            n = 64.0 * 0.02 / N
            build = lambda d: [
                f'quadrupole("wcs","z",0.05, 0.1, {5.0 + d:.12g}, 0.5);']
            gt = fd_grad(work, stock, f"N_tree_{dp}_{N}", build, 1e-9,
                         "spacecharge3Dtree(0.5);", 0.005,
                         dp=dp, n=n, N=N, timeout=timeout)
            g3 = fd_grad(work, stock, f"N_3d_{dp}_{N}", build, 1e-9,
                         "spacecharge3D();", 0.005,
                         dp=dp, n=n, N=N, timeout=timeout)
            rows.append({"study": "large_N", "dp": dp, "N": N, "n": n,
                         "g_tree": gt, "g_3d": g3,
                         "rel_err_model_vs_tree": abs(g3 - gt) / abs(gt)})
            print(f"N dp={dp} N={N}: "
                  f"err={rows[-1]['rel_err_model_vs_tree']:.4e}", flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "tests" / "_work_sc3d_tree_error"))
    ap.add_argument("--gpt-exe", default=str(DEFAULT_STOCK))
    ap.add_argument("--only", default="all",
                    choices=["all", "energy", "long", "complex", "density", "N"])
    ap.add_argument("--timeout", type=float, default=300.0,
                    help="seconds per stock GPT run")
    args = ap.parse_args()
    stock = Path(args.gpt_exe).resolve()
    work = Path(args.out).resolve()
    work.mkdir(parents=True, exist_ok=True)
    scans = {
        "energy": scan_energy,
        "long": scan_long,
        "complex": scan_complex,
        "density": scan_density,
        "N": scan_large_N,
    }
    rows = []
    selected = list(scans) if args.only == "all" else [args.only]
    for name in selected:
        print(f"=== {name} ===", flush=True)
        rows.extend(scans[name](work, stock, args.timeout))
    out = work / "tree_error_data.json"
    out.write_text(json.dumps(rows, indent=2) + "\n")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
