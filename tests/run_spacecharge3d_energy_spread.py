#!/usr/bin/env python3
"""Energy-spread study for the GPT space-charge models.

This is a heavier study script, not part of the default validation suite.
It needs the stock ``gpt.exe``, ``numpy`` and ``easygdf``:

    PYTHONPATH=python python3 tests/run_spacecharge3d_energy_spread.py \
        --out tests/_work_sc3d_energy

The deck uses 64 macro-particles, 55 um-scale separation, a fringe
quadrupole and a two-stream longitudinal momentum distribution pz0 +/- dp.
For each energy spread the script computes:

* central-difference gradients of stock spacecharge3D, spacecharge3Dtree and
  spacecharge3Dmesh;
* the weak, non-symplectic adjoint gradient of spacecharge3D;
* the canonical-gate residual of the spacecharge3D transport.

The mesh value uses MeshNtotal=21 (a convergence/accuracy caveat is recorded
in docs/space-charge.md).  The output JSON/CSV contains the raw values; the
repository also stores a rendered SVG curve in docs/.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad import Config, gradient  # noqa: E402
from gpt_ad.io import read_state_jacobian  # noqa: E402
from gpt_ad.runner import run_gpt_ad  # noqa: E402


DEFAULT_STOCK = Path("/mnt/c/Program Files/General Particle Tracer/bin/gpt.exe")
STOCK = DEFAULT_STOCK
DP_VALUES = [0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4]
NPART = 64
MACRO_CHARGE = 0.02
QUAD_G = 5.0
FD_STEP = 0.005


def energy_spread(dp: float) -> float:
    p0 = math.sqrt(1.1**2 - 1.0)
    ghi = math.sqrt(1.0 + (p0 + dp) ** 2)
    glo = math.sqrt(1.0 + (p0 - dp) ** 2)
    return (ghi - glo) / (ghi + glo)


def make_deck(sc_element: str, dp: float) -> str:
    p0 = math.sqrt(1.1**2 - 1.0)
    lines = ["accuracy(12,12);", "G0 = 1.1;", "p0 = sqrt(G0^2-1);"]
    for i in range(NPART):
        ix = i % 4
        iy = (i // 4) % 4
        iz = i // 16
        x = (ix - 1.5) * (4e-6 / 3.0)
        y = (iy - 1.5) * (4e-6 / 3.0)
        z = -0.05 + (iz - 1.5) * (4e-6 / 3.0)
        pz = p0 + (dp if i % 2 == 0 else -dp)
        lines.append(
            f'setstartpar("beam", {x:.17g}, {y:.17g}, {z:.17g}, '
            f'0, 0, {pz:.17g}, me, qe, {MACRO_CHARGE:.17g});')
    lines += [
        'setrmacrodist("beam", "u", 1e-12, 0);',
        'quadrupole("wcs","z",0.05, 0.1, 5.0, 0.5);',
        sc_element,
        'tout(1e-9);',
    ]
    return "\n".join(lines) + "\n"


def read_rms_x(gdf_path: Path) -> float:
    import easygdf
    data = easygdf.load(str(gdf_path))
    block = [b for b in data["blocks"] if b["name"] == "time"][-1]
    cols = {c["name"]: np.asarray(c["value"]) for c in block["children"]}
    x = cols["x"]
    return float(np.sqrt(np.mean((x - x.mean()) ** 2)))


def gate_residual_from_state(state_path: Path) -> float:
    """Fast numpy version of the coupled canonical gate for the study."""
    data = read_state_jacobian(state_path)
    if not data.get("coupled"):
        raise ValueError("expected a coupled N-body state Jacobian")
    M = np.asarray(data["global_matrix"], dtype=float)
    n = M.shape[0]
    if n % 6:
        raise ValueError("coupled matrix dimension is not a multiple of 6")
    O = np.zeros((n, n), dtype=float)
    for i in range(n // 6):
        o = 6 * i
        for a in range(3):
            O[o + a, o + 3 + a] = 1.0
            O[o + 3 + a, o + a] = -1.0
    S = M.T @ O @ M - O
    return float(np.linalg.norm(S) / np.linalg.norm(O))


def render_svg(rows: list[dict], path: Path) -> None:
    """Render the three relative-error curves without third-party plotting."""
    width, height = 920, 540
    left, right, top, bottom = 82, 34, 54, 74
    xmax = max(r["energy_spread"] for r in rows) * 100.0
    xmax = 14.0
    ymin, ymax = 1e-5, 1e1  # percent
    plot_w = width - left - right
    plot_h = height - top - bottom

    def xp(es):
        return left + (es * 100.0 / xmax) * plot_w

    def yp(v):
        v = max(v, ymin)
        t = (math.log10(v) - math.log10(ymin)) / (
            math.log10(ymax) - math.log10(ymin))
        return top + (1.0 - t) * plot_h

    series = [
        ("rel_weak_ad_vs_fd3d", "#1f77b4", "weak 3D adjoint vs 3D FD"),
        ("rel_tree_vs_3d", "#2ca02c", "tree FD vs 3D FD"),
        ("rel_mesh_vs_3d", "#d62728", "mesh FD vs 3D FD"),
    ]
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="460" y="27" text-anchor="middle" '
        'font-family="sans-serif" font-size="17" font-weight="bold">'
        'Space-charge gradient error vs initial energy spread</text>',
        '<text x="460" y="45" text-anchor="middle" '
        'font-family="sans-serif" font-size="11" fill="#444">'
        'N=64 macro-particles, n=0.02, fringe quadrupole, metric rms_x, '
        'fractional G spread</text>',
        f'<rect x="{left}" y="{top}" width="{plot_w}" height="{plot_h}" '
        'fill="none" stroke="#333" stroke-width="1"/>',
    ]
    # y grid and labels
    for exp in range(-5, 2):
        val = 10.0 ** exp
        y = yp(val)
        parts.append(f'<line x1="{left}" y1="{y:.1f}" x2="{left+plot_w}" '
                     f'y2="{y:.1f}" stroke="#e3e3e3" stroke-width="0.7"/>')
        parts.append(f'<text x="{left-8}" y="{y+4:.1f}" text-anchor="end" '
                     'font-family="sans-serif" font-size="10">'
                     f'{val:g}%</text>')
    # x ticks
    for tick in range(0, 15, 2):
        x = xp(tick / 100.0)
        parts.append(f'<line x1="{x:.1f}" y1="{top}" x2="{x:.1f}" '
                     f'y2="{top+plot_h}" stroke="#f0f0f0" stroke-width="0.7"/>')
        parts.append(f'<text x="{x:.1f}" y="{top+plot_h+18}" '
                     'text-anchor="middle" font-family="sans-serif" '
                     f'font-size="10">{tick}</text>')
    parts += [
        f'<text x="{left+plot_w/2}" y="{height-22}" text-anchor="middle" '
        'font-family="sans-serif" font-size="12">'
        'initial energy spread, σ(G)/mean(G) [%]</text>',
        f'<text x="19" y="{top+plot_h/2}" text-anchor="middle" '
        'font-family="sans-serif" font-size="12" '
        f'transform="rotate(-90 19 {top+plot_h/2})">'
        'relative gradient difference [%] (log scale)</text>',
    ]
    # curves
    for key, color, label in series:
        pts = []
        for row in rows:
            v = row[key] * 100.0
            if v < ymin:
                continue
            pts.append(f'{xp(row["energy_spread"]):.1f},{yp(v):.1f}')
        parts.append(f'<polyline fill="none" stroke="{color}" '
                     f'stroke-width="2" points="{" ".join(pts)}"/>')
        for row in rows:
            v = row[key] * 100.0
            if v < ymin:
                continue
            parts.append(f'<circle cx="{xp(row["energy_spread"]):.1f}" '
                         f'cy="{yp(v):.1f}" r="3" fill="{color}"/>')
    # legend
    lx, ly = left + 14, top + 14
    for i, (_, color, label) in enumerate(series):
        y = ly + i * 19
        parts.append(f'<line x1="{lx}" y1="{y}" x2="{lx+26}" y2="{y}" '
                     f'stroke="{color}" stroke-width="2"/>')
        parts.append(f'<text x="{lx+34}" y="{y+4}" font-family="sans-serif" '
                     f'font-size="11">{label}</text>')
    parts.append('</svg>')
    path.write_text("\n".join(parts) + "\n")


def run_stock(work: Path, deck: str, name: str) -> float:
    for attempt in range(5):
        (work / "deck.in").write_text(deck)
        run = run_gpt_ad(work / "deck.in", work, output=name + ".gdf",
                         exe=STOCK)
        gdf = work / (name + ".gdf")
        if run.returncode == 0 and gdf.exists() and gdf.stat().st_size > 0:
            return read_rms_x(gdf)
        time.sleep(0.5)
    raise RuntimeError(f"stock GPT failed for {name}: "
                       + (run.stderr + run.stdout)[-500:])


def stock_gradient(work: Path, sc_element: str, dp: float, label: str) -> float:
    base = make_deck(sc_element, dp)
    vals = []
    for sign in (-1, 1):
        deck = base.replace(
            f"{QUAD_G:.1f}, 0.5",
            f"{QUAD_G + sign * FD_STEP:.12g}, 0.5")
        vals.append(run_stock(work, deck, f"{label}_fd{sign}"))
    return (vals[1] - vals[0]) / (2.0 * FD_STEP)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "tests" / "_work_sc3d_energy"))
    ap.add_argument("--gpt-exe", default=str(DEFAULT_STOCK))
    ap.add_argument("--svg", default=None,
                    help="optional SVG output path for the error curves")
    args = ap.parse_args()
    global STOCK
    STOCK = Path(args.gpt_exe).resolve()
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for dp in DP_VALUES:
        spread = energy_spread(dp)
        row = {"dp": dp, "energy_spread": spread}
        print(f"case dp={dp} spread={spread:.4%}", flush=True)

        for label, element in [
            ("3d", "spacecharge3D();"),
            ("tree", "spacecharge3Dtree(0.5);"),
            ("mesh", 'spacecharge3Dmesh("MeshNtotal",21,21,21);'),
        ]:
            row["g_fd_" + label] = stock_gradient(
                out, element, dp, label)
            print(f"  fd {label}: {row['g_fd_' + label]:.12g}", flush=True)

        deck_path = out / "deck_3d_ad.in"
        deck_path.write_text(make_deck("spacecharge3D();", dp))
        res = gradient(
            deck_path, out / "ad3d", "rms_x", selectors=["quad1.G"],
            config=Config(enable_weak_space_charge=True,
                          symplectic_enabled=False))
        if not res.available or not res.gradients:
            raise RuntimeError(res.reason or "weak adjoint failed")
        row["g_weak_ad_3d"] = res.gradients["quad1.G"]
        row["gate_rel_3d"] = gate_residual_from_state(
            out / "ad3d" / "ad_state.bin")
        print(f"  weak adjoint: {row['g_weak_ad_3d']:.12g} "
              f"gate={row['gate_rel_3d']:.3e}", flush=True)
        rows.append(row)

    for row in rows:
        g3 = row["g_fd_3d"]
        row["rel_weak_ad_vs_fd3d"] = abs(
            row["g_weak_ad_3d"] - g3) / max(abs(g3), 1e-300)
        row["rel_tree_vs_3d"] = abs(
            row["g_fd_tree"] - g3) / max(abs(g3), 1e-300)
        row["rel_mesh_vs_3d"] = abs(
            row["g_fd_mesh"] - g3) / max(abs(g3), 1e-300)

    json_path = out / "spacecharge3d-energy-spread.json"
    json_path.write_text(json.dumps(rows, indent=2) + "\n")
    csv_path = out / "spacecharge3d-energy-spread.csv"
    with csv_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {json_path}")
    print(f"wrote {csv_path}")
    if args.svg:
        render_svg(rows, Path(args.svg))
        print(f"wrote {args.svg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
