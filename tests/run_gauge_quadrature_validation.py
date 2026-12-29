#!/usr/bin/env python3
"""Regression test for the Poincare-gauge quadrature (GitHub issue #1).

The canonical momentum used by the symplectic gate and by every gradient is
built from the Poincare-gauge vector potential

    A(r) = int_0^1 lambda B(lambda r) x r dlambda .

A field localized on a scale ``width`` is seen from a point a distance ``d``
away as a bump of width ``width/|d|`` in ``lambda``.  With a single fixed
rule on ``[0,1]`` the fringe of a long lattice is under-resolved: in the
two-``bzgauss`` 4f relay below the old 16-point rule left a canonical
residual of 4.10e-4 and the gate rejected a transport that is physically
symplectic to 2.9e-6 (the time-stepping floor).  The fix uses an adaptive
Gauss-Kronrod 7/15 rule: every interval carries a local error estimate for
``A`` and ``dA/dr``, and the worst interval is bisected until the summed
estimate is below the tolerance.  The fixed composite Gauss-Legendre rule is
still available through ``gauge_panels`` for diagnostics and A/B comparisons.

Run::

    PYTHONPATH=python python3 tests/run_gauge_quadrature_validation.py

Requires ``gpt-ad/build/bin/gpt_ad.exe`` and, for the finite-difference
reference, stock ``gpt.exe`` plus ``numpy`` and ``easygdf``.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "tests"))

from gpt_ad import Config, gradient, gradient_reverse  # noqa: E402
from gpt_ad.api import check_symplectic  # noqa: E402
from gpt_ad.runner import run_gpt_ad  # noqa: E402

WORK = ROOT / "tests" / "_work_gauge_quadrature"
STOCK = Path(os.environ.get(
    "GPT_STOCK", "/mnt/c/Program Files/General Particle Tracer/bin/gpt.exe"))
if not STOCK.is_file() and Path(os.environ.get("GPT_STOCK", "gpt.exe")).is_file():
    STOCK = Path(os.environ.get("GPT_STOCK", "gpt.exe"))

# Two bzgauss lenses forming a 4f relay for a 300 keV electron.  This is the
# deck from the bug report: 16-point single-panel quadrature -> 4.095e-4.
BASE = (0.266048543, 0.005, -0.266048543, 0.005)
NAMES = ["bzgauss1.amplitude", "bzgauss1.width",
         "bzgauss2.amplitude", "bzgauss2.width"]
T_OUT = 5.1547171e-10


def relay_deck(a1=BASE[0], w1=BASE[1], a2=BASE[2], w2=BASE[3], *,
               start="setparticles", accuracy=12) -> str:
    if start == "setstartpar":
        head = 'setstartpar("beam",1e-5,0,0,0,0,GB);'
    else:
        head = "\n".join([
            'setparticles("beam",1,me,qe,0);',
            'setxdist("beam","d",0);',
            'setydist("beam","d",0);',
            'setzdist("beam","d",0);',
            'setGBxdist("beam","d",1e-5*GB);',
            'setGBydist("beam","d",0);',
            'setGdist("beam","d",G);',
        ])
    return "\n".join([
        "E0=300e3;",
        "G=1+abs(qe)*E0/(me*c^2);",
        "GB=sqrt(G*G-1);",
        f"accuracy({accuracy},{accuracy});",
        head,
        f'bzgauss("wcs","z",0.030,{a1:.12g},{w1:.12g},9);',
        f'bzgauss("wcs","z",0.090,{a2:.12g},{w2:.12g},9);',
        f"tout({T_OUT});",
        "",
    ])


def mean_x(path: Path) -> float:
    import easygdf
    data = easygdf.load(str(path))
    block = [b for b in data["blocks"] if b["name"] == "time"][-1]
    cols = {c["name"]: np.asarray(c["value"]) for c in block["children"]}
    return float(np.mean(cols["x"]))


def stock_mean_x(name: str, text: str) -> float:
    deck = WORK / f"{name}.in"
    deck.write_text(text)
    out = WORK / f"{name}.gdf"
    if out.exists():
        out.unlink()
    run = run_gpt_ad(deck, WORK, output=out.name, exe=STOCK, timeout=600)
    if run.returncode != 0 or not out.is_file():
        raise RuntimeError(f"{name}: stock GPT failed:\n{run.stderr[-600:]}")
    return mean_x(out)


def fd_mean_x(idx: int, h: float = 1e-5, accuracy: int = 16) -> float:
    """Central difference of mean_x with respect to parameter *idx*.

    The step is *relative* (``h``), which keeps the truncation error of the
    smooth 4f response below the 1e-8 level for a 1e-5 step.
    """
    vals = []
    for sign in (-1, 1):
        args = list(BASE)
        args[idx] *= 1.0 + sign * h
        vals.append(stock_mean_x(
            f"fd{idx}{sign:+d}",
            relay_deck(*args, start="setstartpar", accuracy=accuracy)))
    return (vals[1] - vals[0]) / (2.0 * h * BASE[idx])


def relerr(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-300)


def main() -> int:
    WORK.mkdir(parents=True, exist_ok=True)
    failures: list[str] = []
    rows: list[dict] = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        print(("PASS " if cond else "FAIL ") + name +
              (("  " + detail) if detail else ""))
        if not cond:
            failures.append(name)

    # ------------------------------------------------------------------
    # 1. The reported deck must pass the gate, and the result must be the
    #    converged one rather than a quadrature artefact.
    # ------------------------------------------------------------------
    deck = WORK / "doublet_4f.in"
    deck.write_text(relay_deck())
    t0 = time.time()
    default = check_symplectic(deck, WORK / "check_adaptive", tol=1e-5,
                               config=Config())
    check("4f relay passes the canonical gate", default.ok,
          f"relative={default.relative:.6e}")
    check("4f relay residual is at the time-stepping floor",
          default.relative < 1e-5, f"{default.relative:.6e}")

    # A deliberately coarse fixed rule must fail: this is the pre-fix
    # behaviour and it pins the reason the adaptive rule exists.
    coarse = check_symplectic(deck, WORK / "check_coarse", tol=1e-5,
                              config=Config(gauge_panels=1))
    check("single-panel quadrature still fails the gate", not coarse.ok,
          f"relative={coarse.relative:.6e}")

    # Convergence in the panel count, and agreement of the adaptive rule
    # with the finest fixed rule.
    sweep = {}
    for panels in (1, 2, 4, 8, 16):
        cfg = Config(gauge_panels=panels)
        sweep[panels] = check_symplectic(
            deck, WORK / f"check_p{panels}", tol=1e-5, config=cfg).relative
        print(f"     panels={panels:<3d} relative={sweep[panels]:.6e}")
    check("panel sweep is monotone after the first refinement",
          sweep[4] < sweep[2] < sweep[1] and sweep[8] <= sweep[4],
          " ".join(f"{k}:{v:.2e}" for k, v in sweep.items()))
    check("adaptive rule matches the 16-panel rule",
          relerr(default.relative, sweep[16]) < 1e-6,
          f"adaptive={default.relative:.6e} p16={sweep[16]:.6e}")
    # ------------------------------------------------------------------
    # 1b. Adaptive Gauss-Kronrod refinement.  A lens whose distance/width
    #     ratio is large is certified by the default adaptive rule, and when
    #     the panel cap is deliberately set too small the report says the
    #     quadrature did not converge instead of quietly blaming the
    #     transport for its own residual.
    # ------------------------------------------------------------------
    def lens_pair(sigma: float) -> Path:
        """Two lenses at fixed focal length; sigma sets the |r|/width ratio."""
        amp = 0.266048543 * 5e-3 / sigma
        path = WORK / f"lens_{sigma:.0e}.in"
        path.write_text("\n".join([
            "E0=300e3;",
            "G=1+abs(qe)*E0/(me*c^2);",
            "GB=sqrt(G*G-1);",
            "accuracy(16,16);",
            'setparticles("beam",1,me,qe,0);',
            'setxdist("beam","d",0);',
            'setydist("beam","d",0);',
            'setzdist("beam","d",0);',
            'setGBxdist("beam","d",1e-5*GB);',
            'setGBydist("beam","d",0);',
            'setGdist("beam","d",G);',
            f'bzgauss("wcs","z",0.030,{amp:.10g},{sigma:.6g},9);',
            f'bzgauss("wcs","z",0.090,{-amp:.10g},{sigma:.6g},9);',
            "tout(5.1547171e-10);",
            "",
        ]))
        return path

    fine = check_symplectic(lens_pair(5e-4), WORK / "lens_d180_default",
                            tol=1e-5, config=Config())
    check("distant lens (|r|/width=180) is certified by the default rule",
          fine.ok and fine.relative < 1e-6 and fine.quadrature_ok,
          f"relative={fine.relative:.3e} warnings={fine.warnings}")
    small_cap = check_symplectic(
        lens_pair(5e-4), WORK / "lens_d180_cap4", tol=1e-5,
        config=Config(gauge_max_panels=4))
    check("a too-small panel cap is reported, not hidden",
          not small_cap.quadrature_ok and bool(small_cap.warnings)
          and small_cap.relative > fine.relative * 10.0,
          f"cap4={small_cap.relative:.3e} default={fine.relative:.3e}")

    hard = check_symplectic(lens_pair(1e-4), WORK / "lens_d900_default",
                            tol=1e-5, config=Config())
    check("a 900 distance/width ratio is certified by the default rule",
          hard.ok and hard.relative < 1e-6 and hard.quadrature_ok,
          f"relative={hard.relative:.3e} warnings={hard.warnings}")
    capped = check_symplectic(
        lens_pair(1e-4), WORK / "lens_d900_cap4", tol=1e-5,
        config=Config(gauge_max_panels=4))
    check("the small-cap warning also fires at a ratio of 900",
          not capped.quadrature_ok and bool(capped.warnings),
          f"cap4={capped.relative:.3e} warnings={capped.warnings}")
    resolved = check_symplectic(
        lens_pair(1e-4), WORK / "lens_d900_cap64", tol=1e-5,
        config=Config(gauge_max_panels=64))
    check("raising the cap resolves it",
          resolved.ok and resolved.quadrature_ok
          and resolved.relative < 1e-6,
          f"relative={resolved.relative:.3e}")
    reference = check_symplectic(
        lens_pair(1e-4), WORK / "lens_d900_fixed1024", tol=1e-5,
        config=Config(gauge_panels=1024))
    check("the adaptive result agrees with the fixed 1024-panel reference",
          reference.ok and relerr(hard.relative, reference.relative) < 1e-3,
          f"adaptive={hard.relative:.3e} fixed1024={reference.relative:.3e}")

    rows.append({
        "case": "4f_gate",
        "adaptive_relative": default.relative,
        "single_panel_relative": coarse.relative,
        "panel_sweep": {str(k): v for k, v in sweep.items()},
        "seconds": time.time() - t0,
    })

    # ------------------------------------------------------------------
    # 2. Continuous-adjoint gradients of the two lens amplitudes and widths
    #    against a stock-GPT central difference.
    # ------------------------------------------------------------------
    single = WORK / "doublet_4f_single.in"
    single.write_text(relay_deck(start="setstartpar", accuracy=16))
    t0 = time.time()
    adj = gradient(single, WORK / "grad", "mean_x", selectors=NAMES,
                   config=Config())
    fd_rows = []
    for idx, name in enumerate(NAMES):
        ref = fd_mean_x(idx)
        got = adj.gradients[name]
        err = relerr(got, ref)
        # The widths agree to ~3e-9; the amplitudes to ~2e-7, which is the
        # time-stepping difference between the AD and the stock trajectory,
        # not the quadrature (the gradient is panel-independent above 4).
        check(f"adjoint dmean_x/d{name}", err < 1e-6,
              f"adj={got:.12g} FD={ref:.12g} rel={err:.2e}")
        fd_rows.append({"parameter": name, "adjoint": got, "fd": ref,
                        "rel_err": err})
    rows.append({"case": "4f_adjoint_gradient", "gradients": fd_rows,
                 "seconds": time.time() - t0})

    # ------------------------------------------------------------------
    # 3. Reverse-perturbation gradient of the same deck.  This path also
    #    consumes dA/dr (through K - K^T), so it must agree with the same
    #    finite-difference reference.
    # ------------------------------------------------------------------
    t0 = time.time()
    rev = gradient_reverse(single, WORK / "reverse", "mean_x",
                           selectors=NAMES, epsilon=1e-5,
                           config=Config(symplectic_enabled=False))
    check("reverse-perturbation gradient available", rev.available,
          rev.reason or "")
    if rev.available:
        for row in fd_rows:
            name = row["parameter"]
            got = rev.gradients[name]
            err = relerr(got, row["fd"])
            check(f"reverse dmean_x/d{name}", err < 1e-6,
                  f"rev={got:.12g} FD={row['fd']:.12g} rel={err:.2e}")
            row["reverse"] = got
            row["reverse_rel_err"] = err
        rows.append({"case": "4f_reverse_gradient",
                     "base_s": rev.base_seconds,
                     "reverse_s": rev.reverse_seconds,
                     "seconds": time.time() - t0})

    (WORK / "results.json").write_text(json.dumps(rows, indent=2))
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all Poincare-gauge quadrature checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
