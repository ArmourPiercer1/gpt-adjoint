#!/usr/bin/env python3
"""End-to-end validation of the adjoint and symplectic modules.

Run from the project root:
    python3 tests/run_validation.py

The reference values were obtained by the production adjoint path and, for
validation only, cross-checked with central differences of GPT runs.  No
finite difference is used in the gradient computation itself.
"""
from __future__ import annotations

import math
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad import check_symplectic, gradient  # noqa: E402


WORK = ROOT / "tests" / "_work"


def relerr(got, expected):
    return abs(got - expected) / max(abs(expected), 1e-300)


def main() -> int:
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    failures = []

    def check(name, cond, detail=""):
        print(("PASS " if cond else "FAIL ") + name + (("  " + detail) if detail else ""))
        if not cond:
            failures.append(name)

    # 1. Uniform electric field.
    r = gradient(ROOT / "examples" / "uniform_field.in",
                 WORK / "uniform", "mean_z", symplectic_tol=1e-5)
    check("uniform available", r.available, r.reason or "")
    if r.gradients:
        check("uniform dmean_z/dE",
              relerr(r.gradients["erect1.E"], -8.536856841052174e-8) < 1e-6,
              f"got {r.gradients['erect1.E']:.12g}")

    # 2. Fringe-field quadrupole: all three parameters in one forward +
    #    one adjoint solve.
    r = gradient(ROOT / "examples" / "quadrupole.in",
                 WORK / "quad", "mean_x", symplectic_tol=1e-5)
    check("quad available", r.available, r.reason or "")
    check("quad forward+adjoint solve count",
          r.as_dict()["forward_runs"] == 1 and r.as_dict()["adjoint_runs"] == 1)
    if r.gradients:
        check("quad dmean_x/dG",
              relerr(r.gradients["quad1.G"], 1.5237940446403977e-4) < 1e-6,
              f"got {r.gradients['quad1.G']:.12g}")
        check("quad has three parameters", len(r.gradients) == 3)

    # 3. Finite solenoid.
    r = gradient(ROOT / "examples" / "solenoid.in",
                 WORK / "solenoid", "mean_x", symplectic_tol=1e-5)
    check("solenoid available", r.available, r.reason or "")
    if r.gradients:
        check("solenoid dmean_x/dI",
              relerr(r.gradients["solenoid1.I"], 2.278374082682049e-8) < 1e-5,
              f"got {r.gradients['solenoid1.I']:.12g}")

    # 4. Multi-particle emittance.
    r = gradient(ROOT / "examples" / "quad_beam.in",
                 WORK / "quad_beam", "emittance_x",
                 selectors=["quad1.G"], symplectic_tol=1e-5)
    check("beam emittance available", r.available, r.reason or "")
    if r.gradients:
        check("beam demittance_x/dG",
              relerr(r.gradients["quad1.G"], -5.135603151745454e-12) < 1e-3,
              f"got {r.gradients['quad1.G']:.12g}")

    # 5. Lower-accuracy quadrupole must be refused by the symplectic gate.
    low = WORK / "quad_lowacc.in"
    text = (ROOT / "examples" / "quadrupole.in").read_text()
    low.write_text(text.replace("accuracy(10,10);", ""))
    r = gradient(low, WORK / "quad_lowacc", "mean_x", symplectic_tol=1e-5)
    check("low-accuracy quad refused", not r.available and r.gradients is None,
          r.reason or "")
    check("no adjoint launched on refusal",
          r.as_dict()["adjoint_runs"] == 0)

    # 6. Hard-edge field: the piecewise-constant derivative is not captured
    #    by the tangent ODE; the checker must report it rather than pass.
    rep = check_symplectic(ROOT / "examples" / "quadrupole_hard_edge.in",
                           WORK / "hard_edge", tol=1e-5)
    check("hard-edge quad rejected", not rep.ok,
          f"relative={rep.relative:.3g}")

    # 7. Standalone symplectic check passes on the smooth quadrupole.
    rep = check_symplectic(ROOT / "examples" / "quadrupole.in",
                           WORK / "check_quad", tol=1e-5)
    check("smooth quad symplectic", rep.ok, f"relative={rep.relative:.3g}")

    print()
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all validation checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
