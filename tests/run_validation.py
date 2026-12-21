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

from gpt_ad import (  # noqa: E402
    Config, DeckConversionError, check_symplectic, convert_deck,
    expand_selectors, gradient, gradient_reverse,
)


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

    # 8. Free-space N-body space charge (classic pairwise model).
    sc_cfg = Config(enable_space_charge=True)
    r = gradient(ROOT / "examples" / "spacecharge_classic.in",
                 WORK / "spacecharge", "rms_x",
                 selectors=["quad1.G"], symplectic_tol=1e-5,
                 config=sc_cfg)
    check("spacecharge available", r.available, r.reason or "")
    check("spacecharge coupled gate",
          r.symplectic is not None and r.symplectic.ok
          and r.symplectic.dimension == 12,
          f"dimension={r.symplectic.dimension if r.symplectic else None}")
    if r.gradients:
        check("spacecharge d rms_x/dG",
              relerr(r.gradients["quad1.G"], 3.756703466277896e-7) < 1e-4,
              f"got {r.gradients['quad1.G']:.12g}")

    # 8b. Weak, explicitly non-symplectic relativistic pairwise space charge.
    weak_deck = WORK / "spacecharge3d_weak.in"
    weak_deck.write_text(
        'accuracy(12,12);\n'
        'G0 = 1.1;\n'
        'setstartpar("beam", -1e-6, 0, -0.05, 0, 0, sqrt(G0^2-1), me, qe, 1);\n'
        'setstartpar("beam",  3e-6, 0, -0.05, 0, 0, sqrt(G0^2-1), me, qe, 1);\n'
        'setrmacrodist("beam", "u", 1e-12, 0);\n'
        'quadrupole("wcs","z",0.05, 0.1, 5.0, 0.5);\n'
        'spacecharge3D();\n'
        'tout(1e-9);\n')
    weak_cfg = Config(enable_weak_space_charge=True, symplectic_enabled=False)
    r = gradient(weak_deck, WORK / "spacecharge3d_weak", "rms_x",
                 selectors=["quad1.G"], config=weak_cfg)
    check("weak spacecharge3D available", r.available, r.reason or "")
    if r.gradients:
        check("weak spacecharge3D d rms_x/dG",
              relerr(r.gradients["quad1.G"], 3.675561454499144e-7) < 1e-4,
              f"got {r.gradients['quad1.G']:.12g}")
    if r.forward is not None:
        rep = r.forward.symplectic()
        check("weak spacecharge3D gate fails as expected", not rep.ok,
              f"relative={rep.relative:.3g}")

    # 8c. Nonlinear small-perturbation reverse gradient on the uniform field.
    #     The method is independent of the tangent/adjoint implementation; it
    #     needs an explicit small step and perturbation for this short test.
    rev_deck = WORK / "uniform_reverse.in"
    rev_text = (ROOT / "examples" / "uniform_field.in").read_text()
    rev_deck.write_text(
        "accuracy(14,14);\n" +
        rev_text.replace("accuracy(10,10);", ""))
    r_rev = gradient_reverse(
        rev_deck, WORK / "uniform_reverse", "mean_z",
        epsilon=1e-5, max_step=1e-11,
        config=Config(symplectic_enabled=False))
    check("reverse uniform available", r_rev.available, r_rev.reason or "")
    if r_rev.gradients:
        check("reverse uniform dmean_z/dE",
              relerr(r_rev.gradients["erect1.E"], -8.536856841052174e-8) < 1e-4,
              f"got {r_rev.gradients['erect1.E']:.12g}")
        check("reverse uses one base + one reverse run",
              r_rev.as_dict()["base_runs"] == 1 and
              r_rev.as_dict()["reverse_runs"] == 1)

    # 9. Static 3D field map: field scale and translation parameters.
    fm_cfg = Config(enable_field_maps=True)
    r = gradient(ROOT / "examples" / "fieldmap3d.in",
                 WORK / "fieldmap3d", "mean_x",
                 selectors=["map3d1.Bfac", "map3d1.dx"],
                 symplectic_tol=1e-5, config=fm_cfg)
    check("fieldmap3d available", r.available, r.reason or "")
    if r.gradients:
        check("fieldmap3d dmean_x/dBfac",
              relerr(r.gradients["map3d1.Bfac"], 0.005124710136580093) < 1e-4,
              f"got {r.gradients['map3d1.Bfac']:.12g}")
        check("fieldmap3d dmean_x/ddx",
              relerr(r.gradients["map3d1.dx"], -3.7021457027595672) < 1e-4,
              f"got {r.gradients['map3d1.dx']:.12g}")

    # 10. 2D axisymmetric field maps (magnetic and electric).
    r = gradient(ROOT / "examples" / "fieldmap2d.in",
                 WORK / "fieldmap2d", "mean_x",
                 selectors=["map2d1.Bfac"], symplectic_tol=1e-5,
                 config=fm_cfg)
    check("fieldmap2d B available", r.available, r.reason or "")
    if r.gradients:
        check("fieldmap2d B dmean_x/dBfac",
              relerr(r.gradients["map2d1.Bfac"], -1.21330412124969e-4) < 1e-4,
              f"got {r.gradients['map2d1.Bfac']:.12g}")
    r = gradient(ROOT / "examples" / "fieldmap2d_e.in",
                 WORK / "fieldmap2d_e", "mean_z",
                 selectors=["map2d1.Efac"], symplectic_tol=1e-5,
                 config=fm_cfg)
    check("fieldmap2d E available", r.available, r.reason or "")
    if r.gradients:
        check("fieldmap2d E dmean_z/dEfac",
              relerr(r.gradients["map2d1.Efac"], -2.6122304451293436e-6) < 1e-4,
              f"got {r.gradients['map2d1.Efac']:.12g}")

    # 11. Unsupported space-charge / field-map variants must fail closed.
    bad_sc = WORK / "bad_spacecharge3d.in"
    bad_sc.write_text(
        'G0 = 1.1;\n'
        'setstartpar("beam", 0,0,-0.02, 0,0,sqrt(G0^2-1));\n'
        'spacecharge3D();\n'
        'tout(1e-12);\n')
    try:
        convert_deck(bad_sc, enable_space_charge=True)
        check("spacecharge3D weak opt-in required", False, "no error")
    except DeckConversionError as exc:
        check("spacecharge3D weak opt-in required",
              "weak_space_charge" in str(exc),
              str(exc))
    for kw, args in [("spacecharge3Dmesh", "()"),
                     ("spacecharge3Dtree", "(0.5)")]:
        tree_mesh_deck = WORK / f"bad_{kw}.in"
        tree_mesh_deck.write_text(
            'accuracy(12,12);\n'
            'G0 = 1.1;\n'
            'setstartpar("beam", 0,0,-0.02, 0,0,sqrt(G0^2-1));\n'
            f'{kw}{args};\n'
            'tout(1e-12);\n')
        try:
            convert_deck(tree_mesh_deck, enable_weak_space_charge=True)
            check(f"{kw} unsupported", False, "no error")
        except DeckConversionError as exc:
            check(f"{kw} unsupported", kw in str(exc), str(exc))
    bad_map = WORK / "bad_map1d.in"
    bad_map.write_text(
        'G0 = 1.1;\n'
        'setstartpar("beam", 0,0,-0.02, 0,0,sqrt(G0^2-1));\n'
        'map1D_B("wcs","I","some.gdf","z","Bz",1.0);\n'
        'tout(1e-12);\n')
    try:
        convert_deck(bad_map, enable_field_maps=True)
        check("unsupported map1D rejected", False, "no error")
    except DeckConversionError as exc:
        check("unsupported map1D rejected", "map1D_B" in str(exc), str(exc))

    # 12. Selector wildcards and configuration defaults.
    check("selector wildcard",
          expand_selectors(["quad*.G", "*.b1"],
                           ["quad1.G", "quad1.L", "quad1.b1"]) ==
          ["quad1.G", "quad1.b1"])

    print()
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all validation checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
