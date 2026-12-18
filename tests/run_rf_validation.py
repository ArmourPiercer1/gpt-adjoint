#!/usr/bin/env python3
"""Validation of the analytic RF element support.

Run from the project root:
    python3 tests/run_rf_validation.py

The reference values were cross-checked by central differences of the stock
GPT executable.  The suite itself uses only the AD path and does not need
easygdf.
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

from gpt_ad import Config, DeckConversionError, convert_deck, gradient  # noqa: E402


WORK = ROOT / "tests" / "_work_rf"
HEAD = 'accuracy(12,12);\nG0 = 1.1;\n'


def relerr(got, expected):
    return abs(got - expected) / max(abs(expected), 1e-300)


CASES = [
    ("tm010cylcavity", "tm010cyl1.A", "mean_z",
     'setstartpar("beam",0,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM010cylcavity("wcs","I",0.2,0.05,1e6,0.0);\n',
     -2.930782673927351e-10),
    ("te011cylcavity", "te011cyl1.A", "mean_x",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TE011cylcavity("wcs","I",0.2,0.05,0.1,0.0);\n',
     -2.1365791283553187e-4),
    ("tm110cylcavity", "tm110cyl1.A", "mean_z",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM110cylcavity("wcs","I",0.2,0.05,1e6,0.0);\n',
     -1.4867381050234772e-11),
    ("tm010gauss", "tm010gauss1.A", "mean_z",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM010gauss("wcs","I",1e6,0.02,0.0,1e9);\n',
     -6.521973656698886e-10),
    ("te011gauss", "te011gauss1.A", "mean_x",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TE011gauss("wcs","I",1e-3,0.02,0.0,1e9);\n',
     -8.182056377911695e-6),
    ("te110gauss", "te110gauss1.A", "mean_z",
     'setstartpar("beam",2e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TE110gauss("wcs","I",1e3,0.02,0.0,1e9);\n',
     -1.802084740112897e-11),
    ("tm110gauss", "tm110gauss1.A", "mean_z",
     'setstartpar("beam",2e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM110gauss("wcs","I",1e-3,0.02,0.0,1e9);\n',
     -1.255993080807177e-3),
    ("tmrectcavity", "tmrect1.const", "mean_z",
     'setstartpar("beam",0.01,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TMrectcavity("wcs","I",0.2,0.2,0.3,1,1,1,1e6,0.0);\n',
     -6.2283149124264804e-12),
    ("terectcavity", "terect1.const", "mean_z",
     'setstartpar("beam",0.01,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TErectcavity("wcs","I",0.2,0.2,0.3,1,1,1,0.1,0.0);\n',
     -1.6249463385964444e-3),
    ("trwcell", "trwcell1.Ezef", "mean_z",
     'setstartpar("beam",0,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'trwcell("wcs","I",1e6,0.0,1e9,0.3);\n',
     -4.060396702242411e-11),
]

# One additional, non-amplitude parameter per element.  These check that the
# parameter-slot mapping is right (geometry, frequency, width, phase).
EXTRA_CASES = [
    ("tm010cylcavity_R", "tm010cyl1.R", "mean_z",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM010cylcavity("wcs","I",0.2,0.05,1e6,0.0);\n',
     0.004624877882964187),
    ("te011cylcavity_R", "te011cyl1.R", "mean_x",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TE011cylcavity("wcs","I",0.2,0.05,0.1,0.0);\n',
     0.006490084914411927),
    ("tm110cylcavity_R", "tm110cyl1.R", "mean_z",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM110cylcavity("wcs","I",0.2,0.05,1e6,0.0);\n',
     0.00040716907701368593),
    ("tm010gauss_omega", "tm010gauss1.omega", "mean_z",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM010gauss("wcs","I",1e6,0.02,0.0,1e9);\n',
     1.1418725828164084e-15),
    ("te011gauss_sigma", "te011gauss1.sigma", "mean_x",
     'setstartpar("beam",1e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TE011gauss("wcs","I",1e-3,0.02,0.0,1e9);\n',
     3.7459710897427834e-7),
    ("te110gauss_omega", "te110gauss1.omega", "mean_z",
     'setstartpar("beam",2e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TE110gauss("wcs","I",1e3,0.02,0.0,1e9);\n',
     1.3621916095107878e-20),
    ("tm110gauss_sigma", "tm110gauss1.sigma", "mean_z",
     'setstartpar("beam",2e-3,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TM110gauss("wcs","I",1e-3,0.02,0.0,1e9);\n',
     -6.396679410117234e-6),
    ("tmrectcavity_a", "tmrect1.a", "mean_z",
     'setstartpar("beam",0.01,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TMrectcavity("wcs","I",0.2,0.2,0.3,1,1,1,1e6,0.0);\n',
     1.1663272702234355e-5),
    ("terectcavity_a", "terect1.a", "mean_z",
     'setstartpar("beam",0.01,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'TErectcavity("wcs","I",0.2,0.2,0.3,1,1,1,0.1,0.0);\n',
     0.0002877153168164871),
    ("trwcell_w", "trwcell1.w", "mean_z",
     'setstartpar("beam",0,0,-0.01,0,0,sqrt(G0^2-1));\n'
     'trwcell("wcs","I",1e6,0.0,1e9,0.3);\n',
     -1.8223636853026415e-14),
]


def main() -> int:
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    failures = []

    def check(name, cond, detail=""):
        print(("PASS " if cond else "FAIL ") + name
              + (("  " + detail) if detail else ""))
        if not cond:
            failures.append(name)

    cfg = Config(enable_rf=True)
    for name, selector, metric, body, expected in CASES + EXTRA_CASES:
        deck = WORK / f"{name}.in"
        deck.write_text(HEAD + body + "tout(1e-10);\n")
        try:
            r = gradient(deck, WORK / name, metric, selectors=[selector],
                         config=cfg, symplectic_tol=1e-5)
        except Exception as exc:  # keep the report readable for one bad case
            check(name + " runs", False, repr(exc))
            continue
        check(name + " available", r.available, r.reason or "")
        check(name + " symplectic",
              r.symplectic is not None and r.symplectic.ok
              and r.symplectic.dimension == 6,
              f"relative={r.symplectic.relative if r.symplectic else None}")
        if r.gradients:
            got = r.gradients[selector]
            check(name + " gradient", relerr(got, expected) < 1e-3,
                  f"got {got:.12g}, expected {expected:.12g}")

    # The RF feature is opt-in.
    opt_in = WORK / "opt_in.in"
    opt_in.write_text(
        HEAD + 'setstartpar("beam",0,0,-0.01,0,0,sqrt(G0^2-1));\n'
        'TM010cylcavity("wcs","I",0.2,0.05,1e6,0.0);\ntout(1e-10);\n')
    try:
        convert_deck(opt_in)
        check("RF disabled by default", False, "no conversion error")
    except DeckConversionError as exc:
        check("RF disabled by default", "features.rf" in str(exc), str(exc))

    # Unsupported RF variants and numerical RF maps must still fail closed.
    unsupported = WORK / "unsupported.in"
    unsupported.write_text(
        HEAD + 'setstartpar("beam",0,0,0,0,0,sqrt(G0^2-1));\n'
        'trwlinac("wcs","I",0.01,0.01,1,10,1,0,0,1e9,1);\ntout(1e-10);\n')
    try:
        convert_deck(unsupported, enable_rf=True)
        check("trwlinac rejected", False, "no conversion error")
    except DeckConversionError as exc:
        check("trwlinac rejected", "trwlinac" in str(exc), str(exc))
    rfmap = WORK / "rfmap.in"
    rfmap.write_text(
        HEAD + 'setstartpar("beam",0,0,-0.02,0,0,sqrt(G0^2-1));\n'
        'map1D_TM("wcs","I","rf.gdf","z","Ez","Bz",1.0,1e9,0);\n'
        'tout(1e-10);\n')
    try:
        convert_deck(rfmap, enable_rf=True, enable_field_maps=True)
        check("numerical RF map rejected", False, "no conversion error")
    except DeckConversionError as exc:
        check("numerical RF map rejected", "map1D_TM" in str(exc), str(exc))

    print()
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all RF validation checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
