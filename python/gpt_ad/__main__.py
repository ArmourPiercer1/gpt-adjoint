from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .api import (
    GptRunError, check_symplectic, gradient, run_forward,
)
from .deck import DeckConversionError, convert_deck
from .symplectic import check_from_arrays, check_gdf_time_slices


def _json_dump(obj) -> None:
    if hasattr(obj, "as_dict"):
        obj = obj.as_dict()
    elif hasattr(obj, "symplectic"):
        pass
    print(json.dumps(obj, indent=2, ensure_ascii=False))


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="gpt-ad")
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("convert", help="convert a GPT deck to AD-enabled form")
    c.add_argument("deck")
    c.add_argument("out")
    c.add_argument("--mode", choices=["forward", "adjoint"], default="forward")
    c.add_argument("--selectors", nargs="*", default=None)
    c.add_argument("--T", type=float, default=None)
    c.add_argument("--traj", default="ad_traj.bin")
    c.add_argument("--state", default="ad_state.bin")
    c.add_argument("--seed", default="ad_seed.bin")
    c.add_argument("--grad", default="ad_grad.txt")

    f = sub.add_parser("forward", help="run the forward base solve")
    f.add_argument("deck")
    f.add_argument("workdir")
    f.add_argument("--selectors", nargs="*", default=None)

    g = sub.add_parser("gradient", help="forward + reverse-adjoint gradient")
    g.add_argument("deck")
    g.add_argument("workdir")
    g.add_argument("--metric", required=True,
                   help="built-in metric, e.g. mean_x, rms_x, emittance_x")
    g.add_argument("--selectors", nargs="*", default=None)
    g.add_argument("--tol", type=float, default=1e-5)

    s = sub.add_parser("check", help="standalone canonical symplectic check")
    s.add_argument("deck")
    s.add_argument("workdir")
    s.add_argument("--tol", type=float, default=1e-5)

    a = sub.add_parser("check-arrays", help="check an affine map fitted to two ensembles")
    a.add_argument("json_file")
    a.add_argument("--tol", type=float, default=1e-5)

    gg = sub.add_parser(
        "check-gdf",
        help="mechanical-map check from GPT tout slices (valid for A=0/electric-only)")
    gg.add_argument("gdf")
    gg.add_argument("--initial-time", type=float, default=None)
    gg.add_argument("--final-time", type=float, default=None)
    gg.add_argument("--tol", type=float, default=1e-5)

    ns = p.parse_args(argv)
    try:
        if ns.cmd == "convert":
            r = convert_deck(
                ns.deck, mode=ns.mode, selectors=ns.selectors, T=ns.T,
                traj=ns.traj, state=ns.state, seed=ns.seed, grad=ns.grad,
                output_deck=ns.out)
            _json_dump({
                "out": str(Path(ns.out).resolve()),
                "mode": r.mode,
                "elements": r.elements,
                "selectors": r.selectors,
                "controller": r.controller_line,
            })
        elif ns.cmd == "forward":
            r = run_forward(ns.deck, ns.workdir, selectors=ns.selectors)
            _json_dump({
                "T": r.T,
                "npar": len(r.final_states),
                "selectors": r.converted.selectors,
                "symplectic": r.symplectic().as_dict(),
            })
        elif ns.cmd == "gradient":
            r = gradient(ns.deck, ns.workdir, ns.metric,
                         selectors=ns.selectors, symplectic_tol=ns.tol)
            _json_dump(r.as_dict())
        elif ns.cmd == "check":
            _json_dump(check_symplectic(ns.deck, ns.workdir, tol=ns.tol).as_dict())
        elif ns.cmd == "check-arrays":
            data = json.loads(Path(ns.json_file).read_text())
            _json_dump(check_from_arrays(data["z0"], data["z1"],
                                         tol=ns.tol).as_dict())
        elif ns.cmd == "check-gdf":
            _json_dump(check_gdf_time_slices(
                ns.gdf, ns.initial_time, ns.final_time,
                tol=ns.tol).as_dict())
        return 0
    except (DeckConversionError, GptRunError, FileNotFoundError, ValueError,
            RuntimeError, KeyError) as exc:
        print(f"gpt-ad: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
