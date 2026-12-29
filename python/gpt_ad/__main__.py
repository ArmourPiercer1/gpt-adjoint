from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .api import (
    GptRunError, check_symplectic, gradient, run_forward,
)
from .reverse import gradient_reverse
from .config import Config, ConfigError, load_config
from .deck import DeckConversionError, convert_deck
from .symplectic import check_from_arrays, check_gdf_time_slices


def _json_dump(obj) -> None:
    if hasattr(obj, "as_dict"):
        obj = obj.as_dict()
    elif hasattr(obj, "symplectic"):
        pass
    print(json.dumps(obj, indent=2, ensure_ascii=False))


def _add_common(p, *, selectors: bool = False, tol: bool = False,
                features: bool = True) -> None:
    p.add_argument("--exe", default=None, help="path to gpt_ad executable")
    p.add_argument("--timeout", type=float, default=None,
                   help="subprocess timeout in seconds; 0 disables")
    p.add_argument("--threads", type=int, default=None,
                   help="0 leaves GPT/OpenMP thread choice unchanged")
    if selectors:
        p.add_argument("--selectors", nargs="*", default=None,
                       help="element.parameter names or wildcards; empty = all")
    if tol:
        p.add_argument("--tol", type=float, default=None,
                       help="canonical symplectic relative tolerance")
    if features:
        p.add_argument("--space-charge", action=argparse.BooleanOptionalAction,
                       default=None,
                       help="enable experimental spacecharge3Dclassic support")
        p.add_argument("--weak-space-charge", action=argparse.BooleanOptionalAction,
                       default=None,
                       help="enable weak non-symplectic spacecharge3D support")
        p.add_argument("--field-maps", action=argparse.BooleanOptionalAction,
                       default=None,
                       help="enable experimental map2D/map3D support")
        p.add_argument("--rf", action=argparse.BooleanOptionalAction,
                       default=None,
                       help="enable experimental analytic RF cavity support")
        p.add_argument("--symplectic", action=argparse.BooleanOptionalAction,
                       default=None, help="enable/disable the symplectic gate")


def _config_from_cli(ns) -> Config:
    cfg = load_config(ns.config)
    updates = {}
    if getattr(ns, "exe", None) is not None:
        updates["exe"] = ns.exe
    if getattr(ns, "timeout", None) is not None:
        updates["timeout"] = (None if ns.timeout == 0 else ns.timeout)
    if getattr(ns, "threads", None) is not None:
        if ns.threads < 0:
            raise ValueError("--threads must be >= 0")
        updates["threads"] = ns.threads
    if getattr(ns, "space_charge", None) is not None:
        updates["enable_space_charge"] = ns.space_charge
    if getattr(ns, "weak_space_charge", None) is not None:
        updates["enable_weak_space_charge"] = ns.weak_space_charge
    if getattr(ns, "field_maps", None) is not None:
        updates["enable_field_maps"] = ns.field_maps
    if getattr(ns, "rf", None) is not None:
        updates["enable_rf"] = ns.rf
    if getattr(ns, "symplectic", None) is not None:
        updates["symplectic_enabled"] = ns.symplectic
    if getattr(ns, "tol", None) is not None:
        if ns.tol < 0:
            raise ValueError("--tol must be >= 0")
        updates["symplectic_tol"] = ns.tol
    return cfg.with_overrides(**updates)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="gpt-ad")
    p.add_argument("--version", action="version",
                   version=f"%(prog)s {__version__}")
    p.add_argument("--config", default=None,
                   help="TOML configuration file (default: gpt-ad.toml in cwd)")
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("convert", help="convert a GPT deck to AD-enabled form")
    c.add_argument("deck")
    c.add_argument("out")
    c.add_argument("--mode", choices=["forward", "adjoint", "base", "reverse"],
                   default="forward")
    c.add_argument("--T", type=float, default=None)
    c.add_argument("--traj", default="ad_traj.bin")
    c.add_argument("--state", default="ad_state.bin",
                   help="canonical-transform output file for --mode base")
    c.add_argument("--seed", default="ad_seed.bin")
    c.add_argument("--grad", default="ad_grad.txt")
    c.add_argument("--epsilon", type=float, default=None,
                   help="small final-state perturbation for --mode reverse")
    _add_common(c, selectors=True)

    f = sub.add_parser("forward", help="run the forward base solve")
    f.add_argument("deck")
    f.add_argument("workdir")
    _add_common(f, selectors=True, tol=True)

    g = sub.add_parser("gradient", help="forward + reverse-adjoint gradient")
    g.add_argument("deck")
    g.add_argument("workdir")
    g.add_argument("--metric", required=True,
                   help="built-in metric, e.g. mean_x, rms_x, emittance_x")
    _add_common(g, selectors=True, tol=True)

    rv = sub.add_parser(
        "reverse", help="nonlinear small-perturbation time-reversal gradient")
    rv.add_argument("deck")
    rv.add_argument("workdir")
    rv.add_argument("--metric", required=True,
                    help="built-in metric, e.g. mean_x, rms_x, emittance_x")
    rv.add_argument("--epsilon", type=float, default=1e-5,
                    help="small terminal canonical perturbation scale")
    rv.add_argument("--max-step", type=float, default=None,
                    help="overwrite dtmax in the generated base/reverse decks")
    _add_common(rv, selectors=True, tol=False)

    s = sub.add_parser("check", help="standalone canonical symplectic check")
    s.add_argument("deck")
    s.add_argument("workdir")
    _add_common(s, tol=True)

    l = sub.add_parser("list-parameters",
                       help="show supported differentiable parameters in a deck")
    l.add_argument("deck")
    _add_common(l, selectors=True)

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
        cfg = _config_from_cli(ns)
        if ns.cmd == "convert":
            selectors = (ns.selectors if ns.selectors is not None
                         else (cfg.default_selectors or None))
            r = convert_deck(
                ns.deck, mode=ns.mode, selectors=selectors, T=ns.T,
                traj=ns.traj, state=ns.state, seed=ns.seed, grad=ns.grad,
                output_deck=ns.out,
                enable_space_charge=cfg.enable_space_charge,
                enable_weak_space_charge=cfg.enable_weak_space_charge,
                enable_field_maps=cfg.enable_field_maps,
                enable_rf=cfg.enable_rf,
                reverse_eps=ns.epsilon)
            _json_dump({
                "out": str(Path(ns.out).resolve()),
                "mode": r.mode,
                "elements": r.elements,
                "selectors": r.selectors,
                "controller": r.controller_line,
            })
        elif ns.cmd == "forward":
            r = run_forward(ns.deck, ns.workdir, selectors=ns.selectors,
                            config=cfg)
            _json_dump({
                "T": r.T,
                "npar": len(r.final_states),
                "selectors": r.converted.selectors,
                "symplectic": r.symplectic().as_dict(),
            })
        elif ns.cmd == "gradient":
            if not cfg.symplectic_enabled:
                print("gpt-ad: warning: symplectic gate disabled by configuration",
                      file=sys.stderr)
            r = gradient(ns.deck, ns.workdir, ns.metric,
                         selectors=ns.selectors,
                         symplectic_tol=cfg.symplectic_tol, config=cfg)
            _json_dump(r.as_dict())
        elif ns.cmd == "reverse":
            if cfg.enable_rf:
                raise ValueError(
                    "reverse perturbation supports static fields only; RF is not supported")
            r = gradient_reverse(
                ns.deck, ns.workdir, ns.metric,
                selectors=ns.selectors, epsilon=ns.epsilon,
                max_step=ns.max_step, config=cfg)
            _json_dump(r.as_dict())
        elif ns.cmd == "check":
            report = check_symplectic(ns.deck, ns.workdir,
                                      tol=cfg.symplectic_tol, config=cfg)
            for warning in report.warnings:
                print(warning, file=sys.stderr)
            _json_dump(report.as_dict())
        elif ns.cmd == "list-parameters":
            selectors = (ns.selectors if ns.selectors is not None
                         else (cfg.default_selectors or None))
            r = convert_deck(
                ns.deck, mode="forward", selectors=selectors,
                enable_space_charge=cfg.enable_space_charge,
                enable_weak_space_charge=cfg.enable_weak_space_charge,
                enable_field_maps=cfg.enable_field_maps,
                enable_rf=cfg.enable_rf,
                reverse_eps=ns.epsilon)
            _json_dump({
                "deck": str(Path(ns.deck).resolve()),
                "elements": r.elements,
                "parameters": r.selectors,
            })
        elif ns.cmd == "check-arrays":
            data = json.loads(Path(ns.json_file).read_text())
            _json_dump(check_from_arrays(data["z0"], data["z1"],
                                         tol=ns.tol).as_dict())
        elif ns.cmd == "check-gdf":
            _json_dump(check_gdf_time_slices(
                ns.gdf, ns.initial_time, ns.final_time,
                tol=ns.tol).as_dict())
        return 0
    except (ConfigError, DeckConversionError, GptRunError, FileNotFoundError,
            ValueError, RuntimeError, KeyError) as exc:
        print(f"gpt-ad: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
