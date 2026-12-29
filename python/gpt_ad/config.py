"""Runtime configuration for the GPT-AD productized interface.

The Python API remains usable without any configuration file.  The CLI loads
``gpt-ad.toml`` (or the file named by ``--config``/``GPT_AD_CONFIG``) and
applies explicit command-line flags on top of it.  Configuration is deliberately
small and explicit: features that change the adjoint model (space charge and
field maps) are opt-in.
"""
from __future__ import annotations

import os
import tomllib
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any


class ConfigError(ValueError):
    pass


DEFAULTS: dict[str, Any] = {
    "backend": {
        "exe": None,
        "timeout": None,
        "threads": 0,
    },
    "symplectic": {
        "enabled": True,
        "tol": 1e-5,
    },
    "features": {
        "space_charge": False,
        "weak_space_charge": False,
        "field_maps": False,
        "rf": False,
    },
    "adjoint": {
        # Dense trajectory is still written for the C++ adjoint.  The Python
        # driver only needs the final record for the terminal seed.
        "final_record_only": True,
    },
    "numerics": {
        # Poincare-gauge quadrature used to build the canonical momentum.
        # ``gauge_panels`` forces a fixed panel count (0 = adaptive).  The
        # adaptive rule needs about 3 panels per (distance/field-width) ratio
        # of the farthest element, so 256 covers |r|/width ~ 250; beyond that
        # it warns instead of failing silently.
        "gauge_panels": 0,
        "gauge_min_panels": 1,
        "gauge_max_panels": 256,
        "gauge_tol": 1e-11,
    },
    "selectors": {
        "parameters": [],
    },
}


@dataclass
class Config:
    exe: str | None = None
    timeout: float | None = None
    threads: int = 0
    symplectic_enabled: bool = True
    symplectic_tol: float = 1e-5
    enable_space_charge: bool = False
    enable_weak_space_charge: bool = False
    enable_field_maps: bool = False
    enable_rf: bool = False
    final_record_only: bool = True
    gauge_panels: int = 0
    gauge_min_panels: int = 1
    gauge_max_panels: int = 256
    gauge_tol: float = 1e-11
    default_selectors: list[str] = field(default_factory=list)
    source: str | None = None

    def with_overrides(self, **kwargs) -> "Config":
        return replace(self, **kwargs)

    def gauge_env(self) -> dict[str, str]:
        """Environment overrides for the C++ Poincare-gauge quadrature."""
        return {
            "GPT_AD_GAUGE_PANELS": str(int(self.gauge_panels)),
            "GPT_AD_GAUGE_MIN_PANELS": str(int(self.gauge_min_panels)),
            "GPT_AD_GAUGE_MAX_PANELS": str(int(self.gauge_max_panels)),
            "GPT_AD_GAUGE_TOL": f"{float(self.gauge_tol):.17g}",
        }


def _merge(base: dict[str, Any], update: dict[str, Any], where: str = "") -> None:
    for key, value in update.items():
        full = f"{where}.{key}" if where else key
        if key not in base:
            raise ConfigError(f"unknown configuration key '{full}'")
        if isinstance(base[key], dict):
            if not isinstance(value, dict):
                raise ConfigError(f"'{full}' must be a table")
            _merge(base[key], value, full)
        else:
            base[key] = value


def _from_mapping(data: dict[str, Any], source: str | None) -> Config:
    merged = {section: dict(values) for section, values in DEFAULTS.items()}
    _merge(merged, data)
    backend = merged["backend"]
    sym = merged["symplectic"]
    features = merged["features"]
    adjoint = merged["adjoint"]
    selectors = merged["selectors"]["parameters"]
    if not isinstance(selectors, list) or not all(isinstance(s, str) for s in selectors):
        raise ConfigError("selectors.parameters must be a list of strings")
    if not isinstance(sym["enabled"], bool):
        raise ConfigError("symplectic.enabled must be a boolean")
    if not isinstance(features["space_charge"], bool):
        raise ConfigError("features.space_charge must be a boolean")
    if not isinstance(features["weak_space_charge"], bool):
        raise ConfigError("features.weak_space_charge must be a boolean")
    if not isinstance(features["field_maps"], bool):
        raise ConfigError("features.field_maps must be a boolean")
    if not isinstance(features["rf"], bool):
        raise ConfigError("features.rf must be a boolean")
    if not isinstance(adjoint["final_record_only"], bool):
        raise ConfigError("adjoint.final_record_only must be a boolean")
    threads = int(backend["threads"])
    if threads < 0:
        raise ConfigError("backend.threads must be >= 0")
    num = merged["numerics"]
    try:
        gauge_panels = int(num["gauge_panels"])
        gauge_min = int(num["gauge_min_panels"])
        gauge_max = int(num["gauge_max_panels"])
        gauge_tol = float(num["gauge_tol"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ConfigError(
            "numerics.gauge_panels/gauge_min_panels/gauge_max_panels must be "
            "integers and numerics.gauge_tol must be a number") from exc
    if gauge_panels < 0:
        raise ConfigError("numerics.gauge_panels must be >= 0")
    if gauge_min < 1:
        raise ConfigError("numerics.gauge_min_panels must be >= 1")
    if gauge_max < gauge_min:
        raise ConfigError("numerics.gauge_max_panels must be >= gauge_min_panels")
    if not (gauge_tol > 0.0):
        raise ConfigError("numerics.gauge_tol must be positive")
    return Config(
        exe=backend["exe"],
        timeout=(None if backend["timeout"] is None else float(backend["timeout"])),
        threads=threads,
        symplectic_enabled=sym["enabled"],
        symplectic_tol=float(sym["tol"]),
        enable_space_charge=features["space_charge"],
        enable_weak_space_charge=features["weak_space_charge"],
        enable_field_maps=features["field_maps"],
        enable_rf=features["rf"],
        final_record_only=adjoint["final_record_only"],
        gauge_panels=gauge_panels,
        gauge_min_panels=gauge_min,
        gauge_max_panels=gauge_max,
        gauge_tol=gauge_tol,
        default_selectors=list(selectors),
        source=source,
    )


def _bool_env(name: str) -> bool | None:
    value = os.environ.get(name)
    if value is None:
        return None
    lowered = value.strip().lower()
    if lowered in {"1", "true", "yes", "on"}:
        return True
    if lowered in {"0", "false", "no", "off"}:
        return False
    raise ConfigError(f"{name} must be a boolean (true/false)")


def load_config(path: str | Path | None = None, *, use_default_file: bool = True) -> Config:
    """Load configuration from TOML, then environment, then return a Config.

    Search order: explicit *path*, ``GPT_AD_CONFIG``, ``gpt-ad.toml`` in the
    current directory.  Environment overrides are applied after the file.
    """
    if path is None:
        path = os.environ.get("GPT_AD_CONFIG")
    source: str | None = None
    data: dict[str, Any] = {}
    chosen: Path | None = None
    if path is not None:
        chosen = Path(path)
        if not chosen.is_file():
            raise FileNotFoundError(f"configuration file not found: {chosen}")
    elif use_default_file:
        candidate = Path.cwd() / "gpt-ad.toml"
        if candidate.is_file():
            chosen = candidate
    if chosen is not None:
        try:
            with chosen.open("rb") as f:
                data = tomllib.load(f)
        except tomllib.TOMLDecodeError as exc:
            raise ConfigError(f"{chosen}: invalid TOML: {exc}") from exc
        source = str(chosen)
    cfg = _from_mapping(data, source)

    # Environment overrides (used by CI and by the build/test harness).
    overrides: dict[str, Any] = {}
    exe = os.environ.get("GPT_AD_EXE")
    if exe:
        overrides["exe"] = exe
    v = _bool_env("GPT_AD_ENABLE_SPACE_CHARGE")
    if v is not None:
        overrides["enable_space_charge"] = v
    v = _bool_env("GPT_AD_ENABLE_WEAK_SPACE_CHARGE")
    if v is not None:
        overrides["enable_weak_space_charge"] = v
    v = _bool_env("GPT_AD_ENABLE_FIELD_MAPS")
    if v is not None:
        overrides["enable_field_maps"] = v
    v = _bool_env("GPT_AD_ENABLE_RF")
    if v is not None:
        overrides["enable_rf"] = v
    v = _bool_env("GPT_AD_SYMPLECTIC")
    if v is not None:
        overrides["symplectic_enabled"] = v
    tol = os.environ.get("GPT_AD_SYMPLECTIC_TOL")
    if tol:
        overrides["symplectic_tol"] = float(tol)
    threads = os.environ.get("GPT_AD_THREADS")
    if threads:
        overrides["threads"] = int(threads)
    panels = os.environ.get("GPT_AD_GAUGE_PANELS")
    if panels:
        overrides["gauge_panels"] = int(panels)
    panels = os.environ.get("GPT_AD_GAUGE_MIN_PANELS")
    if panels:
        overrides["gauge_min_panels"] = int(panels)
    panels = os.environ.get("GPT_AD_GAUGE_MAX_PANELS")
    if panels:
        overrides["gauge_max_panels"] = int(panels)
    gauge_tol = os.environ.get("GPT_AD_GAUGE_TOL")
    if gauge_tol:
        overrides["gauge_tol"] = float(gauge_tol)
    return cfg.with_overrides(**overrides)
