"""Convert an ordinary GPT deck into an AD-aware deck.

The conversion is textual and preserves comments/formatting.  Supported field
elements are renamed to their AD-enabled counterparts and receive a trailing
label argument; one trailing ``ad(...)`` controller element is appended.

Feature-gated/unsupported field solvers (BEM/CSR, numerical RF maps, remaining
space-charge models, scattering/apertures, ...) are rejected rather than
silently producing a wrong derivative.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fnmatch import fnmatchcase
from pathlib import Path
from typing import Iterable, Sequence


@dataclass(frozen=True)
class SupportedElement:
    ad_name: str
    params: tuple[str, ...]
    label_prefix: str


SUPPORTED: dict[str, SupportedElement] = {
    "quadrupole": SupportedElement("adquad", ("L", "G", "b1"), "quad"),
    "solenoid": SupportedElement("adsolenoid", ("R", "I"), "solenoid"),
    "erect": SupportedElement("aderect", ("a", "b", "L", "E"), "erect"),
    "ezgauss": SupportedElement("adezgauss", ("amplitude", "width"), "ezgauss"),
    "bzgauss": SupportedElement("adbzgauss", ("amplitude", "width"), "bzgauss"),
    "bzsolenoid": SupportedElement("adbzsolenoid", ("R", "L", "nI"), "bzsolenoid"),
    "sextupole": SupportedElement("adsextupole", ("L", "G"), "sextupole"),
    "magdipole": SupportedElement("admagdipole", ("m",), "magdipole"),
    "barmagnet": SupportedElement("adbarmagnet", ("a", "b", "L", "B"), "barmagnet"),
}

# Stage-1 field-map support: the map interpolation is read by an AD-enabled
# copy of GPT's map element.  Field strength and translation offsets are
# differentiable; the map samples/grid themselves are fixed data.  Rotation
# (ECS orientation) is intentionally not a parameter yet.  The syntax of the
# converted element is
#     admap2D_B(ECS,file,r,z,Br,Bz,Bfac,label,dx,dy,dz)
# and analogously for map2D_E/map3D_B/map3D_E.
FIELD_MAPS: dict[str, SupportedElement] = {
    "map2D_B": SupportedElement("admap2D_B", ("Bfac", "dx", "dy", "dz"), "map2d"),
    "map2D_E": SupportedElement("admap2D_E", ("Efac", "dx", "dy", "dz"), "map2d"),
    "map3D_B": SupportedElement("admap3D_B", ("Bfac", "dx", "dy", "dz"), "map3d"),
    "map3D_E": SupportedElement("admap3D_E", ("Efac", "dx", "dy", "dz"), "map3d"),
}

# Free-space pairwise electrostatic space charge.  It is an N-body force, so
# its adjoint couples all particles; it is enabled only for small ensembles
# (the limit is checked by the C++ controller and documented in
# docs/space-charge.md).
SPACE_CHARGE: dict[str, SupportedElement] = {
    "spacecharge3Dclassic": SupportedElement(
        "adspacecharge3Dclassic", (), "spacecharge"),
}

# Weak support: the relativistic pairwise model can be differentiated as an
# ODE, but its canonical map is not symplectic and the gate will normally
# reject it.  The user must explicitly opt in and normally disable the gate.
SPACE_CHARGE_WEAK: dict[str, SupportedElement] = {
    "spacecharge3D": SupportedElement(
        "adspacecharge3D", (), "weak_spacecharge"),
}

# Optional space-charge models left untouched by the nonlinear reverse
# perturbation method.  It propagates the original model in both directions
# and only needs derivatives of selected external field elements, so these
# models do not need a differentiable Python/C++ force implementation.
STOCK_REVERSE_SPACE_CHARGE: set[str] = {
    "spacecharge3Dclassic", "spacecharge3D", "spacecharge3Dtree",
}

# Analytic RF elements supported in the first RF pass.  Only scalar field
# parameters are exposed; integer mode indices are fixed.  For cylindrical
# TM modes the length L only affects the support boundary (the field is
# uniform along z), so it is not exposed as a differentiable parameter.
RF_SUPPORTED: dict[str, SupportedElement] = {
    "TM010cylcavity": SupportedElement(
        "adTM010cylcavity", ("R", "A", "phi"), "tm010cyl"),
    "TE011cylcavity": SupportedElement(
        "adTE011cylcavity", ("L", "R", "A", "phi"), "te011cyl"),
    "TM110cylcavity": SupportedElement(
        "adTM110cylcavity", ("R", "A", "phi"), "tm110cyl"),
    "TM010gauss": SupportedElement(
        "adTM010gauss", ("A", "sigma", "phi", "omega"), "tm010gauss"),
    "TE011gauss": SupportedElement(
        "adTE011gauss", ("A", "sigma", "phi", "omega"), "te011gauss"),
    "TE110gauss": SupportedElement(
        "adTE110gauss", ("A", "sigma", "phi", "omega"), "te110gauss"),
    "TM110gauss": SupportedElement(
        "adTM110gauss", ("A", "sigma", "phi", "omega"), "tm110gauss"),
    "TErectcavity": SupportedElement(
        "adTErectcavity", ("a", "b", "L", "const", "phi"), "terect"),
    "TMrectcavity": SupportedElement(
        "adTMrectcavity", ("a", "b", "L", "const", "phi"), "tmrect"),
    "trwcell": SupportedElement(
        "adtrwcell", ("Ezef", "phi", "w", "L"), "trwcell"),
}


# Elements that either generate fields not implemented by the v1 providers or
# change the particle ensemble in a way that invalidates the v1 adjoint model.
UNSUPPORTED: set[str] = {
    # Static/dynamic field solvers not dualized in v1.
    "bend", "sectormagnet", "isectormagnet", "rectmagnet", "rectcoil",
    "Bmultipole", "linecur", "magline", "magplate", "magpoint",
    "ecyl", "ehole", "ezcell",
    # Field maps.
    "map1D_E", "map1D_B", "map1D_TM", "map1D_GH", "map1D_E_Ylm",
    "map1D_B_Ylm", "map2D_E", "map2D_B", "map2D_V", "map2Dr_E",
    "map2D_Et", "map25D_E", "map25D_B", "map25D_TM", "map3D_E",
    "map3D_B", "map3D_V", "map3D_TM", "map3D_Ecomplex",
    "map3D_Hcomplex", "map3D_remove",
    # RF / accelerating structures.
    "TE011cylcavity", "TE011gauss", "TE110gauss", "TErectcavity",
    "TM010cylcavity", "TM010gauss", "TM110cylcavity", "TM110gauss",
    "TMrectcavity", "trwcell", "trwlinac", "trwlinbm", "unduplan",
    "undueqfo", "GLmm", "wakefield",
    # Space charge / CSR / BEM.
    "spacecharge3D", "spacecharge3Dtree",
    "spacecharge3Dmesh", "spacecharge2Dcircle", "spacecharge2Dline",
    "spacechargeP2Pgpu", "csr1d", "BEMcharges", "pointchargeset",
    "pointcharge", "linecharge", "platecharge", "circlecharge",
    # Particle loss / scattering.
    "scattertorus", "scattersphere", "scatterplate", "scatterpipe",
    "scattermesh", "scatteriris", "scattercone", "scatterbitmap",
    "collision", "forwardscatter", "copperscatter", "aperture", "rmax",
    "multislit", "zminmax", "xymax", "Gminmax", "map3D_remove",
    # Other non-electromagnetic forces.
    "gravity", "viscosity",
}


class DeckConversionError(ValueError):
    pass


@dataclass
class ConvertedDeck:
    text: str
    mode: str
    selectors: list[str]
    elements: list[dict]
    controller_line: str
    assets: list[Path] = field(default_factory=list)


def _skip_string(text: str, i: int) -> int:
    quote = text[i]
    i += 1
    while i < len(text):
        if text[i] == "\\":
            i += 2
        elif text[i] == quote:
            return i + 1
        else:
            i += 1
    return i


def _skip_comment(text: str, i: int) -> int:
    j = text.find("\n", i)
    return len(text) if j < 0 else j


def _iter_calls(text: str):
    """Yield (keyword, keyword_start, keyword_end, open_paren, close_paren)."""
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch == "#":
            i = _skip_comment(text, i)
            continue
        if ch in "\"'":
            i = _skip_string(text, i)
            continue
        if ch.isalpha() or ch == "_":
            start = i
            i += 1
            while i < n and (text[i].isalnum() or text[i] == "_"):
                i += 1
            kw = text[start:i]
            j = i
            while j < n and text[j].isspace():
                j += 1
            if j < n and text[j] == "(":
                # Find matching ')'
                depth = 1
                k = j + 1
                while k < n and depth:
                    c = text[k]
                    if c == "#":
                        k = _skip_comment(text, k)
                        continue
                    if c in "\"'":
                        k = _skip_string(text, k)
                        continue
                    if c == "(":
                        depth += 1
                    elif c == ")":
                        depth -= 1
                    k += 1
                if depth == 0:
                    yield kw, start, i, j, k - 1
            continue
        i += 1


def _apply_edits(text: str, edits: list[tuple[int, int, str]]) -> str:
    # Apply from right to left.  Insertions use start==end.
    for start, end, repl in sorted(edits, key=lambda e: (e[0], e[1]), reverse=True):
        text = text[:start] + repl + text[end:]
    return text


def _quoted_strings(text: str) -> list[str]:
    out: list[str] = []
    i = 0
    while i < len(text):
        if text[i] in "\"'":
            quote = text[i]
            i += 1
            buf: list[str] = []
            while i < len(text):
                if text[i] == "\\" and i + 1 < len(text):
                    buf.append(text[i + 1])
                    i += 2
                elif text[i] == quote:
                    i += 1
                    break
                else:
                    buf.append(text[i])
                    i += 1
            out.append("".join(buf))
        else:
            i += 1
    return out


def expand_selectors(requested: Sequence[str],
                     available: Sequence[str]) -> list[str]:
    """Expand exact names and shell-style wildcards, preserving order.

    Commas are accepted as separators so that a config entry or a single CLI
    argument can name several selectors.  A wildcard with no match is an error;
    silently dropping a requested parameter would hide a user mistake.
    """
    known = list(available)
    if not requested:
        return []
    out: list[str] = []
    seen: set[str] = set()
    for item in requested:
        for raw in str(item).split(","):
            pattern = raw.strip()
            if not pattern:
                continue
            if any(ch in pattern for ch in "*?["):
                matches = [s for s in known if fnmatchcase(s, pattern)]
                if not matches:
                    raise DeckConversionError(
                        f"selector pattern '{pattern}' matched no converted "
                        f"parameter; available: {sorted(known)}")
            else:
                if pattern not in known:
                    raise DeckConversionError(
                        f"selector '{pattern}' does not match any converted "
                        f"element parameter; available: {sorted(known)}")
                matches = [pattern]
            for match in matches:
                if match not in seen:
                    seen.add(match)
                    out.append(match)
    if not out:
        raise DeckConversionError(
            f"no differentiable parameters were selected; available: "
            f"{sorted(known)}")
    return out


def convert_deck(
    input_deck: str | Path,
    *,
    mode: str = "forward",
    traj: str = "ad_traj.bin",
    state: str = "ad_state.bin",
    seed: str = "ad_seed.bin",
    grad: str = "ad_grad.txt",
    selectors: Sequence[str] | None = None,
    T: float | None = None,
    output_deck: str | Path | None = None,
    enable_space_charge: bool = False,
    enable_weak_space_charge: bool = False,
    enable_field_maps: bool = False,
    enable_rf: bool = False,
    reverse_eps: float | None = None,
) -> ConvertedDeck:
    """Convert *input_deck* and optionally write the result to *output_deck*.

    Modes ``base`` and ``reverse`` implement the nonlinear reverse-perturbation
    method.  In those modes the stock static space-charge models listed in
    :data:`STOCK_REVERSE_SPACE_CHARGE` are left untouched; for ``base`` the
    ``state`` argument names the canonical-transform output file, and for
    ``reverse`` ``T`` and ``reverse_eps`` are required.
    """
    if mode not in {"forward", "adjoint", "base", "reverse"}:
        raise DeckConversionError(
            "mode must be 'forward', 'adjoint', 'base', or 'reverse'")
    if mode == "adjoint" and T is None:
        raise DeckConversionError("adjoint mode requires the forward final time T")
    if mode == "reverse" and (T is None or reverse_eps is None):
        raise DeckConversionError(
            "reverse mode requires T and reverse_eps")
    if mode in {"base", "reverse"} and enable_rf:
        raise DeckConversionError(
            "reverse perturbation supports static fields only; RF is not supported")
    text = Path(input_deck).read_text(encoding="utf-8")
    if selectors is None:
        default_selectors = True
        selectors = []
    else:
        default_selectors = False
        selectors = list(selectors)

    edits: list[tuple[int, int, str]] = []
    elements: list[dict] = []
    assets: list[Path] = []
    counts: dict[str, int] = {}
    found_selectors: list[str] = []
    active_supported = dict(SUPPORTED)
    if enable_field_maps:
        active_supported.update(FIELD_MAPS)
    if enable_space_charge:
        active_supported.update(SPACE_CHARGE)
    if enable_weak_space_charge:
        active_supported.update(SPACE_CHARGE_WEAK)
    if enable_rf:
        active_supported.update(RF_SUPPORTED)

    for kw, kstart, kend, oparen, cparen in list(_iter_calls(text)):
        if kw == "ad":
            raise DeckConversionError(
                "deck already contains an ad(...) controller; remove it first")
        if mode in {"base", "reverse"} and kw in STOCK_REVERSE_SPACE_CHARGE:
            # Keep the original algorithm in the nonlinear base/reverse runs.
            continue
        if mode in {"base", "reverse"} and kw in RF_SUPPORTED:
            raise DeckConversionError(
                "reverse perturbation supports static fields only; RF element "
                f"'{kw}' is not supported")
        if kw in active_supported:
            spec = active_supported[kw]
            count = counts.get(kw, 0) + 1
            counts[kw] = count
            label = f"{spec.label_prefix}{count}"
            edits.append((kstart, kend, spec.ad_name))
            if kw in SPACE_CHARGE:
                raw_args = text[oparen + 1:cparen].strip()
                if raw_args and raw_args.strip('"') not in {"DoublePrecision"}:
                    raise DeckConversionError(
                        "spacecharge3Dclassic precision options other than "
                        "DoublePrecision are not supported by the AD element")
                edits.append((oparen + 1, cparen, f'"{label}"'))
            elif kw in SPACE_CHARGE_WEAK:
                # Drop the optional precision argument; the weak AD provider
                # always uses double arithmetic.
                raw_args = text[oparen + 1:cparen].strip()
                if raw_args and raw_args.strip('"') not in {"DoublePrecision"}:
                    raise DeckConversionError(
                        "spacecharge3D precision options other than "
                        "DoublePrecision are not supported by the weak AD "
                        "provider")
                edits.append((oparen + 1, cparen, f'"{label}"'))
            elif kw in FIELD_MAPS:
                edits.append((cparen, cparen,
                              f', "{label}", 0, 0, 0'))
                strings = _quoted_strings(text[oparen + 1:cparen])
                # The ECS itself contributes several quoted tokens ("wcs",
                # "I", ...).  Field-map files are GDF paths; identify that
                # argument by its extension rather than by a fixed token
                # position.
                for token in strings:
                    if token.lower().endswith(".gdf"):
                        asset = Path(token)
                        if asset not in assets:
                            assets.append(asset)
                        break
            else:
                edits.append((cparen, cparen, f', "{label}"'))
            elements.append({
                "keyword": kw,
                "ad_name": spec.ad_name,
                "label": label,
                "params": list(spec.params),
            })
            for p in spec.params:
                found_selectors.append(f"{label}.{p}")
        elif kw in FIELD_MAPS:
            raise DeckConversionError(
                f"field map '{kw}' requires features.field_maps=true or "
                "--field-maps; stage-1 supports map2D_B/E and "
                "map3D_B/E with fixed map data and differentiable "
                "field-scale/translation parameters")
        elif kw in SPACE_CHARGE:
            raise DeckConversionError(
                f"space charge '{kw}' requires features.space_charge=true "
                "or --space-charge (experimental: free-space "
                "spacecharge3Dclassic only)")
        elif kw in SPACE_CHARGE_WEAK:
            raise DeckConversionError(
                f"space charge '{kw}' requires features.weak_space_charge=true "
                "or --weak-space-charge; this is weak, non-symplectic support "
                "and normally requires --no-symplectic")
        elif kw in RF_SUPPORTED:
            raise DeckConversionError(
                f"analytic RF element '{kw}' requires features.rf=true "
                "or --rf; the first RF pass supports cylindrical/rectangular "
                "cavity modes and trwcell with scalar field parameters")
        elif kw in UNSUPPORTED:
            raise DeckConversionError(
                f"unsupported element '{kw}' for GPT AD; supported model "
                "elements are quadrupole/solenoid/erect/ezgauss/bzgauss/"
                "bzsolenoid/sextupole/magdipole/barmagnet, plus opt-in "
                "map2D_B/E, map3D_B/E, analytic RF cavities/trwcell and "
                "spacecharge3Dclassic/weak spacecharge3D; BEM, CSR, other "
                "space-charge models, unsupported RF elements and particle-loss "
                "elements are rejected")

    if default_selectors:
        selectors = found_selectors
    else:
        selectors = expand_selectors(selectors, found_selectors)

    text = _apply_edits(text, edits)

    sel_items = ", ".join(f'"{s}"' for s in selectors)
    if mode == "forward":
        args = f'"{traj}", "{state}"'
        if sel_items:
            args += ", " + sel_items
        controller = f'ad("forward", {args});'
    elif mode == "base":
        args = f'"{traj}", "{state}"'
        if sel_items:
            args += ", " + sel_items
        controller = f'ad("base", {args});'
    elif mode == "reverse":
        assert T is not None and reverse_eps is not None
        args = f'"{traj}", "{grad}", "{float(reverse_eps):.17g}"'
        if sel_items:
            args += ", " + sel_items
        controller = f'ad("reverse", {args});'
    else:
        args = f'"{traj}", "{seed}", "{grad}"'
        if sel_items:
            args += ", " + sel_items
        controller = f'ad("adjoint", {args});'

    if mode == "adjoint":
        extra = (
            "\n# --- GPT AD adjoint driver ---\n"
            f"tmax = {float(T):.17g};\n"
            f"tout({float(T):.17g});\n"
        )
    elif mode == "reverse":
        extra = (
            "\n# --- GPT AD reverse perturbation driver ---\n"
            f"tmax = {float(T):.17g};\n"
            f"tout({float(T):.17g});\n"
        )
    else:
        extra = ""
    out_text = text.rstrip() + "\n\n" + controller + "\n" + extra

    converted = ConvertedDeck(out_text, mode, list(selectors), elements,
                              controller, assets)
    if output_deck is not None:
        Path(output_deck).write_text(out_text, encoding="utf-8")
    return converted
