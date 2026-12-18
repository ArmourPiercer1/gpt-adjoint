"""Convert an ordinary GPT deck into an AD-aware deck.

The conversion is textual and preserves comments/formatting.  Supported field
elements are renamed to their AD-enabled counterparts and receive a trailing
label argument; one trailing ``ad(...)`` controller element is appended.

Unsupported field solvers (BEM/CSR, field maps, RF cavities, space charge,
scattering/apertures, ...) are rejected rather than silently producing a wrong
derivative.
"""
from __future__ import annotations

from dataclasses import dataclass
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
    "spacecharge3D", "spacecharge3Dclassic", "spacecharge3Dtree",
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
) -> ConvertedDeck:
    """Convert *input_deck* and optionally write the result to *output_deck*."""
    if mode not in {"forward", "adjoint"}:
        raise DeckConversionError("mode must be 'forward' or 'adjoint'")
    if mode == "adjoint" and T is None:
        raise DeckConversionError("adjoint mode requires the forward final time T")
    text = Path(input_deck).read_text(encoding="utf-8")
    if selectors is None:
        default_selectors = True
        selectors = []
    else:
        default_selectors = False
        selectors = list(selectors)

    edits: list[tuple[int, int, str]] = []
    elements: list[dict] = []
    counts: dict[str, int] = {}
    found_selectors: list[str] = []

    for kw, kstart, kend, oparen, cparen in list(_iter_calls(text)):
        if kw == "ad":
            raise DeckConversionError(
                "deck already contains an ad(...) controller; remove it first")
        if kw in SUPPORTED:
            spec = SUPPORTED[kw]
            count = counts.get(kw, 0) + 1
            counts[kw] = count
            label = f"{spec.label_prefix}{count}"
            edits.append((kstart, kend, spec.ad_name))
            edits.append((cparen, cparen, f', "{label}"'))
            elements.append({
                "keyword": kw,
                "ad_name": spec.ad_name,
                "label": label,
                "params": list(spec.params),
            })
            for p in spec.params:
                found_selectors.append(f"{label}.{p}")
        elif kw in UNSUPPORTED:
            raise DeckConversionError(
                f"unsupported element '{kw}' for GPT AD v1; the first version "
                "only supports field-element input-function parameters of "
                "quadrupole/solenoid/erect/ezgauss/bzgauss/bzsolenoid/"
                "sextupole/magdipole/barmagnet and rejects BEM, CSR, field "
                "maps, RF cavities, space charge and particle-loss elements")

    if default_selectors:
        selectors = found_selectors
    else:
        # Validate user selectors against the converted labels.
        known = set(found_selectors)
        for s in selectors:
            if s not in known:
                raise DeckConversionError(
                    f"selector '{s}' does not match any converted element "
                    f"parameter; available: {sorted(known)}")

    text = _apply_edits(text, edits)

    sel_items = ", ".join(f'"{s}"' for s in selectors)
    if mode == "forward":
        args = f'"{traj}", "{state}"'
        if sel_items:
            args += ", " + sel_items
        controller = f'ad("forward", {args});'
    else:
        args = f'"{traj}", "{seed}", "{grad}"'
        if sel_items:
            args += ", " + sel_items
        controller = f'ad("adjoint", {args});'

    if mode == "adjoint":
        extra = (
            "\n# --- GPT AD adjoint driver ---\n"
            f"tmax = {float(T):.17g};\n"
            'setstartpar("ad_dummy",0,0,0,0,0,0,1,0,1);\n'
            f"tout({float(T):.17g});\n"
        )
    else:
        extra = ""
    out_text = text.rstrip() + "\n\n" + controller + "\n" + extra

    converted = ConvertedDeck(out_text, mode, list(selectors), elements,
                              controller)
    if output_deck is not None:
        Path(output_deck).write_text(out_text, encoding="utf-8")
    return converted
