# Static field-map support (stage 1)

Stage 1 adds fixed-GDF field maps to the AD path.  The map samples and grid
are **fixed data**; the differentiated parameters are the field scale and the
local map translation.  This is intentionally narrower than differentiating
the map solver or every grid sample.

## Supported elements

| GPT element | AD element | differentiable parameters |
|---|---|---|
| `map2D_B` | `admap2D_B` | `Bfac`, `dx`, `dy`, `dz` |
| `map2D_E` | `admap2D_E` | `Efac`, `dx`, `dy`, `dz` |
| `map3D_B` | `admap3D_B` | `Bfac`, `dx`, `dy`, `dz` |
| `map3D_E` | `admap3D_E` | `Efac`, `dx`, `dy`, `dz` |

The source syntax is the ordinary GPT syntax.  The converter renames the
element, appends a deterministic label, and appends three translation
arguments initialized to zero.  For example::

```
map3D_B("wcs","I","fieldmaps/b3d_quad.gdf","x","y","z","Bx","By","Bz",1.0);
```

becomes

```
admap3D_B("wcs","I","fieldmaps/b3d_quad.gdf","x","y","z","Bx","By","Bz",1.0,
          "map3d1", 0, 0, 0);
```

Selectors are `map3d1.Bfac`, `map3d1.dx`, `map3d1.dy`, `map3d1.dz` (or
`map2d1.Efac`, ... for an electric map).  The feature is opt-in with
`--field-maps` / `features.field_maps = true`.

## Parameter meaning

For a map value `F_map(r)` and element-local coordinates `r`, the field
implemented here is

```
F(r; fac, off) = fac * F_map(r - off)
```

Thus `Bfac`/`Efac` multiplies the map, and `dx/dy/dz` translate the map
pattern in metres in the element's local coordinate system.  The map file
itself is not rewritten and its grid is not differentiated.  For a 2D
axisymmetric map, `dx`/`dy` move the symmetry axis and `dz` moves the map
along its axis.

The implementation interpolates the map exactly as GPT's bilinear/trilinear
map elements do.  The tangent and adjoint also need spatial derivatives, so
the provider differentiates that interpolation analytically within a cell.
The map's field scale and translation derivatives are exact for the
interpolated field.  The source GDF arrays are read into an internal
canonical tensor order, independent of the file's row ordering.

## Symplectic gate and vector potential

For magnetic maps the controller reconstructs the vector potential with the
same Poincare gauge used for the analytic magnetic elements.  The gate checks
`M^T Ω M - Ω` on the canonical map, so a magnetic map can be accepted only if
its **interpolated** field is symplectic to the requested tolerance.  A
divergence-free analytic field sampled on a fine grid is fine; a coarse or
discontinuous interpolation may be rejected.  This is a model-discretization
diagnostic, not a failure of the adjoint algebra.

At the map boundary GPT returns zero field outside the grid.  If a particle
crosses that boundary, the field can jump and the gate will normally reject
the trajectory.  Keep the beam inside the map or make the map values decay
smoothly to zero.

## Relative paths

GPT resolves a relative GDF filename against its current working directory,
which is the work directory used by the API.  When the source deck and its
map files live together (for example `examples/fieldmap3d.in` and
`examples/fieldmaps/b3d_quad.gdf`), the API copies the referenced relative
GDF files into the work directory before running.  A Windows absolute path
is left untouched.  This copy step also runs for `check`.

## Examples and validation

The repository contains:

* [examples/fieldmap3d.in](../examples/fieldmap3d.in) — 3D linear magnetic
  quadrupole; `Bfac` and `dx` derivatives are validated;
* [examples/fieldmap3d_e.in](../examples/fieldmap3d_e.in) — 3D constant
  electric map;
* [examples/fieldmap2d.in](../examples/fieldmap2d.in) — axisymmetric linear
  magnetic map;
* [examples/fieldmap2d_e.in](../examples/fieldmap2d_e.in) — axisymmetric
  electric map with zero divergence and curl;
* [examples/make_fieldmaps.py](../examples/make_fieldmaps.py) — regenerates
  the committed GDF files when `easygdf`/`numpy` are available.

Validation results (full details in
[tests/run_validation.py](../tests/run_validation.py)):

* `dmean_x/dBfac` for the 3D linear quadrupole:
  `0.005124710137`, matching a central difference of stock GPT;
* `dmean_x/ddx`: `-3.702145703`, matching shifted-map GPT runs;
* 2D magnetic and electric maps pass the gate and have checked field-scale
  derivatives;
* the 3D linear-quadrupole map shows canonical error below `1e-10` at
  `accuracy(12,12)`.

## Not implemented in stage 1

* `map1D_*`, `map25D_*`, `map2Dr_*`, `map3D_V/TM/Ecomplex/Hcomplex`;
* map rotation/Euler-angle parameters (use the ECS for a fixed rotation);
* varying grid samples, map smoothing, or derivatives with respect to GDF
  contents;
* time-dependent maps and map-driven RF/space-charge coupling;
* automatic re-gridding or divergence correction of a map.

In particular, the numerical RF map family (`map*_TM`, complex E/H maps,
and their harmonic phase/frequency arguments) is outside this stage.  The
present map provider is static and treats the GDF samples as fixed data;
analytic time-dependent RF elements are handled separately in
[rf-fields.md](rf-fields.md).

These are listed in [status.md](status.md) as future work.
