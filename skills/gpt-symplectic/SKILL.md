---
name: gpt-symplectic
description: Use when checking or diagnosing whether a GPT particle transport is symplectic, when tuning GPT accuracy/dtmax against a numerical-quality criterion, when an adjoint/AD gradient is refused because the transport is not symplectic, or when a standalone symplecticity diagnostic is needed for a GPT simulation. Explains the canonical-momentum conversion required because GPT tracks mechanical momentum.
---

# gpt-symplectic — standalone canonical symplectic checker

The checker is part of the GPT-AD repository.  For uncoupled particles it
computes the canonical 6D transport Jacobian
`M = d(x,y,z,Px,Py,Pz)_final / d(x,y,z,Px,Py,Pz)_initial`
and reports
`E = M^T Omega M - Omega`, with
`Omega = [[0,I],[-I,0]]`, plus `det(M)`.  It does not rely on `det(M)=1`
alone: a volume-preserving but non-symplectic map (e.g. a Boris step) is
correctly rejected.

For the opt-in free-space `spacecharge3Dclassic` path the checker instead uses
the full `(6N)×(6N)` N-body canonical map, because particles are coupled and
independent 6×6 checks would not validate the transport.  The matrix ordering
is `(r_1,p_1,r_2,p_2,...)`; the symplectic form is the direct sum of the N
single-particle forms.  The report includes `dimension`.

## Important: GPT momentum is mechanical

GPT's state is `(x,y,z,GBx,GBy,GBz)` with `GB = gamma*beta`, the mechanical
normalized momentum.  In a magnetic field the canonical momentum is
`P = GB + (q/(m c)) A(r)`.  Using the raw `(x,GB)` Jacobian would report a
large false non-symplecticity.  The AD element therefore warns/checks in
canonical variables, using the Poincare gauge
`A(r)=int_0^1 lambda B(lambda r) x r dlambda` for the supported static
magnetic elements.  Electric-only fields have `A=0`.

For the opt-in analytic RF elements the magnetic field is time dependent, so
the same Poincare gauge is evaluated at `tstart` and at the final time:
`P(r,t) = GB + (q/(m c)) A(r,t)`.  The flow of a time-dependent Hamiltonian is
still symplectic at fixed initial/final times; the gate uses the same
`M^T Omega M - Omega` residual.  The RF provider is evaluated at the current
stage time in forward tangents and at the stored base time in the adjoint.

## Check an AD-supported deck (tangent method, recommended)

```bash
cd <path-to-gpt-adjoint>
export PYTHONPATH=$PWD/python
python3 -m gpt_ad check examples/quadrupole.in work_check --tol 1e-5
```
The command runs one forward solve with six state-tangent directions and
reports `max_abs`, `relative`, `det_min`, `det_max`, and per-particle errors.
This is a direct diagnostic; it does not differentiate parameters.

## Check from existing GPT output (no AD element)

If an arbitrary GPT run has at least two `tout` slices, the standalone
ensemble fit can be used (requires `easygdf`/numpy):
```bash
python3 -m gpt_ad check-gdf run.gdf --tol 1e-5
```
This fits an affine 6D map by least squares.  It is meaningful for a small,
approximately linear beam; nonlinearity biases the map.  The tangent-based
check is preferred whenever the deck is supported by the AD converter.

For two saved particle ensembles, `gpt_ad check-arrays file.json` accepts
`{"z0": [[...],...], "z1": [[...],...]}` and checks the fitted map.

**GDF mechanical-momentum caveat.**  `check-gdf` reconstructs
`gamma*beta` from the GDF `Bx/By/Bz` (beta) and `G` (gamma) columns.  This is
mechanical momentum, so the GDF path is a valid symplectic check only when
`A=0` (electric-only systems).  In a magnetic field it will show a large
residual even for a correct run; use the tangent-based canonical check (or
canonicalize the ensembles externally).  This is not a numerical error in the
fit: e.g. an electric-only `ezgauss order=9` run gave `rel=1.1e-5`, while a
solenoid gave `rel=0.78` from the mechanical map.

## Interpreting the report

- `relative = ||M^T Omega M - Omega||_F / ||Omega||_F`; default gate
  tolerance is `1e-5`.  Use a tighter tolerance for precision studies.
- `det_min`/`det_max` should be close to 1; the full symplectic residual is
  the primary criterion.
- A large error means either GPT's adaptive RK5 is under-resolved for this
  map or the model is physically non-Hamiltonian.  GPT's embedded RK5 is not
  a symplectic integrator, so the error is generally nonzero; increasing
  accuracy reduces it.
- **Hard-edge fields are a special case.**  A piecewise-constant field
  (quadrupole without `b1`, `sextupole`, hard-edged `barmagnet`, crossing an
  `erect` face) has a discontinuous transverse derivative.  The tangent ODE
  uses `dB/dz=0` on both sides and misses the boundary delta; the reported
  error then stays large even when GPT accuracy/dtmax is tightened.  This is
  a genuine limitation of the v1 tangent model, not a tuning failure; switch
  to a smooth fringe field or wait for a jump-aware tangent.
- **Low-order Gaussian fields can also fail.**  `ezgauss`/`bzgauss` use an
  off-axis series expansion of order `N`.  With `order=3`, the truncated
  electric field has a relative symplectic error of about `8e-5` that does
  not improve with accuracy; `order=9` gives `1.3e-11` on the same test.  Use
  a sufficiently high order (typically 9) when the symplectic gate must pass.
- **Overlapping local elements are undefined in GPT.**  GPT's local-element
  optimization does not sum fields when local elements overlap (ranges must
  not extend past neighbouring local-element centers; see the GPT manual and
  `overlaptest()`).  A deck with overlapping local quadrupoles can show a
  large gate error even when accuracy is increased; fix the layout rather
  than the tolerance.  Global elements do superpose.
- **A long lattice can expose the gauge quadrature.**  The canonical momentum
  needs `A(r) = int_0^1 lambda B(lambda r) x r dlambda`.  A localized field
  seen from a distance `d` is a bump of width `width/d` in `lambda`, so a
  fixed rule under-resolves a lens that is many widths away and inflates the
  residual without any accuracy problem in GPT itself.  Since 0.4.3 the
  default is an adaptive Gauss-Kronrod 7/15 rule with a local error estimate:
  only the interval with the worst estimated error is bisected, and a
  boundary-layer guard makes sure the peak of a very short lens at `lambda=0`
  cannot fall between nodes.  If a residual still looks like a quadrature
  artefact, tighten `GPT_AD_GAUGE_TOL` or raise `GPT_AD_GAUGE_MAX_PANELS`, and
  use `GPT_AD_GAUGE_PANELS=1` to confirm.  A reference case: a two-`bzgauss`
  4f relay went from `4.10e-4` (single 16-point panel) to `2.91e-6`
  (adaptive), which is its time-stepping floor.  The controller warns on
  stderr when the cap is reached without convergence, and
  `SymplecticReport.quadrature_ok` turns false, so check that flag before
  believing a "not symplectic" verdict.  With the default cap of 256 intervals
  both `|r|/w = 180` and `|r|/w = 900` are certified without a warning
  (`3.7e-8` and `1.7e-9`, the latter matching a fixed 1024-panel rule); the
  interval count grows like `log(|r|/w)` (a manual check at `3e5` used 32
  intervals).  The field must also be resolved in time: keep
  `dtmax < width/(beta c)`.

Measured on the quadrupole example:

| GPT setting | relative canonical symplectic error |
|---|---|
| default accuracy | `8.88e-5` |
| `accuracy(10,10)` | `1.26e-8` |
| `accuracy(12,12)` (20-particle beam) | `1.42e-10` |

Additional measured checks at `accuracy(12,12)` (one-particle tests):
`bzgauss` `1.38e-8`, `bzsolenoid` `2.56e-8`, `magdipole` `9.66e-8`,
`ezgauss order=9` `1.31e-11`; hard-edge quadrupole `0.598`, sextupole
`0.0335`, `barmagnet` `3.7e-4` (model limits, not integrator error).

The adjoint workflow calls the same checker and returns
`available=false` **without launching the adjoint solve** when
`relative > tolerance`.

## Limits

- The tangent check uses the AD-enabled field elements, plus the opt-in
  `spacecharge3Dclassic`, static `map2D/3D` field-map paths, and the ten
  supported analytic RF elements (`TM*`, `TE*`, and `trwcell`).  BEM/CSR,
  other space-charge models, 1D maps, numerical RF maps, the remaining RF
  variants, and particle-loss/scattering elements are rejected.  Field-map,
  RF, and space-charge gates may reject a model whose interpolated/truncated
  field is not Hamiltonian enough for the requested tolerance.
- `spacecharge3D` is available only in weak mode (`--weak-space-charge`);
  its pairwise velocity-dependent self-field is not covered by the current
  canonical-momentum conversion.  The gate is expected to reject it.  Use
  `--no-symplectic` only if you explicitly want the uncertified ODE adjoint,
  and treat the result as a reference gradient.
- The weak 3D adjoint is exact for `spacecharge3D` itself (validated to about
  `1e-5` relative in the tested ordinary/low-spread decks), but it is only a
  **surrogate** for the distinct `spacecharge3Dtree` model; no true tree
  adjoint is implemented.  The measured >1% error boundaries for that
  surrogate (`metric=rms_x`, derivative wrt the first quadrupole `G`,
  low-energy two-stream beam) are in
  [docs/spacecharge3d-tree-error.md](../../docs/spacecharge3d-tree-error.md):
  the reference short `b1=0.5`, `G=5`, `T=1 ns` quad crosses 1% at
  `sigma_G/mean_G ~= 9.8%`, while localized strong-fringe optics can cross
  at 3.76% spread.  The single-quad + strong-solenoid current scan is
  non-monotonic and finite-`N`/FD-step sensitive, with no stable current
  threshold.  GPT `tmax` is a stop time, not a maximum step: use an explicit
  `dtmax = 1e-12;` (or smaller) and higher `accuracy` for strong-focusing
  decks.  With no `dtmax`, a strong-solenoid weak-adjoint case had 10%
  numerical error; `dtmax=1e-12` fixed that `dp=0` case, but `dp=0.1` at
  `I=4000/10000` still changed by >10% between accuracy 12/14/16.  The
  reference 9.8% threshold and localized-FODO checks were stable under
  explicit `dtmax`.  A passing/disabled gate says nothing about these model
  errors.
- The coupled N-body gate and the current canonical form assume a common
  particle mass (future work for mixed-species beams).
- The GDF ensemble-fit check assumes a linear map over the sampled beam.
- The checker diagnoses the canonical transport map.  Passing does not prove
  the adjoint derivative is physically correct; it is one necessary numerical
  quality gate.
- For large ensembles the tangent check integrates 36 extra numbers per
  particle.  Use the standalone checker on a small representative beam if the
  production run is very large.

## Files

- Wrapper: `skills/gpt-symplectic/scripts/gpt_symplectic.py`
- Implementation: `python/gpt_ad/symplectic.py`, `gpt-ad/src/ad_controller.cpp`
- Examples: `examples/quadrupole.in`, `examples/quad_beam.in`
