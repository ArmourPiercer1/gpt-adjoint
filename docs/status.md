# Project status, limits, and roadmap

Last updated: 2026-12-19.  This is the product-level reference for what the
GPT continuous-adjoint module currently does and does not do.  The numerical
gates and measured results are in [performance.md](performance.md),
[space-charge.md](space-charge.md), [field-maps.md](field-maps.md), and
[rf-fields.md](rf-fields.md).

## Current status

The module is a usable research/engineering tool, not a general-purpose
replacement for GPT.  It computes a scalar-metric gradient with **one forward
and one adjoint GPT solve**; the number of selected field parameters does not
multiply the number of solves.

### Implemented

* **Continuous adjoint**: canonical transport Jacobian, canonical symplectic
  gate, backward costate integration, and one-run accumulation of all selected
  scalar parameters.
* **Analytic field elements** (scalar input-function parameters):
  `quadrupole`, `solenoid`, `erect`, `ezgauss`, `bzgauss`, `bzsolenoid`,
  `sextupole`, `magdipole`, `barmagnet`.
* **Free-space pairwise space charge**: the GPT `spacecharge3Dclassic`
  electrostatic model, with the full N-body tangent and costate coupling.
  This is opt-in and limited to small ensembles (64 particles).
* **Static field maps**: `map2D_B`, `map2D_E`, `map3D_B`, `map3D_E`, with
  differentiable field scale (`Bfac`/`Efac`) and local map translations
  (`dx`, `dy`, `dz`).  The map samples are fixed data.
* **Analytic RF elements**: time-dependent cavity fields
  `TM010cylcavity`, `TE011cylcavity`, `TM110cylcavity`, `TM010gauss`,
  `TE011gauss`, `TE110gauss`, `TM110gauss`, `TMrectcavity`, `TErectcavity`,
  and `trwcell`, with scalar field parameters such as amplitude, phase,
  frequency, width, and cavity geometry.  This is opt-in
  (`features.rf` / `--rf`) and uses the time-dependent canonical gate.
* **Selectors**: exact `element.parameter` names, comma-separated lists, and
  shell-style wildcards such as `quad*.G` or `*.G`.  A wildcard that matches
  nothing is an error.
* **Configuration**: TOML file, environment overrides, and CLI flags.
  Space-charge, field-map, and RF features are off by default so that an
  ordinary deck cannot silently enter a model with different assumptions.
* **Product interface**: `python -m gpt_ad` / console script, forward/check/
  gradient/list-parameters commands, and a small Python API.
* **Build reproducibility**: [gpt-ad/bootstrap_build.py](../gpt-ad/bootstrap_build.py)
  recreates the ignored private build tree from a licensed GPT installation;
  custom libraries/binaries are not stored in the repository.

### Verified in the current suite

The tests in [tests/run_validation.py](../tests/run_validation.py) check:

* uniform `erect`, fringe `quadrupole`, finite `solenoid`, 20-particle
  `emittance_x`, and the known hard-edge/low-accuracy refusals;
* free-space `spacecharge3Dclassic` with a 2-particle N-body Jacobian
  (the adjoint gradient agrees with a central difference to about 1e-4);
* `map2D_B`, `map2D_E`, `map3D_B`, and `map3D_E` gradients and the
  field-scale/translation derivatives;
* fail-closed conversion for unsupported `spacecharge3D` and `map1D_B`;
* selector wildcards and configuration parsing.

[tests/run_rf_validation.py](../tests/run_rf_validation.py) additionally checks
all ten analytic RF elements, their canonical gates, and their gradients
against stock-GPT central differences.

## Known limitations

### Model and element coverage

* **Relativistic pairwise space charge** (`spacecharge3D`) is not enabled.
  Its velocity-dependent magnetic self-field is not represented by the
  current canonical-momentum transformation, so the gate cannot certify it.
  Use `spacecharge3Dclassic` for the supported free-space electrostatic
  model, or run stock GPT without AD for `spacecharge3D`.
* `spacecharge3Dmesh`, `spacecharge3Dtree`, 2D space-charge models,
  `spacechargeP2Pgpu`, CSR, and all BEM/charge-solver elements are
  **unsupported**.
* Only **static** field maps are supported.  `map1D_*`, `map25D_*`,
  `map2Dr_*`, `map3D_V/TM/Ecomplex/Hcomplex`, and map data/grid
  differentiation are not implemented.  Map rotation parameters are not
  parameters yet; only the field scale and local translation are.
* Analytic RF support is a **first subset**: the ten elements listed above
  are supported; numerical RF maps (`map1D_TM`, `map25D_TM`, `map3D_TM`,
  complex maps), `trwlinac`, `trwlinbm`, `GLmm`, undulator elements, and
  `wakefield` remain unsupported.  Harmonic map interpolation and RF-map
  data/phase derivatives are future work.
* Emission, wakefields, collision/scattering, particle removal, and dedicated
  apertures remain unsupported.
  The build-in far-off-axis removal branch of some GPT field elements is not
  differentiated.
* The paper's electrode-boundary/coil-current sensitivity formula (Eq. 6) is
  not implemented; only scalar input-function parameters are differentiated.

### Numerical/model gates

* The tangent ODE omits the delta-function jump at a discontinuity in the
  field itself (hard-edge quadrupoles/sextupoles/bar magnets, or an `erect`
  boundary crossing).  The symplectic gate intentionally rejects these.  Use
  smooth fringe fields or map interpolation that resolves the boundary.
* The canonical gate currently assumes the particles share one mass (the
  common electron/proton beam case).  A beam with mixed species needs a
  mass-weighted symplectic form; the gate may reject it even when the
  underlying N-body dynamics is Hamiltonian.
* A passing symplectic test is necessary but not sufficient.  The base
  trajectory and costate must also be resolved; report the tolerance and the
  GPT accuracy with results.
* An exactly on-axis probe in an axisymmetric field with a nonzero axial
  component can produce a spurious gate residual in the current generic
  Poincare-gauge tangent path.  This is pre-existing (for example the static
  `bzgauss` element at `x=y=0`) and also affects axisymmetric RF modes; the
  validation decks use a small transverse offset.  It is a diagnostic
  limitation, not a claim about the underlying Hamiltonian.
* Field-map values are interpolated linearly (bilinear/trilinear).  The
  interpolation must be smooth/divergence-free enough for the requested gate
  tolerance.  A coarse or discontinuous map can be rejected.  At the map
  boundary the field can jump to zero.
* Local GPT elements (`quadrupole`, `erect`, `sextupole`) must not overlap in
  the GPT sense.  The AD providers sum all providers; an invalid local
  overlap is exposed by the gate rather than silently accepted.

### Scale and operation

* The free-space N-body adjoint is limited to **64 particles**.  Its forward
  gate integrates the full `(6N)×(6N)` canonical Jacobian, so the cost grows
  quickly.  Larger ensembles need `spacecharge3Dmesh`/a PIC adjoint (future).
* The adjoint still tracks the original beam in the adjoint deck to preserve
  GPT's adaptive-step behavior.  Removing it changed step control and
  degraded gradients in the earlier test; costate error control is needed
  before that optimization can be enabled.
* The dense trajectory is still stored and read by the C++ adjoint.  The
  Python driver defaults to the final-record-only mode, but very long runs or
  many output records can still be large.  Checkpointing/streaming is future
  work.
* Windows GPT remains a build/runtime dependency.  The repository ships
  source, scripts, and the Python package, not GPT's proprietary libraries or
  executable.

## Future plan (priority order)

1. **Costate error control and removing the original adjoint beam** — reduce
   the remaining adjoint cost without changing the validated step behavior.
2. **Fast field evaluation for the adjoint** — cache/interpolate field values
   and derivatives along the stored trajectory, and benchmark against the
   current analytic evaluation.
3. **Space-charge breadth** — a reliable `spacecharge3D` canonical treatment
   or an explicit fail-closed statement per model; PIC/mesh adjoint only with
   a defensible discretization/adjoint of the solver.  No CSR/BEM until the
   corresponding solvers are part of the scope.
4. **Field-map breadth** — `map1D_*`, rotations/ECS parameterization,
   potential-derived maps, and optional derivatives with respect to map
   samples/grid.  The current stage deliberately treats map samples as fixed.
5. **More GPT elements** — dipole/sector/bend variants, the remaining RF
   elements and numerical RF maps, and particle-loss events with jump terms.
6. **Multi-metric/vectorized adjoint** — one costate solve for several metrics
   where practical, and a full Jacobian output option.
7. **Mass-weighted canonical gate** — support mixed-species beams.
8. **Distribution/position sensitivities** — initial-distribution and
   general element-position/orientation parameters, not only field-element
   input functions and field-map offsets.
9. **Packaging/CI** — a reproducible Windows build recipe and validation on a
   second GPT installation; the current build paths are configurable but
   still Windows/Visual Studio specific.

## Ground rules kept in this version

* Never silently claim a derivative for a feature the tangent/adjoint model
  does not cover; fail closed with a diagnostic.
* Use finite differences only for validation, never as the production
  gradient path.
* Keep the symplectic gate independent of the API caller: a failing gate
  returns `available=false` and does not launch the adjoint.
