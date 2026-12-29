# Project status, limits, and roadmap

Last updated: 2026-12-21.  This is the product-level reference for what the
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
* **Nonlinear reverse-perturbation gradient** (`gradient_reverse` /
  `gpt-ad reverse`): one nonlinear base run and one nonlinear reverse run
  with a small metric-dependent canonical terminal perturbation.  It supports
  stock `spacecharge3Dtree` dynamics with no tree derivative and selected
  static external field parameters; it is more `epsilon`/timestep-sensitive
  than the continuous adjoint and is static-field only.  See
  [reverse-perturbation.md](reverse-perturbation.md).
* **Analytic field elements** (scalar input-function parameters):
  `quadrupole`, `solenoid`, `erect`, `ezgauss`, `bzgauss`, `bzsolenoid`,
  `sextupole`, `magdipole`, `barmagnet`.
* **Free-space pairwise space charge**: the GPT `spacecharge3Dclassic`
  electrostatic model, with the full N-body tangent and costate coupling.
  This is opt-in and limited to small ensembles (64 particles).  The
  reverse-perturbation path can also propagate stock
  `spacecharge3Dclassic`/`spacecharge3D`/`spacecharge3Dtree` without the
  64-particle adjoint cap (external-field parameters only).
* **Weak relativistic pairwise space charge**: `spacecharge3D` with its
  velocity-dependent self-fields.  This is explicitly opt-in
  (`features.weak_space_charge` / `--weak-space-charge`); the canonical gate
  normally fails and must be disabled explicitly.  The ODE adjoint itself is
  exact for the pairwise model, including source-position and source-momentum
  coupling.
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
  Strong space-charge, weak space-charge, field-map, and RF features are off
  by default so that an ordinary deck cannot silently enter a model with
  different assumptions.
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
* weak `spacecharge3D`, including the expected gate failure and an ODE
  adjoint gradient checked against central differences;
* `map2D_B`, `map2D_E`, `map3D_B`, and `map3D_E` gradients and the
  field-scale/translation derivatives;
* fail-closed conversion for `map1D_B` and weak-3D opt-in enforcement;
* selector wildcards and configuration parsing.

[tests/run_rf_validation.py](../tests/run_rf_validation.py) additionally checks
all ten analytic RF elements, their canonical gates, and their gradients
against stock-GPT central differences.

[tests/run_reverse_validation.py](../tests/run_reverse_validation.py) checks
the nonlinear reverse-perturbation path on the uniform electric field, the
fringe quadrupole, and a small stock-`spacecharge3Dtree` central-difference
reference.  The default validation suite includes a light uniform-field
reverse check.

[tests/run_gauge_quadrature_validation.py](../tests/run_gauge_quadrature_validation.py)
checks the Poincare-gauge quadrature that feeds the canonical gate: the
two-`bzgauss` 4f relay from issue #1 passes at `2.9e-6` (time-stepping floor),
a coarse fixed rule fails, the panel sweep converges monotonically, and four
amplitude/width gradients from the continuous adjoint and from the
reverse-perturbation path agree with stock-GPT central differences to `1e-7`
or better.  The default rule is an adaptive Gauss-Kronrod 7/15 rule with a
local error estimate on every interval; the boundary layer at `lambda=0` of a
distant, short lens is detected separately so the estimate cannot be fooled by
a peak that falls between nodes.  The suite pins the envelope: two lenses held
at a fixed focal length with `sigma` shrunk to distance/width ratios of 180
and 900 are certified without a warning (`3.7e-8` and `1.7e-9`, the latter
matching a fixed 1024-panel rule), and a deliberately small cap is reported
through `SymplecticReport.quadrature_ok=false` instead of a silent failure.
`[numerics]` and `GPT_AD_GAUGE_*` control it; the operating envelope and the
warning emitted at the cap are documented in
[design.md](design.md#poincare-gauge-quadrature).

[tests/run_spacecharge3d_energy_spread.py](../tests/run_spacecharge3d_energy_spread.py)
is the heavier energy-spread study for `spacecharge3D`,
`spacecharge3Dtree`, and `spacecharge3Dmesh`; its data and curve are discussed
in [space-charge.md](space-charge.md).

The extended tree-surrogate study in
[spacecharge3d-tree-error.md](spacecharge3d-tree-error.md) quantifies the
measured 1% error boundary across energy spread, long transport, charge
density, large `N`, and complex quad+solenoid optics.  The reference short
quadrupole crosses 1% at `sigma_G/mean_G ~= 9.8%`, but localized strong
fringe optics can cross at 3.76% spread.  A precision retest showed that the
strong-solenoid current scan is non-monotonic and finite-`N`/FD-step
sensitive, with no stable current threshold; explicit `dtmax`/higher accuracy
does not remove that, though it does fix weak-adjoint errors in the
zero-spread solenoid case.  Details and data are in that report.  The
stock-FD portion is reproducible with
[tests/run_spacecharge3d_tree_error.py](../tests/run_spacecharge3d_tree_error.py).

## Known limitations

### Model and element coverage

* **Relativistic pairwise space charge** (`spacecharge3D`) is **weak**
  support: the canonical gate normally rejects it because the
  velocity-dependent self-field is not represented by the canonical
  momentum transformation.  With `--weak-space-charge --no-symplectic`, the
  ODE adjoint is exact for the pairwise model and matches finite differences
  to about `1e-5` relative in the study decks, but it carries no canonical
  certificate and is not a general replacement for a validated gradient.
  `spacecharge3Dtree` has no implemented tangent/costate adjoint: the
  installed GPT tree API only evaluates the field/potential and does not
  expose nodes, multipoles, interaction lists, or derivatives.  The nonlinear
  `gradient_reverse` path supplies a tree gradient for external static field
  parameters by reversing the stock tree dynamics; it does not provide tree
  parameter derivatives and needs `epsilon`/`dtmax` convergence checks.  A
  true tree adjoint would need a derivative-capable Barnes-Hut
  implementation.  The weak 3D adjoint is exact for `spacecharge3D` itself
  (subject to numerical convergence) and is only a **surrogate** when applied
  to the different `spacecharge3Dtree` model.
  Accordingly, `spacecharge3D` is basically reliable in validated ordinary
  decks, while `spacecharge3Dtree` is not safe to treat this way.  The
  measured surrogate/model error is
  reported in [spacecharge3d-tree-error.md](spacecharge3d-tree-error.md):
  it exceeds 1% for the reference short quad above about 9.8% two-stream
  `sigma_G/mean_G`, and can exceed 1% at 3.76% spread for localized
  strong-fringe optics.  The single-quad + strong-solenoid scan has no stable
  current threshold: it is non-monotonic and finite-`N`/FD-step sensitive.
  Long transport, high charge density, and large `N` alone did not cross 1%
  at 3.76% spread in the tested single-quad geometries; 10.7% spread exceeds
  1% for `N=64..512`.  In strong complex optics the weak 3D adjoint itself
  can exceed 1% numerical error without an explicit maximum timestep
  (`dtmax`); `tmax` is a stop time.  Even with `dtmax=1e-12`, finite-spread
  strong-solenoid adjoints still changed >10% with accuracy 12/14/16, so
  validate locally and keep numerical and model-gap checks separate.
* `spacecharge3Dmesh` is intentionally out of scope for weak support: its
  gradient was numerically unstable in the study and no defensible
  differentiable PIC/Poisson interface is exposed.  The finite-difference
  curve is retained only as a negative result.  `spacecharge3Dmesh`, 2D space-charge models, `spacechargeP2Pgpu`, CSR, and
  all BEM/charge-solver elements remain **unsupported by both gradient paths**
  (the reverse path handles `spacecharge3Dtree` only among the stock
  space-charge models not implemented by the continuous adjoint).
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
  quickly.  Larger ensembles would need a defensible differentiable PIC or
  tree solver; the built-in mesh path is intentionally not being pursued.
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
3. **Space-charge breadth** — a canonical/Hamiltonian treatment of
   relativistic pairwise space charge (the current path is explicitly
   weak); a true Barnes-Hut tree adjoint only with a derivative-capable tree
   interface or our own differentiable tree.  The adaptive Poisson mesh is
   intentionally out of scope for adjoint support.  No CSR/BEM until the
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
