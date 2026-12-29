---
name: gpt-ad
description: Use when the user wants gradients/sensitivities of a GPT (General Particle Tracer) simulation with respect to many field-element input-function parameters and explicitly wants the low-solve-cost adjoint method (one forward + one adjoint solve), or wants to run, document, or extend the custom GPT AD module in the GPT-AD repository. Not a finite-difference/GDFsolve wrapper; the output is a continuous-adjoint gradient of a scalar metric w.r.t. all selected parameters.
---

# gpt-ad — continuous-adjoint gradients in GPT

This skill drives GPT-AD in the repository that contains this skill.  The
method is a continuous adjoint of the GPT particle equations: **one forward
solve + one backward/adjoint solve** gives `dM/dtheta` for all selected
field-element parameters at once.  The number of parameters does not multiply
the number of GPT solves.

The analysis layer is the caller's responsibility: the caller supplies a
scalar metric `M` and its terminal derivative `dM/dz_i(T)` for every final
particle state `z_i=(x,y,z,GBx,GBy,GBz)`.  Built-in helpers cover common
statistics (`mean_<coord>`, `rms_<coord>`, `emittance_<x|y|z>`); any statistic
can be used through a callable.

## Preflight

1. Confirm the custom executable exists:
   ```bash
   ls gpt-ad/build/bin/gpt_ad.exe
   ```
   If missing, recreate the private build tree from a licensed GPT
   installation:
   ```bash
   python3 gpt-ad/bootstrap_build.py \
       --gpt-root "/path/to/General Particle Tracer"
   bash gpt-ad/build.sh
   ```
   The build uses a private copy under `gpt-ad/build`; the installed GPT is
   not modified.  Proprietary GPT libraries are not committed.  This is a
   source-only release: never publish `gpt-ad/build/` or a rebuilt `gpt_ad.exe`;
   see [docs/licensing.md](../../docs/licensing.md).
2. Run from the project root and put the package on `PYTHONPATH`:
   ```bash
   cd <path-to-gpt-adjoint>
   export PYTHONPATH=$PWD/python
   ```
3. Use a **standard GPT deck** (with `quadrupole`, `solenoid`, `erect`, ...).
   The converter appends labels, renames supported elements to `ad*`, appends
   the `ad(...)` controller, and rejects unsupported solvers.

Configuration is available through `--config`, `GPT_AD_CONFIG`,
`gpt-ad.toml`, and the keys in [docs/configuration.md](../../docs/configuration.md).
Selectors can be exact names or wildcards such as `quad*.G`, and a default
list can be placed in `[selectors] parameters`.

## Supported elements

`quadrupole`, `solenoid`, `erect`, `ezgauss`, `bzgauss`, `bzsolenoid`,
`sextupole`, `magdipole`, `barmagnet`.

Only their scalar input-function parameters are differentiated.  Optional
extensions (all off by default) are:

* `spacecharge3Dclassic` — free-space N-body electrostatic space charge with
  the full coupled adjoint, limited to 64 particles (`--space-charge`);
* `spacecharge3D` — weak, explicitly non-symplectic relativistic pairwise
  space charge (`--weak-space-charge`); use `--no-symplectic`, and treat the
  gradient as a reference.  The ODE adjoint is exact for the pairwise model,
  but the canonical gate normally rejects the transport;
* `map2D_B/E`, `map3D_B/E` — static field maps with fixed map data, treating
  `Bfac`/`Efac`, `dx`, `dy`, `dz` as differentiable (`--field-maps`).
* Analytic time-dependent RF elements (`--rf`): `TM010cylcavity`,
  `TE011cylcavity`, `TM110cylcavity`, `TM010gauss`, `TE011gauss`,
  `TE110gauss`, `TM110gauss`, `TMrectcavity`, `TErectcavity`, `trwcell`.
  The RF provider receives the stage time and the adjoint evaluates it at the
  stored base time; the canonical gate uses a time-dependent vector potential.

General element positions/orientations, initial-distribution parameters,
`spacecharge3Dmesh`, 1D maps,
numerical RF maps (`map*_TM`, complex maps), the remaining RF variants
(`trwlinac`, `trwlinbm`, `GLmm`, undulators, `wakefield`), BEM/CSR, and
particle-loss/scattering elements remain unsupported; the converter fails
closed on them.  See
[docs/status.md](../../docs/status.md),
[docs/space-charge.md](../../docs/space-charge.md), and
[docs/field-maps.md](../../docs/field-maps.md), as well as
[docs/rf-fields.md](../../docs/rf-fields.md).

`spacecharge3Dtree` has no derivative-capable GPT interface (the BHtree API
exposes only force/potential values), so no true tree tangent/costate adjoint
is implemented.  A separate nonlinear **reverse-perturbation** path
(`gradient_reverse` / `gpt-ad reverse`) runs the stock tree dynamics backward
with a small terminal perturbation and differentiates selected static
external-field parameters; it needs no tree derivative but must be
`epsilon`/`dtmax`-converged and validated against tree FD.  See
[docs/reverse-perturbation.md](../../docs/reverse-perturbation.md).  The
continuous-adjoint weak `spacecharge3D` path is still only a surrogate for
the different `spacecharge3Dtree` model.  `spacecharge3Dmesh` is intentionally
out of scope for weak support; its energy-spread study is retained only as a
negative result in [docs/space-charge.md](../../docs/space-charge.md).

Do not confuse the models: the weak 3D adjoint is the **exact ODE adjoint of
`spacecharge3D` itself**.  In ordinary/low-spread validated decks it matches
central differences around `1e-5` relative and is basically reliable subject
to its documented numerical limits (`N<=64`, strong complex convergence).
It is a **surrogate only when used for `spacecharge3Dtree`**, which is the
dangerous use described below.

### `spacecharge3Dtree` surrogate error boundaries (measured)

If you use the weak `spacecharge3D` adjoint as a **tree surrogate**, the
measured relative error against stock tree finite differences is documented
in [docs/spacecharge3d-tree-error.md](../../docs/spacecharge3d-tree-error.md).
These are results for `metric=rms_x`, derivative wrt the first quadrupole `G`,
`G0=1.1`, a low-energy two-stream beam, and valid non-overlapping geometry;
they are not universal.  The measured >1% boundaries are:

* **Reference short fringe quadrupole** (`G=5`, `b1=0.5`, `T=1 ns`,
  `N=64`, `n=0.02`): error crosses 1% at two-stream
  `sigma_G/mean_G ~= 9.8%` (`dp ~= 0.271`, rest-frame stream separation
  `~0.48 c`, max rest-frame `G ~= 1.03`).  At 3.76% spread it is 0.146%; at
  7.37% it is 0.568%; at 14.7% it is 2.15%.  The built-in `Gmax=2` warning
  is far too loose to protect a 1% gradient requirement.
* **Optics dependence**: a short localized quadrupole (`b1=500`, `G=0.05`,
  `T=0.8 ns`) is already 1.18% at 3.76% spread.  Do not treat a small energy
  spread as a guarantee of <1% without checking the actual optics.
* **Complex transport** (one local quad + global solenoid, `T=2.5 ns`):
  the current scan is **non-monotonic and N/FD-step-sensitive**, so there is
  **no stable scalar current threshold**.  The earlier `N=64` coarse scan
  (`I=3500` 3.48%, `I=5000` 16.8%, `I=10000` 513%) was partly finite-N/FD
  noise.  Fixed-total-charge retests (`dtmax=1e-12`, accuracy 14) still show
  >1% bands but they move with `N`: at `I=3000`, `N=128` is 0.70% while
  `N=256/512` are 28%/172%; at `I=10000`, `N=128/256/512` are 0.60%/21%/921%.
  Local FD/N checks are required; do not use an `I` cutoff, and near-zero
  gradients make relative error unstable.  A zero-spread `N=64` scan stayed
  below 0.12% to `I=30000`; `I>=35000` was FD-step-sensitive and is not a
  boundary.
* **High charge density** (single quad, up to `n=10`, 500x baseline):
  error at 3.76% spread saturates near 0.54%; at zero spread it is below
  `1e-7`.  High density alone did not cross 1%.
* **Long transport**: single quad to 16 ns at 3.76% spread stayed at
  ~0.61%; a valid localized FODO chain to 8 quadrupoles/6.4 ns gave
  0.0014--0.16% for `k=2,3,4,6,8` (the `k=1` short case was 1.18%), rechecked
  with `dtmax=1e-12` and accuracy 14.  Long transport alone did not cross
  1% in these valid tests, but it amplifies existing energy-spread error.
* **Large N** (fixed total charge, baseline single quad): at 3.76% spread,
  `N=64..512` stayed at 0.14--0.27%; at 10.7% spread all `N=64..512` were
  1.14--2.31% (driven by spread, not cured by `N`).  The weak adjoint itself
  is capped at `N=64`; `N>64` numbers are stock-FD model gap only.  The
  complex-solenoid case is different and strongly `N`-sensitive (above).
* **Maximum timestep and weak-adjoint numerical accuracy**: GPT `tmax` is a
  stop time, not a maximum step.  The maximum step keyword is `dtmax`; put
  an explicit `dtmax = 1e-12;` (or smaller) in strong-focusing decks and
  raise `accuracy`.  With no `dtmax`, the weak 3D adjoint at `I=10000`,
  `dp=0` had 10.1% error vs stock 3D FD; `dtmax=1e-12` reduced it to about
  `2e-6` relative at accuracy 12/14.  At `dp=0.1` (`I=4000/10000`) the
  adjoint still changed by >10% between accuracy 12/14/16 even with
  `dtmax=1e-12`: those finite-spread strong-complex cases are not converged
  at the tested settings.  Do not assume `accuracy(14,14)` alone fixes them;
  validate against FD/3D and keep the model-gap check separate.  Fringe-field
  FODO/reference checks were stable under explicit `dtmax`; the localized
  `k=1` 1.18% and reference 9.8% boundaries did not move.

The tree grouping approximation (`theta=0.5` vs `0.0`) was negligible
(`<=1.2e-7` relative up to `N=512`) compared with the common-rest-frame/model
gap.  For any production use near these boundaries, run a local central
difference; do not certify a tree truth from this surrogate.

**Use smooth field models.**  Hard-edge variants (a `quadrupole` without
`b1`, `sextupole`, hard-edged `barmagnet`, or an `erect` the particle crosses
at its boundary) have a discontinuous field derivative.  The tangent ODE does
not include the delta-function jump at the face, so the symplectic gate will
normally reject them even at high GPT accuracy.  For gradients, add a fringe
parameter to quadrupoles (e.g. `b1=0.5`, as in `examples/quadrupole.in`) or use
a smooth field element.  The rejection is intentional and is diagnosed by
`gpt-symplectic`.

**Respect GPT's local-element overlap rule.**  `quadrupole`, `erect`, and
`sextupole` are local elements; GPT requires their ranges not to extend past
neighbouring local-element centers.  Do not overlap two local elements
(including overlapping fringe ranges) on the assumption that fields add.
Use `overlaptest()`/GPT's rules, or switch a suitable element to global with
an ECS override where physically justified.  Global elements (solenoid,
Gaussian lenses, dipole, bar magnet) superpose normally.  For a fringe
quadrupole with `b1>0` the local support is `|z-z0| <= L/2 + 10/b1`; `b1=0.5`, `L=0.1`
therefore extends `+/-20 m` beyond the center, so multiple `b1=0.5` local
quads overlap unless separated by >40 m.  Use a localized fringe (for example
`b1=500` with `L=0.04` gives `+/-0.04 m`) or global elements for multi-element
studies; otherwise AD provider superposition and stock local fields disagree
spuriously.

The fringe quadrupole also inherits GPT's far-off-axis
`gptremoveparticle` branch; particle removal is a discontinuous event and is
not differentiated.  Keep the beam inside the model or expect the gate to
reject the trajectory.

## Standard workflow

1. **Check whether the transport is symplectic** (this also validates the
   numerical accuracy of the base map):
   ```bash
   python3 -m gpt_ad check examples/quadrupole.in work_quad --tol 1e-5
   ```
   `ok=false` means the canonical transport map is not symplectic within the
   tolerance.  Raise GPT accuracy (e.g. `accuracy(10,10)`) or inspect the
   reported error before trusting a gradient.  If the residual is large only
   for a long lattice (a distant lens/fringe), the Poincare-gauge quadrature
   may be the cause: it adapts its panel count by default, so first try a
   smaller `numerics.gauge_tol` (e.g. `GPT_AD_GAUGE_TOL=1e-13`) or more
   `GPT_AD_GAUGE_MAX_PANELS`.  `GPT_AD_GAUGE_PANELS=1` reproduces the old
   single-panel behaviour when you need to confirm that diagnosis.
2. **Run the adjoint gradient**:
   ```bash
   python3 -m gpt_ad gradient examples/quadrupole.in work_quad \
       --metric mean_x --selectors quad1.G --tol 1e-5
   ```
   Default selectors are all parameters of every converted field element.
3. **Read the result**:
   - `available: true` and `gradients: {selector: value}` — success.
   - `available: false` and `reason: "particle transport is not symplectic..."` —
     no adjoint solve was launched; increase accuracy or relax `--tol`.
   - `available: false` with a run error — inspect `ad_forward.in` /
     `ad_adjoint.in` and the GPT stderr in the work directory.

The same API is available from Python:
```python
from gpt_ad import gradient, check_symplectic
r = gradient("examples/quadrupole.in", "work_quad", "mean_x",
             selectors=["quad1.G"], symplectic_tol=1e-5)
print(r.available, r.gradients)
```

For a custom data-processing script, pass a callable that receives
`(states, alive)` (or just `states`) and returns either the `N x 6` terminal
gradient matrix or `(metric_value, gradient_matrix)`:
```python
def my_metric(states, alive):
    # ... user's own statistic and its derivative w.r.t. final particle states
    return grad   # N x 6
gradient("my_deck.in", "work", my_metric)
```
This is the reverse-mode counterpart of the caller applying the chain rule to
particle derivative signals: the adjoint turns the terminal seed into all
parameter gradients.

## Cost and why not finite differences

For `N` parameters, a finite-difference gradient needs `N+1` (or `2N` central)
GPT runs.  This project runs **one forward solve** (base particles plus six
state-tangent directions for the symplectic gate) and **one adjoint solve**
(costate plus a cheap gradient accumulator); the gradient accumulation is the
only part that grows with `N`, and it does not add GPT solves.  Do not replace
this with an MR/GDFsolve finite-difference scan when the user asked for the
adjoint method.

## Symplecticity gate

The adjoint workflow automatically checks the canonical transport Jacobian
before launching the adjoint solve.  If it is not symplectic within the
tolerance, it returns `available=false` and the reason; no gradient is
returned.  The checker is also available standalone as `gpt_symplectic`
(`skills/gpt-symplectic/SKILL.md`).

Important: GPT tracks **mechanical** normalized momentum `GB=gamma*beta`.  The
check converts to canonical momentum `P = GB + (q/(m c)) A(r)` using the
Poincare-gauge vector potential of the supported static magnetic fields; do not
use `det(J)=1` on the raw `(x,GB)` map as a symplectic test.

## Speed and memory

Do not confuse "two GPT solves" with "two base-run costs".  In the final
back-to-back 20,000-particle, 18-record fringe-quadrupole comparison, the
forward pass went from 3.70 s to 2.82 s and the adjoint pass from 2.86 s to
1.51 s; Python e2e went from 7.69 s to 5.83 s.  Peak Windows working sets were
about 36 / 136 / 76 MB (base/forward/adjoint).  The Python driver now defaults
to reading only the final trajectory record for the seed, reducing its e2e
peak RSS from about 190 MB to about 84 MB.  Normal GPT runs without AD
elements/controller are unaffected.  Details and thread scaling:
[docs/performance.md](../../docs/performance.md).

## Validation reference

The project was checked against GPT's own base map and central differences
(validation only, not the production method):

- Uniform `erect`: `d mean(z) / dE = -8.53685684e-8`, matching central
  difference and the adjoint result.
- `quadrupole` (fringe `b1=0.5`, `accuracy(10,10)`):
  `d mean(x) / dG = 1.52379404e-4`, matching a central-difference run.
- `solenoid`: `d mean(x) / dI = 2.27837408e-8`, matching a central-difference
  run.
- Quadrupole canonical symplectic error: default accuracy `8.88e-5` relative;
  `accuracy(10,10)` `1.26e-8`; `accuracy(12,12)` `1.42e-10` (20-particle beam).
  The gate refuses the default-accuracy run at `tol=1e-5`.
- Free-space space charge (`spacecharge3Dclassic`, 2 particles): the full
  12×12 gate passed at relative `5.4e-8`; `d rms_x/dG` was
  `3.7567e-7`, matching a central difference.
- Weak `spacecharge3D` (2 particles): the gate fails as expected
  (relative ~`4.6e-5`); the weak ODE adjoint `d rms_x/dG = 3.67556e-7`
  agrees with a central difference to about `1.5e-5` relative.  The
  energy-spread study is in `docs/space-charge.md`.
- `map3D_B` linear quadrupole: `d mean_x/dBfac = 5.1247e-3`,
  `d mean_x/ddx = -3.7021`; 2D magnetic/electric maps also pass.
- All ten supported analytic RF elements pass their gates, and their
  amplitude plus one geometry/frequency/width gradient per element agree with
  stock-GPT central differences; run `tests/run_rf_validation.py`.

## Files

- Wrapper: `skills/gpt-ad/scripts/gpt_ad.py`
- C++ element/controller sources: `gpt-ad/src/`
- Build support: `gpt-ad/build_support/`; recreate the ignored private tree
  with `gpt-ad/bootstrap_build.py`
- Python package: `python/gpt_ad/`
- Examples: `examples/`
- Status/config/features: `docs/status.md`, `docs/configuration.md`,
  `docs/space-charge.md`, `docs/field-maps.md`, `docs/rf-fields.md`
