---
name: gpt-ad
description: Use when the user wants gradients/sensitivities of a GPT (General Particle Tracer) simulation with respect to many field-element input-function parameters and explicitly wants the low-solve-cost adjoint method (one forward + one adjoint solve), or wants to run, document, or extend the custom GPT AD element in /home/user/new-tech/gpt/AD. Not a finite-difference/GDFsolve wrapper; the output is a continuous-adjoint gradient of a scalar metric w.r.t. all selected parameters.
---

# gpt-ad — continuous-adjoint gradients in GPT

This skill drives the project at `/home/user/new-tech/gpt/AD`.  The method is a
continuous adjoint of the GPT particle equations: **one forward solve + one
backward/adjoint solve** gives `dM/dtheta` for all selected field-element
parameters at once.  The number of parameters does not multiply the number of
GPT solves.

The analysis layer is the caller's responsibility: the caller supplies a
scalar metric `M` and its terminal derivative `dM/dz_i(T)` for every final
particle state `z_i=(x,y,z,GBx,GBy,GBz)`.  Built-in helpers cover common
statistics (`mean_<coord>`, `rms_<coord>`, `emittance_<x|y|z>`); any statistic
can be used through a callable.

## Preflight

1. Confirm the custom executable exists:
   ```bash
   ls /home/user/new-tech/gpt/AD/gpt-ad/build/bin/gpt_ad.exe
   ```
   If missing, recreate the private build tree from a licensed GPT
   installation:
   ```bash
   python3 gpt-ad/bootstrap_build.py \
       --gpt-root "/mnt/c/Program Files/General Particle Tracer"
   bash gpt-ad/build.sh
   ```
   The build uses a private copy under `gpt-ad/build`; the installed GPT is
   not modified.  Proprietary GPT libraries are not committed.
2. Run from the project root and put the package on `PYTHONPATH`:
   ```bash
   cd /home/user/new-tech/gpt/AD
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
`spacecharge3Dmesh/tree`, 1D maps,
numerical RF maps (`map*_TM`, complex maps), the remaining RF variants
(`trwlinac`, `trwlinbm`, `GLmm`, undulators, `wakefield`), BEM/CSR, and
particle-loss/scattering elements remain unsupported; the converter fails
closed on them.  See
[docs/status.md](../../docs/status.md),
[docs/space-charge.md](../../docs/space-charge.md), and
[docs/field-maps.md](../../docs/field-maps.md), as well as
[docs/rf-fields.md](../../docs/rf-fields.md).

`spacecharge3Dtree` currently has no derivative-capable GPT interface (the
BHtree API exposes only force/potential values), so no true tree adjoint is
implemented.  `spacecharge3Dmesh` is intentionally out of scope for weak
support; its energy-spread study is retained only as a negative result in
[docs/space-charge.md](../../docs/space-charge.md).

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
Gaussian lenses, dipole, bar magnet) superpose normally.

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
   reported error before trusting a gradient.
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
