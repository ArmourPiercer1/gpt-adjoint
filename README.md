# GPT continuous-adjoint module

This repository implements the adjoint idea of Antonsen, Chernin & Petillo,
*Adjoint approach to beam optics sensitivity based on Hamiltonian particle
dynamics*, Phys. Plasmas **26**, 013109 (2019),
[DOI 10.1063/1.5079629](https://doi.org/10.1063/1.5079629), for GPT
(General Particle Tracer).

The primary implementation is a **continuous-adjoint (reverse-mode)
sensitivity solver**, not a finite-difference wrapper:

* **one forward GPT solve** computes the base particles, a dense base
  trajectory, and the 6D canonical state-transport Jacobian;
* a **symplectic gate** checks `M^T Ω M - Ω` for the canonical map;
* if it passes, **one adjoint GPT solve** integrates the costate and
  accumulates `dM/dθ` for **all selected field-element parameters**;
* if it fails, the API returns `available=false` and launches no adjoint solve.

A second path implements the target paper's **nonlinear small-peak
perturbation + backward integration** recipe (`gradient_reverse` / `gpt-ad
reverse`).  It uses one nonlinear base run and one nonlinear reverse run with
a small metric-dependent terminal perturbation and no state/tree Jacobian.
It is slower and more tuning-sensitive than the linearized continuous adjoint,
but it supports stock `spacecharge3Dtree` dynamics, for which no
derivative-capable tree interface exists.  Only static external field
parameters are differentiated by this path.  See
[docs/reverse-perturbation.md](docs/reverse-perturbation.md).

For `P` parameters the production cost is therefore **two GPT solves**, not
`P+1` (finite differences) or `2P` (central finite differences).  The forward
state-tangent integration is a fixed six-direction overhead for the symplectic
check, independent of `P`.  The gradient accumulator in the adjoint pass has
`P` entries, but that is scalar arithmetic, not additional GPT solves.  If
several unrelated scalar metrics are requested, each metric needs its own
adjoint seed/solve (still independent of `P`).

The target paper uses the symplectic reciprocity of Hamiltonian dynamics and a
time-reversed perturbed trajectory.  The continuous-adjoint path realizes the
same two-pass structure by linearizing the GPT particle ODE exactly; the
`gradient_reverse` path realizes the paper's nonlinear small-perturbation
recipe directly.  The paper's electrode-boundary/coil-current sensitivity
formula (its Eq. 6) is not implemented; this version differentiates selected
scalar input-function parameters of supported field elements, plus the
field-scale and local translation parameters of static field maps and the
scalar amplitude, phase, frequency, and geometry parameters of supported
analytic RF elements (the reverse path supports static fields only).

**Status and limits:** [docs/status.md](docs/status.md) is the authoritative
list of what is implemented, what is deliberately unsupported, and the future
plan.  [docs/configuration.md](docs/configuration.md),
[docs/space-charge.md](docs/space-charge.md), and
[docs/field-maps.md](docs/field-maps.md), plus
[docs/rf-fields.md](docs/rf-fields.md) cover the opt-in features.

## Quick start

Install the Python package and build the AD-enabled GPT executable as
described in [docs/installation.md](docs/installation.md).  The build is
source-only and requires your own licensed GPT installation.

From the repository root:

```bash
export PYTHONPATH=$PWD/python

# Standalone canonical symplecticity check
python3 -m gpt_ad check examples/quadrupole.in work_quad --tol 1e-5

# One forward + one adjoint for all quadrupole parameters
python3 -m gpt_ad gradient examples/quadrupole.in work_quad \
    --metric mean_x --tol 1e-5

# Restrict to selected parameters (exact names, comma-separated, or wildcards)
python3 -m gpt_ad gradient examples/quadrupole.in work_quad \
    --metric mean_x --selectors quad1.G --tol 1e-5

# Inspect what can be differentiated
python3 -m gpt_ad list-parameters examples/fieldmap3d.in --field-maps

# Opt-in free-space N-body space charge
python3 -m gpt_ad gradient examples/spacecharge_classic.in work_sc \
    --metric rms_x --selectors quad1.G --space-charge --tol 1e-5

# Opt-in analytic RF cavity
python3 -m gpt_ad gradient examples/rf_tm010.in work_rf \
    --metric mean_z --selectors tm010cyl1.A --rf --tol 1e-5

# WEAK, explicitly non-symplectic spacecharge3D gradient
python3 -m gpt_ad gradient examples/spacecharge3d_weak.in work_wsc \
    --metric rms_x --selectors quad1.G \
    --weak-space-charge --no-symplectic --tol 1e-5

# Nonlinear small-perturbation + reverse-run gradient (static fields/tree)
python3 -m gpt_ad reverse examples/quad_beam.in work_rev \
    --metric rms_x --selectors quad1.G --epsilon 1e-5 --max-step 1e-11 \
    --no-symplectic
```

Output is JSON; a successful result contains the gradient dictionary,
`param_names`, the symplectic report, `forward_runs: 1`, and
`adjoint_runs: 1`.  A refused transport has `available: false`, a reason, and
does not start the adjoint run.

For an installed package, set `GPT_AD_EXE` to your built executable (or pass
`--exe`).  The published Python wheel does not contain GPT or `gpt_ad.exe`.

The Python API is:

```python
from gpt_ad import Config, gradient, gradient_reverse, check_symplectic, load_config

r = gradient("examples/quadrupole.in", "work_quad", "mean_x",
             selectors=["quad1.G"], symplectic_tol=1e-5)
if not r.available:
    print(r.reason)
else:
    print(r.gradients)              # {"quad1.G": 1.523794e-4, ...}

# Feature opt-ins are explicit Config fields or a TOML/env setup:
cfg = Config(enable_field_maps=True, threads=8,
             default_selectors=["map3d1.Bfac", "map3d1.dx"])
r = gradient("examples/fieldmap3d.in", "work_map", "mean_x", config=cfg)

# Analytic RF is another explicit opt-in
cfg = Config(enable_rf=True)
r = gradient("examples/rf_tm010.in", "work_rf", "mean_z",
             selectors=["tm010cyl1.A"], config=cfg)

# Nonlinear reverse-perturbation path (supports stock spacecharge3Dtree;
# tune epsilon and dtmax for the deck)
r = gradient_reverse("my_tree_deck.in", "work_rev", "rms_x",
                     selectors=["quad1.G"], epsilon=1e-5,
                     max_step=1e-11, config=Config(symplectic_enabled=False))
```

The caller's data-processing script supplies the metric's terminal derivative
`dM/dz_i(T)` (one 6-vector per final particle), either through a built-in name
(`mean_x`, `rms_x`, `emittance_x`, ...) or through a callable:

```python
def my_metric(states, alive):
    # states[i] = (x,y,z,GBx,GBy,GBz) at the final time
    # return the N x 6 matrix dM/dstates, or (M, dM/dstates)
    ...
    return grad

r = gradient("my_deck.in", "work", my_metric)
```

The callable is the only place where the user's statistic enters.  The adjoint
then converts that terminal seed into `dM/dtheta` for all selected GPT
field-element parameters.  This is the reverse-mode counterpart of the user's
script applying the chain rule to particle derivative signals.

## Configuration and parameter selection

Configuration is a TOML file (`--config`, `GPT_AD_CONFIG`, or `gpt-ad.toml`
in the current directory), plus environment overrides and CLI flags.  A
documented template is [gpt-ad.toml.example](gpt-ad.toml.example); see
[docs/configuration.md](docs/configuration.md) for all keys.

Important switches:

* `features.space_charge` / `--space-charge` — enable the experimental
  `spacecharge3Dclassic` N-body path.
* `features.weak_space_charge` / `--weak-space-charge` — enable the weak,
  non-symplectic `spacecharge3D` path; normally combine with
  `--no-symplectic`.
* `features.field_maps` / `--field-maps` — enable fixed-data
  `map2D_B/E`/`map3D_B/E`.
* `features.rf` / `--rf` — enable the supported analytic RF elements.
* `symplectic.enabled`, `symplectic.tol` — gate control (disabling the gate is
  not recommended).
* `backend.threads` — 0 lets GPT/OpenMP choose; a positive value caps both.
* `adjoint.final_record_only` — Python reads only the final trajectory record
  for the seed (default true).
* `selectors.parameters` — default parameter list.  Exact names and
  shell-style wildcards are accepted; an unmatched wildcard is an error.

The feature opt-ins are off by default so an ordinary deck cannot silently
enter a model with different assumptions.  A deck containing an unsupported
element fails closed at conversion.

## Stable-v1 analytic field elements

| ordinary GPT element | AD element | differentiable scalar parameters |
|---|---|---|
| `quadrupole` | `adquad` | `L`, `G`, `b1` |
| `solenoid` | `adsolenoid` | `R`, `I` |
| `erect` | `aderect` | `a`, `b`, `L`, `E` |
| `ezgauss` | `adezgauss` | `amplitude`, `width` |
| `bzgauss` | `adbzgauss` | `amplitude`, `width` |
| `bzsolenoid` | `adbzsolenoid` | `R`, `L`, `nI` |
| `sextupole` | `adsextupole` | `L`, `G` |
| `magdipole` | `admagdipole` | `m` |
| `barmagnet` | `adbarmagnet` | `a`, `b`, `L`, `B` |

The converter renames these elements, appends a deterministic label
(`quad1`, `solenoid1`, ...), and appends one `ad(...)` controller.  Labels are
deterministic, so the forward and adjoint conversions of the same deck select
the same parameter order.

**Smooth-field requirement.**  The tangent/adjoint equations use the
derivatives of the field with respect to position and parameters.  A
piecewise-constant (hard-edge) field has a discontinuous derivative at its
faces; the tangent ODE with `dB/dz=0` inside and outside does not include the
delta-function jump, so its map is not the derivative of the exact transport
map.  The symplectic checker correctly reports this (the error does not shrink
when GPT accuracy is increased).  Use a smooth fringe model for production
gradients; for example, give `quadrupole` a nonzero fringe `b1` (the
`examples/quadrupole.in` uses `b1=0.5`).  `sextupole`, a `quadrupole` without
`b1`, and a hard-edged `barmagnet` are implemented and can be converted, but
the gate will normally reject them.  `examples/quadrupole_hard_edge.in`
demonstrates this refusal.

**GPT local-element overlap rule.**  GPT treats `quadrupole`, `erect`,
`sextupole`, and `barmagnet` according to their own local/global registration.
By design, GPT does **not** define the superposition of overlapping *local*
elements: their field ranges must not extend past neighbouring local-element
centers.  Use `overlaptest()` or fix the layout.  Global elements superpose
and are summed by both GPT and the AD providers.  If local elements overlap,
the tangent/gauge (which sums all providers) and GPT's actual local field
evaluation can disagree; the symplectic gate will generally return
unavailable.

## Opt-in extensions

### Free-space space charge

| model | adjoint path | practical status |
|---|---|---|
| `spacecharge3Dclassic` | full coupled canonical adjoint, `(6N)×(6N)` gate | **supported**, `N <= 64`; electrostatics only |
| `spacecharge3D` | weak ODE adjoint exact for its own relativistic pairwise model | **basically reliable within validated range**; `N <= 64`, non-canonical gate, validate strong complex decks |
| `spacecharge3Dtree` | **no true tree tangent/costate adjoint**; `gradient_reverse` uses stock tree dynamics with a nonlinear reverse-perturbed run for external-field parameters | **supported by the reverse path** after `epsilon`/`dtmax` convergence checks; weak 3D remains only a surrogate |
| `spacecharge3Dmesh` | none | intentionally unsupported; mesh FD was non-monotonic |

`spacecharge3Dclassic` — free-space, non-relativistic pairwise
softened-Coulomb space charge — is enabled with `--space-charge`.  The forward
gate holds the complete `(6N)×(6N)` canonical map; implementation and limits
are in [docs/space-charge.md](docs/space-charge.md).

`spacecharge3D` (relativistic pairwise) is enabled with
`--weak-space-charge`.  Its force depends on source velocity, so the
canonical gate normally rejects the map; use `--no-symplectic` and treat the
result as a reference gradient.  The weak path integrates the exact ODE
adjoint of the **pairwise model itself**, including source-position and
source-momentum coupling; it is therefore not a surrogate for
`spacecharge3D`.  In the tested ordinary/low-spread cases it agrees with
central differences at about `1e-5` relative.  It becomes a surrogate only
when used to approximate `spacecharge3Dtree`.  Strong complex decks still
need explicit `dtmax`/accuracy and a local validation; the weak adjoint is
capped at `N=64`.

`spacecharge3Dtree` has no tangent/costate adjoint: the installed GPT tree API
exposes only force/potential evaluation, not tree nodes, interaction lists, or
derivatives.  The nonlinear `gradient_reverse` path nevertheless supports stock
tree dynamics for selected external field parameters (not for tree parameters
or particle-loss events).  It reverses the full tree force and needs no tree
derivative.  Its accuracy depends on the perturbation size and on resolving
the base/reverse time grid; see
[docs/reverse-perturbation.md](docs/reverse-perturbation.md).  The weak 3D
adjoint used as a tree surrogate can exceed 1% for
the reference short quadrupole above about 9.8% two-stream energy spread,
already exceeds 1% at 3.76% spread for localized strong-fringe optics, and
the single-quad + strong-solenoid current scan is non-monotonic and
finite-`N`/FD-step sensitive with no stable current threshold.  Explicit
`dtmax` and higher accuracy converge the base integration but do not remove
that behavior.  See
[docs/spacecharge3d-tree-error.md](docs/spacecharge3d-tree-error.md) for the
measured error boundaries and the `dtmax` retest.

`spacecharge3Dmesh` and the 2D models, CSR, and BEM remain unsupported.

### Static field maps

`map2D_B`, `map2D_E`, `map3D_B`, `map3D_E` are supported with these
differentiable parameters:

| element | parameters |
|---|---|
| `map2D_B`, `map2D_E` | `Bfac`/`Efac`, `dx`, `dy`, `dz` |
| `map3D_B`, `map3D_E` | `Bfac`/`Efac`, `dx`, `dy`, `dz` |

The custom element implements `F(r) = fac * map(r - offset)` in local
coordinates.  The map samples and grid are fixed data; the interpolation
derivatives, field scale, and translations are handled exactly by the
provider.  Magnetic maps use the same Poincare-gauge vector potential as the
analytic elements.  A map is accepted only if its interpolated field is
symplectic to the requested tolerance; a coarse or discontinuous map may be
rejected.  The feature is enabled with `--field-maps`; details, examples, and
current omissions (no 1D maps, rotations, or derivative w.r.t. grid samples)
are in [docs/field-maps.md](docs/field-maps.md).

### Analytic RF fields

The first RF pass supports time-dependent analytic GPT cavity elements:

| GPT element | differentiable parameters |
|---|---|
| `TM010cylcavity`, `TM110cylcavity` | `R`, `A`, `phi` |
| `TE011cylcavity` | `L`, `R`, `A`, `phi` |
| `TM010gauss`, `TE011gauss`, `TE110gauss`, `TM110gauss` | `A`, `sigma`, `phi`, `omega` |
| `TMrectcavity`, `TErectcavity` | `a`, `b`, `L`, `const`, `phi` |
| `trwcell` | `Ezef`, `phi`, `w`, `L` |

The RF provider uses the time argument already present in the field interface,
the adjoint evaluates the same field at the stored base time, and the
canonical gate uses a time-dependent Poincare-gauge vector potential.  The
hard cavity faces are still discontinuous; keep the beam inside or use the
Gaussian-profile modes.  Enabled with `--rf`; see
[docs/rf-fields.md](docs/rf-fields.md).

The validation probes for axial-field modes use a small transverse offset;
an exactly on-axis probe can show the same pre-existing Poincare-gauge
tangent residual as the static `bzgauss` path.

Numerical RF maps (`map1D_TM`, `map25D_TM`, `map3D_TM`, complex maps, ...)
and the remaining RF variants (`trwlinac`, `trwlinbm`, `GLmm`, undulators,
`wakefield`) are **not** supported yet.  The current static map support is
not a harmonic RF map implementation.

## The canonical-momentum detail (important)

GPT tracks the **mechanical** normalized momentum `GB = gamma*beta`, not the
canonical momentum.  For a magnetic field the flow in `(x, GB)` is not a
symplectic map with the standard constant symplectic form.  The checker thus
converts to canonical momentum

```
P = GB + (q/(m c)) A(r)
```

where `A` is a vector potential of the supported static magnetic fields.
The implementation uses the Poincare gauge

```
A(r) = integral_0^1 lambda * ( B(lambda r) x r ) dlambda
```

which is constructed numerically from the same AD field providers.  Electric
fields have `A=0`.  The forward run integrates its state tangents in canonical
initial variables and applies the final canonical transformation before
writing the Jacobian.  Without this step a magnetic field would show a large
false symplectic error.

For the coupled space-charge path the canonical map is the full N-body
`(6N)×(6N)` matrix.  The current canonical form assumes the particles share a
mass; a mixed-species beam needs a mass-weighted form (future work).

## Symplectic checker

The checker reports `max_abs`, `relative`, `det_min`, `det_max`, `dimension`,
and per-particle values.  Default gate tolerance is `relative <= 1e-5`; it is
a parameter of both `check_symplectic(..., tol=...)` and
`gradient(..., symplectic_tol=...)`.  The standalone check and the adjoint gate
use the same canonical Jacobian.

Measured on `examples/quadrupole.in`:

| GPT setting | relative canonical symplectic error |
|---|---:|
| default accuracy | `8.88e-5` |
| `accuracy(10,10)` | `1.26e-8` |
| `accuracy(12,12)` (20-particle beam) | `1.42e-10` |

GPT's embedded RK5 is not a symplectic integrator, so the error is not
identically zero; increasing accuracy reduces it.  The gate is useful both as
an accuracy diagnostic and as a guard against trusting a numerically
under-resolved gradient.  There is also a standalone ensemble-fit check for
arbitrary GPT output with at least two `tout` slices:

```bash
python3 -m gpt_ad check-gdf run.gdf --tol 1e-5
```

(requires `easygdf`; it fits a linear 6D map from `tout` groups).  **Caution:**
GDF stores beta (`Bx/By/Bz`) plus gamma (`G`), so this path checks the
*mechanical* momentum map.  It is valid as a symplectic test for electric-only
fields (`A=0`); in a magnetic field the mechanical map is not canonical, and
this fallback will report a large residual even for a perfectly good GPT run.
For magnetic systems use the tangent-based canonical checker above (or
canonicalize the two ensembles externally and call `check_from_arrays`).

## Validation

`python3 tests/run_validation.py` runs the current end-to-end suite.  The
production path is the adjoint; finite differences are used only for
verification.

| case | metric | adjoint result | central-difference check |
|---|---|---|---|
| `examples/uniform_field.in` | `mean_z` vs `erect1.E` | `-8.536856841e-8` | `-8.536856841e-8` |
| `examples/quadrupole.in` | `mean_x` vs `quad1.G` | `1.523794045e-4` | `1.523792250e-4` |
| `examples/solenoid.in` | `mean_x` vs `solenoid1.I` | `2.278374083e-8` | `2.278370504e-8` |
| `examples/quad_beam.in` (accuracy 10) | `emittance_x` vs `quad1.G` | `-5.135603152e-12` | `-5.127693418e-12` |
| `examples/spacecharge_classic.in` | `rms_x` vs `quad1.G` | `3.756703466e-7` | `3.7565e-7` |
| `examples/spacecharge3d_weak.in` | `rms_x` vs `quad1.G` | `3.67556e-7` | `3.67551e-7` |
| `examples/fieldmap3d.in` | `mean_x` vs `map3d1.Bfac` | `0.005124710137` | checked |
| `examples/fieldmap3d.in` | `mean_x` vs `map3d1.dx` | `-3.702145703` | checked (shifted map) |
| `examples/rf_tm010.in` | `mean_z` vs `tm010cyl1.A` | `-2.93249e-10` | `-2.93078e-10` |

The suite also checks the low-accuracy/hard-edge refusals, the 2D magnetic and
electric maps, weak-3D opt-in and expected gate failure, unsupported
`map1D_B` fail-closed conversion,
and selector wildcards.  See [docs/status.md](docs/status.md) for the current
coverage and limitations.

[tests/run_rf_validation.py](tests/run_rf_validation.py) validates all ten
supported RF elements, their gates, and their gradients against stock-GPT
central differences.

[tests/run_gauge_quadrature_validation.py](tests/run_gauge_quadrature_validation.py)
is the regression test for the Poincare-gauge quadrature (issue #1).  It runs
the two-`bzgauss` 4f relay of the report, pins the canonical gate residual at
the time-stepping floor (`2.9e-6`, passing `1e-5`), shows that a coarse fixed
rule still fails, and checks four amplitude/width gradients of the continuous
adjoint and of the reverse-perturbation path against stock-GPT central
differences.  It also pins the operating envelope of the adaptive
Gauss-Kronrod rule: lenses at distance/width ratios of 180 and 900 are
certified without a warning at the default cap, a deliberately small cap is
reported through `quadrature_ok=false` / a stderr warning instead of a silent
failure, and the adaptive result matches a fixed 1024-panel reference.  The
quadrature is adaptive and configurable; see
[docs/design.md](docs/design.md#poincare-gauge-quadrature).

## Build

The private build tree is intentionally not committed: it contains GPT's
proprietary libraries and binaries and is **not** redistributed with this
project.  Recreate it from your licensed GPT installation:

```bash
python3 gpt-ad/bootstrap_build.py \
    --gpt-root "/path/to/General Particle Tracer"
bash gpt-ad/build.sh
```

On Windows, use the Windows GPT installation path (for example
`C:\Program Files\General Particle Tracer`) and run the two batch files
described below.  The full installation/configuration flow is in
[docs/installation.md](docs/installation.md).

`bootstrap_build.py` copies `bin`, `kernel`, and `intel` from GPT 3.55 into
`gpt-ad/build`, installs the tracked custom build scripts from
`gpt-ad/build_support/`, and does not modify the installed GPT.  The build
uses:

* Windows Visual Studio 2026 Community, MSVC 14.44 toolset (the original GPT
  readme mentions VS2019; the newer toolset works);
* `/openmp` only for the controller and pairwise space-charge element; the
  Intel OpenMP library supplies the `vcomp` compatibility symbols;
* `makeelems.exe kernel\elemkrnl kernel\elemlist` with the tracked
  `build_support/elemlist`;
* `gptelems.lib`, `kernel.lib`, `gdf.lib`, and `Utils.lib` from the installed
  GPT.

`gpt-ad/build_support/build_ad.bat` uses `GPT_AD_VC`/`GPT_AD_SDK` overrides
and relative paths; adapt those environment variables if your Visual Studio or
Windows SDK is installed elsewhere.  The installed GPT was untouched.

## Performance and memory

The adjoint path is not free: "one forward + one adjoint" means two GPT
solves, each more expensive than a plain base run.  On a 20,000-particle,
18-record fringe-quadrupole test, the final optimized build gave roughly:

* base `0.36–0.50 s`, forward AD `2.8–3.0 s`, adjoint `1.4–1.5 s`;
* peak Windows working sets about `36 MB`, `136 MB`, and `76 MB`;
* Python e2e gradient `5.8 s` (down from `7.7 s` in a back-to-back A/B run
  with the pre-optimization executable);
* Python driver e2e peak RSS about `84 MB` after switching to final-record-only
  reading (down from about `190 MB` for the old full-trajectory read).

Normal GPT runs that do not use the AD elements/controller are unaffected.
The adjoint pass improved about 47% in the same-host A/B run; details,
thread scaling, and memory tables are in
[docs/performance.md](docs/performance.md).

## Examples

* [examples/uniform_field.in](examples/uniform_field.in) — uniform `erect`;
  analytic/adjoint cross-check.
* [examples/quadrupole.in](examples/quadrupole.in) — fringe-field quadrupole;
  all three parameters.
* [examples/solenoid.in](examples/solenoid.in) — finite solenoid with
  elliptic-integral fields.
* [examples/quad_beam.in](examples/quad_beam.in) — 20-particle beam,
  `emittance_x`.
* [examples/ezgauss_order9.in](examples/ezgauss_order9.in) — smooth Gaussian
  lens that passes the gate.
* [examples/quadrupole_hard_edge.in](examples/quadrupole_hard_edge.in) —
  negative example; the gate rejects it.
* [examples/spacecharge_classic.in](examples/spacecharge_classic.in) —
  opt-in N-body free-space space charge.
* [examples/spacecharge3d_weak.in](examples/spacecharge3d_weak.in) —
  weak, non-symplectic relativistic pairwise `spacecharge3D`.
* [examples/fieldmap3d.in](examples/fieldmap3d.in),
  [examples/fieldmap3d_e.in](examples/fieldmap3d_e.in),
  [examples/fieldmap2d.in](examples/fieldmap2d.in),
  [examples/fieldmap2d_e.in](examples/fieldmap2d_e.in) — static field maps.
* [examples/rf_tm010.in](examples/rf_tm010.in),
  [examples/rf_te011.in](examples/rf_te011.in),
  [examples/rf_tm010gauss.in](examples/rf_tm010gauss.in) — analytic RF
  cavity examples.
* [examples/custom_metric.py](examples/custom_metric.py) — caller-owned
  terminal-gradient callback.

## Files

```
README.md                         this file
LICENSE / NOTICE                  Apache-2.0 for original code; GPT is not included
CHANGELOG.md                      release notes
docs/installation.md              install, build, and verify the module
docs/licensing.md                 licensing and open-source release boundary
docs/release.md                   source-release checklist
docs/status.md                    current state, limits, and roadmap
docs/configuration.md             TOML/env/CLI switches and selectors
docs/space-charge.md              N-body free-space space-charge method
docs/spacecharge3d-tree-error.md  detailed tree-surrogate error report
docs/spacecharge3d-tree-spread.svg   tree error vs energy spread
docs/spacecharge3d-tree-complex.svg  tree error vs solenoid current
docs/spacecharge3d-tree-regimes.svg  representative tree error regimes
docs/spacecharge3d-tree-spread.csv   energy-spread study values
docs/spacecharge3d-tree-complex.csv  complex-transport N=128/256/512 retest
docs/spacecharge3d-tree-dtmax.csv    dtmax/accuracy/FD-step precision retest
docs/spacecharge3d-tree-fringe-precision.csv  fringe-field precision retest
docs/spacecharge3d-tree-regimes.csv  long/density/N study values
docs/spacecharge3d-tree-adjoint-accuracy.csv  weak-adjoint numerical convergence
docs/spacecharge3d-energy-spread.svg  energy-spread comparison curve
docs/spacecharge3d-energy-spread.csv  energy-spread study raw values
docs/field-maps.md                stage-1 static map support
docs/rf-fields.md                 analytic time-dependent RF support and limits
docs/literature-review.md         related-work survey around the target paper
docs/design.md                    adjoint/canonical-transformation design
docs/performance.md               measured CPU/memory, A/B and scaling
gpt-ad/src/                       custom GPT elements, controller, SC, maps (C++)
gpt-ad/build_support/             tracked build scripts and element list
gpt-ad/bootstrap_build.py         recreate the ignored private build tree
python/gpt_ad/                    deck converter, config, IO, runner, checker, API
examples/                         reproducible decks and field maps
skills/gpt-ad/                    DSH/Claude-style skill for the module
skills/gpt-symplectic/            DSH/Claude-style skill for the checker
tests/run_validation.py           end-to-end validation
tests/run_rf_validation.py        analytic RF element validation
tests/run_gauge_quadrature_validation.py  Poincare-gauge quadrature regression (issue #1)
tests/run_spacecharge3d_energy_spread.py  heavy space-charge study
tests/run_spacecharge3d_tree_error.py     tree-surrogate model-gap scans
tests/benchmark.py                wall-time benchmark
```

For local development the two skills can be registered in
`~/.dsh/skills/gpt-ad` and `~/.dsh/skills/gpt-symplectic` (symlinks into this
checkout).

## Target paper and literature

* Formal reference: T. M. Antonsen Jr., D. Chernin, J. J. Petillo, *Phys.
  Plasmas* **26**, 013109 (2019), DOI
  [10.1063/1.5079629](https://doi.org/10.1063/1.5079629); arXiv
  [1807.07898](https://arxiv.org/abs/1807.07898).
* The survey in [docs/literature-review.md](docs/literature-review.md) covers
  the prior adjoint/DA/Taylor/symplectic literature and direct follow-ups
  (including MICHELLE adjoint work, Neustock et al. 2019, Adams/Werner/Cary
  2023, and Huebl & Mitchell 2026 on ImpactX).  It notes that no published
  GPT implementation of this adjoint method was found in the search.

## Practical cautions

* The trajectory is stored densely at every successful GPT step.  Very long
  runs or many particles produce large `ad_traj.bin` files; the C++ adjoint
  needs the full file, while the Python driver defaults to the final record.
* Dedicated particle-removal/scattering elements, CSR, BEM, RF, and the
  unsupported space-charge models are rejected.  The fringe quadrupole
  inherits GPT's far-off-axis removal condition (`gptremoveparticle`); that
  event is discontinuous and is not differentiated.
* A passing symplectic check is necessary, not sufficient, for a correct
  gradient: the base trajectory and costate integration must also be
  resolved.  The tolerance is an engineering choice; report it with results.
* Do not run space-charge or field-map AD features with an old GPT executable:
  rebuild `gpt_ad.exe` with the current source and element list.  The element
  list and build scripts are versioned in this repository.

## License and GPT dependency

Original code and documentation in this repository are licensed under the
Apache License 2.0; see [LICENSE](LICENSE) and [NOTICE](NOTICE).  General
Particle Tracer is a separate commercial product of Pulsar Physics.  No GPT
binaries, libraries, proprietary headers, manuals, or prebuilt AD executable
are distributed here; users must obtain their own licensed GPT installation.
The release boundary and the custom-element-source question are documented in
[docs/licensing.md](docs/licensing.md) and the checklist in
[docs/release.md](docs/release.md).
