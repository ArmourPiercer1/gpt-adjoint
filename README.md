# GPT continuous-adjoint module

This workspace implements the adjoint idea of Antonsen, Chernin & Petillo,
*Adjoint approach to beam optics sensitivity based on Hamiltonian particle
dynamics*, Phys. Plasmas **26**, 013109 (2019),
[DOI 10.1063/1.5079629](https://doi.org/10.1063/1.5079629), for GPT
(General Particle Tracer).

The implementation is a **continuous-adjoint (reverse-mode) sensitivity
solver**, not a finite-difference wrapper:

* **one forward GPT solve** computes the base particles, a dense base
  trajectory, and the 6D canonical state-transport Jacobian;
* a **symplectic gate** checks `M^T Omega M - Omega` for the canonical map;
* if it passes, **one adjoint GPT solve** integrates the costate and
  accumulates `dM/dtheta` for **all selected field-element parameters**;
* if it fails, the API returns `available=false` and launches no adjoint solve.

For `P` parameters the production cost is therefore **two GPT solves**, not
`P+1` (finite differences) or `2P` (central finite differences).  The forward
state-tangent integration is a fixed six-direction overhead for the symplectic
check, independent of `P`.  The gradient accumulator in the adjoint pass has
`P` entries, but that is scalar arithmetic, not additional GPT solves.  If
several unrelated scalar metrics are requested, each metric needs its own
adjoint seed/solve (still independent of `P`).

The target paper uses the symplectic reciprocity of Hamiltonian dynamics and a
time-reversed perturbed trajectory.  Here the same two-pass structure is
realized as the standard continuous adjoint of the GPT particle ODE.  The
paper's electrode-boundary/coil-current sensitivity formula (its Eq. 6) is not
implemented; v1 differentiates the scalar input-function parameters of
supported field elements.  BEM/CSR, field maps, RF cavities, space charge,
emission and particle-loss/scattering elements are rejected by the deck
converter rather than silently producing an incomplete derivative.

## Quick start

```bash
cd /home/user/new-tech/gpt/AD
export PYTHONPATH=$PWD/python

# Standalone canonical symplecticity check
python3 -m gpt_ad check examples/quadrupole.in work_quad --tol 1e-5

# One forward + one adjoint for all quadrupole parameters
python3 -m gpt_ad gradient examples/quadrupole.in work_quad \
    --metric mean_x --tol 1e-5

# Restrict to one parameter (still one forward + one adjoint)
python3 -m gpt_ad gradient examples/quadrupole.in work_quad \
    --metric mean_x --selectors quad1.G --tol 1e-5
```

Example output:

```json
{
  "available": true,
  "param_names": ["quad1.L", "quad1.G", "quad1.b1"],
  "gradients": {
    "quad1.L": 0.007618177256553002,
    "quad1.G": 0.00015237940446403977,
    "quad1.b1": 0.0015228439856197254
  },
  "symplectic": {"ok": true, "relative": 1.2567e-08}
}
```

Python API:

```python
from gpt_ad import gradient, check_symplectic

r = gradient("examples/quadrupole.in", "work_quad", "mean_x",
             selectors=["quad1.G"], symplectic_tol=1e-5)
if not r.available:
    print(r.reason)                 # e.g. "particle transport is not symplectic..."
else:
    print(r.gradients)              # {"quad1.G": 1.523794e-4, ...}
```

The caller's data-processing script supplies the metric's terminal derivative
`dM/dz_i(T)` (one 6-vector per final particle), either through a built-in name
or through a callable:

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

## Examples

* `examples/uniform_field.in` — uniform `erect`; analytic/adjoint cross-check.
* `examples/quadrupole.in` — fringe-field quadrupole; all three parameters.
* `examples/solenoid.in` — finite solenoid with elliptic-integral fields.
* `examples/quad_beam.in` — 20-particle beam, `emittance_x`.
* `examples/ezgauss_order9.in` — smooth Gaussian lens that passes the gate.
* `examples/quadrupole_hard_edge.in` — negative example; the gate rejects it.
* `examples/custom_metric.py` — caller-owned terminal-gradient callback.

## Supported v1 field elements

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

The converter renames these elements, appends a label (`quad1`, `solenoid1`,
...), and appends one `ad(...)` controller.  Labels are deterministic, so the
forward and adjoint conversions of the same deck select the same parameter
order.  The AD controller can be anywhere in the deck; the converter appends
it.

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
the v1 gate will normally reject them.  `examples/quadrupole_hard_edge.in`
demonstrates this refusal.  A uniform `erect` field is valid while the
particle does not cross its boundary; crossing a hard boundary also requires a
jump-aware tangent in a later version.

**GPT local-element overlap rule.**  GPT treats `quadrupole`, `erect`,
`sextupole`, and `barmagnet` according to their own local/global registration
(the current AD elements match: quadrupole/erect/sextupole are local;
solenoid/Gaussian/bzsolenoid/dipole/bar-magnet are global).  By design, GPT
does **not** define the superposition of overlapping *local* elements: their
field ranges must not extend past neighbouring local-element centers.  Use the
GPT `overlaptest()` element, or space the elements according to GPT's local
range rules.  If local elements overlap, the AD tangent/gauge (which sums all
providers) and GPT's actual local field evaluation can disagree; the
symplectic gate will generally return unavailable.  This is a modeling error,
not something to tune away.  Global elements (solenoids, Gaussian lenses,
dipoles, bar magnets) do superpose and are summed by both GPT and the AD
providers.

Not supported in v1 (converter raises a clear error): `bend`,
`sectormagnet`, `rectcoil`/`rectmagnet`, field maps (`map1D_*`, `map2D_*`,
`map25D_*`, `map3D_*`), RF cavities (`TE*`, `TM*`, `trw*`), `GLmm`,
`wakefield`, `csr1d`, all `spacecharge*`, `BEMcharges`, point/line/plate
charges, and particle-loss/scattering elements.  This follows the requested
v1 boundary (no BEM/CSR; only field-element input-function parameters).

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
false symplectic error (e.g. about 4.4e-2 relative for the quadrupole test on
the raw mechanical map).

## Symplectic checker

The checker reports `max_abs`, `relative`, `det_min`, `det_max` and per-particle
values.  Default gate tolerance is `relative <= 1e-5`; it is a parameter of
both `check_symplectic(..., tol=...)` and `gradient(..., symplectic_tol=...)`.
The standalone check and the adjoint gate use the same canonical Jacobian.

Measured on `examples/quadrupole.in`:

| GPT setting | relative canonical symplectic error |
|---|---|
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
canonicalize the two ensembles externally and call `check_from_arrays`).  On an
electric-only `ezgauss order=9` test this fallback gave a relative error of
`1.1e-5` at `accuracy(12,12)`; on a solenoid it reports the expected mechanical
non-symplecticity (`0.78`), which is not an integration error.

The standalone checker also exposes **modeling** limitations that are not
integrator errors.  Measured at `accuracy(12,12)` unless noted:

| case | relative symplectic error | interpretation |
|---|---|---|
| fringe quadrupole (`b1=0.5`, `accuracy(10,10)`) | `1.26e-8` | pass |
| finite solenoid | `4.01e-6` | pass at tol `1e-5` |
| `bzgauss` | `1.38e-8` | pass |
| `bzsolenoid` | `2.56e-8` | pass |
| `magdipole` (analytic dipole gauge) | `9.66e-8` | pass |
| `ezgauss` order 3 | `7.98e-5` | truncated off-axis field expansion; use higher order |
| `ezgauss` order 9 | `1.31e-11` | pass |
| hard-edge quadrupole (no `b1`) | `0.598` | boundary delta missing from tangent; model limit |
| hard-edge sextupole | `0.0335` | boundary delta missing; model limit |
| hard-edge `barmagnet` | `3.7e-4` | sharp-edge/singularity limit |

The `ezgauss` result is a useful check that the field model itself (not just
GPT's time integration) is Hamiltonian to the requested truncation order.
The hard-edge cases do not converge when `accuracy`/`dtmax` are tightened,
because the finite-step tangent equations use `dB/dz=0` on both sides of a
discontinuous face and omit the boundary jump.

## Validation

The production path is the adjoint; finite differences below were used only to
verify it.

| case | metric | adjoint result | central-difference check |
|---|---|---|---|
| `examples/uniform_field.in` | `mean_z` vs `erect1.E` | `-8.536856841e-8` | `-8.536856841e-8` |
| `examples/quadrupole.in` | `mean_x` vs `quad1.G` | `1.523794045e-4` | `1.523792250e-4` |
| `examples/solenoid.in` | `mean_x` vs `solenoid1.I` | `2.278374083e-8` | `2.278370504e-8` |
| `examples/quad_beam.in` (accuracy 10) | `emittance_x` vs `quad1.G` | `-5.135603152e-12` | `-5.127693418e-12` |

The small differences are at the level of the finite-difference step and
integration/interpolation error.  Raising `accuracy` reduces them (the
emittance case improves from about 1.5e-3 to about 7.3e-5 relative mismatch
between accuracy 10 and 12).  The forward state tangent was checked against a
central-difference Jacobian of the base map to about `1e-10` for the
quadrupole.

Hard-edge warning: `quadrupole` without `b1` produced a tangent/adjoint map
that was not symplectic even at `accuracy(12,12)`/`dtmax=1e-14` (the raw
boundary jump is missing), so the gate returned unavailable.  With a fringe
`b1=0.5` the same element passes.  The standalone checker is useful precisely
for exposing this kind of modeling/numerical limitation.

## Build

The executable is already built at:

```
gpt-ad/build/bin/gpt_ad.exe
```

It is a private relink of GPT 3.55 (`gptelems.lib` + `kernel.lib` from the
installed GPT plus our custom elements); the installation under
`C:\Program Files\General Particle Tracer` is untouched.

Configuration that worked on this machine:

* Windows Visual Studio 2026 Community, MSVC 14.44 toolset (the readme says
  VS2019; the newer toolset works when compiled with `/TP /MD`);
* `makeelems.exe kernel\elemkrnl kernel\elemlist` generates `gps.c` from the
  built-in list `elemkrnl` plus our custom list `kernel/elemlist`;
* compile with `/TP /MD` and link against GPT's `gptelems.lib`, `kernel.lib`,
  `gdf.lib`, `Utils.lib`, plus the Intel runtime library.

To rebuild from the project root:

```bash
bash gpt-ad/build.sh
```

See `gpt-ad/build/build_ad.bat` and `gpt-ad/build/run_makeelems.bat` for the
exact commands.  The build files use this machine's paths; adapt the Visual
Studio/SDK paths if moving to another Windows host.  A working GPT
installation (including `kernel/` and `elems/` development files) is required.

## Performance and memory

The AD path is not free per solve: "one forward + one adjoint" means two GPT
solves, each more expensive than a plain base run.  On a 20,000-particle,
18-record fringe-quadrupole test, measured Windows process wall times were
`0.43 s` (base), `2.10 s` (forward AD), and `2.40 s` (adjoint); peak working
sets were `38 MB`, `142 MB`, and `79 MB`; the Python driver added a separate
`~190 MB` peak because it reads the dense trajectory.  Normal GPT runs that
do not use the AD elements/controller are unaffected.  Details, methods,
per-pass CPU ratios, trajectory scaling, and optimization notes are in
[docs/performance.md](/home/user/new-tech/gpt/AD/docs/performance.md).

## Files

```
README.md                         this file
docs/literature-review.md         related-work survey around the target paper
docs/design.md                    adjoint/canonical-transformation design notes
docs/performance.md               measured CPU/memory and scaling
custom-elements-probe/REPORT.md   Windows GPT custom-elements feasibility test
gpt-ad/src/                       custom GPT elements and AD controller (C++)
gpt-ad/build/                     private GPT build tree + gpt_ad.exe
python/gpt_ad/                    deck converter, IO, runner, checker, adjoint API
examples/                         small reproducible decks
skills/gpt-ad/                    DSH/Claude-style skill for the adjoint module
skills/gpt-symplectic/            DSH/Claude-style skill for the checker
```

The two skills are registered in `~/.dsh/skills/gpt-ad` and
`~/.dsh/skills/gpt-symplectic` (symlinks into this workspace).

## Target paper and literature

* Formal reference: T. M. Antonsen Jr., D. Chernin, J. J. Petillo, *Phys.
  Plasmas* **26**, 013109 (2019), DOI
  [10.1063/1.5079629](https://doi.org/10.1063/1.5079629); arXiv
  [1807.07898](https://arxiv.org/abs/1807.07898).
* The survey in [`docs/literature-review.md`](docs/literature-review.md) covers
  the prior adjoint/DA/Taylor/symplectic literature and direct follow-ups
  (including MICHELLE adjoint work, Neustock et al. 2019, Adams/Werner/Cary
  2023, and Huebl & Mitchell 2026 on ImpactX).  It notes that no published
  GPT implementation of this adjoint method was found in the search.

## Practical cautions

* The trajectory is stored densely at every successful GPT step.  Very long
  runs or many particles produce large `ad_traj.bin` files; the v1 interface
  favors correctness and inspectability over memory optimization.
* Dedicated particle-removal/scattering elements and space charge are rejected
  in v1.  The fringe quadrupole inherits GPT's far-off-axis removal condition
  (the `gptremoveparticle` branch); that event is discontinuous and is not
  differentiated.  The adjoint seed is applied only to particles alive at the
  final time, but a non-symplectic map from a removal event would also fail
  the gate.
* A passing symplectic check is necessary, not sufficient, for a correct
  gradient: the base trajectory and costate integration must also be
  resolved.  The tolerance is an engineering choice; report it with results.
