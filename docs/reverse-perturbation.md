# Nonlinear small-peak reverse-perturbation gradients

This document describes the target paper's nonlinear time-reversal sensitivity
recipe as implemented in GPT-AD.  It is a second gradient path alongside the
linearized continuous adjoint (`gradient`):

* `gradient_reverse` / `gpt-ad reverse` runs one base forward solve and one
  nonlinear **reverse** solve with a small terminal perturbation;
* it never differentiates the state dynamics element-by-element and needs no
  tree Jacobian/costate ODE;
* it supports stock `spacecharge3Dclassic`, `spacecharge3D`, and
  **`spacecharge3Dtree`** dynamics, plus the differentiable external static
  field elements;
* only selected external field parameters are differentiated.  Internal
  space-charge/tree parameters are not exposed as selectors, and the paper's
  electrode-boundary/coil-current integral (Eq. 6) is not implemented.

The method is deliberately more sensitive to perturbation size and numerical
resolution than the continuous adjoint.  It is not a replacement for the
continuous adjoint on decks it already supports, but it fills the
`spacecharge3Dtree` gap and gives an independent cross-check.

## Equations and implementation

Let `u = (r, p)` be GPT's mechanical state (`p = GB`) at the base final time
`T`, and let `M` be the scalar metric.  The caller supplies
`g = dM/du(T)` (the same built-in/callable metric seed used by `gradient`).
Because GPT integrates mechanical momentum, the canonical state is
`z = (r, p + k A(r))` with `k = q/(m c)` and vector potential `A` in the
Poincare gauge.  With `K = k dA/dr` and `DC = [[I,0],[K,I]]`, a canonical
symplectic tangent of magnitude one is converted to the mechanical reverse
perturbation

```
w_r = g_p,
w_p = (K^T - K) g_p - g_r.
```

The reverse deck starts at the base final positions and **negative** base
momenta, displaced by the small parameter `epsilon`:

```
r_rev(0) = r_base(T) + epsilon w_r
p_rev(0) = -p_base(T) - epsilon w_p.
```

The reverse forward-time GPT run uses the time-reversed static fields:
`E` is unchanged, magnetic fields are negated, and the particle momentum is
negated.  For the stock space-charge models the model is left untouched; the
installed GPT `spacecharge3Dclassic`, `spacecharge3D`, and `spacecharge3Dtree`
forces are time-reversal invariant to machine precision in the tested
zero-external-field/uniform-field checks.  External magnetic AD elements
multiply their applied `B` by a controller sign flag; their derivative buffers
still expose base-field derivatives for the gradient accumulation.  This
gives the reverse equations

```
dr/ds = v(p),    dp/ds = q(E - v x B)
```

for the primed state, which maps back to the physical backward trajectory by
`p_physical = -p_primed`.  The reverse trajectory difference from the stored
base trajectory gives the tangent displacement `w_u(t)` (divided by
`epsilon`).  The mechanical costate used for the parameter derivative is

```
mu_r = -(K - K^T) w_r - w_p,     mu_p = w_r,
dM/dtheta = integral mu(t)^T (dF/dtheta)(u_base(t)) dt.
```

The integral runs over the reverse simulation and uses the selected static
external field derivative evaluated at the **base** trajectory.  The `K`
matrices are computed with the same Poincare-gauge field providers as the
continuous adjoint.  No derivative of the tree/pairwise space-charge force is
needed.

The paper instead evaluates the right hand side through Green's theorem over
electrode boundaries and coil currents (its Eq. 6).  GPT-AD uses the equivalent
ODE parameter-derivative integral for the supported analytic field elements;
this is not a field-source solver.

## API, CLI, and deck contract

```bash
# One base solve + one nonlinear reverse run.  Tune epsilon/dtmax for the deck.
python3 -m gpt_ad reverse examples/quad_beam.in work_rev \
    --metric rms_x --selectors quad1.G --epsilon 1e-5 --max-step 1e-11 \
    --no-symplectic
```

```python
from gpt_ad import Config, gradient_reverse
r = gradient_reverse(
    "my_tree_deck.in", "work_rev", "rms_x",
    selectors=["quad1.G"], epsilon=1e-5, max_step=1e-11,
    config=Config(symplectic_enabled=False))
print(r.available, r.gradients, r.base_seconds, r.reverse_seconds)
```

The method uses the original stock deck's `setstartpar` explicit particles
(one base particle per start call); distributions such as `setparticles` are
not yet accepted for the reverse construction.  Particle mass, charge, macro
weight, and the optional remaining `setstartpar` arguments are preserved.
All particles must start at `t=0` and be alive at the base final time; delayed
release and particle loss are not supported by this path.

Supported states:

* static enough external field elements from the normal AD set:
  `quadrupole`, `solenoid`, `erect`, `ezgauss`, `bzgauss`, `bzsolenoid`,
  `sextupole`, `magdipole`, `barmagnet`, and static `map2D_B/E`/`map3D_B/E`
  when field maps are enabled;
* stock `spacecharge3Dclassic`, `spacecharge3D`, or `spacecharge3Dtree`
  dynamics in the base/reverse runs.  They are **not** replaced by the AD
  pairwise providers in this mode.  `spacecharge3Dmesh` is currently rejected;
* no time-dependent fields or RF.  The reverse transformation is only valid
  for static external fields; `--rf`/`features.rf` is rejected.

The external differentiable elements are converted to the usual `ad*` field
elements so that selected parameters can be evaluated in the gradient
accumulator.  The behavior and field values remain those of the stock model;
only the time-reversal sign flag and derivative bookkeeping are added.

## Accuracy controls

`epsilon` (paper `lambda`) controls the finite-difference truncation versus
numerical-noise tradeoff.  The default is `epsilon=1e-5`, but **there is no
universal optimum**.  For a given deck:

* a large `epsilon` also perturbs nonlinear space-charge motion (O(epsilon)
  bias);
* a small `epsilon` is divided by in `w_u = (u_rev-u_base)/epsilon`, so
  timestep/interpolation error and roundoff grow;
* the base and reverse trajectories must be resolved on consistent time
  grids.  GPT's adaptive step is state-dependent and a perturbed reverse run
  can choose different steps from the base run.  Sparse adaptive records make
  the four-point base interpolation error dominate.  Set an explicit
  `dtmax` in the deck (or `max_step=...` in `gradient_reverse`, which
  overwrites `dtmax` in the generated base/reverse decks) and raise
  `accuracy` when convergence is needed.  This is the same `dtmax` issue as
  in the space-charge study: `tmax` is a stop time, not a maximum step.

Recommended production protocol:

1. start with `accuracy(14,14); dtmax = 1e-11;` (or the precision protocol
   already needed by the optics) and `epsilon=1e-5`;
2. sweep `epsilon` over one or two decades and confirm the gradient is
   stable; if changing `epsilon` changes the answer by more than the desired
   tolerance, reduce `epsilon` or the time step until it converges;
3. spot-check with a central finite difference (especially for
   `spacecharge3Dtree`) before using the result in an optimization.

Both the base run and the reverse run build the canonical momentum from the
Poincare-gauge quadrature described in [design.md](design.md); its adaptive
rule carries a local error estimate, so a long lattice with a distant element no longer biases
`K - K^T` in the costate transformation.  The settings
(`[numerics] gauge_panels/gauge_min_panels/gauge_max_panels/gauge_tol`, or
`GPT_AD_GAUGE_PANELS/GPT_AD_GAUGE_MIN_PANELS/GPT_AD_GAUGE_MAX_PANELS/`
`GPT_AD_GAUGE_TOL`) are forwarded to both runs.  For the two-`bzgauss` 4f
relay of issue #1 the reverse gradient now agrees with a stock central
difference to `1e-7` relative or better on all four amplitude/width
parameters (`tests/run_gauge_quadrature_validation.py`).

Measured default-deck behavior on the reference short quadrupole illustrates
why this matters: with adaptive steps and `accuracy(12,12)` the tree
reverse result was about 3% from stock-tree FD at `epsilon=1e-2`, whereas
with an explicit `dtmax=1e-11`, `accuracy(14,14)`, and `epsilon=1e-5` the
same `spacecharge3Dtree` deck agreed with central FD to about `1.6e-4`
relative in 1.4 s (base + reverse).  The continuous adjoint for the analogous
`spacecharge3D` deck was about 1e-5 relative; the reverse method is not
claiming that accuracy at default settings.

## Speed and error study

The exact timing depends on host load and GPT process startup.  The committed
regression script [tests/run_reverse_validation.py](../tests/run_reverse_validation.py)
checks the uniform electric field, the fringe quadrupole, and a small
stock-`spacecharge3Dtree` central-difference reference.  The multi-scenario
tree study is [tests/run_reverse_tree_study.py](../tests/run_reverse_tree_study.py),
which uses the same deck generator as
[tests/run_spacecharge3d_tree_error.py](../tests/run_spacecharge3d_tree_error.py);
the accompanying table records the settings and reference gradient for each
case (base and reverse GPT times only; FD is a separate reference).  The
complex `I=4000` row below was run separately from the study script to expose
the strong-focusing failure.

**Short reference quadrupole, `rms_x`, `d/dG` (tree unless stated):**

| case | reverse | continuous adjoint / FD | relative error | reverse time (base+reverse) | reference time |
|---|---|---|---|---|---|
| no space charge | `2.24604e-7` | adjoint `2.24616e-7` | `5.3e-5` (default steps) | 1.62 s | 1.53 s |
| `spacecharge3D` (weak) | `2.52967e-7` | weak adjoint `2.45764e-7` | `2.9%` (default steps) | 1.67 s | 3.28 s |
| `spacecharge3Dclassic` | `2.58110e-7` | FD `2.50035e-7` | `3.2%` (default steps) | 1.75 s | — |
| `spacecharge3Dtree` | `2.53381e-7` | tree FD `2.46123e-7` | `2.95%` (default steps) | 1.88 s | — |

The default-step numbers above are with `epsilon=0.01`.  With fixed step and
small perturbation on the same `spacecharge3Dtree` baseline:

| settings | reverse `d rms_x/dG` | tree FD | relative error | time |
|---|---|---|---|---|
| `N=64, accuracy(14,14), dtmax=1e-11, epsilon=1e-5` | `2.46163e-7` | `2.46123e-7` | `1.61e-4` | 1.47 s |
| same but `epsilon=3e-6` | `2.46098e-7` | `2.46123e-7` | `1.05e-4` | 1.73 s |

**`spacecharge3Dtree` scenarios** (all use the tree rebuild every force
evaluation; no tree derivative is accessed; reference is stock-GPT central
FD):

| scenario | settings | reverse | tree FD | rel. error | reverse time |
|---|---|---|---|---|---|
| baseline | `N=64, T=1 ns, dp=.1, dtmax=1e-11, eps=1e-5` | `2.46163e-7` | `2.46123e-7` | `1.61e-4` | 1.47 s |
| high density | `n=10` (500x) | `2.91484e-6` | `2.91810e-6` | `1.12e-3` | ~2.1 s |
| large `N` | `N=256`, fixed total charge | `2.48719e-7` | `2.48720e-7` | `1.3e-6` | ~3.0 s |
| long transport | `T=16 ns` | `9.37432e-2` | `9.33726e-2` | `3.97e-3` | ~20 s |
| zero spread | `dp=0` | `3.01395e-7` | `3.01303e-7` | `3.1e-4` | ~4.6 s |
| high spread | `dp=.3` | `2.16264e-7` | `2.16224e-7` | `1.9e-4` | ~8.7 s |
| localized FODO, `k=4` | `b1=500, G=.05, T=3.2 ns` | `3.28636e-4` | `3.28624e-4` | `3.5e-5` | ~8.6 s |
| complex, solenoid `I=1000` | `T=2.5 ns, quad+solenoid` | `3.67139e-6` | `3.66896e-6` | `6.6e-4` | ~2.8 s |
| complex, solenoid `I=4000` | strong focusing | `-9.748e-6` | `-2.952e-7` | **fails** (near-zero) | ~4.4 s |

The high-density/large-N/zero-spread/high-spread/long rows were measured
before the OpenMP branch was enabled; all times are shared-host wall-clock and
illustrative, not a hardware benchmark.  The important behavior is that the
tree gradient converges to tree FD as `epsilon` and the step are reduced, and
that no weak-3D surrogate is involved.  The long `16 ns` case is the clearest
speed warning: the extra `K` vector-potential-gradient quadrature in the
reverse controller can make this two-run nonlinear method slower than a stock
central difference (and than the linearized continuous adjoint when that path
is available).  The method is not universally faster than the continuous
adjoint; it is a broader-support fallback.

The complex `I=4000` failure is informative, not a typo.  The reference
gradient is close to zero (`-2.95e-7`; FD steps `h=0.005/0.00125/0.0005`
gave `-3.45/-2.95/-2.92e-7`, so it is not only an FD step artifact), the
strong-solenoid dynamics is very sensitive to the small perturbation, and
the `epsilon=1e-5` run gave `-9.75e-6`; lowering `epsilon` to `1e-6` moved
it to `-8.55e-7` but did not yet reproduce the FD value.  At `I=1000` the
same geometry agrees at `6.6e-4`; at `I=0` (quadrupole only) it agrees at
`8.1e-4`.  This is exactly the small-perturbation/strong-focusing regime in
which the paper's method must be checked with an `epsilon` sweep and a local
FD reference before use.

The committed script [tests/run_reverse_validation.py](../tests/run_reverse_validation.py)
regression result on the small tree deck (`N=32`) is about `6.3e-4` relative
to stock FD.  See the generated `tests/_work_reverse_validation/results.json`
after running it for the local timings; do not treat the timings as a
hardware benchmark.

## Relation to the continuous adjoint

The continuous path (`gradient`) remains preferable when it is available and
passes its symplectic gate:

* it linearizes exactly and does not require choosing `lambda`/`epsilon`;
* it uses one forward tangent solve plus one costate solve and does not need
  the nonlinear reversed `K` conversion per trajectory point;
* it gives the exact ODE adjoint of the implemented model and its error can be
  checked by the canonical symplectic gate.

The reverse path's value is broader model support: for `spacecharge3Dtree` no
true tree derivative exists, but the reversed nonlinear stock tree run plus
external-field derivatives gives a usable tree-model gradient.  It also
supports `spacecharge3Dclassic`/`spacecharge3D` dynamics without using their
pairwise derivative implementations.  Its accuracy is conditional on the
small-peak/time-step convergence checks above.
