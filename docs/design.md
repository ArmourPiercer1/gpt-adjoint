# Design notes: continuous adjoint and the canonical symplectic check

## 1. GPT state and equations of motion

GPT integrates, with simulation time `t` as the independent variable,

```
z = (r, p),        p = GB = gamma*beta (mechanical normalized momentum)
dr/dt = c p / G
dp/dt = q/(m c) [ E(r,t) + (c/G) p x B(r,t) ],     G = sqrt(1 + p^2)
```

The field elements below are static in v1, so `E` and `B` do not depend on
time.  The derivative of the force with respect to the state is

```
J = [ 0                    c/G (I - beta beta^T)                    ]
    [ q/(m c)(dE/dr + c/G [p x dB/dr])   q/m * [ (d beta/dp) x B ] ]
```

where `beta = p/G` and `d beta/dp` is `(1/G)(I - beta beta^T)`.
For a field-element parameter `theta`,

```
dF/dtheta = [ 0 ; q/(m c)(dE/dtheta + c/G (p x dB/dtheta)) ].
```

The dual-number field elements in `ad_elements.cpp` provide `E,B`, the
Jacobian `dE/dr,dB/dr`, and the parameter derivatives `dE/dtheta,dB/dtheta`
in WCS.  No finite differences are used in production.

## 2. Forward state tangent and symplectic gate

GPT's `ad` controller in forward mode adds 36 scalars per particle: six
columns of the tangent map.  They obey

```
d(delta z)/dt = J(z(t)) delta z.
```

The columns are initialized in **canonical** variables and transformed at the
end (section 4).  The resulting 6x6 matrix is checked with

```
E = M^T Omega M - Omega,     Omega = [[0,I],[-I,0]].
```

The checker reports both `||E||_F/||Omega||_F` and `max |E|`, as well as
`det(M)`.  The production gate is
`relative <= symplectic_tol` (default `1e-5`).  If it fails, the Python API
returns `available=false` and does not start the adjoint solve.

GPT's adaptive RK5 is not symplectic, so `E` is generally nonzero.  It is a
good numerical-accuracy diagnostic: on the fringe-field quadrupole example
the relative canonical error drops from `8.88e-5` (default accuracy) to
`1.26e-8` (`accuracy(10,10)`) and `1.42e-10` (`accuracy(12,12)` for the
20-particle beam).

## 3. Continuous adjoint

Let a scalar metric be a sum over live final particles,

```
M = sum_i m_i(z_i(T)),     lambda_i(T) = d m_i / d z_i(T).
```

The adjoint/costate equation is

```
d lambda_i / dt = -J(z_i(t))^T lambda_i(t).
```

For a field-element parameter `theta`, with the initial particle state
independent of `theta`,

```
dM/dtheta = sum_i integral_0^T lambda_i(t)^T dF/dtheta(z_i(t)) dt.
```

The adjoint controller integrates the costate backward using the stored dense
forward trajectory: `s = T - t`, so

```
d lambda_i/ds = +J^T lambda_i,
d g_theta/ds  = sum_i lambda_i^T dF/dtheta.
```

`g_theta` is a single global accumulator array of length `P`, appended to the
GPT ODE state.  Every selected `theta` is therefore accumulated in the same
adjoint run.  The cost is:

* forward: one GPT solve plus 36 state-tangent values per particle (constant);
* adjoint: one GPT solve plus 6 costate values per particle and `P` scalar
  accumulators.

`P` adds no GPT solves.  This is the requested "one forward + one adjoint"
structure.  Compared with the paper's nonlinear small-lambda time-reversal
recipe, these equations are linearized exactly and no `lambda` perturbation
must be tuned.  The paper's electrode-boundary (Eq. 6) sensitivity is a
special case for boundary parameters and is not part of v1.

The paper's nonlinear recipe is also implemented as a separate,
static-field path (`gradient_reverse` / `gpt-ad reverse`): one nonlinear base
forward run and one nonlinear reverse-perturbed run, with no tangent or
costate ODE.  It supports stock `spacecharge3Dtree` dynamics, for which no
derivative-capable tree interface exists, and differentiates selected static
external field parameters.  It requires tuning the perturbation amplitude and
the base/reverse time grid and does not use the linearized symplectic gate.
The derivation and measured behavior are in
[reverse-perturbation.md](reverse-perturbation.md).

The backward integration uses the stored forward trajectory and a four-point
Lagrange interpolation of each particle state.  The forward trajectory is
written after every successful adaptive step by an ODE end callback; the
adjoint uses a separate GPT run with a dummy q=0 particle and `tmax=T` so that
the ODE solver advances the reverse-time variable to `T`.

## 4. Why canonical momentum is required

The Hamiltonian form uses canonical momentum `P`.  GPT's dynamics uses
mechanical `p = GB`, with the relation

```
P = GB + (q/(m c)) A(r).
```

The flow in `(r,GB)` is not symplectic with the constant form `dr ^ dp` when
`A` is non-trivial (magnetic fields).  For the quadrupole test, the raw
mechanical map has a relative symplectic error of about `4.4e-2`; after the
canonical transformation it is `8.9e-5` (default accuracy) or `1.3e-8` with
`accuracy(10,10)`.

The code uses the Poincare gauge

```
A(r) = integral_0^1 lambda ( B(lambda r) x r ) dlambda,
```

and its gradient, evaluated by composite Gauss-Legendre quadrature over the
same AD field providers.  This works for any divergence-free static magnetic
field that decays at infinity.  Electric-only fields have `A=0`; the
transformation becomes the identity.  The adjoint gradient itself is computed
for the mechanical GPT ODE and remains the correct derivative; the canonical
transformation is used for the symplectic gate (and for validating the
physical quality of the transport).

### Poincare-gauge quadrature

The integral is not equally easy everywhere.  A field localized on a scale
`w` (a Gaussian lens of width `w`, a fringe of length `w`) is seen from a
point a distance `d` away as a bump of width `w/d` in the integration
variable `lambda`: `B(lambda r)` only samples the region `lambda <~ w/d`.
The further the particle is from the element, the narrower the integrand.
In a long lattice the fringe of the first element is easily `10-20 w` away,
i.e. a bump `1/10 - 1/20` wide on `[0,1]`; a short lens seen from far away
can make the bump `10^-6` or narrower.

A single fixed rule on `[0,1]` therefore under-resolves exactly the far
elements, which is where a smooth-looking transport accumulates its
canonical-momentum error.  In the two-`bzgauss` 4f relay of issue #1 the old
16-point single-panel rule left a gate residual of `4.10e-4` and rejected a
transport whose actual (time-stepping) residual is `2.91e-6`.

The default rule is adaptive and carries its own error estimate.  Each
interval uses a 15-point Gauss-Kronrod rule with the embedded 7-point Gauss
rule; their difference, scaled with the standard QUADPACK `resasc` factor and
floored at `50 eps * integral |f|`, estimates the error of all 12 components
(the three components of `A` and the nine of `dA/dr`).  The interval with the
largest error relative to the global scale is bisected until the summed
estimate of both families satisfies

    err <= gauge_tol * |value| + absolute floor

in every component (floor `1e-18 T m` for `A`, `1e-15 T` for `dA/dr`), or
the cap is reached.  The same rule is used by the gate and by both gradient
paths, so the canonical momentum is consistent between them.

Two safeguards keep the error estimate honest.  First, a localized element
whose gauge origin is its field centre has its field peak at `lambda = 0`.
When the particle is far away the layer is only `width/|r|` wide, so a rule
whose smallest node lies outside the layer sees an apparently smooth zero and
returns a small error.  The controller compares `|B(lambda) x (r - O)|` at
the rule's smallest node with the value at the origin and bisects the
leftmost interval until a node lies inside the layer (or the cap is reached).
If the layer is still unresolved at the cap the run is marked unconverged
even when the sampled estimate looks small.  Second, the sum over intervals
is used as the global error bound, so cancellation between intervals cannot
hide an error.

`gauge_panels > 0` selects a fixed composite 8-point Gauss-Legendre rule
with that many equal panels instead.  It is kept for diagnostics and A/B
comparisons (the regression test uses `gauge_panels=1` to reproduce the
pre-fix failure and sweeps 1..16 to show the fixed-rule convergence); the
adaptive rule is the default for the gate and both gradient paths.

Controls (`[numerics]` in `gpt-ad.toml`, or the equivalent environment
variables, which is how the Python driver forwards the settings):

| setting | environment | default | meaning |
| --- | --- | --- | --- |
| `gauge_panels` | `GPT_AD_GAUGE_PANELS` | `0` | `0` = adaptive Gauss-Kronrod; `>0` = fixed composite Gauss-Legendre with that many panels |
| `gauge_min_panels` | `GPT_AD_GAUGE_MIN_PANELS` | `1` | initial number of intervals for the adaptive rule |
| `gauge_max_panels` | `GPT_AD_GAUGE_MAX_PANELS` | `256` | cap on intervals per integrand; the run warns if it is reached without convergence |
| `gauge_tol` | `GPT_AD_GAUGE_TOL` | `1e-11` | relative error estimate accepted as converged |

Measured convergence for the 4f relay (canonical gate residual):

| panels | 1 | 2 | 4 | 8 | 16 | adaptive |
| --- | --- | --- | --- | --- | --- | --- |
| residual | 2.12e-1 | 6.67e-3 | 6.03e-6 | 2.905e-6 | 2.905e-6 | 2.905e-6 |

The residual plateaus at `2.905e-6` from 8 panels on, which is the
`accuracy(12,12)` time-stepping floor of that deck: adding panels no longer
changes the answer.  The adaptive rule reaches the same plateau with 2-3
intervals and its error estimate certifies it after 4 intervals (60 field
evaluations).

#### Operating envelope

With the boundary-layer guard the number of intervals grows like
`log2(|r|/w)` rather than `|r|/w`, so the cap is not a distance limit.  Two
lenses held at a fixed focal length with `sigma` shrunk (`accuracy(16,16)`;
the residual listed is the time-stepping residual left once the quadrature
has converged):

| `|r|/w` | gate residual | intervals used |
| --- | --- | --- |
| 18 | 4.0e-10 | 4 |
| 90 | 1.6e-8 | 10 |
| 180 | 3.7e-8 | 11 |
| 900 | 1.7e-9 | 13 |

The 900 row agrees with an independent fixed 1024-panel rule to all printed
digits.  A manual sweep to `|r|/w = 3e5` was certified the same way with 32
intervals and no warning.  (At those extreme ratios the GPT trajectory no
longer samples the lens at `accuracy(16,16)`, so the gate residual collapses
to round-off and only the canonical-transform accuracy is being exercised.)

The error estimate is conservative: a deliberately small cap can warn even
when the residual happens to sit at the time-stepping floor (for the 180 row,
`gauge_max_panels=8` still gives `3.7e-8` but is not certified; 11 intervals
are).  Conversely, a warning does **not** by itself mean the transport is
bad; it means the residual is no longer a trustworthy measure.  When
refinement reaches the cap without convergence the controller says so on
stderr, once per run and at the point with the largest `|dA/dr|`:

```
AD warning: Poincare-gauge quadrature did not converge within
gauge_max_panels=256 intervals (estimated relative error 1.0e+00 at t=...,
|A|=... |dA/dr|=...); the canonical residual may be quadrature-limited.
Raise GPT_AD_GAUGE_MAX_PANELS or [numerics] gauge_max_panels and re-check.
```

The warning is carried into `SymplecticReport.warnings` /
`quadrature_ok`, so a script sees `"quadrature_ok": false` instead of a bare
`ok: false`; `gpt-ad check` also prints it to stderr.  The gate, the tangent
path and the adjoint path all evaluate `A`; the reported point is the
unconverged call with the largest `|dA/dr|`.  A field-free point converges
immediately or reports at the `eps` level (the error estimate has its own
round-off floor) and is not warned about.

A zero from the coarsest rule is only trusted when the deck has no magnetic
provider at all.  With a magnetic element present refinement continues,
because a bump narrower than one node spacing is invisible to the first rule
and returning zero there would silently drop the canonical transform (the
gate would then report the mechanical residual).

One limit remains: a field shorter than the integrator step is not resolved
by GPT itself, so `dtmax` has to be smaller than `sigma/(beta c)` before any
quadrature discussion is meaningful.
`tests/run_gauge_quadrature_validation.py` pins the gate result, the
fixed-panel sweep, the envelope cases (a certified 180 and 900 ratio, the
warning at a deliberately small cap, agreement with a fixed 1024-panel rule)
and the agreement of the continuous-adjoint and reverse-perturbation
gradients with a stock-GPT central difference.

## 5. Element implementation

Each supported element has an `ad<name>_init` custom element and an
`eval_local_dual` virtual method.  A small fixed-size Jet has 3 spatial
directions + up to 4 local scalar parameter directions.  The local field
models are explicit C++ copies of GPT's analytic element fields (quadrupole
fringe, finite solenoid with Carlson elliptic integrals, Gaussian profiles,
sextupole, point dipole, bar magnet, uniform rectangular field).  The field
element also provides the base field to GPT, so the same `_sim` call keeps
GPT's normal tracking.

The `ad` controller:

* resolves selectors `label.parameter` at the first simulation step;
* allocates per-element derivative buffers;
* in forward mode, writes the dense trajectory and canonical state Jacobian;
* in adjoint mode, loads trajectory/seed, adds costate/gradient ODE variables,
  and accumulates the gradient;
* registers a TER callback to write the Jacobian or gradient files.

## 6. Deliberate v1 limits

* Supported field elements: quadrupole, solenoid, erect, ezgauss, bzgauss,
  bzsolenoid, sextupole, magdipole, barmagnet.  Opt-in additions are
  `spacecharge3Dclassic`, the fixed-data `map2D_B/E`/`map3D_B/E` elements,
  and the analytic RF elements described in Section 9.  Other field/dynamics
  elements, including BEM, CSR, other space-charge models, numerical RF maps,
  and particle-loss/scattering, are rejected.
* Only scalar input-function parameters are differentiated.  General element
  positions, orientations, and ECS transforms are not; field-map local
  translations and field scales are the stage-1 exception.  Initial
  distributions and self-consistent emission are not.
* Output is a scalar-metric gradient.  A full Jacobian for many metrics would
  require one adjoint seed/solve per metric (or a vectorized costate), not a
  change to the parameter scaling.
* The base elements are static.  Time-dependent analytic RF fields are an
  opt-in extension (Section 9); time-dependent maps and numerical RF maps
  remain future work.
* Piecewise-constant (hard-edge) fields have a discontinuous derivative at
  their faces.  The v1 tangent ODE uses the smooth field derivatives and does
  not include the delta-function jump; the symplectic gate therefore rejects
  hard-edge quadrupoles/sextupoles/bar magnets (or particles crossing an
  `erect` face) even though the exact ideal field has a canonical flow.  Use
  a smooth fringe parameter for production gradients; a jump-aware tangent is
  future work.
* The Gaussian elements use a truncated off-axis expansion of order `N`.
  Low orders can violate the exact Hamiltonian structure enough to fail the
  symplectic gate (`ezgauss` order 3 gives ~8e-5 at high GPT accuracy;
  order 9 gives ~1e-11).  The `N` argument is a field-model accuracy choice.
* GPT local elements (`quadrupole`, `erect`, `sextupole`) must not overlap
  beyond their allowed ranges; only global fields superpose by design.  The
  AD tangent/gauge sums all registered providers, so an invalid overlapping
  local layout can disagree with GPT's actual local field evaluation.  The
  symplectic gate exposes this; use `overlaptest()` or fix the layout.
* The dense trajectory file is not tape-compressed; large runs may need
  checkpointing/recomputation later.
* The optional GDF ensemble fit uses the mechanical GDF momentum
  (`gamma*beta` reconstructed from beta `B*` and gamma `G`).  It is only a
  canonical symplectic test when the vector potential is zero; magnetic
  systems must use the tangent-based canonical checker or an external
  canonicalization.

## 7. N-body space-charge extension

The optional `spacecharge3Dclassic` path extends the state from independent
single-particle maps to a coupled N-body map.  For target `i`,

```
dp_i/dt += C_i Σ_{j≠i} Q_j (r_i-r_j)/(|r_i-r_j|^2 + r2_j)^(3/2),
C_i = q_i/(m_i c)/(4π ε0),  Q_j = n_j q_j.
```

The full Jacobian is block sparse:

```
J_{ii}^{p,r} = C_i Σ_{k≠i} Q_k K(r_i-r_k, r2_k)
J_{ij}^{p,r} = -C_i Q_j K(r_i-r_j, r2_j),  i≠j
K(d,eps) = I/R^3 - 3 d d^T/R^5,  R^2 = |d|^2 + eps.
```

The forward pass now integrates all `6N` canonical initial directions, so the
symplectic gate holds the complete `(6N)×(6N)` matrix.  The state-Jacobian
file is version 2 for this mode.  The costate equation is
`dλ/ds = J^T λ` in reverse time, with the transpose coupling

```
(J^T λ)_i^r += -Σ_{j≠i} C_j Q_i K(r_i-r_j, r2_i) λ_j^p
```

in addition to the diagonal block.  The softened radius in that off-diagonal
term belongs to the source coordinate `i`.  Only external field-element
parameters enter the gradient source.  The implementation is limited to 64
particles because the full tangent map is dense in the particle index.

`spacecharge3D` is available as a **weak, non-symplectic** path.  Its
velocity-dependent magnetic self-field is not covered by the static-field
canonical conversion, so the canonical gate normally fails.  The ODE adjoint
is nevertheless exact for the mechanical pairwise force: it adds the full
source-position and source-momentum derivative blocks (including the
velocity-dependent Lorentz boost and `p x E'` magnetic term) to the N-body
Jacobian.  The forward/adjoint driver requires explicit
`features.weak_space_charge` and normally `--no-symplectic`.  The
The `spacecharge3Dmesh` Poisson solver and `spacecharge3Dtree` Barnes-Hut
solver are not differentiated; only finite-difference model comparisons are
reported in [space-charge.md](space-charge.md).  The separate nonlinear
reverse-perturbation path can use the stock tree dynamics for external-field
parameters without a tree derivative; see
[reverse-perturbation.md](reverse-perturbation.md).  CSR and BEM remain
outside the current model.

## 8. Static field-map extension

The stage-1 map providers (`map2D_B/E`, `map3D_B/E`) treat the GDF samples as
fixed data and expose

```
Bfac (or Efac), dx, dy, dz
```

with `F(r) = fac * map(r - off)` in the element's local coordinates.  A map
provider returns the interpolated field, its Cartesian spatial derivative,
and the parameter derivatives.  The 2D path converts radial/axial values and
their `R,Z` derivatives to local Cartesian components; the 3D path uses the
exact trilinear cell derivatives.  The magnetic map participates in the same
Poincare-gauge vector potential as the analytic elements.  A map is accepted
by the gate only if the interpolated field is symplectic to the requested
tolerance; the map data itself is not corrected or re-gridded.

Map translation is a local coordinate offset; rotation remains part of the
fixed ECS.  The converter copies relative GDF assets beside the generated
work deck so the API works when the source deck and its map files live in a
different directory.

The detailed behavior, examples, and current omissions are in
[field-maps.md](field-maps.md) and [space-charge.md](space-charge.md).

## 9. Time-dependent analytic RF extension

The RF pass keeps the same state/costate equations but lets every provider
depend on the simulation time.  The element callback evaluates `E(r,t)` and
`B(r,t)`; the parameter derivatives are held at fixed `t`.  The forward
tangent uses the field Jacobian at the current stage time, and the adjoint
re-evaluates the provider at `tbase = T - t`.

For the canonical gate, the magnetic vector potential is time dependent:

```
P(r,t) = GB + (q/(m c)) A(r,t).
```

The Poincare-gauge construction uses B at the initial or final time.  For a
time-dependent Hamiltonian the flow in `(r,P)` is still symplectic at fixed
initial and final times, so the existing `M^T Ω M - Ω` test remains the
correct numerical diagnostic.  The parameter source for the gradient is
again `λ · ∂F/∂theta`; no `∂F/∂t` term appears because the parameter
derivative is taken at fixed time.

The ten implemented elements cover cylindrical pillbox/TM/TE modes,
Gaussian-profile modes, rectangular modes, and one travelling-wave cell.
The field expressions are the stock GPT formulas; a larger first-order
dual number carries the extra scalar parameter directions (five for
rectangular modes, four for most others).  Logical mode indices remain
fixed.  Hard cavity faces are not differentiable and are left to the gate
to reject if crossed.  Numerical harmonic RF maps are not part of this pass.
