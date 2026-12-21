# Free-space space-charge support

This document covers:

* the exact-adjoint path for GPT's **`spacecharge3Dclassic`** model
  (free-space, non-relativistic, pairwise softened-Coulomb space charge);
* **weak, non-symplectic support** for GPT's relativistic pairwise
  **`spacecharge3D`** model; and
* the finite-difference study of **`spacecharge3Dtree`** and
  **`spacecharge3Dmesh`**, for which no derivative of the internal
  tree/Poisson solver is implemented; and
* the nonlinear **`gradient_reverse`** path, which reverses stock
  `spacecharge3Dtree` (and stock `spacecharge3D`/`classic`) dynamics with a
  small terminal perturbation and needs no tree derivative, but only for
  selected static external-field parameters.  See
  [reverse-perturbation.md](reverse-perturbation.md).
  `spacecharge3Dmesh` is intentionally **not offered as a weak-support
  target**; the study is kept only as a negative result.

It does **not** include CSR, BEM, image charges, or a validated Hamiltonian
canonical treatment of the relativistic pairwise self-field.

## Reliability summary

| model | adjoint | reliability and scope |
|---|---|---|
| `spacecharge3Dclassic` | full coupled canonical adjoint; `(6N)×(6N)` gate | supported up to `N=64`; electrostatic model; validated against FD |
| `spacecharge3D` | weak ODE adjoint, exact for the relativistic pairwise model | **basically reliable within the validated range** (`~1e-5` vs FD in ordinary/low-spread decks); `N<=64`; gate normally fails by construction; strong complex/finite-spread decks need explicit `dtmax`, higher accuracy, and local validation |
| `spacecharge3Dtree` | **no tree tangent/costate adjoint**; `gradient_reverse` gives a tree-model gradient for external static fields | reverse path validated vs tree FD (e.g. `~1.6e-4` at baseline with tuned step/epsilon); complex strong-solenoid case can lose accuracy and is a known convergence warning; weak 3D is only a surrogate |
| `spacecharge3Dmesh` | none | intentionally unsupported; finite-difference mesh gradient was non-monotonic |

Thus the weak 3D adjoint is not a surrogate for `spacecharge3D` itself: it
differentiates that pairwise model directly.  It becomes a surrogate only
when used to approximate the distinct `spacecharge3Dtree` model.

## What was added

* `spacecharge3Dclassic` is renamed to `adspacecharge3Dclassic` by the deck
  converter.
* The per-particle Jacobian and costate equations include the full N-body
  coupling, not a frozen-field approximation.
* The canonical symplectic gate checks the whole `(6N)×(6N)` transport matrix
  (state-Jacobian v2), not only per-particle 6×6 blocks.
* The feature is **off by default**; enable it with
  `--space-charge` or `features.space_charge = true`.
* The limit is `AD_MAX_SPACECHARGE_PARTICLES = 64`.  Larger ensembles are
  rejected with a diagnostic rather than silently using an incomplete
  coupling.

The example is
[examples/spacecharge_classic.in](../examples/spacecharge_classic.in); it uses
two macro-particles through a fringe quadrupole with the metric `rms_x`.

The weak relativistic path is separate:

* `spacecharge3D` can be converted only with
  `--weak-space-charge` / `features.weak_space_charge = true`.
* Its canonical gate normally fails; the intended workflow explicitly uses
  `--no-symplectic`.
* It computes the exact ODE adjoint of the pairwise relativistic force,
  including the dependence of the force on **source positions and source
  momenta**.  It is not a frozen-field approximation.
* The result is a **reference gradient only**.  It has no canonical
  certificate and must not be presented as a Hamiltonian sensitivity.

The weak example is
[examples/spacecharge3d_weak.in](../examples/spacecharge3d_weak.in).

## Model and equations

For particle `i` with state `z_i = (r_i, p_i)` and `p_i = GB_i = γβ_i`, GPT's
classic element adds

```
E_i = ffac * Σ_{j≠i} Q_j (r_i - r_j) /
      (|r_i - r_j|^2 + r2_j)^(3/2)
```

where `Q_j = n_j q_j`, `r2_j` is the Plummer radius squared, and
`ffac = 1/(4π ε0)`.  The equation of motion is

```
dp_i/dt = q_i/(m_i c) [ E_ext(r_i) + (c/G_i) p_i × B_ext(r_i) + E_i ]
```

with `G_i = sqrt(1 + |p_i|^2)`.  Define

```
C_i = q_i/(m_i c) * ffac,
K(d, eps) = I/R^3 - 3 d d^T/R^5,      R^2 = |d|^2 + eps.
```

Then the N-body Jacobian blocks are

```
J_{ii}^{p,r} = C_i Σ_{k≠i} Q_k K(r_i - r_k, r2_k)   (plus external fields)
J_{ij}^{p,r} = -C_i Q_j K(r_i - r_j, r2_j),  i≠j
```

All other SC blocks are zero in the classical model.  The forward pass
integrates this full variational equation.  The adjoint costate satisfies
`dλ/ds = J^T λ` in reverse-time, and the transpose coupling is

```
(J^T λ)_i^r =
  C_i Σ_{k≠i} Q_k K(r_i-r_k, r2_k) λ_i^p
  - Σ_{j≠i} C_j Q_i K(r_i-r_j, r2_i) λ_j^p
```

plus the external-field terms.  The softened radius in the second term
belongs to the **source** particle `i`; this matters when particles have
different radii.

The gradient source is still only the external field-element parameters;
the charges, masses, multiplicities, and `r2` values are fixed model inputs
in this version.  Gradient accumulation uses the full coupled costate.

## Weak support for `spacecharge3D`

GPT's `spacecharge3D` adds a velocity-dependent magnetic self-field from each
pair.  The current canonical-momentum transformation only includes the
vector potential of the static field elements, so the canonical gate cannot
certify the resulting N-body map.  The weak path nevertheless integrates the
ODE adjoint of the mechanical pairwise model.  For each pair and target it
differentiates:

* the target-position dependence of `E` and `B`;
* the source-position dependence (the negative of the target derivative);
* the source-momentum dependence, including `G=sqrt(1+|p|^2)`, the
  pair-wise Lorentz boost, and the `p x E'` magnetic field.

The forward/adjoint controller adds these source-position and
source-momentum blocks to the full `(6N)x(6N)` mechanics Jacobian.  The
forward tangent is the derivative of the same model; the gate failure is a
statement about the canonical/Hamiltonian diagnostic, not about the
consistency of the ODE tangent and costate.

Validation on the 2-particle example:

* base final states match stock GPT;
* the canonical gate fails at relative `4.58e-5` for the 2-particle case
  (and about `5.1e-5` in the 64-particle study);
* `d rms_x / d quad1.G` is `3.6755614545e-7` from the weak adjoint and
  `3.6755080490e-7` from a central difference, a relative difference of
  about `1.5e-5`.

This agreement is for the tested ordinary/low-spread decks.  In strong
finite-spread complex fields the weak adjoint has its own numerical
convergence requirements: with no explicit `dtmax`, `I=10000`, `dp=0` showed
about 10% error, reduced to the `1e-6` level by `dtmax=1e-12`; at `dp=0.1`,
`I=4000/10000` still changed by more than 10% between accuracy settings 12/14/16
even with `dtmax=1e-12`.  GPT `tmax` is a stop time; the maximum step is
`dtmax`.  These strong-complex limitations are quantified in
[spacecharge3d-tree-error.md](spacecharge3d-tree-error.md).

`spacecharge3Dmesh` and `spacecharge3Dtree` are different: their forces come
from a Poisson solver or a Barnes-Hut tree, and differentiating those
solvers (including adaptive meshing/grouping) is not implemented.  They are
rejected by the AD converter; the next section reports finite-difference
comparisons but does not claim a mesh/tree adjoint.

## Energy-spread study

The study setup is:

* 64 macro-particles in a 4x4x4 grid, `n = 0.02`, metric `rms_x`;
* a fringe quadrupole with `G = 5.0, b1 = 0.5`, `accuracy(12,12)`, final time
  `1e-9` s;
* a two-stream longitudinal momentum distribution `pz0 +/- dp`;
* central differences of stock GPT with `dG = 0.005`;
* `spacecharge3Dtree(0.5)`;
* `spacecharge3Dmesh("MeshNtotal",21,21,21)`.

The initial energy spread is reported as
`sigma(G)/mean(G)` from the two initial `G` values.  The table gives relative
gradient differences:

| `sigma(G)/mean(G)` | weak 3D adjoint vs 3D FD | tree FD vs 3D FD | mesh FD vs 3D FD |
|---:|---:|---:|---:|
| 0.000% | `8.2e-6` | `2e-10` | `1.8e-3` |
| 0.379% | `9.5e-7` | `1.5e-5` | `7.2e-2` |
| 0.757% | `1.1e-5` | `5.9e-5` | `7.5e-2` |
| 1.890% | `2.6e-6` | `3.7e-4` | `8.6e-2` |
| 3.762% | `9.3e-7` | `1.5e-3` | `8.1e-2` |
| 7.372% | `5.6e-6` | `5.7e-3` | `6.4e-2` |
| 13.628% | `1.7e-5` | `1.9e-2` | `2.8e-2` |

![Energy-spread comparison](spacecharge3d-energy-spread.svg)

The raw values are in
[spacecharge3d-energy-spread.csv](spacecharge3d-energy-spread.csv), and the
reproduction script is
[tests/run_spacecharge3d_energy_spread.py](../tests/run_spacecharge3d_energy_spread.py).

Interpretation:

* **`spacecharge3D`**: the weak ODE adjoint agrees with central differences
  at roughly `1e-5` relative over the whole scan.  The error is essentially
  independent of energy spread; it is a discretization/FD-reference effect,
  not a growing Hamiltonian-model error.  This supports using it as an
  explicitly weak reference gradient.
  The canonical gate residual is about `5.1e-5` and varies only weakly with
  energy spread, so the path remains conceptually non-symplectic even when
  the gradient itself is smooth.
* **`spacecharge3Dtree`**: the tree force uses a common bunch rest frame, and
  the difference from the pairwise 3D gradient grows smoothly with energy
  spread (from zero at zero spread to about 2% at 13.6%).  At small spread
  (below roughly 1%) the discrepancy is small.  This is a **surrogate**
  comparison: the 3D adjoint on a 3D trajectory approximates the tree
  gradient, not the derivative of the Barnes-Hut force.  No true tree adjoint
  is enabled.
* **`spacecharge3Dmesh`**: the mesh gradient is not a smooth function of
  energy spread at this particle count.  It already differs by `0.18%` at zero
  spread, jumps to about `7%` at `0.38%` spread, and remains non-monotonic.
  Increasing the mesh from `21^3` to `25^3`, or increasing `N` to 128/256, did
  not remove this behavior in spot checks.  The exact cause was not isolated,
  but the comparison is a finite-difference model difference that includes
  PIC/adaptive-mesh discretization and longitudinal debunching, not a clean
  rest-frame energy-spread trend.  Mesh is therefore **not** recommended for
  weak-adjoint support at this scale.

The tree/mesh columns are finite-difference **model differences**, not a true
mesh/tree adjoint error.  Differentiating the adaptive Poisson solver or the
Barnes-Hut tree would be required to make the same adjoint-vs-FD statement
for those two models.  The separate nonlinear reverse-perturbation path does
not differentiate either solver and therefore supplies a gradient for the
stock tree model only through external field parameters.  It is not a true
tree adjoint and its accuracy depends on the perturbation/time-step
convergence protocol; see [reverse-perturbation.md](reverse-perturbation.md).

## Tree/mesh solver interface findings

Inspection of the installed GPT 3.55 element sources shows the following.

**`spacecharge3Dtree`** (installed GPT source
`elems/sources/SC/sc3dtree.c`):

* Each force call recomputes the weighted rest-frame parameters `Go`, `GBo`
  and the unweighted average position `avgr`, transforms the source positions
  to the common bunch rest frame, and builds a temporary `pointchargearray`.
* It then calls
  `BHnode::createBHelectrostaticfield(charges, theta)` and, for every target,
  calls only `electrostaticfield::getEfield(ro)`.  The resulting `E` is
  transformed back to lab `E`/`B`.
* The installed `kernel/` headers and the exported `gptelems.lib` symbols
  expose no derivative interface for the tree force or potential.  The
  visible methods are `electrostaticfield::getEfield`, `getV`, and the
  `pointchargearray` direct evaluators
  `getEfield_no_4pi_eps0`/`getV_no_4pi_eps0`.
* There is no public accessor for tree nodes, multipole coefficients,
  accepted-node/interaction lists, opening decisions, or the tree object's
  lifetime: the tree is a local `unique_ptr` inside `sctree_sim` and is
  destroyed after the force evaluation.
* The header used by the source, `utils/BHtree.h`, is not present in the
  installed GPT tree.  Even if it were available, the current API returns
  only the field/potential value, not the data needed to differentiate the
  tree approximation.

Consequently, an **exact tree adjoint cannot be implemented through an
existing GPT interface**.  It would require either a derivative-capable
BHtree implementation from GPT (with interaction-list/multipole access or an
AD-enabled traversal) or our own differentiable Barnes-Hut tree.  In
addition, the tree is rebuilt every RHS and its opening/closing decisions are
piecewise; a derivative obtained by freezing a tree is not automatically the
derivative of the adaptive tree algorithm.  The nonlinear
reverse-perturbation path sidesteps this by running the stock tree forward
and backward and differentiating only the external field elements; it works
for the tree model, not for tree-model parameters.

The common-rest-frame pieces (`Go`, `GBo`, `avgr`, and the boost formulas) are
visible and differentiable in `sc3dtree.c`.  A restricted leaf-exact
`theta=0` common-rest-frame pairwise path is therefore conceivable, but it
would be a separately scoped weak mode, not general `spacecharge3Dtree(theta)`
support, and it has not been enabled.

The expanded measured study of the tree surrogate error is in
[spacecharge3d-tree-error.md](spacecharge3d-tree-error.md).  Its main
empirical boundaries for the weak 3D adjoint used as a tree surrogate
(metric `rms_x`, derivative wrt the first quadrupole `G`, low-energy beam) are:

* reference short fringe quadrupole (`G=5`, `b1=0.5`, `T=1 ns`): error crosses
  1% at `sigma_G/mean_G ~= 9.8%` (rest-frame stream separation `~0.48 c`;
  the built-in `Gmax=2` warning is far too loose);
* a localized quadrupole (`b1=500`, `G=0.05`) can cross 1% already at 3.76%
  energy spread, so the energy-spread threshold is optics-dependent;
* a single quadrupole plus a strong solenoid gives >1% in several current
  bands, but the scan is strongly non-monotonic, finite-`N` sensitive, and
  finite-difference-step sensitive; there is **no stable scalar current
  threshold**.  Explicit `dtmax` and higher accuracy converge the base
  trajectories but do not remove the behaviour; local FD/N checks are needed;
* charge density up to `n=10` (500x baseline), long transport up to 16 ns
  (single quad) or 8 localized FODO cells, and `N` up to 512 at fixed total
  charge did **not** exceed 1% at 3.76% spread in those tests, while
  10.7% spread exceeds 1% for all `N=64..512`;
* in strongly focused complex decks the weak 3D adjoint itself can have >1%
  numerical error related to the maximum timestep: at `I=10000`, `dp=0`,
  `accuracy(12,12)` without `dtmax` gave 10.1%, while `dtmax=1e-12` reduced it
  to about `2e-6` relative (at accuracy 12/14).  At `dp=0.1`, `I=4000/10000`
  the adjoint still changed by >10% between accuracy 12/14/16 with
  `dtmax=1e-12`: those cases are not converged at tested settings.  GPT
  `tmax` is a maximum simulation time; the maximum timestep keyword is
  `dtmax`.

All multi-quadrupole results use non-overlapping elements.  For a GPT
quadrupole with fringe parameter `b1`, the local support extends to
`L/2 + 10/b1`; in particular `b1=0.5`, `L=0.1` extends `+/-20 m`, so multiple
such local quads overlap unless spaced impossibly far.  The report also
documents this geometry pitfall and the resulting false AD/stock discrepancies.

**Decision for `spacecharge3Dmesh`:** the mesh gradient was numerically
unstable/non-monotonic in the energy-spread study and no defensible
differentiable PIC/Poisson interface is exposed.  It is intentionally left
out of the weak-support scope; the finite-difference curve is retained only
as a negative result.  The converter continues to reject it.

## Gate and limitations

* The full canonical matrix is `(6N)×(6N)`.  This is necessary: the particles
  are coupled, so independent 6×6 checks would not validate the map.
* The gate assumes a common particle mass.  A mixed-species beam needs a
  mass-weighted symplectic form (future work); the current gate may reject it
  even though the underlying N-body dynamics is Hamiltonian.
* Particles must be present with their final state available at the time
  slice.  A particle that starts later or is removed gives a zero tangent row
  and will normally fail the gate.
* `spacecharge3Dclassic` is electrostatic; it has no self-magnetic field.
  The relativistic `spacecharge3D` path carries a velocity-dependent
  magnetic self-field and is available only as weak, non-symplectic support.
* The weak 3D path does not include parameter derivatives of the space-charge
  model itself (the model has no scalar field parameters); its gradient is
  with respect to external field parameters.  As with the classic path, the
  beam charge, mass, multiplicity, and Plummer radius are fixed inputs.
* The number of GPT solves still does not depend on the number of selected
  field parameters.  The N-body tangent/costate work does grow with `N`.

## Validation

For the 2-particle example, the coupled gate passed with relative error about
`5.4e-8` at `accuracy(12,12)`.  The adjoint result for
`d rms_x / d quad1.G` was `3.756703466e-7`, in agreement with a central
difference of full GPT runs (`3.75647e-7`, about `6e-5` relative).  The
gridless pure-SC tangent was also checked against a finite-difference N-body
Jacobian; the difference was at the `2e-7` relative level.

For the weak relativistic path, the 2-particle deck has a non-symplectic
canonical residual of about `4.58e-5` at `accuracy(12,12)`.  Its weak ODE
adjoint gives `d rms_x/d quad1.G = 3.6755614545e-7`, compared with
`3.6755080490e-7` from a central difference.  The 64-particle energy-spread
study above additionally checks the weak adjoint and the three model
gradients over seven energy-spread points; `spacecharge3D` agrees with FD at
the `1e-5` level throughout.

## Cost

The forward gate stores the full `(6N)×(6N)` map (36N² values).  Each
right-hand side applies the coupled Jacobian to all columns; the adjoint
applies the transpose to one costate vector per particle.  For large `N`
the cost grows quickly, which is why the current cap is 64.  For realistic
high-particle-count beams, use the stock GPT space-charge solvers without AD
until a PIC/mesh adjoint is implemented.  The weak 3D path uses the same
64-particle cap and the same dense N-body state representation.
