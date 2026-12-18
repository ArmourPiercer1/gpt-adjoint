# Free-space space-charge support

This version adds an opt-in, exact-adjoint path for **GPT's
`spacecharge3Dclassic` model**: free-space, non-relativistic, pairwise
softened-Coulomb space charge.  It does **not** include CSR, BEM, image
charges, or the relativistic `spacecharge3D` model.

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

## Why `spacecharge3D` is not enabled

GPT's `spacecharge3D` adds a velocity-dependent magnetic self-field from each
pair.  The current canonical-momentum transformation only includes the
vector potential of the static field elements, and the gate cannot certify
the resulting N-body map.  The converter therefore rejects `spacecharge3D`
with an explicit message.  The stock GPT executable still runs that model
normally for simulations that do not need gradients.

`spacecharge3Dmesh`, `spacecharge3Dtree`, the 2D models, `spacechargeP2Pgpu`,
CSR, and BEM are rejected as well.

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
  The supported relativistic `spacecharge3D` path does not exist yet.
* The number of GPT solves still does not depend on the number of selected
  field parameters.  The N-body tangent/costate work does grow with `N`.

## Validation

For the 2-particle example, the coupled gate passed with relative error about
`5.4e-8` at `accuracy(12,12)`.  The adjoint result for
`d rms_x / d quad1.G` was `3.756703466e-7`, in agreement with a central
difference of full GPT runs (`3.75647e-7`, about `6e-5` relative).  The
gridless pure-SC tangent was also checked against a finite-difference N-body
Jacobian; the difference was at the `2e-7` relative level.

## Cost

The forward gate stores the full `(6N)×(6N)` map (36N² values).  Each
right-hand side applies the coupled Jacobian to all columns; the adjoint
applies the transpose to one costate vector per particle.  For large `N`
the cost grows quickly, which is why the current cap is 64.  For realistic
high-particle-count beams, use the stock GPT space-charge solvers without AD
until a PIC/mesh adjoint is implemented.
