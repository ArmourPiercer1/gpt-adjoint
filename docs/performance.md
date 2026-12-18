# Performance and memory measurements

Date: 2026-12-19.  Host: Windows GPT 3.55 (launched from WSL2), custom
`gpt_ad.exe`, `accuracy(10,10)`.  The test is a 3-parameter fringe
quadrupole (`quad_beam.in` with `nps` changed to 2000/20000), one `tout` at
1 ns.  The forward trajectory has 18 records.

## What was measured

* **base**: the original deck with built-in GPT `quadrupole`, no AD
  controller.  This is the ordinary GPT calculation.
* **forward AD**: converted to `adquad` + `ad("forward",...)`; includes the
  base particles, 36 canonical state-tangent variables per particle, and the
  trajectory/state-Jacobian files.
* **adjoint**: converted to `ad("adjoint",...)`; includes the base trajectory
  read, costate integration (6 variables per trajectory particle), gradient
  accumulation, and the original beam plus dummy particle in the GPT deck.
* **e2e**: Python `gpt_ad.gradient()` (forward + adjoint, conversion,
  trajectory reading, symplectic gate, seed construction, gradient reading).

Wall times and Windows process peak working set (`peak_wset`) were measured
with Windows Python 3.12 + psutil around the `gpt_ad.exe` process.  The
reported wall time includes the Windows process/launcher startup, which is
about 0.3-0.4 s for these runs.  Python driver peak RSS was measured with
`/usr/bin/time -v` on the WSL Python process.

## Results

Wall time (seconds; single run, launch overhead included):

| case | particles | base | forward AD | adjoint | forward+adjoint | Python e2e |
|---|---:|---:|---:|---:|---:|---:|
| `quad2000` | 2,000 | 0.381 | 0.564 | 0.611 | 1.175 | 1.57 |
| `quad20000` | 20,000 | 0.428 | 2.096 | 2.400 | 4.496 | 7.21 |

CPU time from psutil (user+system, all threads; noisy for the short 2k run)
and peak process working set:

| case | pass | CPU (s) | CPU / base | peak working set (MB) | / base |
|---|---|---:|---:|---:|---:|
| `quad2000` | base | 0.19 | 1.0 | 12.2 | 1.0 |
| | forward | 0.27 | 1.4 | 23.7 | 1.94 |
| | adjoint | 0.66 | 3.5 | 16.5 | 1.35 |
| `quad20000` | base | 0.80 | 1.0 | 37.7 | 1.0 |
| | forward | 2.81 | 3.5 | 141.9 | 3.76 |
| | adjoint | 2.38 | 3.0 | 78.7 | 2.09 |

The 20k case is less dominated by launcher startup and is the more useful
scaling measurement.  The 2k result shows that for small calculations the
wall-time ratio is much smaller (fixed startup cost); CPU time still shows
the extra work.

Files and Python memory:

| case | `ad_traj.bin` | `ad_state.bin` | Python e2e peak RSS |
|---|---:|---:|---:|
| `quad2000` | 2.07 MB | 0.576 MB | 32.8 MB |
| `quad20000` | 20.72 MB | 5.76 MB | 190.4 MB |

The trajectory format stores about `56 bytes × particles × records` (plus
the header): 20,000 × 18 records accounts for 20.16 MB of the 20.72 MB file.
The state-Jacobian file is `288 bytes × particles`.  The Python driver reads
the entire dense trajectory into Python lists, so its peak RSS grows with
`particles × records`; it is larger than the GPT process peaks in the 20k
case.

## Interpretation

* A **normal GPT calculation that does not use the AD elements/controller is
  not changed**: the AD logic is not executed and the original GPT executable
  remains untouched.  The `gpt_ad.exe` base run with built-in elements is in
  the same wall-time range as ordinary GPT (~0.4 s for these two cases).
* Enabling AD is not free.  "One forward + one adjoint" means **two GPT
  solves**, not two solves at base-run cost.  The forward pass carries 36
  tangent variables per particle and evaluates dual-number fields; the
  adjoint pass carries 6 costates plus gradient accumulators, reads the
  dense trajectory, and currently tracks the original beam again as well.
* On this cheap analytic-quadrupole test, the 20k combined forward+adjoint
  CPU was about `6.5×` one base run (wall about `10.5×` including the base's
  fixed launch).  For three parameters, central finite differences would
  involve six base runs, so the AD advantage at small parameter counts is
  not dramatic for cheap forward models; the structural advantage is that
  the number of GPT solves does not grow with the number of parameters
  (e.g. 10 parameters: two AD solves versus 20 perturbation runs for central
  differences, or 21 if a separate baseline is counted).
  The actual break-even depends on the base forward cost and the AD
  per-solve overhead.  This report does not use finite differences as a
  production method.
* The forward memory increase is mostly the 36-per-particle tangent state
  and solver working storage; the adjoint memory increase is the costates
  plus the loaded dense trajectory.  For 20k particles the forward peak was
  ~142 MB and the adjoint ~79 MB, versus ~38 MB for the base process.  The
  Python driver adds a separate peak of ~190 MB because it parses the full
  trajectory.
* Attempting to strip the original particles from the adjoint deck (leaving
  only a q=0 dummy particle) reduced work but changed GPT's adaptive step
  control and made gradients inaccurate (e.g. the solenoid case), so that
  optimization is **not enabled**.  The adjoint currently keeps the beam
  particles for the same step control as the validated run.

## Practical guidance

* Use ordinary GPT for the base physics when no derivative is needed.
* For AD runs with many particles, keep the observation window/`tout`
  cadence moderate: the dense trajectory and Python read dominate memory and
  I/O, not just the ODE solve.
* The symplectic gate currently checks the canonical Jacobian for every
  particle (36 tangent variables per particle).  Checking a representative
  subset would reduce this cost, but that API/accuracy trade-off is not in
  v1.
* Future optimizations that do not change the method: read only the final
  trajectory record in the Python driver for seeding (the C++ adjoint still
  needs the full trajectory), checkpoint/stream the dense trajectory,
  compute only the 3 spatial Jet directions in the forward pass, and add
  costate error control so the original beam can be removed from the
  adjoint deck.

The lightweight benchmark script is [tests/benchmark.py](/home/user/new-tech/gpt/AD/tests/benchmark.py).
Run it on the normal WSL/Windows host with:

```bash
python3 tests/benchmark.py --repeats 1
```

It reports wall times including process launch for the smaller example
decks.  The 2k/20k data above were collected with a Windows psutil helper
to obtain process CPU/peak-working-set values.
