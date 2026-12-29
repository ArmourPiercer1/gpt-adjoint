# Performance and memory measurements

Date of final optimization: 2026-12-19.  Host: Windows GPT 3.55 launched from
WSL2; custom `gpt_ad.exe`; `accuracy(10,10)`; fringe quadrupole (the
`quad_beam.in` deck with `nps` changed); 3 parameters; observation time 1 ns.
Runs use the small two-particle example unless stated otherwise.

## What is measured

* **base** — the original deck with built-in `quadrupole`, no AD controller.
* **forward AD** — `adquad` + `ad("forward",...)`: base particles, 36 canonical
  state-tangent values per particle, and trajectory/state-Jacobian files.
* **adjoint** — `ad("adjoint",...)`: stored-trajectory interpolation, costate
  integration, and gradient accumulation for the selected parameters.
* **e2e** — `gpt_ad.gradient()`: conversion, forward, symplectic gate, seed
  construction, adjoint, and gradient read.

Wall times include the Windows process/launcher startup, roughly 0.3–0.4 s.
CPU time is user+system from Windows `psutil`; peak working set is the
Windows process peak.  The Python driver peak is from `/usr/bin/time -v` on
the WSL process.  Measurements are single-host and somewhat load-dependent;
the A/B numbers below were collected back-to-back on the same decks.

## Optimization A/B (20,000 particles)

“before” is the pre-optimization controller (same GPT installation and
compiler), “after” is the current controller.  Three runs each, median wall
time:

| pass | before (s) | after (s) | change |
|---|---:|---:|---:|
| base (ordinary GPT path) | ~0.36–0.50 | ~0.36–0.50 | unchanged |
| forward AD | 3.70 | 2.82 | about −24% |
| adjoint | 2.86 | 1.51 | about −47% |
| Python e2e gradient | 7.69 | 5.83 | about −24% |

The e2e A/B used the same final-record-only Python driver for both
executables.  The adjoint improvement comes from precomputing the time
interpolation weights once per right-hand-side call, avoiding per-particle
scratch allocations, and parallelizing the per-particle costate/provider loop
with OpenMP.  The forward pass benefited from the same code-generation and
scratch-layout changes, although its 36 tangent values are still inherently
more work than the base run.

### Thread scaling of the adjoint pass

The adjoint pass uses OpenMP (`backend.threads`; 0 lets GPT choose).  On this
host (`gptCPUs` default):

| threads | adjoint wall (s) |
|---:|---:|
| 1 | 3.67 |
| 4 | 1.87 |
| 8 | 1.77 |
| 0 (GPT default) | 1.42 |

The default is fastest here; the controller uses only the standard OpenMP
thread-count query supplied by GPT.  For a machine with many cores, this is
the main tunable knob.

## Process memory and CPU

Windows `psutil` around the 20,000-particle executable, one representative
run:

| pass | wall (s) | CPU (s) | peak working set (MB) |
|---|---:|---:|---:|
| base | 0.36 | 0.30 | 35.9 |
| forward AD | 2.97 | 1.88 | 136.2 |
| adjoint | 1.37 | 3.98 | 75.8 |

The forward peak is dominated by 36 tangent values per particle plus solver
working storage.  The adjoint peak includes the loaded dense trajectory and
the costate/gradient variables.  CPU time is larger than wall time for the
adjoint because its per-particle loop runs on multiple threads.

The state-Jacobian file is about `288 bytes × particles` (5.76 MB for
20,000 particles).  The trajectory file is about `56 bytes × particles ×
records`; 20,000 particles × 18 records gives about 20.7 MB.  The C++ adjoint
still needs the dense trajectory; the Python reader now defaults to
`adjoint.final_record_only = true` and reads only the last record for seeding.
This reduced the Python e2e peak RSS from about 190 MB (full Python list) to
about 84 MB in the same 20,000-particle test.

## Pre-optimization reference data (historical)

Before the optimization pass, the same test (single runs) gave:

| particles | base | forward | adjoint | e2e |
|---:|---:|---:|---:|---:|
| 2,000 | 0.38 | 0.56 | 0.61 | 1.57 |
| 20,000 | 0.43 | 2.10 | 2.40 | 7.21 |

At that time the Python driver read every trajectory record; its peak RSS was
190 MB at 20,000 particles.  These numbers are retained to show the scale, but
the back-to-back A/B table above is the better comparison because host load
and compilation changed.

## What did not change

* Normal GPT runs that do not use the AD elements/controller are unaffected;
  the installed GPT executable is not modified.
* The method is still one forward + one adjoint solve.  The parameter count
  does not multiply GPT solves; gradient accumulation is scalar work in the
  adjoint pass.
* The adjoint still tracks the original beam in the adjoint deck, because
  stripping it changed GPT's adaptive step control and degraded gradients.
  A costate error-control rewrite could remove that cost and is listed in
  [status.md](status.md).
* The dense trajectory is still required by the C++ adjoint.  Checkpointing
  or streaming is future work.
* The Poincare-gauge quadrature (0.4.3) is an adaptive Gauss-Kronrod 7/15
  rule: 15 field evaluations per interval, carrying a local error estimate for
  `A` and `dA/dr`, with only the worst interval bisected.  A smooth, well
  resolved deck converges in one or a few intervals, so the typical cost is
  about the same as the 24 evaluations the previous uniform-doubling rule
  needed at its minimum; a short field far from the particle then costs
  `O(log(|r|/w))` intervals instead of `O(|r|/w)` uniform panels.  The 4f
  relay of issue #1 is certified at 4 intervals (60 evaluations) and a
  distance/width ratio of 900 at 13 intervals.  The per-integrand boundary
  probe costs one extra field evaluation.  Pure-electric decks skip the
  quadrature entirely because no provider reports a magnetic field.  The
  `spacecharge3Dtree` reverse baseline
  (`tests/run_reverse_tree_study.py --only baseline`) runs in ~0.9-1.0 s
  after the change, the same as the ~0.9-1.0 s recorded for 0.4.1/0.4.2.

## Practical guidance

* Keep the default `backend.threads = 0` unless you need to cap CPU use.  The
  single-thread inverse-scaling data above is useful for placing a cap.
* For large beams, keep the observation window and `tout` cadence moderate;
  dense trajectory storage and Python parsing were the main memory limits.
* The lightweight benchmark is [tests/benchmark.py](../tests/benchmark.py).
  The 2,000/20,000 A/B data above were collected with temporary Windows
  psutil helpers that are not part of the repository; the method is recorded
  here.

## Analytic RF notes

The RF validation decks are small (one particle, one cavity element) and are
used to check correctness, not large-beam throughput.  RF elements use a
larger first-order dual number than the static elements because rectangular
cavities expose five scalar parameters, so their per-evaluation arithmetic is
heavier.  The time-dependent adjoint uses the same controller and trajectory
format as the static cases.  No large-ensemble RF performance claim is made
here; benchmark a production RF deck with `tests/benchmark.py`-style timing
before sizing a run.
