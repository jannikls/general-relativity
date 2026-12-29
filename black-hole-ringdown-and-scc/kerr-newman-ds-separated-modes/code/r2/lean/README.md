# Algebra, order and interval implications for the coupled calculation

This Lean 4.37.1 project has 85 authored theorem declarations. It shares a
namespace with the scalar project. Build them in separate environments.
In particular, each defines its own `Rotscc.earlier_strict`.

## Reading the statements

- [Gravity](Rotscc/Gravity.lean) derives inner surface gravity from the
  factored polynomial. [Infimum](Rotscc/Infimum.lean) propagates an
  assumed damping floor and an assumed local branch. The proposed strip
  through \(10^{-1000}\) enters `coupled_infimum` through `hstrip`.
- [Flux](Rotscc/Flux.lean), [Circle](Rotscc/Circle.lean),
  [Intertwine](Rotscc/Intertwine.lean) and [Reduction](Rotscc/Reduction.lean)
  check local algebra and differentiation. [SmallSpin](Rotscc/SmallSpin.lean)
  and [Margins](Rotscc/Margins.lean) propagate supplied estimates.
- [Contraction](Rotscc/Contraction.lean) applies the fixed point theorem
  given Lipschitz and displacement bounds. [Crossing](Rotscc/Crossing.lean)
  checks the derivative formula at a transverse crossing and the resulting
  local ordering. [Ordering](Rotscc/Ordering.lean) treats contact and
  attainment for abstract families. [Asymptotic](Rotscc/Asymptotic.lean)
  bounds the finite-frequency shift under a remainder hypothesis.
- [Export](Rotscc/Export.lean) contains exact rational interval endpoints.
  For example, `m2_fixed_435` derives a strict sub-half index from interval
  membership. The program [export.py](export.py) compares the generated
  module with the coupled and scalar root tables and checks the leading
  coefficient and slope endpoints. Interval membership itself requires
  the separate enclosures.

No proof here constructs the spectral problem, validates the ball
arithmetic or reconstructs physical fields.

## Reproduction

Run these commands from the parent directory. The first two read the
published files using only Python 3.

```sh
python3 -B lean/export.py --check
python3 -B lean/verify.py --check-log
```

For a new replay, use a disposable copy with Elan, Git, Bash, Python 3 and
access to the pinned dependencies. The driver invokes the Mathlib cache
downloader when needed. It checks dependency revisions, builds the project,
runs the module and fresh kernel replays, and prints the axiom dependencies
of every authored theorem.

```sh
bash lean_check.sh > replay.log 2>&1
python3 -B lean/verify.py --check-log replay.log
```

The recorded [transcript](../lean.log) includes the source digests.
The offline check compares those digests, the dependency pins, the replay
markers and the theorem axiom lists. A new compilation may differ in
timings and module order.
