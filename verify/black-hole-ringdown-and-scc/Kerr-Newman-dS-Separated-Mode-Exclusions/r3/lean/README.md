# Implications used in the scalar calculation

This Lean 4.37.1 project has 52 authored theorem declarations. The coupled
project has a different module named `Rotscc.Reduction` and a different
statement named `Rotscc.earlier_strict`. Build the projects separately.

## Reading the statements

- [Hermitian](Rotscc/Hermitian.lean) checks the signs of two Hermitian
  forms and a periodic obstruction given the differential identities and
  endpoint conditions. [Phase](Rotscc/Phase.lean) uses supplied energy,
  mean and phase data. The theorem `shifted_obstruction` assumes the
  quantization identity, phase error bound and clearance estimates.
  The periodic ratio and its bounds require analysis outside Lean.
- [Argument](Rotscc/Argument.lean) and [Persistence](Rotscc/Persistence.lean)
  prove a local contour identity and persistence of a zero under a
  perturbation. [Collision](Rotscc/Collision.lean) checks evaluation on a
  triangular matrix given convergence. [Ground](Rotscc/Ground.lean) checks
  removal of a simple factor, including a coincident zero of the remaining
  product. The physical projections and simplicity are external inputs.
- [FirstContact](Rotscc/FirstContact.lean), [Escape](Rotscc/Escape.lean)
  and [Reduction](Rotscc/Reduction.lean) give auxiliary implications under
  compactness, chart or energy hypotheses. In particular `line_suffices`
  assumes the exclusion of equality. The order lemma `onset_infimum`
  assumes both strict lower separation and inclusion of a right interval.
  It supplies no witness on that interval.

The scalar exclusion and the continuous coupled root enclosure require
analytic and interval arguments outside this project.

Two equation numbers in the source comments refer to local derivations.
In `joint_bounds`, (15) means the input bounds
\(|m|\le(100/3)|\Im z|\) and \(\|L\|\le 10+4037(\Im z)^2\).
In `shifted_obstruction`, (19) means the enlarged damping allowance
whose phase effect is bounded in `hg` by
\(250\cdot10^{-8}(2e+20d)\). Here \(e\) is the inverse scale and
\(d\) the spin distance. These labels are local to the proof files.

## Reproduction

Run the following command from the parent directory to check the published
[transcript](../lean.log) with Python 3. It checks the source digests,
dependency pins, replay markers and theorem axiom lists.

```sh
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
