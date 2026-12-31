# Kerr–Newman transformed estimates and photon trapping

Jannik Schilling · 31 December 2026

Computational supplement to *Full-triangle axisymmetric transformed Morawetz estimates, frequency-dependent angular gaps, photon-resolvent trapping, and non-axisymmetric obstructions on four-dimensional Kerr–Newman black holes*.

## What is proved

The charged transformed equation is the starting assumption. The axisymmetric sign holds at real frequencies for squared charge in (0,1) and nonnegative rotation deficit. The outgoing estimate also needs the indicated end and source assumptions. The closed face D = 0 in the interval calculation is a limit of regularized expressions. It supplies no transform at unit squared charge. The all-azimuthal result describes a neutral principal symbol. The rational spinor obstructs a particular uniqueness assertion for a full coefficient. It gives no instability conclusion.

## Map of the archive

| Paper | Source | Evidence |
| --- | --- | --- |
| II–IV, local operator identities | `operators.py`, `triangle/derive.py`, `lean/Angular.lean`, `lean/Gap/Angular.lean` | `exact/operators.log`, `exact/derivation.log`, `formal/axioms.log` |
| V–VI, single-scale currents | `strip/check.cpp`, `strip/identities.py`, `strip/*.dat`, `strip/legacy.txt` | `receipts/*-*.log`, `exact/tables.log`, `exact/coverage.log` |
| VII–IX, two-scale current | `triangle/cover.cpp`, `triangle/reference.py`, `triangle/replay.py` | `receipts/*.tree`, `receipts/*.log`, `sanitized/` |
| X, critical and level cubics | `lean/Trapping.lean`, `lean/Gap/Cubic.lean`, `lean/Bridge.lean` | `formal/`, `exact/independent.log` |
| XI, spectral inclusion | `triangle/trial.txt`, `triangle/obstruction.py`, `independent.py` | `exact/trial.log`, `exact/independent.log` |
| XIII, checks and negative controls | `lean/check.sh`, `controls.sh`, `mesh.py` | `formal/run.log`, `exact/controls.log`, `exact/coverage.log` |

The optical dictionary uses a length x in the trapping module and x/M in the cubic module. The cubic uses the Carter level divided by the square of physical frequency. The bridge checks the coordinate substitution. In the numerical programs the mass is one. The X in the single-scale tables represents the center c. In the triangle program X denotes Dx. The term called e in the angular mixed squares is bd minus beta. The radial e is d/Q.

## Replay

Verify the unpacked files with `shasum -a 256 -c SHA256SUMS`. For each set of commands below use a fresh disposable copy of the archive root on a compute machine. Run from that root unless a directory change is shown. Programs create generated sources, trees, executables and logs. Some controls deliberately damage their working inputs and expect rejection. Discard each copy after inspecting the results.

### Native interval verification

Install Bash, a C++17 compiler, shasum and FLINT 3 with Arb headers, MPFR and GMP. Use a platform with 64-bit long. The recorded builds use FLINT 3.0.1 and 3.6.0. The first command below runs both precisions and all covers. The second selects address and undefined-behavior sanitizers on Linux, with leak detection disabled. Run these in separate copies.

```sh
bash verify.sh linux
bash verify.sh sanitized
```

The other build selectors are `arm` for Homebrew on Apple silicon and `limited` for a reduced Linux address-space budget. The main thread participates in the triangle calculation. In the strip calculation it joins at most three worker threads. FLINT itself is set to one thread. The standard release build enables NDEBUG. Input and root-sign checks use REQUIRE and remain active.

Output goes to `output/`. The triangle file records a chart index, seed index and preorder word. A denotes acceptance, O exclusion, and a digit from 0 to 2 bisects the corresponding coordinate. For strip files compare the rows between the header and timing footer. X and Y bisect the first and second parameter, and + indicates acceptance. An unresolved box is a failure. The four strip files per precision correspond to the following tests.

| Data set | Normalization | Accepted per run |
| --- | --- | ---: |
| legacy | original on the recovered partition | 5222 |
| base | original on the fresh base partition | 766 |
| frontier | original extended to 0.917805520 | 287 |
| high | modified on [0.85, 0.99] | 1232 |

For the native two-scale run expect 15346, 4102, 4096 and 3584 leaves. The total is 27128 including 1932 touching D = 0. A separate exact threshold at the point of acceptance checks the four chart floors. Two short rejection messages at the end of the triangle log are required negative controls.

### Python and independent identities

The recorded environment used python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0. The shell commands assume that `python` resolves to Python 3 with these packages. Leave assertions enabled. Use Linux with the compiler and libraries above for the combined checks.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
bash reduce.sh
bash check-records.sh
(cd triangle && python -u replay.py)
```

The reduction script checks the operator and angular identities, quartic discriminant, both radial witnesses, every integer coefficient and the generation of the 33 mutation inputs and their witnesses. It regenerates the data tables in place and compares digests. The control script exercises refusal of optimized Python and rejects corrupted data and reversed root padding in a release build. Its deliberate failures appear in the log.

The records script reconstructs the six full trees and the 24 strip logs. It compares sanitizer partitions, checks the rational geometry and recomputes eight fields at all native accepted centers from the unconjugated pencil at 320 bits. These point checks diagnose transcription errors. The continuum claim uses the interval tests.

The serial driver checks the reference source digest, changes the working precision, uses a serial iterator, widens the divided-difference bracket to include the affine seed, and checks a strict 2758/10^9 threshold before decimal conversion. Expect 19020 accepted leaves at each precision. The short four-significant-digit progress display rounds up. Use the subsequent long minimum and the exact tests.

To check the rational spinor separately, run `cd triangle && python obstruction.py`. The 38 base-ten integers in `trial.txt` are ordered as the trial level, 19 first-component coefficients, then 18 second-component coefficients. Divide each by 10^14. No eigenvalue solver is needed for this check. The optional argument `make` replaces the file with a proposed trial and is excluded from verification.

The optional numerical experiments in `survey.py`, `current.py`, `compare.py`, `regression.py`, `search.py` and `joint.py` have no role in the sign proof. Floating-point survey results depend on the sampling law and truncation. For the comparison script build the triangle executable under the name `check` as in `verify.sh`.

For an optional reconstruction of the older dyadic partition, run in a fresh copy of `strip/`. The intermediate serialization files must be generated by these commands in the same trusted working directory.

```sh
set -e
for n in vm vp w2p w2m; do
  case "$n" in
    vm|vp) python polys.py "$n" ;;
    *) python polys2.py "$n" ;;
  esac
  python dump.py "$n"
done
python recover.py
python printed.py 850 1
python separate.py 850 1
python identities.py
```

### Lean

Use Lean 4.37.1, commit `6be762c4573d467cf3159beda61a8e74cc269a36`, with Mathlib at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Start in an environment where Lean can already import Mathlib and its built dependencies. For example, obtain LEAN_PATH from `lake env printenv LEAN_PATH` inside a matching built project. Use absolute paths.

```sh
cd lean
export LEAN_PATH="$PWD:$LEAN_PATH"
bash check.sh
```

The companion modules have the path prefix `Gap/` and namespaces `Gap.Axis`, `Gap.Bulk` and `Gap.Orbit`. The combined import therefore retains both bulk libraries. A name-by-name check covers 88 primary, 23 reference, 33 witness, 92 companion and six connecting statements. The only reported axioms are propext, Classical.choice and Quot.sound. The 69 negative tests are checked separately from the 242 positive declarations. The first 33 have formal counterexamples. A failed proof on its own does not assert falsity. The files in `formal/` containing errors document these intentional negative tests.

The formal scope is stated in the paper. In particular analytic closure, interpretation of the physical variables, interval coverage and spectral inclusion use arguments and calculations outside the Lean kernel.

### Printed evidence

The three files under `figures/` are standalone vector drawing sources for pdfLaTeX with TikZ and Palatino. The paper archive supplies their compiled PDFs. The manuscript builds with pdfLaTeX, BibTeX and three additional pdfLaTeX passes. The recorded builds used TeX Live 2022 and the Palatino and Pazo fonts.

`publication/numbers.log` identifies the checked PDF and summarizes the numerical transcription check. `publication/tokens.tsv` indexes numeric occurrences in Poppler 26.12.0 raw text, using one-based page, line within page and character column. A token is a run of decimal digits, with consecutive decimal components kept together. The sign is checked separately in the signed data rows. Superscripts sometimes concatenate with the base in plain text. The column of check categories describes the source or role of a numeral. Small algebraic coefficients and indices recur in many equations. Their presence does not constitute a formal check of the equation. Bibliographic and layout numbers are distinguished from quantitative claims.
