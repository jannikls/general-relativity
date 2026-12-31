# Uniform All-Azimuthal Transformed Morawetz Estimates Across the Full Subextremal Four-Dimensional Kerr–Newman Parameter Triangle

## Low Frequencies, Arbitrary Fixed Finite Bands, and High-Frequency Non-Trapping Regimes

Jannik Schilling · 31 December 2026

This supplement contains the numerical and formal evidence for the accompanying preprint. Section XI describes the interval tests, scope of formalization and independent checks. All norms are conditional on the transformed equation, spectral data and outgoing traces specified in Section I. In particular these files establish no map from physical sources or initial data into the transformed weighted spaces.

## How to read the evidence

| Material | Role |
| --- | --- |
| `numeric/cover.cpp` | Sections III and V. Five angular pencils and the repaired low-frequency enclosure in six radial slabs for three signs. |
| `numeric/old_trial.cpp` and `checks/widen.py` | Section VI. Trial polynomial, negative value and upper obstruction, and a separate widened replay for the lower bound. |
| `numeric/certify.cpp` | Sections VII to IX. Ten inequalities per closed box on the full and outer branches. |
| `numeric/tails.cpp` | Fourteen further comparisons for the analytic bounds at the transitions and in the exterior intervals. |
| `formal/low` and `formal/bands` | Local algebraic identities, order implications, exact tests of perturbed statements and witness calculations. |
| `checks` and `numeric/{coeff,direct}.py` | Independent calculations of the coefficients, currents, trial and auxiliary inequalities. |
| `figures` | Vector drawings and their build script. The submitted PDF figures belong to the separate typesetting archive. |
| `certificates` | Run records, full partitions, independent calculations, formal diagnostics and publication checks. |

The `.tree` files give preorder strings after sign, slab and seed. A split is `N`, acceptance is `A` and a strict exterior exclusion is `X`. The 142,693 tested nodes comprise 70,804 splits and 71,889 acceptances. The 67 other leaves are strictly outside. In a `.forest` row the first fields are branch and seed. The 16,384 full and 8,192 outer cells all pass without splitting. The ten comparisons per cell give 245,760 strict signs at each precision. Counts refer to one run, so repetition does not enlarge the cover.

The three default-run directories are `arm` (Darwin arm64) and `linux-a`, `linux-b` (two Linux x86-64 machines). They supply six matching partitions of each kind at 256 and 512 bits. The extra logs in `builds` record release and address/undefined-behavior sanitizer runs on both architectures. Each extra partition was compared byte for byte with its reference during the run. Only the six default copies are retained. The linked arithmetic libraries were supplied by the systems and were not rebuilt with instrumentation. Memory leak detection was disabled. Hexadecimal lower bounds are diagnostics. The sign decisions use Arb comparisons before conversion.

## Check the archived results

Start at the root of a fresh extraction. Use Bash, Python 3.12, mpmath, awk and standard GNU utilities. The scripts use explicit runtime checks, including under optimized Python. `verify.py` checks the six pairs of partitions, log bindings and margins, formal counts and ordered dependencies, and selected independent results. `regression.py` tests corrupt inputs in temporary copies. Neither launches a numerical proof replay.

```sh
set -eu
sha256sum -c SHA256SUMS
for level in 0 1 2
do
  PYTHONOPTIMIZE=$level python3 -B verify.py
  PYTHONOPTIMIZE=$level python3 -B regression.py
done
```

The corresponding outputs are in `certificates/verification`. Structural checks and digests can detect a change of data. Recompute the ball inequalities from source to reproduce their mathematical content.

## Recompute interval bounds

Use a fresh disposable extraction on a worker for each set of computations. Generated programs, test files and logs are written in the working tree. Use a C++17 compiler with POSIX threads, GNU C++ for the default and release builds, Clang with ASan and UBSan for the instrumented build, FLINT 3 with Arb headers, MPFR, GMP and `shasum`. The supplied runs used FLINT 3.0.1 and 3.6.0. Each parallel verifier uses two C++ threads and single-threaded FLINT. The replay script checks the rejection of a disallowed precision before testing both supported precisions.

```sh
set -eu
out="$PWD/recomputed"
mkdir "$out"
cp certificates/arm/256.forest "$out/reference.forest"
cp certificates/arm/256.tree "$out/reference.tree"
(cd numeric && bash replay.sh "$out" default release sanitize)
bash checks/extend.sh "$out" > "$out/extended.log"
```

Each mode writes four logs and both pairs of partitions. For a minimal replay pass only `default`. The widening script changes precisely the frequency endpoint and its occurrences in the reduction to $1/4+2^{-20}$. The upper endpoint comes from a trial vector in the angular form. It need not be an individual eigenfunction. The exact strict-sign ceiling is undetermined.

## Cross-checks and plots

For the additional checks use Linux with Python 3.12, NumPy with extended-precision long double, mpmath, SymPy 1.14 and python-flint 0.9.0. The independent enclosure also uses Arb. The following commands assume a fresh extraction with the same compiler dependencies.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out="$PWD/comparisons"
mkdir "$out"
bash checks/independent.sh "$out"
(cd numeric && python3 -B ../checks/profile.py)
cmp numeric/profile.tsv certificates/independent/profile.tsv
```

`angular.py` gives the 63 exact polynomial minor checks. `bulk.py` tests the current 2,394,795 times, including 478,959 stationary tests. `mixed.py` examines the two distant charts, including a deliberately modified diagnostic copy with the missing factor. `direct.py` compares 160 points with eight values each. `points.py` gives the second comparison, with a maximum scaled discrepancy below $2.394\times 10^{-58}$. Sampling tests the implemented formulas. Uniform positivity uses the analytic reductions and the closed interval covers.

Run `(cd figures && bash build.sh)` with pdfLaTeX, mathpazo, TikZ and Poppler to produce the three standalone vector files. The trial plot carries 129 samples of the trial formula. The lower panel is a normalized lower bound for the replacement energy, with a different scale. The coverage drawing locates the parameter region and reports the counts by family. Its contours do not represent individual interval boxes.

## Formal verification

Use Lean 4.37.1 and a prepared Lake project with compiled Mathlib at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf` and its dependencies. Set `MATHLIB_PROJECT` to the absolute project directory containing `.lake/packages/mathlib`. Use a fresh Linux extraction, Bash, GNU awk, sed, git, Python and elan. The two developments use separate working directories.

```sh
set -eu
export MATHLIB_PROJECT
for part in low bands
do
  (cd "formal/$part" && bash verify.sh && bash extra.sh)
done
```

The 105 and 128 named positive theorems use only `propext`, `Classical.choice` and `Quot.sound`. A positive module must pass completely. The negative modules intentionally generate errors at specified declarations. Empty successful compiler logs are retained. The 148 checks comprise 34 + 8 low rejections, 48 band rejections, 48 closed disproofs and 10 further rejections. An injected admission and a shortened suite are separate driver tests. The proof files do not formalize Arb, the continuum estimates as a whole, or the physical transformation.

## Publication record

With the companion manuscript PDF, Poppler 26.12.0 and a fresh extraction, run

```sh
pdftotext -raw /path/to/manuscript.pdf extracted.txt
python3 -B publication.py extracted.txt
```

The ledger in `certificates/publication/numbers.tsv` records every unsigned numerical token with one-based page and ordinal, zero-based Unicode character offset on that page, original spelling, interpretation and check category. Grouped thousands and decimals stay together. The ledger separates adjacent superscripts by consulting the printed baselines. Extraction versions can differ in whitespace and offsets. `publication.py` checks the exact extraction, coverage counts, interval roundings, selected signs and powers, diagnostics and the plotted trial coordinates. The publication check also compared equation ranges, reference metadata, analytic constants and indices against the source material, with a second PDF reader for per-page digit counts. Lexical agreement of a formula or index is a transcription check. It cannot certify an analytic inference.

The companion source bundle uses REVTeX 4.2, pdfLaTeX, BibTeX, mathpazo and the included bibliography style. Two independent extractions built with TeX Live 2022 yielded the same PDF bytes after pdfLaTeX, BibTeX and two further pdfLaTeX passes.

## AI Assistance Disclosure

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
