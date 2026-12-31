# Reproducing the results

Use the unpacked archive root as the working directory. Check its manifest before regenerating outputs. The root manifest covers all regular files except itself.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B checks/run.py
python3 -B checks/run.py --full
```

The Python checks need assertions enabled. The recorded environment uses Python 3.12, python-flint 0.9.0 with FLINT 3.6.0, SymPy 1.14.0, and Poppler 26.12.0. The full check also uses pdfLaTeX from TeX Live 2022 with TikZ and Palatino. It regenerates the headers, Python Ricci source and vector figures in a private temporary directory or in memory, and reruns the independent numerical controls. The default check verifies the recorded runs. Live recompilation and fresh full integrations are separate commands below. Changes in library, TeX, font or Poppler versions may change byte and layout comparisons.

The primary calculation used the earlier exploratory table, whose displayed digits are retained in [rounding.md](rounding.md), and the checksum manifest of the companion preprint. The subsequent independent comparison verified the three companion artifacts and consulted the manuscript and archived TeX as described in [PRIORITY.md](PRIORITY.md). It checked the displayed scattering values within half a last place. Individual interval endpoints cannot be recovered from rounded digits alone.

## Data paths and units

- `src/verify.py` compares all 408 archived case runs, checks pairwise ball overlaps, reconstructs the initial complex limits and compares the two regenerated CSV files in memory. `src/table_check.py` checks the 18 rounded fields. [NUMERICS.md](NUMERICS.md) defines the columns in the raw logs.
- The initial matrix spans three machines, two precisions, two builds and 34 cases with three finite frequencies each. The 1,224 evaluations share source code. `arm64` used Darwin, Apple Clang 21.0.0 and FLINT 3.6.0. The two x86-64 Linux systems `x86_a` and `x86_b` used Clang 18.1.3 and FLINT 3.0.1. The build variants used optimization or address and undefined-behavior sanitizers. System libraries were not rebuilt under sanitizers.
- The last two 512-bit sanitizer summaries on `x86_a` were incomplete. All individual cases ended successfully. The two exit-replay files contain the 34 clean rerun statuses and matching digests. Both verifiers require matching outputs on `x86_b` as well. The replay is excluded from the run count. The public run summaries retain compiler versions, numerical source digests and batch results. They omit machine names, setup paths and orchestration. The portable macOS build helper obtains the package prefix from Homebrew.
- `independent/scripts/compare.py` recomputes scattering predictions, checks the initial and refined outputs and verifies [the signed table](independent/independent-cases.csv) byte for byte. `independent/logs/independent-*` contains both precision runs of the inward solver. The `green-*` and `volume-*` logs contain 612 independent and 612 rebuilt finite integrals respectively. The former use the weak axial calculation and the independent nonaxisymmetric Ricci source. The latter use the C++ drivers on the smaller frequency grid. They are fresh optimized runs. No new sanitizer runs enter this comparison.
- The table uses the 512-bit arm64 values and gives the maximum discrepancy across all six system and precision combinations in the final column. The first 28 indices follow the axial and electromagnetic grid. The last six, named `odd0` to `odd5`, correspond to global indices 28 through 33, with ZZ denoting EE. Divide by the angular kernel for the first 28 and by the carrier for the last six. In `refinement.csv` the last two fields of the equal-parity rows are unscaled amplitudes. All discrepancies are absolute in the stated normalized units.
- `independent/scripts/endpoints.py` checks the divergence, the horizon metric and the angular moments. `finite_stress.py` and `mutations.py` in the same folder test the retained primitive and numerical sensitivity. In the first panel the weak axial integrand subtracts the derivative of the leading oscillatory primitive and restores its upper value. See Sec. X A of the article.

## Fresh numerical runs

Work in a disposable copy for commands that write outputs. Install Clang, FLINT 3, GMP and MPFR for C++. The drivers accept a bit precision and a zero-based case number. With no arguments they print the number of cases. This example evaluates the interference case and the first equal-parity case.

```sh
(
  cd src
  bash build.sh main release
  ./release 512 10
  bash build.sh odd_main release
  ./release 512 0
)
python3 -B src/compare.py
python3 -B src/break.py
python3 -B src/refine.py
python3 -B checks/volume.py --run > new-volume.log
```

Use the build variant `sanitize` and executable `./sanitize` for the instrumented build. The initial grid covers indices 0 through 27 for main and 0 through 5 for odd_main at 256 and 512 bits. The two generated headers can be recovered by redirecting the standard output of `src/angular.py` and `src/odd.py` to `angular.hpp` and `odd_generated.hpp`. The refined driver in `checks/volume.py` changes the output frequency scale and associated slope scale and prints extra digits. It checks all refined input digests before running.

```sh
(
  cd independent/scripts
  python3 -B ricci.py
  python3 -B waves.py > new-waves.log
  python3 -B finite.py 10 > one-case.log
  python3 -B batch.py > new-green.log
)
```

The last command runs the complete refined grid with three concurrent workers. Use `python3 -B finite.py` with no arguments for serial operation. The independent solver obtains its own scattering data and angular moments. Its finite integration uses the same boundary conditions and three-point model as the C++ calculation. The separate comparison script reads the retained record names in `independent/logs`. A single new run supplies only one of the three system records.

## Formal results

```sh
python3 -B lean/verify.py
python3 -B lean/verify.py --live
```

The first command reconstructs each changed file and checks the recorded source digest, compiler version, exit status, clean dependencies and location of proof failures. The second requires Lean 4.37.1 (commit `6be762c4573d467cf3159beda61a8e74cc269a36`) and compatible compiled Mathlib imports available on the Lean search path. It feeds the source through standard input. Each mutation changes one theorem statement and must generate an error in the corresponding declaration. The first two successful runs are the baselines. Deliberate failures in the remaining transcript are expected. No compiled dependencies are distributed.

## Article, figures and numeric ledgers

The submission archive contains all article sources, bibliography files and three vector figures. The build requires REVTeX 4.2, microtype, the standard Palatino and MathPazo font packages and the other TeX dependencies listed in the preamble. A minimal BasicTeX installation may lack font files even if it supplies the style file. During the two isolated rebuilds, each TeX environment was provisioned with the standard font packages. The [font digests](checks/tex-fonts.txt) identify the extra font files used by pdfTeX 1.40.24. No fonts need to be added to the submission on a full TeX Live installation. In a clean directory unpack it and run `pdflatex -no-shell-escape manuscript.tex`, `bibtex manuscript`, then repeat pdfLaTeX until stable. The same source files are under `article` here. Copy the three figure PDFs into an `article/figures` subdirectory of a working copy for a standalone build. The article uses a fixed date and suppresses variable PDF IDs and timestamps. Byte comparisons refer to the recorded toolchain.

```sh
python3 -B figures/build.py regenerated-figures
python3 -B checks/tables.py regenerated-tables
python3 -B checks/pdf_tokens.py
```

The numeric comparison uses `pdftotext -raw`. [Raw occurrences](raw-numbers.tsv) give page, line, column and nearby text. The [normalized ledger](numbers.tsv) joins explicit thousands groups and splits the attached powers of ten in figure ticks and discrepancy headers. The checker expands TeX inputs and number macros, resolves references and citations from the exported labels and counts the generated equation, section, page, figure and statement numbers. It checks the complete multiset with multiplicities, the ordered signed entries of all four regenerated tables, reported rounding and upper comparisons, and the zero-image inventory. [Origins](origins.tsv) records source classes by value. Common integers can belong to several classes. This check covers transcription and provenance. It does not independently prove every equation or the scientific claims of cited works.
