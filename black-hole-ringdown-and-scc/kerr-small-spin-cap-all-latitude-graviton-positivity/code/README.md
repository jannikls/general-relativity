# Conditional optical graviton flux on the small-spin Kerr cap

Jannik Schilling · 31 December 2026

This supplement accompanies the two-helicity optical-shear calculation on four-dimensional Kerr. In mass units the result is

    a^3 (a^2 + cos^2 θ)^(3/2) C_grav(a,θ) ≥ 0.0039
    0 < a ≤ 10^(-8),  0 ≤ θ ≤ π.

The state, symmetric comparison subtraction, limiting prescription, signed gain, exterior transmission, analytic estimates and computational enclosure semantics are hypotheses. See the accompanying manuscript, especially Sections II and XVII. The formal implication takes the continuous estimates as premises. The estimate excludes zero spin and asserts no nonlinear consequence.

## Start with the evidence

Read COVER_TABLE.md for all 84 rows and six outer balances. In data/rows.csv the endpoints are thousandths of ξ on direct rows and of 1/√ξ on the others. The six columns ending in _14 are integers in units of 10^(-14). The formal target, charge and weighted lower integer use units of 10^(-10). The target comes from a six-place downward truncation of the first build. Use the direct weight at the left endpoint after charging. The middle and far charges already include the common reserve. The first far interval is used only through ξ = 10^6. The outer calculation includes the pole.

The raw subtraction in the weakest outer record is 562923009089 in the first scale. The proof uses 0.0056 and then charges 0.000003. In the last middle cell the lower ξ endpoint is 10000/2809. The Python exterior estimate uses 3.55998 throughout, including the switch calculation, so the entire row ending at 0.53 is covered. The C++ exterior diagnostic and the earlier exterior records used 3.56. Use the full-domain Python check for the translated interpretation.

Run commands from the top of an unpacked copy. Check integrity before creating any new files. On systems with GNU coreutils the equivalent command is sha256sum -c SHA256SUMS.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B scripts/checklean.py
python3 -B scripts/report.py
python3 -B scripts/rates.py
```

These three scripts use the Python standard library. The report writes to result/ and checks the regenerated row and product tables and the human-readable cover. It compares all six numerical records with the literal Lean inputs. The rate check hashes the raw text files and the 540 restricted rate lines per build. Use normal Python with assertions enabled. The checkers refuse -O, -OO and optimized environments.

For the revised exterior calculation and the independent analytic checks, use Python 3 with python-flint.

```sh
python3 -B scripts/exterior.py 256
python3 -B scripts/exterior.py 512
python3 -B checks/analysis.py
```

The exterior ceilings for middle and far are 0.001176387 and 0.001832032. The independent analytic program also evaluates the exact trigonometric potential with series arithmetic at a root of the matched quadratic. Its reinforced allowance fails by a ratio greater than 1.00051. That comparison is deliberately excluded from the lower-bound calculation.

## Formal calculation

Use Lean 4.37.1 and a compatible prebuilt Mathlib. The logs give the exact Lean compiler commit. Set LEAN_BIN to the absolute path of the compiler, or use lean on PATH. Set LEAN_PATH to the colon-separated absolute import directories, including Mathlib and its dependencies. The driver needs Bash and sha256sum. It copies source to a new directory and uses two jobs. Run it in an environment with these dependencies already installed.

```sh
bash scripts/prove.sh proof-output
```

The driver accepts the positive modules with warnings as errors. It requires proof diagnostics from Reject, LedgerNegative and AssertValid, with exit status one. To bind a fresh execution to the complete comparison, work in a disposable copy and run

```sh
for f in logs/kernel/*.log; do cp "proof-output/${f##*/}" "$f"; done
python3 -B scripts/checklean.py
python3 -B scripts/report.py
```

The inventories Axioms and PrintRuns cover 182 and 15 declarations. Controls are excluded. The 56 statement changes have an unchanged proof body within each listed span. The other six supplied pairs test ledger boundaries. Independent and AssertValid give six more pairs. The expected count is 68 pairs. The two extra diagnostics in Reject do not increase that count.

Assembly proves the finite cover and the rescaling. Bridge checks exact row positions and floors, the four-loss subtraction and a rounding discrepancy of at most five raw units. Runs proves the six concrete validity statements. Runs.all_latitudes_of_run requires Bridge.Interpretation for the selected run. The kernel does not parse the CSV, run the numerical solvers or establish the physical assumptions.

## Generating new numerical products

Use an empty destination on each numerical system. Copy only src/, src2/, baseline/, scripts/ and emit.hpp as build inputs. The driver creates all numerical products within the new directory. Its two-worker C++17 programs use standard threads. The three public labels identify the following configurations.

| Label | Platform | Arithmetic |
|---|---|---|
| alphaBox | Darwin arm64, Apple Clang 21 | FLINT 3.6.0 |
| betaBox | Linux x86-64, GCC 13 | FLINT 3.0.1 |
| gammaBox | Linux x86-64, GCC 13 | FLINT 3.0.1 |

Use FLINT with Arb, MPFR and GMP, a 64-bit long and a Python interpreter with python-flint. PYTHON can name the interpreter. The Linux profiles apply a 1300000 KiB address-space limit. Run the stages sequentially. The arithmetic requires substantial time and working space. The following example is for the third configuration. Choose a separate fresh directory and the matching profile on each system.

```sh
bash scripts/recompute.sh gammaBox products
python3 -B scripts/compare.py gammaBox products
```

The first invocation builds both precisions from source. The second runs after generation and needs the published evidence for the selected system. It requires exact agreement of product digests, rows and outer balances, as well as numerical tests. Different software versions may change rounded products. Investigate such a mismatch before reusing the formal targets. Do not initialize a build with rate arrays, grids or angular data from any other calculation.

The limiting angular calculation uses baseline/fresh. For the finite calculation, alphaBox uses the uncached baseline/src2 files and the other configurations use the cached row implementation. The outer call uses the full disk estimate. A positive process status check alone is inadequate. The small-momentum and outer programs can print FAIL and return zero. Require 20 distinct passing records, all 320 larger-momentum inequalities, the outer pass marker and the directed ledger tests. Run the report on the published records as well.

## Separate calculations

The separate quadratures use the system's own fresh 256-bit products. For example, after the Linux build above, from a copy with checks/ available, use

```sh
g++ -std=c++17 -O3 -ffp-contract=off -pthread checks/enclosed.cpp -o products/enclosed -lmpfr -lgmp
(cd products && ./enclosed)
python3 -B checks/polar.py products
g++ -std=c++17 -O3 -pthread -Isrc2 -I. -DJJ=4 -DFINITE checks/refine.cpp -o products/refine -lflint -lmpfr -lgmp
(cd products && ./refine 256 2)
g++ -std=c++17 -O3 -pthread checks/independent.cpp -o products/independent -lflint -lmpfr -lgmp
g++ -std=c++17 -O3 -pthread checks/tensor.cpp -o products/tensor -lflint -lmpfr -lgmp
products/independent
products/tensor
```

The directed inner calculation and polar check use independent cell logic. The refinement uses the numerical cell routine with another integration driver. The independent propagation programs do not use stored numerical products. For the release and targeted sanitizer checks, copy src, src2, emit.hpp and checks/builds.sh into a separate clean tree with no products or logs. Run bash checks/builds.sh gammaBox on Linux or use alphaBox with the matching Darwin environment. It deliberately tests two invalid inputs per configuration. Leak detection was disabled. The reports distinguish these tests from full numerical builds.

## Record provenance

The historical calculations and a second campaign independently generated the six product sets. Reproduction means equality with the corresponding recorded build. Raw rows can differ by up to 3350 units between builds. The large intermediate binary grids are regenerated from source. data/products.csv gives five hashes per build. The text rate arrays are logs/<system>/out/ratesK256 and ratesK512. The 132 rows in ρ and 88 columns in scaled frequency are serialized in row-major order, with integer scale 10000. The jump subdirectories contain restricted calculations.

The original/ subdirectories retain numerical input digests at computation time. Public copies use neutral system and module names, descriptive output labels, portable launchers and edited comments. The out/ input manifests refer to these distributed files, with the appropriate baseline substituted. The product digests and all numerical readings are unchanged. Stage summaries retain only computation and completion records. The original source-to-record comparison ran before the public renaming. The public Lean logs were produced by compiling the distributed modules again. The public numerical checkers were tested against the distributed evidence. The six full numerical builds, their independent replay and the sanitizer exercises predate public packaging.

The checks directory under logs contains measurements from the separate implementations, the source replay comparison, and the verification results. The validation record includes deliberate corruptions and optimized Python refusal. The public-validation record includes the two exterior precisions, the matching calculation, comparison checks and numerical source syntax tests. Only the final independent calculations are used. The recorded command output is evidence of execution, not a proof of the correctness of a numerical library.

## Printed numbers and figures

Run the following with the accompanying PDF. The numeric transcript uses Poppler 26.12.0 raw extraction. Other versions can change line boundaries, glyph order or the way superscripts attach to bases.

```sh
pdftotext -raw manuscript.pdf printed.txt
python3 -B scripts/printcheck.py printed.txt
```

data/numeric.csv records every digit-bearing numeric token by page and line, including reference numbers, indices and labels. Its comparison field identifies the supporting record family or the interpretation of a joined power. Decimal points and version components are retained. Thousands separators in counts are normalized. Unary signs and operators are separate from the numeric tokens. Mathematical signs and exponents require the typeset context. The initial comparison used the analytic estimates, measurement tables, separate calculations and bibliographic records. The script rechecks the transcript and independently tests the numerical tables including directions of rounding. Token agreement alone cannot verify a formula.

The figures directory contains the three vector drawing sources with the plotted coordinates. Compile each with pdfLaTeX and TikZ using Palatino and Pazo fonts. The first profile in the budgets figure uses the 256-bit alphaBox radial upper endpoints. Its second profile reverses the translated rows to order them spatially. The coordinate lists are for plotting only. The paper source contains the resulting vector PDFs.

The paper may be rebuilt from the accompanying source archive with pdfLaTeX, BibTeX and three more passes of pdfLaTeX on manuscript.tex, using BibTeX on the base name manuscript. The supplied bibliography style links titles to the relevant articles. The source bundle includes the generated bibliography.

