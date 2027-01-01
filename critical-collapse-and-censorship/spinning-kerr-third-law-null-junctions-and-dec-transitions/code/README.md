# Null junctions and the third law for spinning Kerr black holes in four dimensions

Jannik Schilling • Code and certificates • 1 January 2027

This archive accompanies the preprint. The two vacuum metrics in the stationary junction are matched locally. Its density is negative with the extremal region to the future. The smooth characteristic construction has strict dominant energy on the open sheet and zero stress at its ends. There is no certified uniform transverse neighborhood through the switches or global spacetime evolution.

## Checking the recorded evidence

Work at the root of a fresh extraction. Use an ordinary Python interpreter with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B src/verify.py
```

On systems with shasum, use `shasum -a 256 -c SHA256SUMS`. The internal manifest covers every regular member except itself. The verifier checks the recorded outputs, including signed witnesses, printed interval bounds, strip data, theorem names and failure locations. It does not rerun the proofs or authenticate a replacement manifest. The distribution includes an external digest for the entire ZIP.

## Live replay

Use separate disposable extractions for the following commands. The tests generate files and the Python controls temporarily replace individual records to test digest checking. Keep the distributed evidence intact for comparison. An early successful line does not establish completion. Check the process exit and the entire output. No exploratory optimizer is needed.

### Exact tensor and profile calculations

The recorded environment was Python 3.12.3 and SymPy 1.14.0. In an isolated environment with the dependencies in `requirements.txt`, run

```sh
sh tests/symbolic.sh
python3 -B tests/refusals.py
```

The first command writes the seven calculation logs in `evidence`. The second checks six clean controls, 18 corrupted executions, 12 refusals of optimized execution on clean inputs, both sign reversals and three altered logs. Run the latter on a pristine copy if the symbolic output format differs across versions. The five primary calculations and the public evidence verifier reject optimized Python.

| Program | Check |
|---|---|
| `src/kerr.py` | Metric inverse, conformal Killing–Yano equation, coframe curvature, signed tidal phase |
| `src/junction.py` | Graph, shift, gradient jump, separation and horizon identities |
| `src/stress.py` | Independent expansion traces and exact radical jump |
| `src/constraints.py` | Gaussian null metric derivatives and extremal horizon data |
| `src/profile.py` | Both polynomial reductions, latitude derivative, cancellations and affine length |
| `tests/geometry.py` | Coordinate curvature at the two points, transformed cuts and a non-diagonal metric jet |
| `tests/stress-general.py` | Symbolic current, density and conservation along the graph |

### Interval arithmetic

Use a C++17 compiler with standard threads and FLINT including Arb headers. The recorded run used Apple clang 21 and FLINT 3.6.0. Set CXX, CPPFLAGS and LDFLAGS if needed for your installation. The numerical driver uses at most four workers and serial FLINT. No OpenMP is used.

```sh
(cd src && WORKERS=4 sh run-arb.sh)
sh tests/interval.sh
```

The arguments to the built executable are precision, latitude strips, time cells and workers, in that order. Require 256 and 512 bits with 512 by 2048 cells in each family. Compare both headers and all six result lines against `evidence/arb.txt`. The expected REJECT line is a certified negative reserve for the comparison data at mass one half. A resolved witness contributes to success of the full verifier. The negative controls alter focusing and the reserve, and test integer parsing with and without NDEBUG. Their expected failure statuses are recorded in `evidence/interval-controls.txt`.

The exterior bound drops a nonnegative initial contribution and uses a common lower bound for the final boost. This proves positivity for every initial mass in the stated interval. The strip endpoint records in `evidence/columns.txt` use the same interval routine in a separate serial run. To regenerate the data and the third vector figure, run

```sh
"${CXX:-c++}" -std=c++17 -O3 -pthread ${CPPFLAGS:-} tests/columns.cpp ${LDFLAGS:-} -lflint -o columns
./columns > evidence/columns.txt
python3 -B tests/figure.py > strips.tex
```

### Lean

Use Lean 4.37.1, commit `6be762c4573d467cf3159beda61a8e74cc269a36`, and a Lake project with Mathlib at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The recorded verification used an installed dependency build. To provision a compatible dependency project, use the toolchain recorded in `lean/lean-toolchain`, declare mathlib as a Git dependency at that revision, and build it or retrieve its matching cache. Set GR_LIB to the absolute path of the project containing the built `.lake/packages/mathlib` tree and the other dependency packages. In a separate fresh extraction run

```sh
cd lean
sh check.sh
sh controls.sh
```

The first script compiles Shell, Flux and Patch, prints all axiom dependencies and checks the negative batch. The second independently generates the 90 names, verifies uniqueness and axiom lists, compiles all restored statements and runs each of 24 mutations separately. Compare the output with `evidence/lean.txt` and `evidence/controls.txt`. The first line of the former is the dependency revision. Detailed expected diagnostics are in `negative.txt` and `isolated.txt` under `evidence`. Only the three positive modules contribute to the theorem count. Algebra and selected analytic lemmas are formalized. Geometric reductions, differential equations, interval inclusion arithmetic and compiler behavior are outside that count.

### Printed numbers

The paper archive supplies the source and all three TikZ figures. With the paper compiled, run `pdftotext -raw manuscript.pdf raw` in its build directory, leave the generated auxiliary and bibliography files there, and run from this package

```sh
python3 -B tests/printed.py "$PAPER_BUILD"
```

Set PAPER_BUILD to that directory. The receipt in `evidence/printed.txt` records source and PDF hashes, checks by section, figure, table and bibliography entry, and the complete ordered page inventories. Tokens are runs of digits, including decimal points between digits. The check accounts for raised indices, integration limits, equation numbering, labels, citation compression, page numbers and TeX fraction syntax. The extraction of ten to the sixth power as a joined token is handled explicitly. The exact point values and rational estimates are recomputed, and the quantitative bounds are checked against the interval balls. A source comparison checks transcription and numbering. The derivations of the equations retain their separate mathematical proof obligations. The extractor version and two independent build records appear in `evidence/rebuild.txt`.

## Disclosure

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
