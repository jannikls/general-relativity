# Coupled horizon flux and angular barriers in near-extremal Kerr–Newman spacetime

**Jannik Schilling · Verification supplement · 1 January 2027**

This supplement checks the matched first variation, endpoint tests, angular comparison and specified finite systems. The physical matching and balance laws are hypotheses. Uniform physical remainder closure and all-charge conservation in the infinite system remain open.

## Reproduce the release

Use Bash in the unpacked directory. Put the virtual environment outside that directory. The reference numerical run used CPython 3.12.15, python-flint 0.9.0 with FLINT 3.6.0, SymPy 1.14.0, mpmath 1.3.0 and Apple clang 21 on arm64. Use unoptimized Python. An optimization request disables assertions, so each Python entry point refuses both `-O` and `-OO`.

```sh
python3.12 -m venv ../kn-env
source ../kn-env/bin/activate
python3 -m pip install -r requirements.txt
bash run.sh check
bash run.sh guards
bash run.sh transcripts
```

* `check` verifies the file manifest, both fixed data collections, cross-run agreement, interval tests and the numerical calculations behind the displayed values. The hash list covers every other file in the distribution. Check the outer ZIP digest against the release manifest before relying on it.
* `guards` tests 36 entry points in both optimization modes, a convergent and a deliberately failed secant, then 25 adverse changes in three modes on temporary copies. Normal execution must reject the changed data or mathematics. In optimized execution the interpreter guard must fire. The recorded 75 rejections cover these specific changes.
* `transcripts` checks the proof registers, captured dependencies, generated edits and source spans against the saved diagnostics. It uses no compiler. `proofs` below performs an independent compilation.

Use separate, newly extracted copies for each live rebuild. Numerical runs overwrite `results/` and compilation writes objects and logs in the two proof directories. The fixed digests refer to the distributed files.

## Calculations

```sh
bash run.sh numerical
```

A C++17 compiler available as `c++`, POSIX threads, Bash and standard Unix utilities are required. The driver uses one FLINT thread and up to two C++ workers. It runs the following groups in sequence. Each also runs separately with `bash numerical.sh GROUP`.

| Group | Quantities and checks |
| --- | --- |
| `bounds` | Independent rational fold, bisection and independent scalar bounds, directed coefficients, connection, direct quadrature, thermal and mass checks, form pivots and barrier cells |
| `flux` | Reorthogonalized QR, alternative basis and meshes, endpoint scan, edge residuals, axis sensitivity |
| `series` | Full adjoint paths at 256 and 512 bits, changed paths, independent coefficient defects, old series diagnostic and finite angular sweeps |
| `extended` | Additional precision, cutoff and connection experiments |

Run `python3 compare.py` after a complete sweep. The tests include overlap of the three balls in each transmission row, the relation between the two traces and their discrepancy, path and precision coverage, quantitative tail checks, QR tolerances and the tightened bounds 0.142, 0.275 and 0.922. The two exterior bounds are losses before phase subtraction. The third is a vertical phase ratio. The stored transfer programs `tower/src/validated.py` and `tower/src/infinity.py` are complete executable recurrences. Their shell wrappers require no source rewriting.

`results/` contains 31 numerical reports. `flux/evidence/` and `tower/evidence/` retain fixed comparison data, including earlier runs on arm64 and two Linux environments, compiler-sensitive diagnostics and failed controls. Platform labels distinguish datasets. Older box reports retain the historical target label 0.930. The new computations and comparison check the sharper target 0.922. Numerical metadata such as timings may vary. The two `src/verify.py` programs bind their selected fixed inputs by digest. Do not replace these inputs with live output. The archived flux summary can be regenerated with `(cd flux/evidence && python3 ../src/summarize.py)`.

The C++ sums are floating-point diagnostics. Long-double behavior varies by architecture. Very small axis values, unstable uncapped series starts and the older nonorthogonal route are especially sensitive. `quantities.py` targets the released precision and layout. Its digit comparisons are stricter than the portability tolerances in `compare.py`. Ball arithmetic certifies the enclosed finite expressions with the analytic error allowances specified in the text. A midpoint reset discards the previous radius. An undefined quotient can be printed as `NA`.

## Formal calculations

The live run used Lean 4.37.1 at `6be762c4573d467cf3159beda61a8e74cc269a36` and Mathlib at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Install the matching toolchain with elan and prepare Mathlib and its pinned dependencies outside this tree. For a fresh dependency checkout run

```sh
elan toolchain install leanprover/lean4:v4.37.1
git clone https://github.com/leanprover-community/mathlib4.git ../kn-mathlib
export MATHLIB="$(cd ../kn-mathlib && pwd)"
(cd "$MATHLIB" && git checkout 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf && lake exe cache get)
bash run.sh proofs
```

A built checkout works directly. Alternatively set `LIBRARIES` to the colon-separated absolute Lean library directories for Mathlib and its dependencies. The driver sets the toolchain and uses two Lean jobs. It builds `flux/lean` and `tower/lean` separately. Keep the two sets of helper modules separate. The driver requires successful controls and deliberate compilation failure of both edited modules. `formal.py live` then validates each rejection against its designated source lines. Linter warnings in the positive logs and error diagnostics in the negative logs are retained.

The 152 and 167 qualified declarations have only `propext`, `Classical.choice` and `Quot.sound` as reported axioms. All 117 unchanged controls compiled and all 117 paired changes failed. `Joint.lean` compares the 319 elaborated types after dropping outer metadata. `KNRem.sq_shift` and `EnvBarrier.sq_up` coincide, giving 318 expression-distinct statements. Four bridge identities are outside that count. These checks cover algebraic and abstract Hilbert-space components. The physical prescription, operator assembly and analytic tail derivations are given in the paper.

## Printed quantities and figures

With the released PDF and the extracted paper sources in sibling locations, run

```sh
bash run.sh paper ../manuscript.pdf ../paper
```

The layout check uses Poppler 26.12.0. A file ending in `.txt` produced by `pdftotext -layout` can replace the PDF argument. Other Poppler versions may change character positions or split superscripts differently. The program regenerates the three TikZ inputs and compares each byte with the paper source.

`receipts/numbers.tsv` records all 2,360 extracted numerical tokens by page, line and column. The program reproduces the inventory, checks 156 signed values or grouped displays against the computational records, and matches all 44 arXiv identifiers. The inventory distinguishes computed outputs, parameters, formula indices, plot scales, pagination and bibliography. Minus signs and grouping are tested in the display comparisons. Exponents can share a token with their base in extracted text. The inventory checks transcription. Analytic arguments require reading the derivations.

`receipts/` also contains the build hashes, archive comparisons, guard and adverse-test reports. `proofs/` contains the compilation, axiom, control, edit and joint-import records.
