# Area law, mass gap and electric flux in four-dimensional Wilson lattice gauge theory

Jannik Schilling • Companion code, data and certificates • 31 December 2026

The paper uses normalized Haar measure and one factor exp(β Re Tr Uₚ / N) per positive plaquette at lattice spacing one. Both infinite-volume conclusions concern the limit of periodic boxes as their minimum side tends to infinity.

| Group | Closed coupling interval | Gap floor | Fundamental tension floor | Strict contraction, all integers L ≥ 2 |
|---|---|---|---|---|
| SU(2) | [0, 1.025049] | 0.006 | 0.000000551358 | 0 < β ≤ 0.610 |
| SU(3) | [0, 2.409227] | 0.006 | 0.000001129314 | 0 < β ≤ 0.507 |

The last column concerns z(2L) < 0.80 z(L) on cubes, summing nonzero electric sectors for a single cut. Both fractions vanish at zero. The contraction is open on the additional part of each closed interval. A small fraction leaves the neutral excited spectrum uncontrolled. The four first-doubling scans are descriptive Monte Carlo measurements. The unanimity boundary for U(1) moves with the sample, and five-dimensional SU(2) shows strong start dependence.

The conclusions require the analytic estimates, the completeness and normalization of the recoupling inputs, and the error models in the paper and the scope notes. Lean verifies selected conditional implications and finite integer tests. The results make no claim of a continuum construction, a Millennium Prize solution, uniqueness for arbitrary boundary conditions, a complex convergence radius or world priority.

## Reading the evidence

* [A](A/README.md) contains the two-step recoupling calculation. Read the [two-color](A/RECOUPLING_RECORD_SU2.md) and [three-color](A/RECOUPLING_RECORD_SU3.md) notes alongside [the hypotheses](A/SCOPE.md). Each triple in [the added cells](A/lean/Extra.lean) gives left and right endpoints in millionths and a ceiling in trillionths. A failed next interval is a failure of that upper estimate.
* [B](B/README.md) contains the [all-size comparison](B/ALL_L_MONOTONICITY.md), earlier cells, propagation and [scan design](B/CROSSOVER_4THEORY.md). See the [limits of formal coverage](B/SCOPE.md). The maximum over the **new** SU(3) cells is 0.054299865669. The preceding cover in B reaches 0.054299875121. Both values are below 0.0543.
* [Earlier calculations](prefix/) include two integer grids, [layer estimates](prefix/SU2.md) and [vertex inequalities](prefix/Vertices.md). These are selected dependencies. The archives for the six earlier calculations are separate.
* [Evidence](evidence/) contains the comparison files. The cell runs used three machines at 256 and 512 bits on common node inputs. The 305 and 72 new intervals agree throughout. The older layer and vertex checks are retained as recorded experiments. A new run of the inherited data analysis tests consistency with the same physical and numerical inputs.
* [Numerical controls](evidence/controls.txt) include the deliberately altered first scan difference. The summary verifier recomputes every field and the diagnostics regroup the raw rows. Other controls remove or duplicate a manifest entry or disable assertions. Errors in these controls and in the intentionally altered Lean file are expected.

## Portable checks

Use a fresh extraction. From its root, with Python 3.12 and NumPy installed, run

~~~sh
shasum -a 256 -c SHA256SUMS
(cd A && python3 -B verify.py)
(cd B && python3 -B verify.py)
python3 -B checks/declarations.py
python3 -B checks/scans.py
python3 -B checks/manifests.py
~~~

Both component verifiers require their own intact manifest by default. Keep assertions enabled and use the -B flag to avoid adding bytecode to sealed directories. The optional sibling-file mode in the historical instructions requires external trees. The standard checks work from this archive alone.

The scan check reintegrates 10,560 primary chains and 5,280 shorter chains. The first run has a complete [summary](B/data/scan.summary). The second has a raw table after the marker “RAW rows” in [the comparison log](evidence/scan.log). Each run covers 113 report points. The comparison checks the stored selected means, errors, start splits, sign boundaries and integration sensitivity. The raw sample for the second run already existed when this release was assembled.

In a **disposable copy** run the following to change and reseal nine test cases in turn. The script restores the files in a finally block.

~~~sh
python3 -B checks/changes.py
shasum -a 256 -c SHA256SUMS
~~~

## Recomputing enclosures and checking formal statements

Use separate disposable trees for each build. The numerical driver uses Linux, bash, clang++ with C++20, GNU time, FLINT 3 with Arb, MPFR, GMP and gmpxx development libraries. It compiles serially with floating-point contraction disabled. It compares the new rows to the deposits and tests overlarge trial endpoints. The separate Python programs use python-flint 0.9.0. Their implementations include a second schedule, independent character and chamber calculations and the seven explicit area updates.

~~~sh
bash -eu checks/replay.sh
for bits in 256 512
do
  for job in independent pressure activation disks lift
  do
    python3 -B "checks/$job.py" "$bits"
  done
done
~~~

The historical runners inside A and B record a specific distributed setup. Labels nodeA, nodeB and nodeC distinguish numerical machines. The proof machine is labeled leanhost. These labels are aliases, and the historical scripts assume a corresponding configuration. The portable commands above require no SSH connection. The C++ simulation and its recorded worker count describe an earlier data collection run. Reintegrating the samples requires no simulation.

For the proof check use Lean 4.37.1 with the corresponding prebuilt Mathlib dependencies. Set MATHLIB_PACKAGES to the absolute path of the dependency packages directory containing mathlib and its peer packages. From a new working copy run

~~~sh
bash -eu checks/proofs.sh > evidence/live.log 2>&1
python3 -B checks/declarations.py
~~~

The second command checks the source hashes, axiom reports, original theorem bodies, positive controls and error line ranges in the modified file. The totals 106 + 104 = 210 count declarations by package, including 92 shared short names, hence 118 distinct short names. The 49 negative controls measure sensitivity to particular changes. They do not prove that each altered theorem is false.

## Typesetting and numerical displays

The separate source archive includes the generated bibliography and three vector figures. With TeX Live 2022, pdfTeX 1.40.24, BibTeX 0.99d, REVTeX 4.2, Palatino and mathpazo installed, unpack the source archive in a separate directory and run

~~~sh
export SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdftotext -raw manuscript.pdf read.txt
~~~

Two independent clean extractions produced the same PDF bytes on the release toolchain. Different fonts, format builds or extraction versions can change bytes or token positions. To regenerate the figures with TikZ and pdfLaTeX, run **python3 -B checks/figures.py** at this archive's root. The program writes to a new figures directory.

Set PAPER to the path of the extracted paper and run from this archive's root

~~~sh
python3 -B checks/displays.py "$PAPER/read.txt" "$PAPER/manuscript.tex" "$PAPER/manuscript.bbl" > checked.tsv
cmp checked.tsv evidence/numbers.tsv
~~~

[The token ledger](evidence/numbers.tsv) uses Poppler 26.12.0 raw text, one-based page, line and character column, and maximal digit strings joined by internal decimal points. There are 2,669 occurrences and 504 distinct spellings. Signs and exponents are also checked in the numerical table comparisons. Adjacent superscripts can be joined in raw extraction. The script tests displayed estimates against integer ceilings, interval outputs, derived bounds and sample statistics. Formula indices, plot labels, numbering and publication metadata are checked against the source, figure program and bibliography. The last column gives a matching source or structural role. Repeated digits can serve several roles. Full coverage means an inventory of the printed digits, with separate semantic checks on quantitative claims. This check cannot establish a mathematical premise or the correctness of a cited work.

## Provenance

[Source checks](evidence/sources.log) list the original digests under normalized path labels, with 268 primary and 1,053 earlier entries. [Inventory totals](evidence/inventory.txt) also include the two direct dependency lists of 57 and 46 entries. The counts measure manifest entries and can include shared files. The two primary packages were revised together in isolated copies. Revisions include the ten-millionth probe width, whole-cell coverage tests, numerical guards, stronger manifest handling, regeneration of the scan summary and corrections to attribution and scope.

[File correspondence](evidence/files.tsv) maps the 268 revised inputs to their public bytes. Public preparation normalizes machine and path names, updates documentation and local references, makes the Lean dependency root configurable and restricts each verifier to the public file set. Digest references for public source paths are consistent with that translation. Original job metadata should be read as a record of the computation, with identifiers normalized. The manifest in each component authenticates its own current files relative to the listed digests. The root manifest covers both component manifests and all supporting files.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
