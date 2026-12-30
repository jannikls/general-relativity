# Regularity and analytic crossing in the smoothed f(R) flow

Jannik Schilling

This package accompanies the study of the stationary full-flow equation (3.24) of [Demmel, Saueressig and Zanusso](https://doi.org/10.1007/JHEP08(2015)113) with their coefficients (3.22) and (3.23). It uses the variables h = π²φ, p = h′ and q = h″. The analytic proofs of the enclosure tests are in the paper. All computational inputs are here. The numerical continuation beyond nine carries no interval guarantee.

## Start here

Use a fresh extraction. Python 3.12 and SymPy 1.14 suffice for the offline check. Avoid optimized Python since some tests use assertions. The inventory includes every file except the manifest itself. Write additional output outside the extracted tree.

~~~sh
python3 -B verify_all.py
~~~

This checks the file inventory, both exact derivations, numerical records, all 24 fixed-slope matches, the two mesh calculations, signs at four offset brackets, pole and endpoint arithmetic, the Lean receipt, the sampling tables and the citation inventory. Fifteen edited results are tested after the file hash stage. Five edits change a field simultaneously at both precisions. The tests include both middle entries, the smaller resonant radius, the isolated origin pair, the movable slope and the middle exponent. An offline pass checks the supplied evidence without compiling Lean or reintegrating the flow.

For fresh interval calculations install a C++17 compiler and the development libraries FLINT 3 with Arb and Acb, MPFR and GMP. The driver accepts CXX and CXXFLAGS. It builds in a temporary directory, runs every primary and independent program at 256 and 512 bits and deletes the build. The second command selects sanitizer instrumentation and requires a compiler that supports it. These runs may take many minutes.

~~~sh
python3 -B verify_all.py --live
python3 -B verify_all.py --sanitized
~~~

## Reading the evidence

* The src directory contains the first solver. The table and checks programs bound the original box and the center on different meshes. The cross and paths programs verify the joint match and real trace signs. The map, landmarks, pairs and critical programs give fixed-slope examples and the local resonance strip. The algebra, barrier and sensitivity programs supply additional tests. The two map partitions are concatenated in increasing partition order. The inputs in src are part of the proof data.
* The independent directory contains a second implementation. Its main program takes the precision and the mode all, points, box, joint or strip. The rectangle computation uses 5184 closed tiles. The continuation to nine is in right.hpp. The additional offsets program uses transport on entire short height intervals and tests the two signs at their ends. It also checks the leading frozen-residue coefficient at the analytic height. The three second-solver transcripts include both precisions. Tiny last-place widths can depend on the platform.
* The primary records are stored once per precision. The matrix lists the common transcripts for optimized and instrumented runs on two Linux x86-64 systems and one macOS arm64 system. Hashes refer to the distributed sources and normalized records. Comments, one reference-row label and platform identifiers were standardized for publication. The interval computations are unchanged. The live option reruns the published sources on the reader's machine. The manifest authenticates nothing beyond consistency with the distributed inventory.
* The records/matches.csv table gives all certified fixed-slope samples. The slopes are input decimals. The remaining entries are rounded. The additional exploration.csv and scripts/trace.py give an exploratory curve only. The common-zero analysis uses scalar-cleared transport. The literal two-quotient equation loses its domain at an earlier scalar zero for the center restart.
* The two exact derivations in scripts/exact.py and independent/derive.py check the earlier inclusive mode weights against the later coefficients, the origin numerator sign, the three residues including the factor of two at six, and the crossover algebra. The tests do not identify which numerical formulae the original authors implemented.
* The scripts/quantities.py checks are independent arithmetic comparisons on the supplied data. See numerics/README.md for the floating-point reconstructions and the boundary-value problem.
* The dated records/literature.tsv contains the 133 titles in the [citation query](https://inspirehep.net/api/literature?q=refersto%3Arecid%3A1365274+and+date+%3C+2026-12-31&size=500&fields=titles,arxiv_eprints,earliest_date,document_type,dois). The latest earliest date is 30 November 2026. A second ID list in scripts agrees. The file records/pdfs.txt preserves source digests including the version of record and arXiv copies. The references file gives bibliographic identifiers checked with INSPIRE and Crossref. The screen does not prove priority.
* The vector plates use the supplied numerical data and rounded labels. With pdfLaTeX, TikZ, Palatino and mathpazo installed, run the following check on the same TeX distribution. On a different TeX distribution run the generator in a working copy without the check flag to allow different PDF encoding.

~~~sh
python3 -B make_figures.py --check
~~~

## Checking the typeset numbers

The companion runs on its own. For an additional audit of the published paper, put both archives into a new working directory and execute these commands there. The paper needs REVTeX 4.2, pdfLaTeX, mathpazo, Palatino and the standard LaTeX packages in its preamble. The supplied bibliography is ready to use. The audit needs Poppler's pdftotext.

~~~sh
tar -xzf arxiv-submission.tar.gz
unzip -q zenodo-code-and-certificates.zip -d code
mkdir audit
cp code/figures/labels.json figures/
export SOURCE_DATE_EPOCH=1798502400 FORCE_SOURCE_DATE=1 TZ=UTC
for pass in 1 2 3
do
  pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode manuscript.tex
done
python3 -B code/scripts/numerals.py
python3 -B code/scripts/comparisons.py
cmp audit/numerals.csv code/records/numerals.csv
~~~

The ledger matches the numbers in the PDF text in reading order to source lines, figure labels, citations and automatic counters. The script resolves joined exponents and checks all digits again with a second extraction layout. Page numbers, line positions and PDF bytes can change with the TeX distribution and text extractor. The separate comparison script tests table roundings and identifiers. The arithmetic tests in verify_all.py also check the endpoint fit against the twenty solver outputs. Complete transcription coverage cannot certify the truth of a formula or give interval status to a numerical experiment.

## Formal scope

The lean directory provides the original thirteen theorems, one separate affine-field identity, controls, a toolchain pin and the diagnostic receipt. They concern exact algebra and conditional real analysis. The ODE bounds, their analytic hypotheses and the matching and continuation theorems depend on the separate interval and analytic work. A mutation failure establishes that the supplied proof fails on the edited statement. See lean/README.md for the replay details.

AI Assistance Disclosure. Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
