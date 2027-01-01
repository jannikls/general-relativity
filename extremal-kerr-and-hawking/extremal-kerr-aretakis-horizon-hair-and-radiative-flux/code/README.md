# Extremal Kerr horizon hair and the remaining radiative flux

Jannik Schilling • Computational supplement • 1 January 2027

This supplement contains the verification sources, the complete numerical tables and transcripts from fresh checks. Run the commands from this directory after extraction. Each command checks SHA256SUMS before it starts. Use a new output directory for each job.

## Reproduction

The numerical programs use Python 3.12 or 3.13, the packages pinned in requirements.txt, a C++17 compiler with standard threads and the GMP C and C++ libraries and headers. Bash, ordinary Unix tools and either sha256sum or shasum are needed. An activated virtual environment is convenient. Alternatively set PYTHON to an absolute interpreter path. The compiler defaults to c++ and accepts CXX, CPPFLAGS and LDFLAGS for a nonstandard GMP installation. Tests used GCC 13 and Apple Clang 21. Clang may warn about GMP literal declarations and unqualified calls to move.

    bash replay.sh integrity
    python3 -m pip install -r requirements.txt
    bash replay.sh reduce ../reduction
    bash replay.sh test ../controls

The reduction job runs exact.py, transport.py, the independent symbolic identities, both Arb implementations, analyze.py and compare.py. It reads saved samples. The test job repeats the reduction, builds both drivers in debug and release modes, checks the small rational system and runs the adverse Python cases in ordinary and optimized modes. The comparison of each printed band with the quoted digits is a regression test. The decimal allowances in the interval programs do not estimate errors in the continuum PDE.

The following jobs regenerate the numerical samples. They can take considerably longer than data reduction.

    bash replay.sh base ../series-A
    bash replay.sh fine ../series-B

Series A uses two solver workers and series B uses four, counting the caller. Each job is sequential across parameter sets. The solver uses std::thread. The series are distinguished by settings and use the same spatial method. The wrapper compares each live file to the corresponding saved file, including the march and probe rows. A single invocation of the full task with a fresh directory combines test, base and fine. The formal build is separate.

For the proof check use a Linux environment with elan, Lean 4.37.1 and the Mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Give the absolute path of the directory containing mathlib and its sibling dependency packages, each already built with that toolchain. The check reads their build libraries and builds the three supplied modules in the new output directory.

    bash replay.sh formal ../proofs "$PKGDIR"

The driver checks the revision, the source declarations, all printed names, their exact axiom lists and the set of mutation lines. The corrected examples must compile first. The intentional errors from Reject.lean belong in the transcript. A second driver removes one declaration or one rejection marker in isolated copies and checks that the counts fail. Formal lemmas do not establish reconstruction, exterior scattering, nonlinear existence or the late matching hypothesis.

## Files and diagnostics

* The three positive Lean modules are Kerr.lean, Bounds.lean and Trace.lean. Their namespaces are Kerr, Hair and Trace. The conditional inputs are visible in the theorem signatures.
* The six data files ending in .txt contain 208 samples. A header gives the degree scale, mode count, bits, inversion order, worker count, node count and lower and upper band indices with the upper endpoint excluded. Each row gives the degree, left cut, inverse-time abscissa, weight, evaluation time, fields, future primitives and the lowest field and primitive at the comparison order. The first sample of every band is the left cut with zero weight. The extension files each use two modes throughout.
* The two march files contain 80 time-domain samples in total. The probe file contains 12 diagnostics. The degree-224 example at time 1600 is intentionally under-resolved. Its field has the opposite sign from the resolved comparison. No probe enters the production quadrature. A final nan in an output slope column means that there is no following band. Nonfinite raw samples are rejected.
* The receipts directory separates the fresh evolution comparisons, the two complete reductions, the small finite-system samples, negative controls and formal results. The two reductions use all six files each, at 256 and 512 bits with one FLINT thread. Repeated digits are evidence of arithmetic reproducibility on those inputs.
* The provenance directory gives the input inventory, the source digests immediately after the validation changes, the numerical row hashes and the 41 bibliographic records. The public manifest at the top level is authoritative for the delivered files.

## Figures and printed values

With pdfLaTeX, TikZ, Palatino, Math Pazo and Poppler installed, the plot job generates three vector PDFs. To check the printed values, use the companion manuscript PDF and the TeX source extracted from the source archive.

    bash replay.sh plots ../plots
    bash replay.sh print ../printed ../manuscript.pdf ../article/manuscript.tex

The print job uses pdftotext -layout. The occurrence ledger is tied to Poppler 26.12.0 and the released page layout. Other extraction versions can change line and column locations. The script compares the occurrence table with the delivered one. It regenerates the data tables and quantitative comparisons, checks the analytic constants, proof counts and references, and reconciles the numeric tokens in the article section by section with the source and vector labels. Page and statement counters, equation and citation numbers, indices and powers are distinguished from measured numbers. In particular compact fractions and some powers can be extracted as a single run of digits. The sign of a decimal is checked with its context for the signed diagnostics. The occurrence ledger is a typesetting and regression check, not a proof of the surrounding prose or of physical hypotheses.

The manuscript gives the definitions and the scope of each result. The preprint has not undergone formal peer review.
