# Four-dimensional Kundt waves and graviton amplitudes

Jannik Schilling · 1 January 2027

The source, checks and records here accompany *Graviton propagation on four-dimensional Kundt waves for all cosmological constants*. Run the commands from a new extraction. The records are text files and the proofs are source files. No compiled proof cache is included.

## Computational replay

Use Bash, POSIX command-line utilities and Python with the dependencies in requirements.txt. The recorded full runs used Python 3.12.3 on Linux and 3.15.1 on macOS, with a single FLINT thread. A Linux replay can use the following commands.

    sha256sum -c SHA256SUMS
    python -m venv env
    . env/bin/activate
    python -m pip install -r requirements.txt
    bash reproduce.sh

The driver creates a new results directory, refuses to reuse it and stops on a failed check. The normal suite includes a wrong-curvature test. The regression scripts change one expression at a time in separate copies, check the failure reason and test refusal of optimized Python. An intentional failure of an altered assertion is expected. The normal-mode suite must exit successfully and its ordered digest report must match receipts/expected.txt. The driver also compares the independent exact residue output. Runtime and memory counters are incidental.

The two stored normal logs omit the machine identity line. The first seven hashes of mathematical outputs identify the ordered rows of the four chart and time choices, two untuned runs and a repeated polar reduction for the shock. The last three identify terminal rational tuples. See receipts/residues.log for the separate full-prefix digests and integer bounds. The two positive runs and the regression replay used the patched sources. The six-file change in extra/assertions.patch is already applied and is supplied for provenance only. Reversing it on a copy reproduces the six original digests in receipts/before.sha256. Do not reverse it for verification. The original source manifest is preserved by its SHA-256 and ordered list of 30 file digests in receipts/source-inventory.txt. Historical private filenames are omitted. The public Lean driver uses configurable paths and exact count checks. The mathematical Lean source is unchanged.

## Algebra and physical inputs

- src/geometry.py constructs ordered Laurent rows and solves the constraints. src/check.py checks the full matrix identities. src/obstruction.py verifies the finite basis, rational ranks and three-row functional.
- extra/lift.py checks the explicit free lift, generator, mixed response and Gram formula. extra/alternate.py varies the lowered curvature and coordinate Hodge operator, reusing the differential ring. See receipts/variation.log.
- src/shock.py specializes the reduced operator and checks rational series and intervals. extra/symbolic.py independently checks the chart, projection, transfer kernels and induction steps and performs the 220-bit angle checks.
- src/strings.py computes all prefixes and checks full polynomials through level 64. extra/residues.py uses truncated polynomial products through level 1024. The all-plus normalization, dispersion assumptions and infinite limits are derived or specified in the text.
- extra/figures.py emits the plot coordinates in the submitted points.tex. The TikZ drawing commands are in the manuscript.

The obstruction is relative to the listed compensators. The impulse is linear in source strength. The helicity inequality is conditional on the published spectral representation and its forward limits. The string checks keep all positive levels and remove the bosonic tachyon. They do not prove partial-wave unitarity or stability.

## Lean replay

Use Lean 4.37.1 and a Lake project in which Mathlib and its dependencies are already built. The Mathlib revision is in receipts/lean/mathlib.txt. Set M to the absolute path of that project, which must contain .lake/packages/mathlib. Set LEAN_BIN to the matching Lean executable if it is not the default lean on PATH. The verification directory must be fresh. With Bash, awk and Perl available, run

    mkdir proof-run
    cp lean/Certificate.lean lean/verify.sh lean/inspect.pl proof-run/
    (cd proof-run && bash verify.sh && perl inspect.pl)

The driver generates the baseline and mutation units anew. Successful verification requires an error-free baseline and a failed mutation compilation with all changes covered. The separate inspector checks every name, the axiom split, edited statement ranges and unchanged proof bodies. The rejection logs concern intentionally changed statements. The 41 diagnostics cover 40 changes. Compare the output with receipts/lean. The formal lemmas check algebra, signs, finite sums and selected limits. They assume the indicated physics and analytic inputs.

## Printed numbers and figures

After building the companion source archive, set ARTICLE to its directory containing manuscript.pdf, manuscript.tex, manuscript.aux and points.tex. With Poppler 26.12.0 run

    pdftotext -raw "$ARTICLE/manuscript.pdf" printed.txt
    python -B extra/figures.py > regenerated.tex
    python -B extra/numerals.py printed.txt "$ARTICLE" regenerated.tex > checked.tsv
    cmp checked.tsv receipts/numbers.tsv

The comparison uses the raw text order of this edition. A token is a digit run with any consecutive dot-separated numeric components. Mathematical signs and placement of superscripts are separate from that tokenization. For example, 10 raised to 15 can extract as 1015. The ledger checks page counters, the equation inventory and every equation call, bibliography records, and the reviewed values for each page. In extra/values.txt, single digits are individual tokens and parentheses group longer ones. Named fields insert receipt data. Ranks, sizes, endpoint floors and proof counts are read from the computation records. The verifier also tests signs, interval rounding, exact factors, spectral coefficients, references and the regenerated coordinate file. Other indices, powers, analytic coefficients and source locators are checked against the transcribed mathematical and bibliographic record. The inventory is a transcription check alongside the proofs and calculations. It cannot certify the physical premises. Changes to the PDF layout or extraction engine may change token order or grouping.

See receipts/production.txt for the TeX environment and rebuild hashes. The arXiv archive is self-contained apart from standard TeX packages. The SHA256SUMS in this directory covers the verification files other than itself.
