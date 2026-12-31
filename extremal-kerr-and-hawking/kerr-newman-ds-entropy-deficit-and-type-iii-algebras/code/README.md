# Rotating horizons, entropy deficits and exterior algebras

Jannik Schilling

Companion to *Exact Four-Dimensional Kerr–Newman–de Sitter Entropy-Deficit Bounds, Higher-Dimensional Failure of the Two-Pi Constant, and Conditional Type-III Rotating Exterior Algebras*.

## Contents and meaning of the evidence

- **Sections II–IV.** Geometry.lean starts from the radial polynomial and proves the scaled bound. Consequences.lean supplies the absolute temperature statement and strictness, warm data and auxiliary rotating inequalities. The metric, choice of thermodynamic generator, area law and charge normalization are physical inputs. The area proof uses the two mass formulas of Sekiwa and the polynomial relation of Hennig as detailed in Section III.
- **Sections V–VII.** Sharp.lean proves four open-interval signs in each of three dimensions. The calculus and construction of the physical limiting sequence are in the paper. The dimension transcripts include three rational horizon ratios per family and dimension, exact rotating sign brackets, bisection enclosures and the conservative rotating floors. The flat rotating threshold is a mass infimum in singular sectors.
- **Sections VIII–XI.** Radiation.lean checks arithmetic consequences of the modular, first-law and mode models. Horizons.lean supplies a separate collection of 25 proofs, including trace estimates. The spectral hypotheses, spatial decomposition, crossed products and flow of weights are analytic inputs and arguments. The state assumption for the radiation formula is a phase-invariant single-mode Gaussian output with vacuum input. The entropy decomposition specializes Frolov and Page, Eqs. (21)–(28).
- **Sections XII–XIII.** The angular residual, radial Taylor and infinite-interval error estimates are explained in the paper. The scattering files enclose individual Teukolsky modes and eight finite quadrature sums. Quadrature error and the continuum flux are outside these enclosures. The direct calculation is a separate convergence check. The floating scalar runs retain the overshoot at spin 0.1.
- **Section XIV.** The logs contain the theorem inventory, live negative controls, numerical transcripts, independent comparisons and the extracted paper number ledger. The two successful mutation batches use matched, compiling controls. Rejection means that the same proof no longer compiles for the altered statement. The intentionally failing diagnostics are evidence for these tests.
- **Figures.** Three TeX files contain the plotted coordinates and vector labels. Compile each with pdfLaTeX and TikZ. Figure 1 uses the two charge boundary equations and the static excess. Figure 2 evaluates the stationary equation on the enlarged strip and displays the warm witnesses. Figure 3 places markers at the scattering nodes. Curves and markers are illustrations. Use the equations or ball transcripts for numerical work.

The archive contains sources and text evidence only. Verify it from the unpacked root with `shasum -a 256 -c SHA256SUMS`. Use a fresh copy for each reproduction. Some commands generate new files in the working directory. Keep the archived logs for comparison.

## Checking the recorded results

Run from the unchanged src directory of a fresh copy, with Python 3 and python-flint 0.9.0. All Python programs require assertions enabled. Use a single numerical thread and disable bytecode generation.

~~~sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 compare.py ../logs
python3 transcript.py
python3 gen_signs.py > generated.txt
cmp generated.txt Sharp.lean
~~~

The comparator checks precision blocks, signs, layout, exact rational overlap of the printed closed intervals, the source declaration list and both control reports. The independent transcript reader reconstructs physical frequencies, occupations, entropy terms and derivative weights. It shares the Legendre zero routine. The 944 common intersections come from 152 times six mode fields and eight times four sum fields. The 24 joint-radius checks use both reference radii. These comparisons test consistency. Regeneration is necessary to check the computations themselves.

## Lean reproduction

Use Lean 4.37.1, commit 6be762c4573d467cf3159beda61a8e74cc269a36, and prebuilt Mathlib commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Set LEAN_BIN to the Lean executable or put it on PATH. Set MATHLIB_PACKAGES to the absolute directory holding the built mathlib checkout and its sibling dependencies. The wrapper adds their build library paths. The independent run records the Mathlib git revision.

In a separate copy of src, with bash, git and Python 3, run

~~~sh
set -euo pipefail
out="$PWD/../proof-results"
mkdir "$out"
bash check.sh > "$out/build.log"
bash mutate.sh > "$out/mutants.log"
bash extra.sh "$out"
cp Axioms.log Cases.txt Mutant.map diff.log rejection.log control.log "$out/"
cp Inventory.lean "$out/Inventory.txt"
~~~

The inventory must have 115 distinct names. Only propext, Classical.choice and Quot.sound are allowed. The batches in mutate.sh and extra.py exercise 35 and 12 statements. Build and control logs include no timeout as a successful rejection. A zero-byte control.log is expected after a silent successful compilation. Temporary test declarations generated during this step should stay out of the clean src directory used for numerical comparison.

## Ball arithmetic and independent checks

The numerical transcripts were generated with python-flint 0.9.0 on three workers, using CPython 3.13.16 or 3.12.3. Each transcript records an anonymous run label and interpreter information. Use the thread settings above. The following example writes one worker's output into a fresh sibling directory.

~~~sh
PYTHON=python3 bash balls.sh runA ../ball-results
~~~

Repeat with labels runB and runC on the other workers. Gather all twelve files in one results directory with build.log, mutants.log and extra.log from Lean. Run compare.py on that directory. For transcript.py use a clean copy of src beside a directory named logs containing the newly collected records. Per worker and precision the tests include 2355 rational interiors, 787 warm equalities, 600 seeded points and 2655 source checks. The two precision blocks are 256 and 512 bits. The two reference values of radius times frequency are 56 and 71.

The independent symbolic run used SymPy 1.14.0. The independent direct solve at spin 0.99 and frequency 0.75 was run twice with the same code. Its finite-truncation balls account for arithmetic. Use modes.py with the paper's remainder estimates for certified scattering values.

~~~sh
SYMPY_GROUND_TYPES=python python3 geometry.py
python3 graviton.py
python3 explore.py
~~~

The exploratory minimization is floating point and is omitted from the proof. To repeat the negative tests run `python3 attack.py` in a disposable copy of src with the archived logs in the sibling logs directory. The script tests damaged copies of transcripts, optimized execution, injected false predicates, failed and incomplete integration and a nonfinite terminal state.

## Scalar diagnostics

The scalar calculation used SciPy 1.18.1 and NumPy 2.5.5. The last two integer arguments before the tolerance give the angular cutoff and the number of nodes per segment. From src run

~~~sh
for x in '0 4 14' '.1 4 14' '.5 4 14' '.9 6 16' '.99 9 20'
do
    python3 scalar.py $x 1e-9
done
for x in '0 5 24' '.1 5 24' '.5 5 24' '.9 4 24' '.99 8 24'
do
    python3 scalar.py $x 1e-10
done
~~~

## Checking the paper

The source submission contains manuscript.tex, the generated bibliography, the BibTeX database and style, and the three figures. Its production environment used pdfTeX 1.40.24 with REVTeX 4.2, Palatino and Math Pazo. A minimal TeX installation may need the palatino, fpl and mathpazo font packages. Build with pdflatex, bibtex and repeated pdflatex until stable. The table checks below expect Poppler pdftotext 26.12.0 in raw order. Set PAPER to the path of the unpacked article sources containing the PDF and bibliography, then run from the root of this archive.

~~~sh
pdftotext -raw "$PAPER/manuscript.pdf" extracted.txt
python3 src/paper_numbers.py "$PAPER" extracted.txt ledger.tsv
cmp ledger.tsv logs/numbers.tsv
~~~

Each contiguous run of decimal digits, with any dot-separated digit groups, is one token. The check retains signs for numerical comparisons and checks powers of ten alongside scientific mantissas. It tests table rows, all displayed rounded results against their respective source intervals or floating records, rational examples, sign coefficient ranges, formal counts and printed versions. It compares the multiplicities of mathematical literals with the TeX source and those of figure labels and bibliographic numbers with their respective sources. Generated numbering is checked separately. The ledger records page and raw extraction line for every token. This is a transcription and coverage check. It cannot certify the physics of a normalization choice or the proof of an equation.

## AI Assistance Disclosure

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
