# Reproducing the calculations

Use a fresh extraction for each workflow and keep the downloaded archive unchanged. The programs generate intermediate files and overwrite outputs in the working copy. Verify the manifest before starting. The manifest covers every regular file except itself. The set names alpha, beta and gamma identify the three point sets and work on any supported machine.

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

Run with Python assertions enabled. Verification rejects optimized execution, including -O, -OO and a nonzero PYTHONOPTIMIZE. Use Bash, Python 3.12, python-flint 0.9.0, SymPy 1.14.0, SciPy 1.18.1, mpmath and NumPy 2.5.5 or 2.5.4. The transport programs require C++17 and GMP with its C++ interface. GNU time, timeout and standard Unix text utilities are used in some longer workflows. Limit numerical library threads before starting.

~~~bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
~~~

## Numerical checks using the point records

From the archive root the first command checks the shipped enclosures without rewriting them. The second runs the full comparison using the stored samples. It rebuilds each exact solve and both precision records, checks cross-set overlaps, reconstitutes the CSV and runs a second exact reconstruction with independent integration. It also checks the symbolic low-order identities, formal inventory records and fit summaries. The comparison with the CSV assumes the indicated python-flint formatting.

~~~bash
python code/alternative/reconstruct.py data/alternative/independent.txt
bash code/verify.sh
~~~

The shifted solve can also be run without its final argument as an original-grid cross-check. Its default independent route above chooses its square subsystems exclusively from the shifted grid. The tests parse the ordered nonzero factors of all 42 arithmetic declarations and check 21 sign statements. See `logs/verification.log` for the expected output. Ball overlap checks consistency. The proof of the function-space bound is in the article.

## Regenerating point records

These are longer calculations. In a separate fresh copy, compare the symbolic generator with the included operator before starting the three grids. Each ordinary grid runs two single-thread programs. The alternative uses two workers in one executable. Run the steps sequentially. The alternative sample command assumes GMP is on the compiler search path.

~~~bash
python code/geometry.py > regenerated.txt
cmp regenerated.txt data/inputs/operator.txt
cp -R data/samples originals
for setname in alpha beta gamma; do
    bash code/run_grid.sh "$setname"
    for part in 0 1; do
        cmp "data/samples/$setname.$part.txt" "originals/$setname.$part.txt"
    done
done
bash code/alternative/sample.sh
bash code/verify.sh
~~~

The two order-nine implementations use different chart and bundle choices. Their rows are compared as rational functions after interpolation. The second program sorts the new output before comparison with its saved samples because the two workers can finish in either order.

## Matching and controlled variations

To compare directly with the distributed fits run the independent solution first. The default uses 55-digit contrasts. The second command selects binary64 singular vectors. Both use a pole representation for the continuation and refit the baseline and sensitivity cases. The 112, 96 and 144 additional fixed-parameter comparisons read the saved fit records. The remaining commands recompute the primary fits. Compare the output to the saved `logs/regression.log`, `logs/svd.log` and the unmodified JSON files in a different extraction.

~~~bash
python code/alternative/regress.py
python code/alternative/regress.py sdp svd
python code/refit.py s alpha
python code/refit.py d beta
python code/refit.py p gamma
python code/summary.py
~~~

The row model is sensitive to rounding, numerical libraries and optimization. The last digits may vary. Each primary fit record contains 16 grid choices in this order.

1. For cuts 12, 14 and 9 in turn, use the later and then the earlier tail start.
2. At cut 12 remove one and then three high rows, then test a still earlier start.
3. Restrict the mass window, withhold zero, use all angular rows, truncate at power eight, then omit the extra odd powers. Each change is made separately.
4. At cut 9 repeat the two shortened angular windows.

The baseline is the first grid. The first accepted full-order member determines the common hyperparameters within a grid. The last full-order member is retuned for the massless-column test. The cut is on squared mass. Each accepted label is [numerator degree, denominator degree, Leroy parameter, vector split flag].

The following optional secondary workflow replays sphere checks, sixteen general Kerr tests, a three-model comparison and earlier free-coefficient controls. It also tests the heavy-copy quadrature, with 160 nodes on each axis. Use a fresh extraction. The older controls have their own fitted model and different ensemble labels.

~~~bash
bash code/replay.sh
python code/reconcile.py
~~~

## Formal work

Use Lean 4.37.1 and a compatible prebuilt Mathlib. Set LEAN_PATH to the absolute library path list for Mathlib and its dependencies before entering the proof directory. For example, from a matching built Mathlib checkout obtain the value with `lake env printenv LEAN_PATH` and export it in the shell that will run the checks. Set LEAN_EXE to the absolute Lean executable path if needed. No dependency build or compiled object is distributed.

~~~bash
cd lean
bash check.sh
bash replay.sh
bash extra.sh
cd ..
python3 code/reconcile.py
~~~

The first step compares a separately regenerated Series.lean and cases.json with the existing files, builds the three modules, checks the exact 72, 25 and 63 declaration counts and verifies the dependency line of every theorem. The 42 integer products have no axioms. The other 118 use only propext, Classical.choice and Quot.sound. The 51 negative compilations require proof diagnostics at the altered targets. The earlier suite checks 35 more. The final group checks seven distinct targets, one with two failing branches. These controls are meant to fail only after their corresponding positive controls succeed.

Lean proves the explicit statements in the modules. It does not derive the full metric operator, interpolation bound, jet implementation, interval integration, statistical model or physical interpretation. Any empirical intervals appearing as hypotheses remain conditional. The historical comparison data do not include every preliminary file from earlier work.

## Figures and printed values

Use an unmodified extraction for the printed comparisons. The article archive supplies the three finished PDF figures. Recreate them with pdfLaTeX, TikZ, geometry, Palatino and Pazo Math if desired.

~~~bash
python figures/draw.py
for name in spectrum matching sensitivity; do
    pdflatex -halt-on-error -output-directory=figures "figures/$name.tex"
done
~~~

For the numeric comparison, put the article PDF and the accompanying manuscript.bbl in the working directory. Poppler 26.12.0 was used for this release. Different extraction engines can change token boundaries.

~~~bash
pdftotext -raw manuscript.pdf extracted.txt
python code/printed.py extracted.txt manuscript.bbl
cmp printed-numbers.csv certificates/printed-numbers.csv
~~~

The comparison uses runs of digits with an optional fractional part. An adjacent sign is retained. Powers, subscripts, fractions and bibliographic numbers can give more than one token. The check compares all 13 numerical tables, the exact signed fractions, refit diagnostics, the Fourier zero modes and the ordered numbers in the references. It also compares the page and signed token sequence with the saved record. Repeated digits can have several possible origins. Small formula indices, page numbers, citation labels and the date are included in coverage and distinguished from measured quantities. The check concerns transcription. Each derivation still requires mathematical review.

The article was built with pdfTeX 1.40.24, TeX Live 2022 and the included bibliography style. In the article directory run pdfLaTeX on manuscript.tex, BibTeX on manuscript, then pdfLaTeX three more times. The included bibliography output allows a build without rerunning BibTeX. Byte identity assumes matching TeX packages, binaries and fonts.
