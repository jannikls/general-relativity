# All-Sector Vanishing Static Tidal Response for Even-Azimuthal Perturbations of Six-Dimensional Double-Bubble Geometries, Forty-Digit Magnetic Quadrupole Enclosures, and Symbolic All-Separation Two-Center BPS Love Numbers

Jannik Schilling

## Reading the evidence

The vacuum problem uses static compact zero modes, regular periods and the simultaneous sheet subtraction defined in the paper. Only independent decaying data enter the response. The positive orbit chart in the two-center calculation belongs to the reduced matching model. A full five-dimensional lift remains open.

* **boundary/** contains the metric and scalar calculations, two-center elimination, interval data for both three-rod chains, four Lean modules and 38 altered statements. The JSON files in data are grouped by machine and precision.
* **sectors/** contains the arbitrary-length construction, exceptional sectors, magnetic trials, sign and mass calculations, symbolic projection and the remaining formal modules. The files logs/ranks_0.log and logs/ranks_1.log cover nine matrices each.
* **independent/** uses separate calculations for the leading ranks, reduced equations, branching conditions, fluxes and variational bounds. The four additional false targets are in Negative.lean.
* **results/** contains the execution records. Start with checked.log for the combined checks. In curvature.log the final entry on every line is the leading rank over the rationals. In bipolar.log the substitution tests all 151 equations for the projected solution of a system with 35 unknowns and rank 31.
* **figures/** contains the three vector drawings. Run pdfLaTeX twice on each TeX file with TikZ and mathpazo installed. The submission includes the finished PDF figures. Plot labels are abbreviated. Use the inequalities and endpoints in the paper and the logs for quantitative work.

The six weak projections in results/weak_*.log use 420 trial functions. The output gives the gap, the lower endpoint and the upper endpoint in dual-potential units. Each gap is below 1.748 times ten to the power −48. Each interval lies inside the rounding cell for −0.0526293269847778725488752938077275736496. The smaller residual trials are recorded separately under sectors/logs. Results for the odd crossing in results/crossing.log include a bound over the whole bracket for the off-diagonal entry. For the three-rod intervals compare results/regional/bounds.log with results/three-256.log and results/three-512.log.

## Verify the distribution

Run the following commands at the root of a fresh extraction. Use a Unix environment with Bash, GNU core utilities, xargs, awk, sed, and an unoptimized Python environment. One tested setup uses CPython 3.13, python-flint 0.9.0 with FLINT 3.6.0, SymPy 1.14.0 and NumPy. Both python and python3 should resolve to that environment. Keep PYTHONOPTIMIZE unset.

~~~sh
sha256sum -c SHA256SUMS
bash replay.sh evidence
~~~

The first step covers every other file in the distribution. The second runs the report and interval checks, including independent rational arithmetic, followed by deliberate changes to copies of the evidence. The final invalid-evidence messages, assertion failures and refusals of optimized execution are expected. The command succeeds only if those tests reject the changes. See results/alterations.log. A successful report check validates the stored records. Use the commands below to repeat the computations.

## Recompute

Use a **separate disposable extraction per command**. These jobs write into the working tree and some require empty output directories. Run the evidence check again after a job to test its outputs against the rest of the distribution. Compare enclosures by inclusion or overlap. Timings, scheduling, diagnostic wording and the final digits of interval radii may vary.

~~~sh
bash replay.sh original
bash replay.sh independent
bash replay.sh magnetic alpha
bash replay.sh magnetic beta
bash replay.sh magnetic gamma
bash replay.sh regional 1
bash replay.sh tensor 256 1
bash replay.sh tensor 512 1
~~~

* The first command exercises 38 entry points normally and under both Python optimization levels. The 76 optimized executions must refuse to proceed. It also checks the generated formal sources. The second repeats the separate symbolic and rational checks.
* Run the three magnetic commands on different machines to test reproducibility. The archived runs used one arm64 machine and two x86_64 machines, respectively. Each command covers both 256 and 512 bits, the residual trials and the odd scalar checks.
* The regional command integrates both three-rod configurations at both precisions. The tensor commands recompute a different cover of 134 boxes at the indicated precision. The last argument of each of these three commands is the worker count. One worker suffices. The integrations and symbolic calculations can take considerable time.

For the proof replay, use Lean 4.37.1 with the matching compiled Mathlib and its dependencies. Set LEAN_PATH to their absolute library directories as in a working Lake environment. The libraries are external dependencies. GNU timeout is needed for the altered statements. The first 38 negative tests use up to five concurrent Lean processes.

~~~sh
bash replay.sh formal
bash replay.sh evidence
~~~

The positive modules account for 116 declarations, 105 further declarations and 38 rechecks. The dependency reports permit only propositional extensionality, classical choice and quotient soundness. Twelve linter and deprecation diagnostics occur in Reference.lean. Of the 92 negative tests, two fail at an unfolding step. The formal checks cover algebraic claims. Regularity, the boundary pairings and the continuum estimates are argued in the paper.

## Link to the paper

The corresponding 38-page manuscript has SHA-256
`8a98b1507bff5aa8fc93600adc4a524ae9b2b1046eeff7e7a8d9259fd6dcc834`.
With the PDF in the parent directory and Poppler 26.12.0, run

~~~sh
pdftotext -layout ../manuscript.pdf text.txt
python check-publication.py text.txt
~~~

The ledger in results/numbers.tsv identifies all 2,772 occurrences by page, line and column, with their comparison basis. Each token is a digit string with any immediately following dot-separated digit groups. Signs and mathematical formatting remain in the surrounding text. The check compares all positions, values and the full extraction digest. A different extraction layout can invalidate that comparison. The ledger includes equation numbers, indices and bibliographic data as well as numerical results. The computational bounds are checked separately.

The manuscript was built with pdfTeX 1.40.24, TeX Live 2022, REVTeX 4.2 and mathpazo. For a build from the submission sources, set SOURCE_DATE_EPOCH to 1798675200 and FORCE_SOURCE_DATE to 1. Run pdflatex on manuscript.tex, bibtex on manuscript, then pdflatex twice more. Exact PDF bytes depend on the TeX distribution and fonts.
