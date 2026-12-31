# Vacuum shells and total ADM angular momentum

Jannik Schilling · December 31, 2026

Computational companion to *Maximal non-axisymmetric vacuum counterexamples to the rotating Penrose inequality with total ADM angular momentum*. All formulas, the explicit construction and the continuum proofs are in the accompanying paper. Use geometric units, one chosen rest end, D = A/(16π), J = |J_ADM| and Q = 4D(M² − D)/J² for J > 0.

The small-amplitude theorem has k = 1/2 and 0 < ε ≤ 10⁻¹⁵. Both null expansions vanish on the throat. The exterior torque changes the rotation flux from zero to a negative z component. The comparison concerns total ADM angular momentum. No conserved axial or horizon-spin inequality is contradicted.

## Checking the distributed files

Run these commands from the unpacked directory using standard Python 3 with assertions enabled.

```sh
shasum -a 256 -c SHA256SUMS
shasum -a 256 -c receipts.sha256
python3 -B check_results.py
```

The complete distribution has its own manifest. The smaller manifest contains the 15 reproduced outputs with the original digests and portable filenames. All 33 entries in the original research manifest matched before and after the replay. The SHA-256 of that original manifest was `47be720263f2854421b1cb5978c526d366f89ff081d7d38f3f5267ea5b8e549d`. The paper supersedes the original notes. The public scripts use portable environment settings and platform labels. No machine cache, compiled library or executable is required from the original environment.

The distribution includes the following distinct calculations.

| Files | Content |
|---|---|
| verify.cpp, arb_*.txt | Three 256-bit FLINT/Arb transcripts with monotone integral bounds, analytic majorants and four discrete first-variation calculations |
| enclosure.cpp, enclosure.txt | Independent 256-bit Taylor integration of the continuum coefficient and propagation of the finite-amplitude bounds in the paper |
| wave.py, refined_*.csv | Nonlinear spectral solution with compactified infinity, three resolutions per parameter set on each of two platforms |
| weak.py, weak.csv | Independent nonlinear finite elements with a truncated far field and a Fourier tensor fit |
| controls.py, focal.py, controls_*.csv, high_*.csv, focal_*.csv | Punctures, cylindrical ends and boosted binaries, including separate graph residuals |
| tensor_check.py, tensor.txt | Sixteen symbolic identities |
| independent.py, independent.txt | Weak moments, six conformal Killing pairings, Hessian integrals and removal of the rotation correction |
| Packet.lean, check_lean.sh, lean.txt, axioms.txt, extra.txt | Thirty ordered-field theorems, individual axiom dependencies and seventeen failing variants |
| check_results.py, comparison.txt | Case, charge, shift, residual and transcript consistency, platform and finite-element comparisons |
| mutations.sh, mutations.txt | Twenty-one transcript or CSV changes and ten compiled interval changes |
| check_print.py, print.txt | Numeric text and table comparisons for the released PDF |
| figures | Vector figure sources and sampled drawing coordinates |

## Reproducing numerical runs

Use an LP64 C++17 environment with FLINT 3 and its Arb headers, a shell with Bash, Python, NumPy, SciPy with sph_harm_y and SymPy. The primary numerical run used Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. The second platform used Python 3.15.1, NumPy 2.6.0 and SciPy 1.18.1. Exact last bits can depend on the platform and libraries. The auxiliary run needs only the C++ dependencies. Set PYTHON or CXX to select an interpreter or compiler. Use the usual compiler include and library search paths for a nonstandard FLINT prefix.

```sh
bash replay.sh linux primary-results
bash replay.sh arm second-results
bash replay.sh aux interval-results
bash mutations.sh
```

The three replay commands correspond to separate platforms. Each creates a new output directory and refuses to reuse an existing one. The primary run includes both independent calculations, the symbolic identities and the weak solver. To compare fresh runs, collect the CSV files and numerical transcripts in a new directory with check_results.py and the matching lean.txt. Run the checker there. The mutation test uses a disposable copy of the distributed tables and transcripts, a C++ positive control and g++ on the search path. It checks that optimized Python with assertions disabled is refused. The ten compiled changes must reach an interval separation failure. Every numerical or log change must be rejected. Use manifest checks independently of the regression tests.

## Reading the numbers

The column a_over_eps is k. In the spectral tables J_over_eps2 is signed. The shifts dM_over_eps2 and dArea16_over_eps3 are d = (M − 2kε)/ε² and h = (D − 4k²ε²)/ε³. In weak.csv these are dm and da. Use Q = 4(4k² + εh) ε (4kd + εd² − h) / (J_z/ε²)². Direct subtraction of rounded mass and area columns can erase the signal.

Ham_over_eps is the sampled defect of the separated equation. The rotation coefficient is measured before removal. The finite angular and radial grids and expansion samples supply diagnostics. Focal binary results take precedence over origin-centered ones. The centered binary and close rows with large defects are retained for diagnosis. Dilation has zero spin and undefined ratio. No numerical control is certified as outermost.

The broad interval bounds include zero in Q. The positive sign follows from the written rigidity argument. Finite-element interval balls in verify.cpp cover discrete arithmetic. Only enclosure.cpp uses the independent continuum integration together with the paper's remainder estimates to resolve the two four-significant-figure nonlinear ratios. Its interval endpoint padding and finite-amplitude constants are justified in the paper. Neither solver supplies a three-dimensional validated nonlinear enclosure.

## Formal calculation

Use Lean 4.37.1 with the imports of Packet.lean available via LEAN_PATH. Set LEAN if the versioned executable is outside the search path. Run `bash check_lean.sh` and compare the output to the concatenation of lean.txt, axioms.txt and extra.txt. The base file contains no sorry or custom axioms. The permitted dependencies are propext, Classical.choice and Quot.sound. Style and unused-variable linter notices do not change these dependencies. The seventeen expected errors in the transcripts come from separate modified inputs. The file assumes the geometric and elliptic bounds as inputs to its conditional implications. Those bounds remain written arguments for independent review.

## Manuscript and figures

The source archive includes the bibliography database, bibliography style, formatted bibliography and three vector PDFs. For the reference build use TeX Live 2022 with REVTeX 4.2, Palatino and mathpazo installed. Run pdfLaTeX, BibTeX on manuscript, then pdfLaTeX three more times. To regenerate a drawing, use pdfLaTeX on flux.tex, convergence.tex or survey.tex in the figures directory. The profile uses equal steps in log radius and cumulative trapezoidal area. The convergence plot compares the discrete slopes to the finer interval centers. The survey diagram uses linear coordinates, with the two smallest values drawn at the origin to plotting precision.

For the numeric comparison use the original PDF and Poppler pdftotext 26.12.0.

```sh
pdftotext -raw manuscript.pdf extracted.txt
python3 -B check_print.py extracted.txt
```

The checker includes page numbers, figure labels and citations. It counts every run of decimal digits, joining decimal and version components separated by a period. Signs and exponents are parsed together for tabular data and scientific comparisons. It checks printed intervals against the outward transcripts, recomputes table rounding from the full CSV values, checks diagnostic bounds, and matches reference metadata. Formula constants and structural indices use a transcribed inventory. Joined superscripts are recorded explicitly. The complete ordered token stream has a separate digest to detect later changes. Text segmentation can vary by extractor version. This is a transcription and consistency test. It does not certify the mathematical arguments.

