# Regular Angular Starobinsky Positivity, Exact Thermal Flux-Transfer Quotients, and Half-Line Inverse Obstructions for Axisymmetric Four-Dimensional Kerr–Newman Perturbations

Jannik Schilling · 31 December 2026

This collection accompanies the article. Its four directories contain source calculations, formal proofs, numerical records and vector figure sources. The internal SHA256SUMS covers every file except itself. Run `shasum -a 256 -c SHA256SUMS` at the collection root before making working copies.

## Results and conventions

Use mass units, x = Q², L = Qλ, k = 2εaω/(1−x) and m = 0. The regular angular product is N = (F²−G²)/x³. The polynomial called N in the Coupled namespace of the proofs is the scaled quantity x³N. The radial coefficient is c_rad = 2xω² + N/8. The two pole multipliers on the regular angular line prove the strict sign.

The charged radial identity and constant have explicit precedent in [Kubota, Kyutoku and Motohashi](https://arxiv.org/abs/2612.23784), Eq. (4) and Supplemental Material S1 and S4. On their gravitational lift at m = 0 the radial product is 72 c_rad / Q². The function field calculation in independent.py checks that equality. The cubic is a solution representative. [Hintz](https://arxiv.org/abs/2609.33661), Steps 3–4, Eqs. (16)–(19), supplies the separated charged setting, conserved pairing and real-axis exclusion. See also [Petersen and Vasy](https://arxiv.org/abs/2608.26034), Remark 7.2, for exponential weights in Kerr, and [Teixeira da Costa and Casals](https://arxiv.org/abs/2102.06734) for the neutral constants.

The transmission quotient uses the incident current on each side. The scattering theorem assumes positive real frequency and nonzero subextremal charge. The zero-charge records evaluate the continuous endpoint formula. No identification with canonical metric energy, uniform physical integrated local energy decay or full-triangle physical decay is claimed.

## Verification without reintegration

The tested numerical environment used CPython 3.12 with python-flint 0.9.0. Additional dependencies for generation are SymPy 1.14.0, mpmath 1.3.0, NumPy 2.5.5 and SciPy 1.18.1. Use a single thread for FLINT and the linked numerical libraries. In a working copy at the collection root run

```sh
python -B code/verify.py
python -B -O code/verify.py
(cd certificates && python -B ../code/compare.py)
```

The first reader checks all nine JSONL files, matches the formal names and axioms, and assigns negative diagnostics to the intended statement spans. The second reader compares precisions and the directly serialized residual fields. Each precision and index must occur exactly once per file. The run labels A, B and C distinguish independent executions. The first-pass data are retained for comparison. Numerical fields of the fresh endpoint and final integration runs matched the original records after omission of clock, machine and memory metadata. The memory field is platform dependent.

For the adverse-input suite run `python -B code/regression.py` in a writable copy at the root. It regenerates clean outputs and exercises 12 independent failures in each interpreter mode in temporary subdirectories. The seven drivers are exact, bridge, balls, diagnostics, compare, improved and refine. The improved driver imports stable. Validation uses explicit exceptions and remains active with optimization enabled. The diagnostics reader needs Mutants.json alongside controls.log and mutants.log. The comparison reader uses the three run prefixes shown in certificates.

## Recreating the numerical data

In a fresh copy of the contents of code, with grid.json in the current directory, execute

```sh
python -B exact.py > exact.log
python -B bridge.py > bridge.log
python -B independent.py > independent.log
python -B radial.py > radial.log
python -B transform.py > transform.log
python -B spot.py > spot.log
python -B balls.py > runA-balls.jsonl
python -B improved.py 0 1 256 512 > runA-improved.jsonl
python -B scatter.py 0 1 256 512 > runA-scatter.jsonl
```

Repeat with distinct prefixes for independent runs. The first two integers on the integration command line are the residue and modulus of the row partition. The values above select the full grid. The final solver is stable.py, the first pass uses ode.py and recentered.py records an intermediate recurrence. The initial 256-bit pass missed the target on eight rows. The final solver discards accumulated interval widths during continuation. Its 768 axisymmetric and 24 prescribed signed comparisons are midpoint diagnostics. Probabilities saved with 48 significant digits cannot reconstruct all the digits of the separate residuals.

The endpoint calculation integrates no ODE. At 256 and 512 bits it checks the two channel conversions and their quotient using Gamma functions against elementary exponential factors. For each of 810 evaluations the relative residual balls contain zero and their absolute upper bounds lie below 2 raised to the power 40 minus the working precision. The other axisymmetric checks isolate the exterior trapping root and evaluate the skew term. An independent Mellin calculation with unequal input norms, two extra signed-charge cases and angular jet checks is in spot.py.

The grid columns are index, family, rotation, charge, frequency, angular input and azimuthal number. A null charge denotes the positive square root of 0.99−a². K denotes near Kerr, R static or slowly rotating, B interior, E the near-extremal arc, and m prescribed nonaxisymmetric inputs. Generate a comparison grid with `python -B grid.py > new-grid.json`. Floating spectral inputs can depend on the eigensolver. The deposited grid fixes them for replay. The last four rows use assigned separation parameters. For those rows interpret only the signed transmissions, thermal quotient and transformed-current residual. Disregard the axisymmetric N, cc, wr and flux fields.

In improved records Tph and Tx are the original and transformed transmissions, ratio is the thermal formula, thermal is Tx/(Tph ratio)−1 and Jx is the normalized net-current discrepancy. On the axisymmetric grid wr is the normalized squared determinant and flux is the relative flux balance residual. In endpoint records endH, endI and transfer are the interval residuals, ratio and target are the two quotient calculations. The W2 fields record the squared lower bound and the reflected coefficient.

## Spectral refinement and ancillary tests

Run `python -B ritz.py` for the self-contained dense Chebyshev weak pencil. It evaluates exact rational moments and uses 2048-bit ball elimination at both bracket ends. The isolated finite dimensions are 99, 139 and 199. The independent banded calculation uses `python -B refine.py` with a copy of certificates/minimum.log beside it. The seed can be regenerated with `python -B locate.py N > minimum.log`. The finite enclosures do not bound the tail of the infinite operator. Its strict sign follows from the regular pole argument.

The optional commands `python -B skew.py`, `python -B locate.py low`, `python -B locate.py high 0.5 0.5` and `python -B locate.py high 0.7 0.7` produce the finite-frequency skew samples and the three groups of Green kernel diagnostics.

## Formal verification

Use Lean 4.37.1 and prebuilt Mathlib at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. In a fresh copy of lean set MATHLIB_PACKAGES to the absolute packages directory containing mathlib and its dependencies. Run `bash check.sh`. The script uses the installed toolchain and imports the dependency builds. It checks seven modules, generates the axiom queries and then builds the positive controls, expected failures and witness. The two negative input files are supposed to fail compilation.

| Module | Declarations | Main content |
|---|---:|---|
| Source | 31 | Matrix and flux algebra |
| Angular | 23 | Cleared polynomial identities |
| Regular | 8 | Endpoint uniqueness and reflection |
| Limits | 17 | Charge scalings at fixed separation shift |
| Spectrum | 9 | Functional transport and spectral sign |
| HalfLine | 15 | Modulation, weighted tails and visibility |
| Boundary | 24 | Conditional endpoint algebra, determinant gap and trapping |

The 127 primary declarations use only propext, Classical.choice and Quot.sound. The 40 paired changes can be regenerated by running mutations.py beside Angular.lean, Limits.lean and Boundary.lean. The independent 13 changes have a separate range file and controls. The 14 errors in the latter group belong to 13 distinct declarations. One altered slope hit a tactic limit. Witness.lean supplies a checked counterexample outside the main count. Empty control logs are expected. To check a fresh run, copy the generated logs into a working copy of certificates and repeat code/verify.py at the root.

The analytic reduction, Gamma evaluation, oscillatory bounds and finite-selection Green argument lie outside the formal coverage. Several algebraic implications explicitly take endpoint hypotheses.

## Article and figures

The companion source archive contains the manuscript, its bibliography and style, a generated bibliography file and the three PDF figures. In an empty directory unpack the source archive, run pdfLaTeX, BibTeX on manuscript, and pdfLaTeX three more times. The reference build used TeX Live 2022, pdfTeX 1.40.24, REVTeX 4.2e, mathpazo and the Palatino and FPL font resources. The figures directory here contains the standalone TikZ inputs. Compile each with pdfLaTeX to obtain the corresponding vector graphic. The preprint uses the compiled figures directly.

For the article checks, create text files in the built source directory using the following commands there.

```sh
pdftotext -raw manuscript.pdf raw
for name in poles thermal rays
do
  pdftotext -raw "figures/$name.pdf" "$name.txt"
done
```

From this collection's root run `python -B code/preprint_check.py` with that directory as its argument. The checker reconciles the complete multiset of extracted numeric tokens against the source, numbering, bibliography and figures. It separately recomputes reported data summaries, checks rounding and row identities against the records, and verifies the sampled curves. The reference extraction used Poppler 26.12.0. Token boundaries depend on the PDF text extractor. This is a transcription and data-consistency check. The analytic proofs establish the mathematical identities.

