# Conditional polar flux bounds on subextremal Kerr

Jannik Schilling · 31 December 2026

This archive accompanies *Conditional all-spin rotation-axis inner-horizon flux positivity for optical gravity, photons, and up to five massless Weyl fields on four-dimensional Kerr black holes*. The independent variable a is the spin in units of mass. Only the two rotation poles are included.

The coefficient Cₙ = G + P + nW multiplies the leading inverse square of a regular inner-horizon null coordinate after comparison subtraction. G is the quadratic optical contraction of linearized gravitational shear divided by 8π. P is one free Maxwell field. W counts a free massless chiral neutrino field with particle and antiparticle once. A real weight interpolates the sum. This excludes masses, other species, interactions, nonlinear evolution, backreaction and the interacting Standard Model.

| Domain | Left side | One | Three | Every real n in [0,5] |
| --- | --- | ---: | ---: | ---: |
| 0 < a ≤ 12/37 | a³(1+a²)³ᐟ² Cₙ | 0.035278259 | 0.024819717 | 0.008876542 |
| 0 < a < 1 | Cₙ | 0.010339 | 0.009387 | 0.008435 |

These are lower bounds under the hypotheses of the manuscript. The direct higher-spin comparison begins at 165/557. The overlap has width 579/20609. The unscaled coefficient diverges uniformly to positive infinity toward both open ends. Neither endpoint enters the state assertion. At n = 6 the row with index five has remainder −0.000068738 in scaled units. This diagnoses the limit of the integer certificate.

## Logical dependencies

Read Sections II, XIII–XVI of the manuscript for the assumptions and the passage from real pointwise estimates to the theorem. The physical inputs include the Unruh covariance, comparison subtraction, optical and matter identification, real mode stability, continued currents, trace and Wronskian relations, regular angular realization, convergence and permissible exchanges of limits. The numerical inputs require the validity of the inclusions, arithmetic libraries, outward conversions and the component estimates at higher spin. The inherited upper-spin scattering calculations are used as external premises. The included tables and proofs check their use here. This distribution does not regenerate the entire history of those scattering calculations.

The exact finite-temperature comparison keeps U = tanh(X/2) and the true transmission. The spin-two radial kernel and that comparison are inherited. The new ingredients are the joint lower-spin ledger, supplementary Weyl prices and the real-interval proof using the inherited components. See [the principal table](COVER_TABLE.md), [the formal input predicates](lean/PoleBudget.lean), [higher-spin inputs](lean/PoleHigh.lean), [the union proof](lean/PoleUnion.lean) and [the covariance calculation](checks/FromPowers.lean).

The scalar interior precedents include [Zilberman, Casals, Ori and Ottewill](https://arxiv.org/abs/2203.08502), [Zilberman, Casals, Levi, Ori and Ottewill](https://arxiv.org/abs/2409.17464), and [Alberti, Zilberman, Casals and Ottewill](https://arxiv.org/abs/2606.27859). The first reports a polar scalar vv crossing near 0.862 on page 4. For the Unruh constructions see [Gérard, Häfner and Wrochna](https://arxiv.org/abs/2008.10995) and Häfner and Klein on [fermions](https://arxiv.org/abs/2403.09261) and [bosonic Teukolsky fields](https://arxiv.org/abs/2602.09796). The latter excludes the inner horizon on page 3. See [the bibliography](references.bib) for the full references.

## Reproduction guide

Extract the archive into a fresh directory. Run the following from the directory containing this guide. Use a trusted copy of the checksum manifest. It detects file changes but does not authenticate itself. Create virtual environments and save outputs outside the extraction. The verifier checks the entire file set.

### Offline verification

Use Bash, Python 3.12 or later and standard Unix utilities. The numerical scripts require assertions enabled. Use `-B` to avoid bytecode in the extraction.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B src/verify.py
bash checks/rows.sh
bash checks/inputs.sh
~~~

The first Python command verifies the manifest, transcripts, original and revised worker digests, raw replay hashes and all named dependency lists. The row check compares all six rate pairs, rebuilds the ledgers in memory, checks the gravity sums in rational arithmetic and compares a separate per-row witness. It also checks the signed and ordinary tables against the independent integration logs and formal input arrays. The input tests deliberately damage isolated copies. A wrong active rate, missing table or changed file must cause failure. Both optimized Python modes must be refused.

### Kernel build

Use Linux with GNU coreutils and sed, Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) and a built Lake project whose dependency tree includes mathlib at 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Set `MATH_ROOT` to that project's absolute directory. The scripts use the compiled libraries below its package directories. No prebuilt proof objects are distributed.

~~~sh
bash checks/sources.sh
bash checks/full.sh
~~~

The source test makes seven separate changes and expects a digest failure for each. The full build uses a temporary copy, compiles all 37 earlier and six new modules, checks the 136 new results and 605 dependency lists, and pairs 44 original and ten independent controls with false statements. Expected diagnostic lines in the rejection transcripts are part of these tests. The last two proof files under [checks](checks) give seven further results. They are counted separately.

### Numerical verification

Activate a Python environment with python-flint 0.9.0 and NumPy. The recorded versions of NumPy were 2.6.0 on arm64 and 2.5.5 on Linux. For the C++ workers install a C++17 compiler, FLINT development headers and libraries with Arb and Acb support, GMP and MPFR. The raw reference builds use FLINT 3.6.0 on arm64 and 3.0.1 on x86-64. The Python interval bindings report FLINT 3.6.0. Use a scratch volume with enough space for temporary builds. The following jobs are independent.

~~~sh
bash checks/enclosures.sh
bash checks/workers.sh
bash checks/replay.sh linuxA
~~~

The enclosure script independently compares angular estimates, large-frequency bounds and all 470 signed charges. It repeats the charge calculation with adverse choices across six sets of raw inputs. Both implementations use the recorded radial results. The worker script requires Linux with Clang and its address and undefined-behavior sanitizers. It tests Release arguments, compares the full gain output at both precisions, and runs sixteen instrumented worker and precision checks. Leak checking is disabled. Computational workers use standard C++ threads.

The last command takes exactly one platform key, `linuxA`, `linuxB`, or `arm`. The two Linux keys denote separate x86-64 runs. The arm build uses the Homebrew prefix on Apple silicon. It also recomputes both spin-two rate tables and the extended tail. The script compares fresh results with the chosen platform's archive. An exact raw comparison is version and platform sensitive. The check of signed integer budgets across platforms is separate.

The replay logs record two checks of the same 120 files. Each platform directory has a replay.log for the corrected production package and a distribution.log for the public code. The latter records the hashes of the computational sources and fresh results before the final comparison. It omits the offline verifier, which reads the completed logs. The full arm64 gain sanitizer checks used the corrected production worker. The Linux sanitizer checks and full Release gain comparison in [the worker log](logs/workers.log) used the distributed version with fixed-size storage. The production transcripts retain the original compiler warning.

### Files and units

* [data/cover.csv](data/cover.csv) contains 65 rows. All credits and costs are in billionths after scaling. Columns ending in Plus and Minus refer to signed azimuth. The final four columns are lower remainders for weights zero, one, three and five.
* [data/weyl.csv](data/weyl.csv) contains 40 rows. The two signed losses are scaled. The price is the ceiling of their sum divided by x³(1+x²), with x the left spin edge. It is an unscaled cost in billionths.
* [data/signed.csv](data/signed.csv) compares 470 signed charges to the independent calculation and the adverse input test. Each row points to the original table and zero-based index. Fields g, p and w denote gravity, photon and Weyl. Costs, rounded requirements and spare amounts are scaled billionths.
* [data/ordinary.csv](data/ordinary.csv) resolves all 270 ordinary upper-spin cells in increasing spin order. The chart endpoints are in thousandths and component bounds are unscaled millionths. The uniform Weyl cost uses the supplementary estimate in the first four rows. The last three columns use the direct costs for one and three fields and the uniform cost for five.
* [data/witness.csv](data/witness.csv) gives every complete run's spare credit in units of ten to the minus eighteen. Mixing the worst panel before summation is a different test. The negative mixed entries at indices 47 and 57 are disclosed in Section VIII.
* [data/gravity](data/gravity) holds the common rate inputs and a historical comparison table. [data/replay](data/replay) contains six rate pairs. The ordinary upper-spin tables in [lean](lean) use millionths unless marked as scaled. Row 269 gives 12001 − 1186 − 476n millionths.
* [logs](logs) contains the six sets of 20 raw output files, relevant production transcripts, independent comparisons, kernel results and fresh digest comparisons. Platform labels replace machine names. Original worker hashes are retained. The transfer list in [src/worker_history.py](src/worker_history.py) permits only exact old and distributed hash pairs for changed workers. A fixed-size list in the gain worker preserves the order of the candidate paths and removes an initializer-list warning.
* [data/numeric-tokens.csv](data/numeric-tokens.csv) is an editorial inventory of the 33-page PDF. The numeric checks recompute the binding rows and prices, compare the main inequalities and signs and classify all remaining tokens against the derivations, figure scales, publication data or numbering. Superscripts joined by extraction are identified explicitly. This inventory provides no independent proof of an equation.

### Figures and printed values

With Poppler 26.12.0, use `pdftotext -raw manuscript.pdf extracted.txt` outside this directory. From here run `python3 -B checks/printed_values.py` with that text file's path as its argument. Different versions may change line ordering or superscript placement. The raw text digest is in [logs/numbers.log](logs/numbers.log).

To reproduce the plots, invoke [checks/figures.py](checks/figures.py) in a separate empty directory with the absolute path to the data directory as its argument. Compile each of cover.tex, budget.tex and channels.tex twice with pdfLaTeX, TikZ and mathpazo. The source submission includes the resulting vector PDFs.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
