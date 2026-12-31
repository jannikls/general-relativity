# Rotation-axis positivity of linearized gravitons at the Kerr inner horizon for every subextremal spin

Jannik Schilling · 31 December 2026

This supplement accompanies the monograph of the same title. Under its state, subtraction, interchange, angular, signed-current, scattering, continuation, interval and inherited high-spin assumptions, the linearized optical-shear coefficient is positive at both rotation poles throughout the open spin interval. Neither endpoint is included.

* The [45 polar cells](Table.md) give a lower bound of 0.042749097 for the **scaled** quantity a³(1+a²)³ᐟ² C on 0 < a ≤ 12/37.
* The [latitude implication](lean/LatitudeCover.lean) gives 0.013296 for the **unscaled** coefficient C at every latitude from 1580/6341 up to, but excluding, one. It inherits the continuum inputs for 333 rows. Those integrals were not recomputed here.
* The [real-spin join](lean/JoinAxis.lean) uses both bounds for the same observable. The general-latitude sign below 1580/6341 remains open.

The positive input is a lower integral over successful ground-state panels with the finite-temperature correction. A failed radial test incurs zero gain and leaves the mode eligible for the full applicable loss. The bounds refer to the integrated coefficient, with no assertion of modewise positivity or nonlinear evolution.

## Contents

| Path | Purpose |
| --- | --- |
| [data/cover.csv](data/cover.csv) | Exact rational endpoints, component integers in billionths of the scaled coefficient, net, and counts |
| [lean/Rows.lean](lean/Rows.lean) | The same low-spin data with endpoints measured in units of 1/7400 |
| src | Active C++17 and Python programs for angular enclosures, radial integration, two contour tables, loss sums and reconstruction |
| src/reference | Historical control data and algorithm. Its rates, conversion and bounds do not enter the claimed estimate |
| logs/A, logs/B, logs/C | Six archived numerical records, two precisions per system. Top-level stage logs retain completion markers. Detailed rates and interval outputs are under the precision and angular directories |
| scripts | Standalone numerical reconstructions, formal test driver, consistency checks, figure source and replay instructions in executable form |
| results/numeric | Rebuilt ledgers, tail checks, series comparisons, control output and selected compilation and execution records |
| results/formal | Axiom reports, inherited checks and expected diagnostics for the altered declarations |
| results/print | Numeric transcription record for the accompanying PDF |
| SHA256SUMS | SHA-256 hashes of the files in this archive except the manifest itself |

Earlier calculations in the same research program supplied the spin partition, scaled variables, initial graph and connection methods, contour tail construction, signed-current reduction and higher-spin estimates. The active implementation includes the signed moving-strip correction, a quadrant restriction, a residual bound for the logarithmic amplitude, a thermal covariance debit, corrected infinite remainders and bisection on the final eleven cells. The first 26 spectral results adapt earlier arguments. The proof checks a conditional implication. The interval software is outside the proof kernel.

## Reading the numerical records

In each record, 256 and 512 denote precision in bits. The two rate files have indices for contour parameter, inverse energy and scaled thermal frequency. The inverse-energy index in the second file is offset by seven. The value 99 signals an excluded box. It cannot authorize use of a rate on its own.

In angular/256 and angular/512 the jobs, index and gain files have corresponding lines. The first two gain fields are outward binary64 endpoints in decimal round-trip form. A line beginning with fail has no interval. The index gives the cell, bisection flag, spin interval, frequency interval and lower polar density in billionths. Debit entries are separate upward charges in units of 10 to the power −15 before the spin prefactor.

The Python ledger uses rational spin endpoints. The C++ cross file uses numerators over 7400. Each has 45 base records followed by 11 refined records for cells 34 through 44. Select the base records through 33 and only the refined records thereafter. Of 3827 selected panels, 3569 earn credit. Across 4575 jobs the six records share 4544 nonempty intersections and 31 common failures. Six failures occur in the selected mesh.

## Reproduction

Run commands in a disposable extraction at the archive root. The programs generate intermediate files. Verify the manifest before running them. Use Bash, standard Unix tools and Python 3.11 or later. The table checks below use the standard library only.

```sh
shasum -a 256 -c SHA256SUMS
bash scripts/compare.sh
```

Numerical reconstruction requires Python with python-flint, NumPy, mpmath and SymPy. The release calculation used Python 3.13, python-flint 0.9.0, NumPy 2.6.0, mpmath 1.3.0 and SymPy 1.14.0. C++ programs require a C++17 compiler and development headers and libraries for FLINT 3 with Arb, MPFR and GMP. Use the activated environment or set PYTHON to the absolute path of its interpreter. Optimized Python modes disable required assertions and are rejected.

```sh
bash scripts/verify.sh
bash scripts/cxx.sh
```

The Python driver checks the six archived records, the optimization guards, the 45 budgets at each precision, the tail with two vertical subintervals, three independent Frobenius point comparisons, the normal form and the infinite charges. The independent Python sum starts from angular and radial enclosures and the rate tables. The C++ driver rebuilds the sums with exported fees and checks the tail with four vertical subintervals in release and sanitizer builds. The latter requires compiler sanitizer support.

For full regeneration use a fresh extraction. The replay driver builds active programs sequentially and uses standard C++ threads for parallel regions. It performs an exact comparison with record A by default. Set MATCH to B or C to compare with the matching numerical platform. Record A used FLINT 3.6.0 on Arm and C used FLINT 3.0.1 on x86-64. Exact intermediate bytes can vary between platforms even if all intervals overlap and the final integers coincide.

```sh
bash scripts/replay.sh
```

The Linux probe commands below run release and instrumented tests. Use a disposable extraction, since one check temporarily corrupts and restores a copy of the input ledger. Deliberate negative tests cause expected aborts. The instrumented run samples three cells per rate program and 205 radial boxes at each precision and checks the extended tail and full ledger. Leak detection was disabled and linked libraries were not instrumented. A GNU compiler warning in an inlined vector assignment was observed. No sanitizer defect was reported.

```sh
bash scripts/probe.sh release
bash scripts/probe.sh
```

The active gain entry point uses jbox.hpp. The older function in dbox.hpp is not the certified route. The optional historical control launcher is separate. The optional check96.py comparison requires external low-precision diagnostic files and is not used by the reproduction commands.

## Formal verification

Use Lean 4.37.1 with the matching built Mathlib and dependencies. Set MATHLIB_PACKAGES to the absolute directory containing the built mathlib package and its sibling packages. The driver uses prebuilt libraries in those packages and builds the supplied proof modules in the extraction.

```sh
bash scripts/formal.sh
```

The three target proof modules have 69, 33 and 21 theorems. All 123 dependency reports use standard axioms only. The driver regenerates the queries, checks unchanged controls, requires local errors in 42 modified declarations and performs 12 additional live tests. The supplied negative diagnostics document expected failures. They are separate from the successful target modules.

To regenerate the three illustrations, run python3 scripts/figures.py with pdfLaTeX, TikZ, Palatino and Pazo Math installed. The figure inputs are the selected budgets and indexed radial enclosures. The plots contain no raster objects.
