# Certified Hawking fluxes and scalar spin response

Jannik Schilling

## Offline verification

Extract the entire archive in a clean directory. Use Python 3.12 and SymPy 1.14.0. Install the dependency in an environment outside the extraction directory. The supplied manifest requires exact membership. Run the following in the extraction directory.

```sh
python3 -B verify_all.py
python3 -B test_verifier.py
shasum -a 256 -c SHA256SUMS
```

All Python entry points reject optimized execution before imports of optional dependencies. The negative tests launch both optimization modes and change files only in a temporary copy. These commands do not call any network service or compile the solver.

The offline check reconstructs the serial stream from compressed polynomials and mode records. It verifies all job labels, both output digests per job, the five C++ inputs and the aggregate. Rational sums bound each field and mixture. Machin's formula with alternating remainder and integer square roots bound the Page fractions. The linear sign test and the eight partial sums use unrounded endpoints. The offline checks do not prove the physical inputs or regenerate scattering samples. The analytic estimates and correspondence between the equations and programs require mathematical review.

## Full reconstruction

The separate, paid replay requires the Modal SDK (tested with 1.5.3) and an authenticated personal profile in workspace jannik-21093. Run from a fresh extraction. This command leaves the archive unchanged and writes a new record outside it. Omit the argument for comparison alone.

```sh
MODAL_PROFILE=personal python3 -B replay.py ../new-replay.json
```

The guard checks the workspace and disallows token overrides. The image receives just the three translation units, replay.hpp and grproof/arb_core.hpp. It builds Clang C++20 with FLINT 3.0.1, GMP and MPFR on Ubuntu 24.04 x86-64. The release build uses -O2. The second uses -O1 with address and undefined behavior sanitizers, signed overflow trapping and no recovery. The linked distribution libraries are uninstrumented. The fresh run is recorded in evidence/replay.json. Job hashes are for standard output. The 706 main jobs and 74 additional jobs must match in both builds before the reconstructed input is sent to the serial aggregate. Timings and worker IDs can vary. The single-header arithmetic wrapper is included, with no sibling project dependency.

## Reading the evidence

- jobs.txt gives the order of the 706 lines of work. Each flux job in panels.zlib (ASCII after zlib inflation) has a panel header with twice spin, twice angular momentum, index, root count and tangent flag. Each poly block stores the decimal error exponent, length and pairs of integer Chebyshev coefficients in units of 10^-32. The integral row gives the leaf count and three outward intervals. Tail jobs contain one infrared or finite shell record.
- modes.txt holds 72 additional scalar samples followed by angular, ultraviolet and small-spin scalar bounds. The last three records precede the samples in enclosures.txt. The serial kernel retains supplementary scalar geometry records to keep the original byte stream reproducible. These records are outside the paper's conclusions.
- In certificates.txt each [i,j]e-p means the closed interval scaled by 10^-p. The species columns are f, H, entropy ratio, Page fraction, integrated angular response and its ratio to f. Partial rows give single and cumulative restricted energy and cumulative restricted angular rate. The balance row gives the zero and the two adjacent integer signs.
- maps.py verifies explicit real transformations. derive.py obtains them separately by solving polynomial equations. check_bounds.py tests barrier constants, disk conditions, panel coverage and the archived independent numerical probes in evidence/blind.jsonl and evidence/refine.json. Those probes have no certified truncation error and do not enter the proof.
- comparison.py uses only the included zero-spin table and fit rows. These were extracted after matching the full data hashes in evidence/blackhawk.txt at [the pinned modified distribution](https://github.com/cewasiuk/Spin-and-Charge-BH-Evolution/tree/0bd531eb948bd11549535a563b55f0d23671589b/scripts/greybody_scripts/fM). It recomputes the interpolant integral and left sum, comparing the latter to the archived native results in evidence/legacy.txt. This is a numerical normalization check on legacy data. No current BlackHawk executable is required.
