# Massive spin two on Kerr

Jannik Schilling, 28 December 2026

Extract this directory on its own. Run `python3 -B verify.py` with standard Python 3.12 for the offline check. It checks every file against the inner manifest, exercises every Python module with both optimization flags, checks the recorded outputs and cover, and repeats two rational calculations for the shift obstruction and the horizon crossings. Optimization disables assertions and is refused before imports.

## Full computation

Use an isolated Linux compute host. The reference environment is Ubuntu 24.04 x86-64, Python 3.12, GCC 13, FLINT 3.0.1 with Arb, MPFR and GMP. Install build-essential, libflint-dev, libmpfr-dev and libgmp-dev, then install the packages in requirements.txt. Run

```sh
python3 -Bu verify.py --full
```

This sequential driver compiles in temporary storage and uses at most four native solver threads at a time. It requires no sibling repository, service account, downloads during replay, TeX installation or prebuilt binary. Exact byte comparisons target the stated versions. The driver fails on compiler diagnostics, nonzero status, diagnostic stderr or differences from the transcripts. The sanitizer build instruments the solver with ASan, UBSan and signed overflow traps. System libraries are linked as distributed.

## Reading the calculation

* `algebra.py` checks the tensor and scalar identities, the constrained energy matrices and spectral algebra with the support of covariant.py, geometry.py and boundary.py. It compares regenerated energy.inc with the actual input. Its transcript includes ancillary separated estimates outside the three main results.
* `witness.py` uses integers and rational square root bounds. `angular.py` rebuilds the angular form by blocks. `crossings.py` verifies the two horizon brackets and divisors. `barriers.py` regenerates spherical_bounds.inc in private storage.
* `spin2_gen4_cert.cpp` uses the two included grproof headers. Parts 0 through 32 cover the geometry and all continuation intervals by residue class. The first four also perform the central convexity test, six point shots and two mass sweeps from spherical.inc. Part 33 checks the joins, anchors, generator bounds, obstruction, Bernstein inequalities and limiting solve. The individual reference digests in records/shards.tsv partition records/records.log in that order. The larger central disk need not pass the unused path positivity flag.
* `tube.inc` contains trial polynomials, with ascending powers of the centered unit spin variable and triples of separation parameter, angular parameter and growth. The differential defects and interval inclusions certify the result. The driver repeats part 33 with the join precision changed from 120 to 96 bits to use the exact slab tilt convention. Both passes are required in each build. `tilt.cpp` also compares the tilts and checks the horizon ranges.

The archived numerical output and symbolic checks can be replayed independently of the paper. The gauge, boundary, compactness and spectral arguments in the paper require mathematical review. This package does not provide a formal proof assistant derivation.
