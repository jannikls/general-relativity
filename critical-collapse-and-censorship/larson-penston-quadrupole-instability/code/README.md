# Local visibility, quadrupole growth and sonic regularity in relativistic self-similar fluid collapse
**Jannik Schilling · Computational companion**

The Ori–Piran local visibility threshold on the specified shooting family rounds to **0.010485125355808154923292571600749963167234**. The error about that printed centre is less than 3 × 10⁻⁴³. The polar exponent has derivative at least 23191/6675 > 3.4743071161. At fixed pressure the worst width ratio to the earlier 0.079 bracket is 4,876.54 to two decimals. Exactly 42 of 98 panels exceed 10,000. The analytic sonic condition follows from Lipschitz reconstructed density amplitude for a continuous matched state on the analytic background in the specified gauge. Pressure analyticity at zero remains open.

## Offline replay

Extract the ZIP into an empty directory. From its root run

    python3 -B verify_all.py
    shasum -a 256 -c SHA256SUMS

The first command needs only the Python 3.12 standard library. The second is an optional independent integrity check. On GNU/Linux one can also use sha256sum. The verifier sets scalar BLAS and OpenMP thread counts to one and works without network access, credentials, parent projects or precompiled executables. Temporary builds use a separate directory. Keep the unpacked tree free of additional files while checking its manifest.

The default run checks the two native streams per program against each other and against every job digest, source digests, the fold residual and pressure rounding, background joins, sign bracket, exterior signs, count records, derivative inequalities, strict disk containments and width ratios. It regenerates the predictor table and checks the 98 numerical midpoints. The independent solver values are diagnostics. Integrity and postprocessing alone cannot validate a radial enclosure.

## Repeating the enclosures

Use x86-64 Linux, GCC with C++20, FLINT 3.0.1 including Arb, MPFR and GMP development headers. The paired builds used Ubuntu 24.04 with g++, libflint-dev, libmpfr-dev and libgmp-dev. Extended precision must have 64 significand bits with round-to-nearest. The compiler must honor the disabled contraction and fast-math flags. Run one of

    python3 -B verify_all.py --native
    python3 -B verify_all.py --sanitize

The first recompiles and executes all optimized groups serially. The second repeats both optimized and instrumented builds, including address and undefined-behaviour checks and signed-overflow traps. Both compare each group bytewise by digest and compare the joined streams directly. They recompute visibility before using the freshly generated background in the spectral programs. These are long CPU runs. A build on a different arithmetic platform is not an equivalent replay.

Each JSON record contains the inputs, precise compiler flags and options, job indices, architecture, library version, elapsed times and a pair of stdout SHA-256 digests per job. The public records retain computational fields and omit cloud account and worker identifiers. Each .release and .sanitize file concatenates stdout in increasing job order. The inputs and both streams are covered by SHA256SUMS. The arithmetic and analytical trust assumptions are detailed in the article and in [the spectral notes](ANALYTIC_BRANCH.md).

## Independent calculations

Install the two Python packages in requirements.txt in an environment outside the extracted tree. These tests also use a C++17 compiler, GMP with gmpxx, and a POSIX shell. On macOS the build helper locates Homebrew GMP. Run

    python3 -B verify_all.py --checks

This repeats the four-dimensional tensor identities, spherical and isothermal algebra, 2,000-slice sonic test, independent 40 by 80 exterior cover and adversarial sonic series, verifies the three saved numerical logs and rebuilds representative independent ODE solves. The first two lines of each log hash the actual source and argument file, named shoot.cpp and trials at execution time. The variants are rebuilt in temporary storage from shoot.cpp by refine.py and polish.py. Use --full instead of --checks to rerun all 234 independent numerical cases serially. The intentional failures labelled REJECT are negative controls. An underresolved isothermal diagnostic at order 114 was retained. The certified bracket uses the infinite exterior estimate.

## Reading the data

* [Visibility](VISIBILITY_CERT.md) gives the regular chart, direction and local causal interpretation, with the original inclusion and the tighter rounding argument. The first visibility record lists pressure, chart time, w, V, d, the derivative of w with respect to chart time, and the two shooting coordinates. An interval formatted [a,b]e-n means [a,b] times 10 to the power −n. The remaining twenty records have twelve real coefficient intervals and one uniform error per coordinate.
* [The spectral construction](ANALYTIC_BRANCH.md) explains the two circles and the derivative losses. In [curve.tsv](curve.tsv), columns ending in e-9 are in units of 10⁻⁹. The predictor uses the listed origin, which is zero for the first fourteen rows. The last two columns are rounded outward. Use the exact integer records for the sharp derivative bound. The source of the interpolation samples is the author's preceding quadrupole calculation. Samples only choose predictors.
* [Regularity](REGULARITY_COROLLARIES.md) gives the Jacobian convention, fractional density coefficient and scope of the physical comparison. The literature comparison is conditional on the external profile satisfying the stated data. The theorems use the independently enclosed shooting family.
* [midpoints.tsv](midpoints.tsv) contains one independent high-precision diagnostic per panel. Its printed digits do not change the certified radii. To regenerate the three vector plates in a working copy use python3 -B make_figures.py with pdfLaTeX, Palatino and mathpazo installed. TeX distributions may produce different font bytes.

Only the named frequency disks are counted. The end of the pressure interval is a validation cutoff. Global escape, an unrestricted spectrum and nonlinear fate are outside the claim.
