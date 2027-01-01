# Kasner response and quartic sign reversals on a curvature wall

Jannik Schilling · Research data and verification programs · 1 January 2027

This distribution accompanies the four-dimensional Weyl effective theory calculation. The density is an Einstein-side geometric source in the specified metric. The quartic crossing theorem concerns the GR background with incoming u = 2. Counts on the equal pair use the half-dual convention. A directional turn occurs at positive expansion. The numerical trajectories have no interval error bound.

## Verification

Unpack into an empty directory. Authenticate the ZIP against the separately published digest and check SHA256SUMS before executing code. From the directory containing this file, use Bash on Linux.

```sh
sha256sum -c SHA256SUMS
bash verify.sh
bash verify.sh algebra
bash verify.sh full
```

The default command needs only Python 3.12 and the standard library. It checks every distributed file, the pinned contents list, data structure, finite CSV columns and archived proof diagnostics under normal execution, -O and -OO. The checksum list covers all files except itself. The guard checks the exact contents record, recomputes the outer listing, rejects symlinks and unlisted files and checks source and replay digests. The ZIP digest supplies the external trust anchor. Keep caches, environments and new files outside the distribution.

For the other commands use CPython 3.12.3 on Linux x86-64 and install requirements.txt into an external environment. The algebra command repeats the Cartan calculation, shell division, scalar projection, root checks, rational and Arb checks, and reconstructs both coefficient files. The full command includes algebra, regenerates the 13 numerical data files and SVG in each interpreter mode, compares complete stdout and products, and checks deliberate mutations in disposable copies. The 105 case tests and exhaustive per-file sweep overlap. Each failure must have the expected integrity diagnostic. Run serially. Temporary files are removed on exit.

Exact replay uses Ubuntu 24.04, c++ (Ubuntu 13.3.0-6ubuntu2~24.04.2) 13.3.0, C++17, -O2, -fno-fast-math, -ffp-contract=off, -fPIC and -shared. The Linux object is compiled locally and checked before loading. A different compiler, CPU, numerical library or runtime can fail a byte comparison. A new platform requires a separate scientific review and new reference hashes. Do not disable checks. The linux-a label denotes the target profile. The arm64-run and linux-b logs are archived comparisons.

## Proofs

For a fresh kernel check use Lean 4.37.1 (6be762c4573d467cf3159beda61a8e74cc269a36) on PATH and set MATHLIB_PROJECT to an external built Lake project containing .lake/packages/mathlib at 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf and its dependencies. Use GNU awk or compatible awk and GNU sed. Run `bash verify.sh lean`. The driver works in a clean directory, checks all 77 declarations and their exact axiom lists, then tests 20 changed statements together and separately. Accepted statements depend on propext, Classical.choice and Quot.sound. The log of deliberate proof failures is evidence of rejection. The geometry, variational argument, root count by Descartes and Sturm, continuity and numerical evolution require separate reasoning.

## Guide

* src contains the harmonic polynomial generation, frame evaluation, conformal kernel, integration and comparison programs. Run via verify.sh so that input and product checks see the right working directory.
* checks contains the independent differential-form and proper-time calculations, translated scalar stresses, additional rational tests and mutation drivers.
* evidence/walls.json uses three curvature exponents as a key. Each row gives the three velocity powers, three acceleration powers and a rational string. There are 2,733 terms. In evidence/forces.json the energy and s1, s2, s3 fields omit acceleration powers and contain 5,264 terms. J, X2 and Y2 denote the cyclic cubic and the two separate quartics.
* Evidence includes the individual calculation logs, the Lean diagnostics and the archived grids. Each architecture has 11 state histories of 201 rows, a 377-row density comparison and a 161-row event grid. The two sets represent 13 trajectory files per platform. In turn.csv the horizontal coordinate is the II clock and both columns use the polynomial normalization. In events.csv the letters J, Q, M indicate cubic, unequal quartic and mixed tests.
* The ODE residual is divided by six times the square of the conformal expansion plus the squared shear norm. The rational and Arb comparisons are pointwise, with 3,376 comparisons per precision. The compact-interval sign argument does not require the numerical integration.

## Provenance

The input checksum list had SHA-256 ac72b198cce79a559930848448986203f184d049580baf162f557c98e3dc075f. The validation changes had digest b4ebde6cc25146108e1a5543ed917ec585470f37cf7ab2bff85a851cf7df07af. The checked input distribution used 76 protected paths and 17 replay products, hence 279 per-file checks in three modes. This public derivative has its own manifest and repeats the sweep over the expanded distribution. Machine names have been replaced by platform labels. The rational tables, CSVs, Lean mathematical source, C++ kernel and Linux replay product pins are unchanged.

The file evidence/validation.log includes the reference rejections and per-file test outcomes. Machine-specific path prefixes were removed and names of the eight input essays replaced by ordinal labels. The last section preserves the input manifest digest sequence with normalized labels. This is a provenance record only. Use SHA256SUMS at the distribution root for this release.
