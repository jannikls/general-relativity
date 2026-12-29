# Radial breather obstructions and interval certificates

**Jannik Schilling**

Companion to *Rigorous Nonexistence of Small Radial Breathers for the 3+1-Dimensional Sine-Gordon and φ⁴ Equations*.

The two calculations measure an obstruction to regularity at the center of a decaying periodic orbit. The exclusions apply in the paper's time-even, radial, finite-energy class near the positive ground-state branch, with its temporal Wiener norm and center bound. The extra well correction concerns a matched expansion. The calculations establish no evolution or lifetime estimate.

## Check the records

From a clean extraction of the archive, enter the directory containing this file. The default check requires Python 3.10 or later and its standard library. No network connection or pre-existing project checkout is needed.

```sh
python3 -B verify.py
```

The check reads the whole manifest, compares the recorded outputs with eleven pairs of build records, checks the shooting and strip data, and verifies the leading well enclosure against the second integration. An independent interval calculation uses integer square roots and rational arithmetic with outward rounding. It evaluates the Bessel and ordinary Struve formulas, the angular moments and all 22 entries of the scalar reduction. It also checks the contour error, the corrected Robin comparison and the extra well finite-part allowance. Thirteen negative controls bypass the digests and require rejection by the corresponding numerical or structural tests.

The optional algebra check uses SymPy. The archived text was generated with SymPy 1.14.0. Other releases may print equivalent expressions differently.

```sh
python3 -B verify.py --symbolic
```

## Recompute the enclosures

Use a C++20 compiler and development headers and libraries for FLINT 3 with Arb, MPFR and GMP. On a system with separate development packages these are typically `libflint-dev`, `libmpfr-dev` and `libgmp-dev`. Use `CXX` for the compiler executable and `FLINT_PREFIX` for a nonstandard installation containing `include/` and `lib/`. The macOS default prefix is `/opt/homebrew`.

```sh
python3 -B replay.py --quick --negative
python3 -B replay.py --tasks shoot well strip
python3 -B replay.py
```

The first command rebuilds the Bessel and reduction programs with the saved inputs for the reduction. It also alters two temporary copies and requires specific failures for the sign of a Bessel term and the logarithmic resonance. The second runs the shooting, triangle integration and strip checks. The third rebuilds every producer, supplies freshly generated inputs to the reduction, and compares each output byte for byte with the corresponding record. All programs run sequentially in a disposable directory. The long variation, direct integration and refined shooting calculations can take considerable time. Add `--sanitize` with a compiler supporting AddressSanitizer, UndefinedBehaviorSanitizer and signed overflow traps. A compiler diagnostic on stderr, a failed inequality or a different outward endpoint stops the replay. A different endpoint warrants inspection even if two intervals overlap.

## Reading the certificate

Each row `name [a,b]e-d` encloses the named real number between the two integers multiplied by 10 to the power −d. The endpoints are rounded outwards. The 30 common significant digits in `K=2Res` belong to the twice-residue convention for real cosine coefficients. The corresponding magnitude of the half jump is π times that interval divided by two.

| Task | Producer under `src/` | Archived output under `records/` |
| --- | --- | --- |
| `shoot` | `first.cpp` runs the real and imaginary shots | `base.txt` lines 1–7 |
| `well` | `first.cpp` uses triangle moments with 748 rows | `base.txt` lines 8–12 |
| `variation` | `cloud.cpp` and `variation.hpp` evaluate the auxiliary well finite part | `base.txt` line 13 |
| `coarse` | `cloud.cpp` and `outer.hpp` compute the first outer brackets | `base.txt` lines 14–16 |
| `strip` | `cloud.cpp` and `strip.hpp` enclose 129 columns, grouped by index modulo 16 | `base.txt` lines 17–32 |
| `direct` | `well_check.cpp` uses 1,080 rows and direct upper integration | `direct.txt` |
| `bessel` | `bessel.cpp` compares the two closed forms with the moment sum | `bessel.txt` |
| `inner` | `inner.cpp` evaluates the second sine variation and the logarithmic coefficient | `inner.txt` |
| `outer` | `outer.cpp`, `real.hpp` and `path.hpp` refine the shots and finite parts | `outer.txt` |
| `reduce` | `reduce.cpp` combines the input intervals and analytic error budgets | `reduce.txt` |

With `--tasks` only the listed producers are recomputed. A selected reduction uses saved values wherever an input was omitted. The two well integrals share a recurrence and a Volterra identity. Their distinct features are the upper integration method, truncation orders and arithmetic precisions.

The refined exterior estimate first improves the bound on the weighted tail of q from 2 to 1.01 in units of 10⁻²³. The Robin correction is then bounded by 9.1809 × 10⁻⁶¹ plus 10⁻¹⁰⁸, below the response margin 10⁻⁶⁰. The test in `repaired_robin` rejects the original loose envelope. The well moment uses the factor a²/j at index j−2. The angular product for the second sine variation gives weight two to the constant row.

## Provenance and limits

The six numeric streams, the symbolic transcript and the computations from which they came predate this serial distribution. `records/replays.json` summarizes the archived x86-64 release and instrumented runs, including their input, executable and output digests. Source names in this summary have been aligned with the file table. The distributed C++ sources use a local header and namespace, an ordered serial loop in place of parallel evaluation, and an updated comment. Historical input hashes refer to the earlier files. `SHA256SUMS` covers the files actually distributed here.

The records are unsigned. The checks test their internal consistency and the stated numerical relations. A separate copy of the archive digest is needed to detect replacement of the entire archive. The default check accepts the stored outputs of the high-order recurrences as inputs. Use the complete replay to regenerate them. Neither command checks the analytic proof of reduction from the differential equations.
