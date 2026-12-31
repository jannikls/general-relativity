# Standard Model selection and one-loop weights of four-dimensional Euclidean de Sitter saddles

Jannik Schilling · 31 December 2026

This supplement contains source, formal declarations, compiler diagnostics, numerical enclosures and plotting files. It contains no third-party articles, libraries or compiled objects.

## Verify the records

Use a clean extraction. The inventory includes every file except its own digest list. Put any additional files outside the extracted tree. Use ordinary Python with assertions enabled.

```sh
python3 -B verify.py
```

The default path uses only the Python standard library. It checks the inventory and the compiler records, recomputes all common interval endpoints as rational numbers, compares the independent numerical outputs and checks the reported exponents and decimal cells. The manifest checks consistency. For provenance compare the digest of the original ZIP with the separately distributed SHA256SUMS.

To repeat the symbolic and independent numerical calculations, use Python 3.12 with SymPy 1.14.0 and mpmath 1.3.0. The comparison includes printed output, which can vary between versions.

```sh
python3 -B verify.py --symbolic
```

The files in src have the following roles.

| File | Content |
|---|---|
| Cert.lean | Thirty algebraic, order and continuity results, including the two half-period ranges |
| mutants.py and make_cases.py | Twenty-seven single-statement modifications and an optional generator for a separate scratch directory |
| exact.py | Rational field sums, weight lattice, radial equations, action and exact root counts |
| check_fields.py | Sections II–IV, including independent curvature matrices, all starting sign patterns and all central subgroups |
| check_geometry.py | Sections V–VI, including the asymmetric case, derivative sign variations and two roots at one coupling |
| coefficients.py | Bracket coefficients, fold polynomial and Appendix A moments |
| check_values.py | Independent point values from the extremal functional, stationary action, field traces and charges |
| check_spectrum.py | Independent Hurwitz continuation by square shells |
| cert.cpp and build.sh | Serial C++17 ball calculations and the two compiler configurations |
| quantities.py | Exact exponent comparisons, interval-to-decimal tests and optional text comparisons |
| remote.py | Optional serial SSH transport for new compiler and ball runs |

The five main theorems use geometric and analytic inputs proved or cited in the text. The formal file covers specific implications. For example, allQuotients assumes lift data, leading assumes the two volume ratios, heat starts from the signed field coefficients, and threshold starts from a reduced eigenvalue expression. The formal component does not construct spin bundles or prove the heat expansion, the elliptic identities or the Mellin tail estimates.

## Repeat the builds

The optional live mode expects two SSH aliases for Linux machines supplied by the reader. Set LEAN_HOST and ARB_HOST to those aliases. Set LEAN_BIN to the remote directory containing the Lean executable and LEAN_PACKAGES to the remote directory whose immediate children contain the prebuilt Mathlib library and its dependencies. All paths refer to the build machine. The runner reads the libraries in place.

* Use Lean 4.37.1, commit `6be762c4573d467cf3159beda61a8e74cc269a36`, with Mathlib `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The compiler uses two threads. The version and revision are checked. The baseline must compile cleanly. The only allowed dependencies reported by the axiom printer are propext, Classical.choice and Quot.sound. Each changed file must fail with its own diagnostic. These tests establish sensitivity to the specified edits.
* The numerical host needs clang++, FLINT 3 with Arb, MPFR, GMP, the Clang sanitizer runtimes, GNU time and systemd with delegated memory control. The build uses a 2 GiB memory limit and disables swap. It checks both settings before compilation. A failed limit check aborts the run. The two build modes are optimized Release and combined AddressSanitizer and UndefinedBehaviorSanitizer. Sanitizers instrument the driver. The script runs both precisions serially.
* The runner uses batch SSH, a fresh private directory for each job and an exit trap. It checks transmitted hashes and verifies removal via a new connection. Temporary transcripts are kept outside the package. The live path compares four new runs with the entire archived intersection.

```sh
python3 -B verify.py --live
```

Alternatively run the source files in disposable directories on suitable build hosts. Compile Cert.lean with its Mathlib dependencies on LEAN_PATH. Use `python3 -B src/make_cases.py "$destination"` with an empty destination outside this tree to generate individual edits. Compile each edit in isolation. For the numerical calculation copy cert.cpp and build.sh to a disposable directory and invoke Bash there. Use the same memory controls for a capped run. The driver accepts either 256 or 512 as a precision argument.

## Reading the evidence

The eleven numbered logs contain 44 fresh evaluations. Sets 01, 04, 07 and 10 used Apple Silicon with FLINT 3.6.0. Sets 02, 05 and 08 used capped Linux builds. The other four sets used a second Linux environment. Both Linux environments used FLINT 3.0.1. Leak detection was enabled on Linux and disabled on Darwin. The records retain source hashes, compiler settings, measured resources, ball outputs and exit markers. Machine paths and temporary context have been omitted. The largest measured capped peak was 247140352 bytes.

The log of the formal computation retains input hashes, axiom lists and error headers. The other logs are the standard output from the corresponding mathematical programs. The interval table records the maximum lower and minimum upper endpoints across all 44 runs for each of 62 quantities. The 56 separate nonspectral values in check_values.log use the triangle parameter for the two-point blowup, converted to a square cut before comparison. The four shell quantities are point checks with analytic truncation estimates. The two remaining columns are positive error bounds in the Mellin method.

In the interval table, nu is the positive vacuum Page root, R is the squared section ratio and N2 is the scale L. The flux suffixes give twice the two periods. The plus and minus inverse rows use couplings one quarter, one half and three quarters, in that order. The delta suffix means the total action difference multiplied by alpha. The SMformal suffix records a curvature evaluation even when the minimal matter bundles are obstructed. The BL suffix denotes the extended massless spectrum. Neither entry includes gauge running, integrations over matter kernels or finite-stress corrections to the vacuum metric.

## Manuscript numbers and figures

The file evidence/numbers.tsv lists 2621 numeric tokens in the order obtained by Poppler 26.12.0 in raw mode. A token is a digit string with any immediately joined decimal or version components. Signs, fractions and scientific exponents are checked in context for the reported results. Page and equation numbers, bibliography, tables, figure labels and body sections have distinct origins. The ledger records typography as well as physics. It is not a count of independent physical measurements.

With the matching article PDF outside this directory, the following commands compare the extracted token stream and the reported quantities.

```sh
pdftotext -raw ../manuscript.pdf ../article.txt
python3 -B src/quantities.py ../article.txt evidence/numbers.tsv
```

Text ordering can depend on the extractor version. The interval and symbolic checks can be run without a PDF. The three vector plots are supplied as TeX drawing sources with sampled coordinates. Compile each twice with pdfLaTeX in a separate directory with TikZ and mathpazo installed. Their plotted paths illustrate the analytic relations. Root tests and bounds use the underlying functions.

For the previously known zero-free unified representation, the metric constructions, the charged Page limit and the heat normalizations, see the source attributions in the accompanying article. The saddle ranking remains restricted to the indicated catalog and branches.
