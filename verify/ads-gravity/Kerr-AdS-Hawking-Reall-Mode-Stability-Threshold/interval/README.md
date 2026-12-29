# Stationary intersections at R = 3/5

The angular index starts at zero. Each row of `roots.txt` gives m, j, expected orientation, a and λ. The decimal centers specify closed boxes of radius 10^-65 in a and λ. The 31 rows of `endpoints.txt` use orientation zero for an exact fixed spin. Their last column seeds Newton iteration in λ. Only the final interval inclusion with an explicit derivative bound is used as evidence.

The source uses the bundled C++ header `../include/grproof/arb_core.hpp`. Install a C++20 compiler and development headers and libraries for FLINT 3 (Arb and Acb), GMP and MPFR. Use Python 3.10 or later with python-flint for the phase count. The tested Python binding is 0.9.0. Set `FLINT_PREFIX` if the headers and libraries are in a nonstandard prefix, and `CXX` if the compiler differs from clang++. Both build modes are serial. The optional instrumented build needs a compiler and runtime supporting ASan, UBSan and `-ftrapv`.

From this directory a fresh release calculation takes all 45 inputs, in order, and computes the phase count on its own output.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
python3 -B run.py --save fresh.log
```

To compare both builds use `python3 -B run.py --both` instead. The option `--save FILE` requires a new file and interprets relative paths from this directory. All executables are temporary. To repeat the four rejection tests, run `bash controls.sh`. They use a positive control on a one-node angular branch and fail on an incorrect node count, opposite slope sign, displaced spin and changed boundary condition. The control script also requires `shasum`.

## Evidence

* `release.log` and `instrumented.log` are the original 896-bit computations with Clang 18.1.3 and FLINT 3.0.1. Both files have SHA-256 `dbb9840ad3e87e2b28ae547b51acde9002bd78f09ebc4db0c721bf029196df91`. The published translation unit differs from that run only in its introductory comment.
* `flint-3.6.0.log` and `replay.log` record a new serial release integration using the supplied source and its phase calculation. All 14 root blocks are byte-identical across the two library versions. Among the fixed-spin blocks, 11 displayed error radii for a and 3 for ν differ, with the same midpoints. The records agree on every inclusion, node count, sign, phase and index.
* `controls.log` records the separate rejection tests. Sanitizers instrument the application translation unit. FLINT and the shared libraries are common dependencies.
* `../count/README.md` explains the phase count over every angular index, including the upper and lower form bounds.

Each `input` block records the angular partition and number of nodes, the enclosures for a, λ and ν, and the real Jacobian determinant. `sum_over_radius` bounds the sum of absolute components of the inverse interval Jacobian times the center residual, divided by the input radius. Root blocks additionally give the absolute complex Jacobian determinant and the growth derivative with respect to spin at fixed R. The phase data give the lift of the argument of y, the phase integral, the lift for the physical minus solution, and the complex logarithmic derivative with respect to z at the outer boundary. The log field `phi` is the integral subtracted from `arg_y`. The phase in (F1) of the manuscript is `arg_v`.

The algorithm, convergence estimates and inclusion argument appear in the monograph under “Certified intersections and an opposite-sign counterexample” and the following subsections. A strict sign is accepted only when the whole real ball has that sign. The norm, phase and node tests apply over the full input boxes. Neither the finite list of local roots nor the signed change alone rules out additional canceling pairs.

## Two extra fixed-spin records

For m = 16, j = 0 and 1 we also check a window about a₀ = 0.992899433997 outside the counted segment. Both labels fail the stationary test throughout |a − a₀| ≤ 10^-12. Here is the eigenvalue variation estimate used by these two records.

Write d = 1 − u², B = d(1 − a²u²), C = Ξ(m − 2u) − (aw + 4a²u)d and V = −8awu − 3B″/2 − b. The normalized angular quadratic form for λ is the integral of B|S′|² + (C²/B + V)|S|². Here aw = ma²Ξ/(q + a²), with q = 9/25. Direct differentiation on the window gives Ξ > 0.014, |aw| < 0.2, |∂ₐ(aw)| < 33, |V| < 20, |∂ₐV| < 300 and |∂ₐB| ≤ 145B.

Since d/√B ≤ 1 and ∂ₐ(ma²/(q+a²)) = 2maq/(q+a²)², we have
|∂ₐC − (Ξ′/Ξ)C| / √B ≤ (Ξ·2maq/(q+a²)² + 8a/Ξ)d/√B < 600.
Thus |∂ₐ(C²/B)| ≤ 1035 C²/B + 600 by 2|s| ≤ 1 + |s|². The pole powers are fixed, and the regular angular eigenvalue is simple. Differentiating the normalized form therefore gives |λ′| ≤ 1100(λ + 20) + 1000 < 31000 while |λ| ≤ 7. Both center values have modulus below 6.3, so a first exit from this range is impossible. The variation is at most 3.1·10^-8.

The program bounds the real radial residual on spin and eigenvalue radii 10^-12 and 5·10^-8 by adding the corresponding derivative error bounds to the central enclosure. The `window_mismatch` balls exclude zero for both labels. This argument makes no claim about other labels or a continuation of the signed count above 0.90.
