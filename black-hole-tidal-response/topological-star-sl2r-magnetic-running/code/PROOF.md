# Proof ledger and reproduction

## How to verify a claim

| Step | Executable evidence | Formal or analytic completion |
|---|---|---|
| Five-dimensional reduction | [Tensor engine](src/reduce.py) and [equations](evidence/reduce.log) | Exact rational identities modulo \(p^2=3sb/4\). The field equations, orientation, ansatz and radial conventions are specified in [SL2R_AND_SUGRA.md](SL2R_AND_SUGRA.md). |
| Electric weights | [General-degree substitution](src/electric.py) and [results](evidence/electric.log) | `Star.derivLow`, `comm_pm`, `casimir`, `raise_equation`, `return_factor` and both degree products. The representation and cap uniqueness arguments are in the static note. |
| Magnetic logs | [Frobenius implementation](src/magnetic.py), [all quotients](evidence/quotients.tsv) and [residuals](evidence/magnetic.log) | `Star.step_one` through `obstruction` give \(\beta_{ww}\) from the quadrupole recurrence at arbitrary coupling. [Supergravity.lean](src/Supergravity.lean) checks the supergravity witnesses for all columns. |
| Real and imaginary dynamics | [Flux calculation](src/flux.py), [matrix](src/matrix.py) and [horizon calculation](src/horizon.py) | `cap_integral`, `horizon_integral`, `fp_difference`, `fp_sign`, `frequency_sign`, `flux_square`, `heating` and limits. The Green identity and reality argument are given in [the dynamics note](DYNAMICAL_AND_QUADRUPOLE.md). |
| Quadratic sources | [Gaunt projection and inversion](src/parity.py) and [counts](evidence/parity.log) | `resonance_factor`, `no_pivot`, `scalar_parity`, `normal_parity`, `step_parity` and `triangular_step`. The all-degree extension follows by descending through the finite polynomial. |
| Dipole and quadrupole | [Integral and mass expansion](src/spin.py) and [results](evidence/spin.log) | `cancellation`, `energy`, `strict_energy`, `spin_signed`, `spin_square`, `quad_ratio`, `prolate` and `kerr_value`. The no-spin conclusion uses the endpoint assumptions. |

## Lean dependencies

The accepted files contain **215 theorem declarations**. Both were compiled with Lean 4.37.1, commit `6be762c4573d467cf3159beda61a8e74cc269a36`, and the installed mathlib tree at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The scripts use the existing remote build via `LEAN_PATH`. No packages need to be copied to the workstation.

* [Certificate.lean](src/Certificate.lean) contains 73 theorems, including operator identities on jets, one derivative proof using `HasDerivAt`, complete quadrupole \(w\)-source recursion to the \(ww\) log, the finite-part and sign results, and spin identities. See [the full axiom report](evidence/lean.log).
* [Supergravity.lean](src/Supergravity.lean) contains two sign lemmas and 140 explicit vector identities. For each degree \(l=1,\ldots,5\) and each of four unit columns \(j\), `row_l_j_kk` checks the four equations at step \(k=1,\ldots,2l+1\). That is \(4(3+5+7+9+11)=140\) steps, or 560 component equalities. These are instances of the same recurrence. See [the complete axiom report](evidence/rows.log).
* Both scripts append `#print axioms` for every theorem to a scratch copy. All reports list exactly `propext`, `Classical.choice` and `Quot.sound`. There are no proof holes, local postulates, native decision procedures or warnings in the accepted run. The separate negative tests are intentionally rejected.

In the generated file, `band` uses \(t=\ell+1-k\). Its coefficient \(L-t(t-1)=k(2\ell+1-k)\) vanishes on the final row. At that row the previous two vectors have zero residual without a logarithm. All preceding pivots are nonzero. The positive-sign witnesses are explicit polynomials in \(b,s\). `flip_band` changes the sign of the coupling and of the last two components. `neg_band` restores unit-source conventions for the last two columns. Index coverage, the identification with the radial equations and this chaining argument are audited outside the kernel. The witnesses can be checked without trusting [their generator](src/make_lean.py). The generator is also rerun and compared byte for byte.

## Interval arithmetic

The common [C++ driver](src/balls.cpp) uses Arb real balls and ACB analytic quadrature with one FLINT thread, no OpenMP and no parallel worker pool. All entries use exact integer inputs or ratios of balls. The interval tests demand both zero containment and a residual enclosed strictly inside \((-2^{-p+74},2^{-p+74})\) at working precision \(p\). Positivity requires strict separation from zero. The printed decimals are rounded for readability.

| Machine | Runtime | Precision | Assertions at each precision | Evidence |
|---|---|---|---:|---|
| `darwin` | Darwin arm64, FLINT 3.6.0 | 256, 512 | 4,246 | [log](evidence/darwin.log) |
| `limited` | Linux x86_64, FLINT 3.0.1 | 256, 512 | 4,246 | [log](evidence/limited.log) |
| `linux` | Linux x86_64, FLINT 3.0.1 | 256, 512 | 4,246 | [log](evidence/linux.log) |

Each run at one precision covers the following.

1. The derivative ladder at \(x=1,5/4,7/3\), degrees 2–10, all nonnegative weights. An independent [quadratic inversion](src/quad.hpp) tests 175 radial slots before angular projection.
2. All 80 magnetic entries at each combination of \(b=1,\ s=1/3,3/5,2\) and \(\lambda=0,1,-1,1/2,-3/2\). The 1,200 comparisons reconstruct the recursion numerically and evaluate the exported quotient polynomials separately.
3. Eight star points at \(b=1\) and four string points at \(s=1\). ACB integrates the original rational density on \([b,b+1]\) for the star and \([s+1/2,s+3/2]\) for the string. The callback rejects analytic boxes containing the pole. The goal and absolute tolerance are \(p-26\) bits and \(2^{26-p}\). The code demands success and a real-compatible complex enclosure. The exterior quadrature tests the primitive. The finite ingoing boundary constant is supplied by the symbolic calculation. No quadrature crosses the horizon.
4. The bubble and Schwarzschild limits, five rotations and the signed spin relation at several couplings. The cap reality conclusion is analytic. Interval arithmetic alone cannot prove exact zero absorption over a continuum.

## Data layout

* [coefficients.dat](evidence/coefficients.dat) contains 632 nonzero terms. A row \(l,i,j,u,v,w,n,d\) contributes \((n/d)b^u s^v\lambda^w\) to \(\beta_{ij}/(1-\lambda^2)\). The row and column numbers use zero-based \(w,v,z,q\) order.
* [density.dat](evidence/density.dat) has rows \(u,v,w,n\) for \(n r^u b^v s^w\) in \(240(r-s)^2{\cal T}\). [horizon.dat](evidence/horizon.dat) has rows \(v,w,n,d\) for \((n/d)b^v s^w\) in \(H_0\).
* [cap.txt](evidence/cap.txt) gives the \(\lambda=1\) solutions in matrix order. Each nested list is a field row, each column a unit source. [quotients.tsv](evidence/quotients.tsv) includes the identically zero entries.

