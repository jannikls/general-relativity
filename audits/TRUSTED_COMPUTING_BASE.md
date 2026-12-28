# Trusted Computing Base & Verification Audit Summary

This document summarizes the mathematical assumptions, computational dependencies, independent checks, and remaining caveats across the **9 distinct monographs** released in `jannikls/general-relativity`.

**Status:** Every manuscript here is a **pre-peer-review computer-assisted proof**. Passing automated verification suites and cross-architecture replays demonstrates deterministic reproducibility of the finite bounds under the stated arithmetic models; it is not a substitute for independent human mathematical peer review.

---

## Common Verification Hygiene

Across all 9 standalone code archives:
- **Assertion enforcement:** Python drivers refuse optimized execution (`python3 -O` / `-OO`) before running proof logic and enforce AST screens banning raw `float`/`complex` literals on certified paths.
- **Native compiler guards:** C++20 verification kernels reject `NDEBUG` and `-ffast-math` at compile time, validate IEEE round-to-nearest mode where binary64 intervals are used, and are tested under AddressSanitizer, UndefinedBehaviorSanitizer, and `-ftrapv`.
- **Ball arithmetic:** Arbitrary-precision enclosures use **FLINT / Arb** (`arb_t`, `acb_t`, `python-flint`) with outward-rounded endpoints.
- **LaTeX reproducibility:** Every PDF compiles cleanly with zero errors, zero warnings, zero overfull/underfull boxes, pure vector figures, and deterministic metadata suppression for byte-identical isolated rebuilds on TeX Live 2022 (`pdfTeX 1.40.24`).

---

## Per-Paper Trusted Computing Base (TCB) & Scope Notes

### 1. Kerr Geodesics (`preprints/kerr-geodesics/`)
- **`Kerr-Resonance-Multiplicity.pdf`:**
  - *TCB:* C++20 custom outward-padded binary64 interval/affine arithmetic (`outer.cpp`, `opt.cpp`) with 170-bit Arb lookup tables (26,412 entries) + 760-bit Arb root isolation and FLINT exact integer polynomial factorization (degree 36 for $a_{\rm c}$).
  - *Scope:* Exterior future-timelike regular bound tori ($0 \le a < 1$, $0 < E < 1$, nonzero radial and polar amplitudes). Excludes extremal Kerr and zero-amplitude boundary orbits.
- **`Fourfold-Kerr-Isofrequency.pdf`:**
  - *TCB:* Arbitrary-precision FLINT/Arb interval Newton contractions on a nonresonant frequency cube of radius $10^{-108}$, cross-checked against 384-bit Boyer–Lindquist Christoffel ODE integrations ($>53$ digits agreement).
  - *Scope:* Fixed spin $a/M = 0.99999$; proves existence of at least four distinct bound tori per frequency triple in the certified cube, plus corank-one cusp and swallowtail singularities and global $\operatorname{sgn}(\Omega_\phi) = \operatorname{sgn}(L_z)$.

### 2. Black-Hole Superradiance (`preprints/black-hole-superradiance/`)
- **`Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf`:**
  - *TCB:* Combines analytic energy/current reductions with C++20 FLINT/Arb + outward-padded binary64 radial transport and 256-bit Arb Bernstein-ellipse Rouché & fixed-charge Hessian concavity checks across all 220,479 retained dipole tuples (`0` undecided; 48 Rouché patches, 14,784 tensor samples, 288 Hessian cells). Verified byte-identical across Apple ARM64 and x86_64 Linux.
  - *Scope:* Neutral ($q = 0$) massive separated test Klein–Gordon field over all subextremal 4D Kerr–Newman black holes ($a^2 + Q^2 < M^2$, $\mu > 0$, all $\ell, m$, all radial modes). Explicitly distinguishes fixed-charge concavity and strictly negative charge-squared derivatives from indefiniteness of the unused full three-variable Hessian at an interior point. Excludes electrically charged fields ($q \neq 0$), nonlinear backreaction, transients, and exact extremality.

### 3. Black-Hole Ringdown & Strong Cosmic Censorship (`preprints/black-hole-ringdown-and-scc/`)
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`:**
  - *TCB:* Native C++20 FLINT/Arb Taylor-model contractions (`model.dylib`) joining validated Leaver continued fractions across $0 \le a < 1$ to extremal double-confluent Heun matching as $b = \sqrt{1-a^2} \to 0^+$.
  - *Scope:* Twelve tracked gravitational quadrupole branches ($s=-2, \ell=2$: $m=2, n=0\ldots 7$ and $m=1, n=0\ldots 3$). Does not claim completeness over untracked overtones.
- **`Kerr-dS-Real-EP3-SCC.pdf`:**
  - *TCB:* 400-bit `python-flint` / Arb Taylor-series transport + Rouché winding proofs for the two real-parameter cubic exceptional points ($EP_3$), paired with an analytic global high-$m$ prograde photon-orbit proof of $\beta < 1/2$ for all uncharged rotating subextremal Kerr–dS black holes and all finite $\mu \ge 0$.
  - *Scope:* Linear separated exterior scalar mode problem; the analytic high-frequency $\beta < 1/2$ step is prose-verified rather than machine-checked, and nonlinear Strong Cosmic Censorship and interior transmission require separate arguments.

### 4. Critical Collapse & Cosmic Censorship (`preprints/critical-collapse-and-censorship/`)
- **`Choptuik-All-Ell-Mode-Stability.pdf`:**
  - *TCB:* Conditional on the published Reiterer–Trubowitz (2019, *CMP* 368; `arXiv:1203.3766` Eq. 60b) exact existence enclosure for Choptuik's critical spacetime, imported via `RefAplusB.dat` ($d_{\rm bg} < 3.61 \times 10^{-40}$). Uses C++20 FLINT/Arb + explicitly bounded binary64 finite-product kernels, signed return maps ($\ell = 0, 1$), null energy currents ($\ell \ge 2$ axial, $\ell \ge 4$ polar via $q = 1/L$), and infinite-dimensional weighted-$\ell^1$ right inverses ($\ell = 2, 3$ polar, zero frozen high harmonics).
  - *Provenance note:* Users replaying the Choptuik supplement should verify `RefAplusB.dat` directly against the ancillary archive of `arXiv:1203.3766`.
  - *Scope:* Linear Floquet mode stability in the declared analytic center/cone profile spaces; does not establish uniform-in-$\ell$ Sobolev evolution estimates or a full nonlinear 3+1D stable manifold.
- **`Christodoulou-3D-Polar-Instability.pdf`:**
  - *TCB:* Headline small-$k$ theorem ($\lambda_\ell(k) = 4k^2/[\ell(\ell+1)] + O_\ell(k^4) > 0$) is analytic (with explicit tensor contractions in Appendix B); finite-$k$ Theorem 1.2 uses 448-bit FLINT/Arb Picard/Taylor ODE enclosures independently cross-checked at 256 bits in a second time coordinate.
  - *Scope:* Linear separated polar modes in the past cone of Christodoulou's CSS naked singularities; makes no nonlinear evolution or trapped-surface claim.
- **`Hirschmann-Eardley-Polar-Instability.pdf`:**
  - *TCB:* Analytic past-cone matching with Arb-certified Taylor remainder bounds and independent covariant + characteristic time-domain cross-checks for $\ell=1, 2$ polar instabilities, plus Cholesky-verified odd-parity energy currents for all $\ell \ge 2$ axial stability on both Hirschmann–Eardley and Evans–Coleman backgrounds.

### 5. Vacuum $\mathrm{AdS}_4$ Geons (`preprints/vacuum-ads4-geons/`)
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`:**
  - *TCB:* Exact rational arithmetic (`FLINT` / `SymPy`) + Arb enclosures for the 11,218-entry 4-wave pure-gravity resonant tensor and 5th-order elliptic splitting $bc_4 = \frac{3467356119}{205004800} - \frac{1373712291}{599785472}\pi^2 < 0$. Passed blind Phase-1 independent conformal-Einstein replication matching both exact 10-digit rational coefficients prior to opening the submission.
  - *Scope:* Finite-order perturbative / resonant-tensor statements; an all-frequency periodic inverse and full nonlinear Banach Floquet stability remain explicitly open.
