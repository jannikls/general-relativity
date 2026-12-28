# General Relativity — Preprints & Computer-Assisted Proofs

This repository collects **9 distinct, non-overlapping, self-contained monographs (214 pages total)**, reproducible LaTeX source archives, standalone deterministic FLINT/Arb verification suites, and explicit trusted-computing-base (TCB) audit notes across five problem families in four-dimensional general relativity.

---

## Problem Families Included (9 Monographs)

1. **Kerr Geodesics (`preprints/kerr-geodesics/`):**
   - Sharp global multiplicity ($\le 2$ stationary points, $\le 3$ preimages) and exact 126-digit fold/cusp spin thresholds ($a_{\rm f} \approx 0.99330$, irreducible degree-36 algebraic $a_{\rm c} \approx 0.99672$) across all subextremal bound Kerr geodesics.
   - Four completely isofrequent bound Kerr orbits at $a/M = 0.99999$ sharing all three coordinate-time frequencies $(\Omega_r, \Omega_\theta, \Omega_\phi)$, plus a certified swallowtail singularity and global $\operatorname{sgn}(\Omega_\phi) = \operatorname{sgn}(L_z)$.
2. **Exact Global Black-Hole Superradiance (`preprints/black-hole-superradiance/`):**
   - Exact global maximum and uniqueness of neutral massive scalar superradiant growth over the entire subextremal **4D Kerr–Newman** family ($a^2 + Q^2 < M^2$, $\mu > 0$, all $\ell, m$, all radial modes), attained uniquely on the uncharged Kerr face at $M\operatorname{Im}\omega_\star \approx 1.7244040009\times 10^{-7}$, $(a_\star/M, Q_\star/M, M\mu_\star) \approx (0.996631, 0, 0.448905)$.
3. **Black-Hole Ringdown & Strong Cosmic Censorship (`preprints/black-hole-ringdown-and-scc/`):**
   - All-spin ($0 \le a < 1$) simplicity and rigorous log-periodic extremal bifurcation of twelve Kerr gravitational quadrupole quasinormal mode branches (disproving any fixed linear coefficient in $b = \sqrt{1-a^2}$).
   - Two certified 100% real-parameter cubic exceptional points ($EP_3$) on Kerr–dS and Kerr–Newman–dS, plus an all-spin analytic proof of $\beta < 1/2$ for massive scalar fields on all rotating subextremal Kerr–dS black holes.
4. **Critical Collapse & Weak Cosmic Censorship (`preprints/critical-collapse-and-censorship/`):**
   - Complete **all-$\ell \ge 0$** (both parities) 3+1D codimension-one linear mode stability of Choptuik's exact critical spacetime (on Reiterer–Trubowitz's 2019 *CMP* background, $d_{\rm bg} < 3.61\times 10^{-40}$).
   - Analytic proof of non-spherical polar curvature instability on Christodoulou's self-similar naked singularities ($\lambda_\ell(k) = 4k^2/[\ell(\ell+1)] + O_\ell(k^4) > 0$, $\delta\Psi_0, \delta\Psi_4 \neq 0$) plus 30 finite-$k$ Arb brackets.
   - Growing oscillatory polar dipole and quadrupole instabilities ($\lambda_1 \approx 0.07345$, $\lambda_2 \approx 0.13323$) of the Hirschmann–Eardley complex-scalar critical solution, plus all-$\ell \ge 2$ odd-parity stability on Hirschmann–Eardley and Evans–Coleman spacetimes.
5. **Vacuum $\mathrm{AdS}_4$ Gravitational Geons (`preprints/vacuum-ads4-geons/`):**
   - 11,218-entry exact rational 4-wave pure-gravity resonant tensor, standing quadrupole nilpotent Jordan-block dichotomy, and exact 5th-order elliptic splitting $[\varepsilon^6]\lambda^2 = \frac{3467356119}{205004800} - \frac{1373712291}{599785472}\pi^2 < 0$.

See **[`CONTENTS.md`](CONTENTS.md)** for direct links to every PDF, LaTeX source archive, and verification suite, and **[`VERIFICATION.md`](VERIFICATION.md)** for build and replay instructions.

---

## Quick Integrity Check & 30-Second Spot Checks

Verify every PDF, source archive, and code archive tracked in Git:

```sh
shasum -a 256 -c SHA256SUMS
```

*(Linux: `sha256sum -c SHA256SUMS`. The single 80 MB Choptuik verification archive is attached to the [`v1.0.0` GitHub Release](https://github.com/jannikls/general-relativity/releases) and checksummed in [`SHA256SUMS.release-assets`](SHA256SUMS.release-assets).)*

### Independent 30-Second Numerical Spot Checks

Before compiling any C++ FLINT/Arb verifier, headline claims can be checked directly in Mathematica, Python, or FLINT:

- **Four isofrequent Kerr orbits ($a/M = 0.99999$):** `(p, e, x)` = `(1.3976365880, 0.0409067754, 0.8524212885)`, `(1.4210552194, 0.0599999919, 0.8500000011)`, `(1.4324346785, 0.0689908389, 0.8488058374)`, and `(2.0023688932, 0.4930808792, 0.7879627118)` (evaluate Orbit 4 above 64-bit precision) all yield $(\Omega_r, \Omega_\theta, \Omega_\phi) \approx (0.002699949069,\; 0.122881800387,\; 0.397185344945)$.
- **Kerr–Newman scalar superradiance maximizer:** At $(a/M, Q/M, M\mu) = (0.99663113731224187349,\; 0,\; 0.44890483646644690896)$, the fundamental $\ell = m = 1$ dipole mode has $M\operatorname{Im}\omega_\star = 1.72440400090661477061\ldots \times 10^{-7}$.
- **Choptuik unstable spherical exponent:** $\lambda_0 = 2.674077669608419342703557255 \pm 5.5\times 10^{-28}$, $\gamma_{\rm Ch} = 0.3739607160125740786651317122 \pm 6.1\times 10^{-29}$.
- **Christodoulou non-spherical flat-limit prefactors:** $C_\ell = \frac{\ell(\ell+1)[(2\ell+1)!]^2}{(\ell+1)!\,\ell!\,(\ell+2)!\,(\ell-1)!} \implies (300,\; 8820,\; 211680)$ for $\ell = 2, 3, 4$.
- **$\mathrm{AdS}_4$ standing geon 5th-order splitting:** $\frac{3467356119}{205004800} - \frac{1373712291}{599785472}\pi^2 \approx -5.691207442361996502$.

---

## AI Assistance Disclosure & Research Disclaimers

- **AI Assistance Disclosure:** AI-assisted coding and writing tools were used in symbolic scripting, verification software implementation, and manuscript drafting. Quantitative bounds and interval-arithmetic certificates are checked deterministically by the accompanying reproducible code; all manuscripts and software in this repository are provided "as is" as pre-peer-review research materials without warranty of any kind.
- **Pre-peer-review status:** All manuscripts in this repository are **preprints and computer-assisted proof artifacts** that have not yet undergone formal journal peer review. Detailed assumptions, arithmetic models, and scope caveats for every paper are documented in **[`audits/TRUSTED_COMPUTING_BASE.md`](audits/TRUSTED_COMPUTING_BASE.md)**.
- **Credit, precedence, and concurrent work:** We defer completely to the general relativity and mathematical physics community on matters of credit, precedence, and concurrent work. Please report any mathematical gap, sign/convention error, verification issue, or overlapping literature via [GitHub Issues](https://github.com/jannikls/general-relativity/issues) (see [`CONTRIBUTING.md`](CONTRIBUTING.md)) — confirmed corrections and gap notices are logged publicly in [`HISTORY.md`](HISTORY.md).

---

## Licensing

- **Code, C++ kernels, Python drivers, and build scripts:** **Apache License 2.0** ([`LICENSE`](LICENSE)).
- **Manuscripts, vector figures, documentation, and numerical datasets:** **Creative Commons Attribution 4.0 International (CC BY 4.0)** ([`LICENSE-MANUSCRIPTS`](LICENSE-MANUSCRIPTS)).
