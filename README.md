# General Relativity

This repository collects AI-assisted preprints in four-dimensional general relativity, together with their LaTeX sources and interval-arithmetic verification code written with FLINT and Arb. The quantitative bounds are checked by the accompanying software, but none of these manuscripts have undergone formal peer review and they could still contain errors or omissions. They are released here as research data.

## Papers

| Paper | Main result | PDF | Source | Code |
|---|---|---:|---|---|
| Kerr resonance multiplicity | Proves a global bound of at most two stationary points and at most three preimages for the frequency ratio on bound Kerr geodesics, along with exact fold and cusp spin thresholds. | [PDF](preprints/kerr-geodesics/Kerr-Resonance-Multiplicity.pdf) (17 pp.) | [source](preprints/kerr-geodesics/Kerr-Resonance-Multiplicity-source.zip) | [code](verify/kerr-geodesics/Kerr-Resonance-Code.zip) |
| Fourfold Kerr isofrequency | Constructs four distinct bound Kerr orbits at $a/M = 0.99999$ sharing all three frequencies $(\Omega_r, \Omega_\theta, \Omega_\phi)$, certifies a swallowtail singularity, and proves $\operatorname{sgn}(\Omega_\phi) = \operatorname{sgn}(L_z)$. | [PDF](preprints/kerr-geodesics/Fourfold-Kerr-Isofrequency.pdf) (11 pp.) | [source](preprints/kerr-geodesics/Fourfold-Kerr-Isofrequency-source.zip) | [code](verify/kerr-geodesics/Fourfold-Kerr-Isofrequency-code.zip) |
| Kerr–Newman scalar superradiance | Proves the global maximum and uniqueness of neutral massive scalar superradiance across all subextremal Kerr–Newman black holes ($a^2 + Q^2 < M^2$), attained uniquely at $Q = 0$. | [PDF](preprints/black-hole-superradiance/Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf) (36 pp.) | [source](preprints/black-hole-superradiance/Kerr-Newman-Global-Superradiance-Exact-Maximum-source.zip) | [code](verify/black-hole-superradiance/Kerr-Newman-Global-Superradiance-Exact-Maximum-code.zip) |
| Kerr extremal ringdown bifurcation | Establishes all-spin simplicity and log-periodic extremal bifurcation for twelve Kerr gravitational quadrupole quasinormal mode branches. | [PDF](preprints/black-hole-ringdown-and-scc/Kerr-Extremal-Ringdown-Bifurcation.pdf) (15 pp.) | [source](preprints/black-hole-ringdown-and-scc/Kerr-Extremal-Ringdown-Bifurcation-source.zip) | [code](verify/black-hole-ringdown-and-scc/Kerr-Extremal-Ringdown-Bifurcation-code.zip) |
| Kerr–dS exceptional points and Strong Cosmic Censorship | Gives an analytic proof of $\beta < 1/2$ for massive scalar fields on rotating Kerr–dS black holes and certifies two real-parameter cubic exceptional points on Kerr–dS and Kerr–Newman–dS. | [PDF](preprints/black-hole-ringdown-and-scc/Kerr-dS-Real-EP3-SCC.pdf) (14 pp.) | [source](preprints/black-hole-ringdown-and-scc/Kerr-dS-Real-EP3-SCC-source.zip) | [code](verify/black-hole-ringdown-and-scc/Kerr-dS-Real-EP3-SCC-code.zip) |
| Choptuik all-$\ell$ mode stability | Proves linear mode stability across all angular degrees $\ell \ge 0$ in both parities around Choptuik's critical spacetime, conditional on the Reiterer–Trubowitz background enclosure. | [PDF](preprints/critical-collapse-and-censorship/Choptuik-All-Ell-Mode-Stability.pdf) (62 pp.) | [source](preprints/critical-collapse-and-censorship/Choptuik-All-Ell-Mode-Stability-source.zip) | [release asset](https://github.com/jannikls/general-relativity/releases/tag/v1.0.0) (80 MB) |
| Christodoulou 3D polar instability | Proves a non-spherical polar curvature instability $\lambda_\ell(k) = 4k^2 / [\ell(\ell+1)] + O_\ell(k^4)$ on Christodoulou's self-similar naked singularities, together with thirty finite-$k$ enclosures. | [PDF](preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability.pdf) (22 pp.) | [source](preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-source.zip) | [code](verify/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-code.zip) |
| Hirschmann–Eardley polar instability | Finds growing oscillatory polar dipole and quadrupole modes on Hirschmann–Eardley complex-scalar collapse and proves axial stability for all $\ell \ge 2$ on the Hirschmann–Eardley and Evans–Coleman spacetimes. | [PDF](preprints/critical-collapse-and-censorship/Hirschmann-Eardley-Polar-Instability.pdf) (15 pp.) | [source](preprints/critical-collapse-and-censorship/Hirschmann-Eardley-Polar-Instability-source.zip) | [code](verify/critical-collapse-and-censorship/Hirschmann-Eardley-Polar-Instability-code.zip) |
| Vacuum $\mathrm{AdS}_4$ standing geons | Computes the exact rational four-wave resonant tensor for vacuum $\mathrm{AdS}_4$ gravity, identifies a nilpotent Jordan block for standing quadrupole geons, and evaluates their fifth-order elliptic splitting. | [PDF](preprints/vacuum-ads4-geons/Vacuum-AdS4-Standing-Geon-Splitting.pdf) (21 pp.) | [source](preprints/vacuum-ads4-geons/Vacuum-AdS4-Standing-Geon-Splitting-source.zip) | [code](verify/vacuum-ads4-geons/Vacuum-AdS4-Standing-Geon-Splitting-code.zip) |

## Verification

You can check the integrity of every tracked PDF and archive with:

```sh
shasum -a 256 -c SHA256SUMS
```

Build instructions, dependencies, and per-paper scope limits are documented in [VERIFICATION.md](VERIFICATION.md). The 80 MB verification archive for the Choptuik paper is attached to the [v1.0.0 release](https://github.com/jannikls/general-relativity/releases/tag/v1.0.0) rather than committed to Git, and its digest is recorded in [SHA256SUMS.release-assets](SHA256SUMS.release-assets).

## Feedback and licensing

If you find a mathematical error, a verification failure, or missing prior work, please open a [GitHub issue](https://github.com/jannikls/general-relativity/issues) or email [janniklschilling@gmail.com](mailto:janniklschilling@gmail.com). Confirmed updates and corrections are recorded in [HISTORY.md](HISTORY.md).

All verification code and build scripts are licensed under the [Apache 2.0 License](LICENSE). The manuscripts, figures, and numerical datasets are licensed under [Creative Commons Attribution 4.0 International](LICENSE-MANUSCRIPTS).
