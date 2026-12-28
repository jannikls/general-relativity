# General Relativity

AI-assisted contributions to general relativity: nine preprints, with LaTeX sources and FLINT/Arb verification code.

## Papers

| Paper | Summary | PDF | Source | Code |
|---|---|---:|---|---|
| Kerr resonance multiplicity | Global bound ($\le 2$ stationary points, $\le 3$ preimages) and fold/cusp thresholds for bound Kerr geodesics | [PDF](preprints/kerr-geodesics/Kerr-Resonance-Multiplicity.pdf) (18 pp) | [source](preprints/kerr-geodesics/Kerr-Resonance-Multiplicity-source.zip) | [code](verify/kerr-geodesics/Kerr-Resonance-Code.zip) |
| Fourfold Kerr isofrequency | Four bound Kerr orbits at $a/M = 0.99999$ sharing $(\Omega_r, \Omega_\theta, \Omega_\phi)$, swallowtail singularity, $\operatorname{sgn}(\Omega_\phi) = \operatorname{sgn}(L_z)$ | [PDF](preprints/kerr-geodesics/Fourfold-Kerr-Isofrequency.pdf) (11 pp) | [source](preprints/kerr-geodesics/Fourfold-Kerr-Isofrequency-source.zip) | [code](verify/kerr-geodesics/Fourfold-Kerr-Isofrequency-code.zip) |
| Kerr–Newman scalar superradiance | Global maximum and uniqueness of neutral massive scalar superradiance over subextremal Kerr–Newman ($a^2 + Q^2 < M^2$), attained at $Q = 0$ | [PDF](preprints/black-hole-superradiance/Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf) (36 pp) | [source](preprints/black-hole-superradiance/Kerr-Newman-Global-Superradiance-Exact-Maximum-source.zip) | [code](verify/black-hole-superradiance/Kerr-Newman-Global-Superradiance-Exact-Maximum-code.zip) |
| Kerr extremal ringdown bifurcation | All-spin simplicity and log-periodic extremal bifurcation for 12 Kerr gravitational quadrupole QNM branches | [PDF](preprints/black-hole-ringdown-and-scc/Kerr-Extremal-Ringdown-Bifurcation.pdf) (15 pp) | [source](preprints/black-hole-ringdown-and-scc/Kerr-Extremal-Ringdown-Bifurcation-source.zip) | [code](verify/black-hole-ringdown-and-scc/Kerr-Extremal-Ringdown-Bifurcation-code.zip) |
| Kerr–dS exceptional points & SCC | Analytic proof of $\beta < 1/2$ for massive scalars on rotating Kerr–dS, plus two real-parameter $EP_3$ points on Kerr–dS and KN–dS | [PDF](preprints/black-hole-ringdown-and-scc/Kerr-dS-Real-EP3-SCC.pdf) (14 pp) | [source](preprints/black-hole-ringdown-and-scc/Kerr-dS-Real-EP3-SCC-source.zip) | [code](verify/black-hole-ringdown-and-scc/Kerr-dS-Real-EP3-SCC-code.zip) |
| Choptuik all-$\ell$ mode stability | Linear mode stability across all $\ell \ge 0$ (both parities) around Choptuik's critical spacetime | [PDF](preprints/critical-collapse-and-censorship/Choptuik-All-Ell-Mode-Stability.pdf) (62 pp) | [source](preprints/critical-collapse-and-censorship/Choptuik-All-Ell-Mode-Stability-source.zip) | [release asset](https://github.com/jannikls/general-relativity/releases/tag/v1.0.0) (80 MB) |
| Christodoulou 3D polar instability | Non-spherical polar curvature instability $\lambda_\ell(k) = 4k^2/[\ell(\ell+1)] + O_\ell(k^4)$ on Christodoulou's naked singularities and 30 finite-$k$ enclosures | [PDF](preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability.pdf) (22 pp) | [source](preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-source.zip) | [code](verify/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-code.zip) |
| Hirschmann–Eardley polar instability | Growing oscillatory polar $\ell = 1, 2$ modes on Hirschmann–Eardley collapse and all-$\ell \ge 2$ axial stability on HE and Evans–Coleman | [PDF](preprints/critical-collapse-and-censorship/Hirschmann-Eardley-Polar-Instability.pdf) (15 pp) | [source](preprints/critical-collapse-and-censorship/Hirschmann-Eardley-Polar-Instability-source.zip) | [code](verify/critical-collapse-and-censorship/Hirschmann-Eardley-Polar-Instability-code.zip) |
| Vacuum $\mathrm{AdS}_4$ standing geons | Exact rational 4-wave resonant tensor, nilpotent Jordan block, and 5th-order elliptic splitting for vacuum $\mathrm{AdS}_4$ geons | [PDF](preprints/vacuum-ads4-geons/Vacuum-AdS4-Standing-Geon-Splitting.pdf) (21 pp) | [source](preprints/vacuum-ads4-geons/Vacuum-AdS4-Standing-Geon-Splitting-source.zip) | [code](verify/vacuum-ads4-geons/Vacuum-AdS4-Standing-Geon-Splitting-code.zip) |

## Verification

Check archive integrity:

```sh
shasum -a 256 -c SHA256SUMS
```

Build and replay instructions are in [VERIFICATION.md](VERIFICATION.md). Per-paper assumptions, arithmetic models, and scope limits are in [audits/TRUSTED_COMPUTING_BASE.md](audits/TRUSTED_COMPUTING_BASE.md). Checksums for the 80 MB Choptuik code archive are in [SHA256SUMS.release-assets](SHA256SUMS.release-assets).

## Notes

- Symbolic calculations, FLINT/Arb verification suites, and manuscript drafts were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but these preprints have not been peer reviewed and could still contain errors or omissions.
- Released as research data. Open an [issue](https://github.com/jannikls/general-relativity/issues) for errors, verification problems, or missing prior/concurrent references. Updates are logged in [HISTORY.md](HISTORY.md).

## License

Code: [Apache-2.0](LICENSE). Manuscripts, figures, and data: [CC BY 4.0](LICENSE-MANUSCRIPTS).
