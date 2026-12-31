# Second-Order Graviton Scattering Handedness Law at Null Infinity and Antipodal Horizon-to-Scri+ Correspondence

**Jannik Schilling**  
30 December 2026

[Article](manuscript.pdf) · [Reproduction](REPRODUCE.md) · [Scope](SCOPE.md) · [Attribution](PRIORITY.md)

A Schwarzschild black hole transmits the two gravitational parities with the same phase. Their reflected phases differ. The resulting signed spin memory depends on incident coherence even when the even magnetic displacement of horizon generators vanishes.

For one zonal degree, write $V+iU=i a_e\bar a_o$, $t=|T|^2$, $r_0=1-t$ and $\tan\delta=12M\omega/[(\ell-1)\ell(\ell+1)(\ell+2)]$. The reduced even horizon record is $tV$. The reduced infinity record is

$$
(t+2r_0\sin^2\delta)V+r_0\sin(2\delta)U .
$$

For the zonal quadrupole, the circular enhancement is **1,633.453677** at $M\omega=0.1$ and the coefficient of $U$ is **+0.2773230628** at $M\omega=0.3$. With a common spectral weight, $\mathcal S_{20}+30\sqrt5\,\mathcal S_{40}=0$ in orthonormal scalar harmonics, including zero response. The odd single-degree correspondence uses explicit endpoint and flux-matching assumptions. Different barriers can invalidate the comparison.

## Evidence

- [Two boundary calculations](PROOF.md) derive the sign, normalization and projections. [The axial limit](LIMIT.md) explains the cancellation in the current divergence and the norm-dependent real-axis estimate.
- [Numerical methods](NUMERICS.md) give the scattering enclosures, the finite integration rules and log formats. The [initial cases](cases.csv), [polarizations](polarizations.csv), [refinement](refinement.csv) and [independent results](independent/independent-cases.csv) use the units specified there.
- The [independent comparison](independent/logs/compare.log) covers 31 vacuum and three Einstein–Maxwell cases. The maximum absolute normalized discrepancy after extrapolation is about $2.80505\times10^{-15}$. **The second-order integral and the extrapolation remainder do not have a certified total error radius.**
- The [algebra](lean/Handedness.lean) and [radial results](lean/Radial.lean) comprise 24 declarations verified with Lean 4.37.1. The [transcript](lean/proofs.log) includes the two clean baselines followed by 24 intentionally altered proofs. Each altered statement failed in its intended declaration.
- The [PDF check](checks/pdf_tokens.py) reconciles all printed numeric tokens with the article sources, regenerated table rows, figure labels and generated counters. The two occurrence ledgers and [sources by value](origins.tsv) retain the results.

The primary calculation independently tested an earlier exploratory proposal and initially consulted only a checksum manifest for the companion preprint. A subsequent independent analysis verified all three companion artifacts and compared the manuscript and archived TeX. [The comparison](PRIORITY.md) records what was already proposed there. This edition incorporates the corrected horizon argument and separates the two sets of numerical evidence.

The article includes the following disclosure.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
