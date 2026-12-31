# Does the pixellon benchmark survive?

**Cross spectra and theory checks · 30 December 2026**

The 71-point Holometer reconstruction disfavors **α = 1** for both reference templates under the one-sided power convention, approximate geometry and fixed independent Gaussian error model. **Smaller amplitudes remain viable.** The primary cross fits show no significant positive signal. The strongest no-cutoff result depends on H1 and H2 sensing the same stochastic field. The optical examples do not supply a universal exclusion.

| Result | No IR cutoff | Smooth IR cutoff |
|---|---:|---:|
| Holometer test of α = 1 | 4.094σ | 3.339σ |
| Holometer conservative one-sided 95% upper endpoint | 0.4488 | 0.5344 |
| S5 projection of the published 95% upper bound | 0.03874 | 23.39 |
| S5 direct template fit with enlarged errors, conservative 95% | 0.03199 | 13.73 |
| Optional joint fit with the same error model | **0.031911688** | **0.533978002** |

The IR factor multiplies power by \(x^2/(1+x^2)\), \(x=2\pi fL/c\). For S5 the smooth prescription uses one common field cutoff length equal to the geometric mean of the two instrument lengths, including in the auto spectra. Holometer uses 71 digitized bins from [Chou et al. Fig. 2](https://arxiv.org/pdf/1703.08503#page=4) and an approximate translated geometry. S5 uses [1,749 numerical bins released by LIGO](https://dcc.ligo.org/public/0020/P1000112/027/Fig6Left_S5H1H2_highfreq_result.txt). The projection preserves a Bayesian statistic. The direct endpoints assume Gaussian errors and floor negative estimates. The joint row assumes one amplitude for the independent S5 and 704 h Holometer fits, with the S5 environmental error held fixed and no additional gain uncertainty. The no-IR endpoint is 0.031911688 to nine decimals. The outward five-decimal bound is α < 0.03192. O4 contributes no weight. A two-sided interpretation of the Holometer plot would raise the joint IR endpoint to 1.066. No official LIGO pixellon limit is claimed.



**Two theoretical findings matter for interpreting the numbers.** Lee, Zurek and Chen in [PRD 109, 084005](https://doi.org/10.1103/PhysRevD.109.084005) acknowledge a negative sign. Their finite part cannot be the variance of a difference for any nonnegative common angular filter. A physical prediction requires specifying the retained modes. The free scalar action of Li, Lee, Chen and Zurek in [PRD 107, 024002](https://doi.org/10.1103/PhysRevD.107.024002) is −2 times the Einstein–Hilbert bulk restriction with the same conventions. The vacuum constraint removes the finite-wavelength scalar. This calculation establishes no physical ghost in vacuum GR.

Four O4 strain files were recovered and checked, including Livingston O4b. The per-file conditional 95% O4 limits exceed unity even though one descriptive median falls below unity. For an assumed 46.6 m projected separation and V² = 0.80, the illustrative PDS 456 budget gives 0.000615 for continuous 0–17 MHz support and 1.167 for only 20 kHz centered at 17.6 MHz. Neither is a calibrated exclusion. No measured GQuEST exclusion was located. A separate 2026 QUEST thesis reports an SR1 limit.

## Reading guide

| Document | What it contains |
|---|---|
| [Discovery and interpretation](DISCOVERY.md) | What survives, what is new in this analysis and what depends on additional assumptions |
| [Blurring calculation](AUDIT_2312_06757.md) | Equation checks, angular sums, wave optics, flat and conformal cases, PDS 456, HST, EHT and narrowband tests |
| [Action and sign](PIXELLON_ACTION_SIGN.md) | Four-coordinate EH expansion, tensor control, constraints, source normalization, signature and Euclidean continuation |
| [Data and fits](HOLOMETER_LIGO_FIT.md) | Response, confidence constructions, Fermilab, S5, O3/O4, noise subtraction, QUEST and GQuEST |
| [Proof and interval methods](PROOF.md) | Theorems, numerical error bounds, compiler evidence and exact limits of certification |
| [Robustness checks](BREAKER.md) | Assumptions that could reverse a verdict, deliberate proof mutations and data controls |
| [Priority search](PRIORITY.md) | Earlier critiques, citation corrections, INSPIRE and arXiv search trail |
| [Scope of comparisons](SCOPE.md) | Section-by-section comparisons, auxiliary calculations, limitations and gaps |

The [source inventory](search/sources.tsv) contains URLs, byte counts and hashes for 125 PDFs including versions and copies, and eight raw data files. [Screening table](search/screen.tsv) · [plot source](panels.py) · [independent numerical log](results/independent.log) · [Arb enclosures](results/arm64.tsv) · [Lean transcript](logs/lean.log). PDF text extraction may lose mathematical typography. Use the actual PDF when checking signs.
