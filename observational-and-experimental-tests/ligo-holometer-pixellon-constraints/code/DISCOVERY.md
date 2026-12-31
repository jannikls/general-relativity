# What changes after the independent audit?

## A benchmark is in tension, a family of models remains open

For the common, isotropic spatial breathing mode with the published occupation and Michelson response, the Fermilab plot disfavors \(\alpha=1\). With a schematic displacement, a one-sided plot convention and fixed diagonal Gaussian errors, the discrepancy is **4.094σ without IR suppression and 3.339σ with the standard smooth IR prescription**. The estimates themselves are negative by less than half a standard deviation. These are tests of a proposed positive amplitude. They are consistent with noise.

The strongest laboratory constraint changes experiment when long wavelengths are suppressed. At kHz frequencies the extra factor \(\omega^2/(\omega^2+c^2/L^2)\) is small. Near the MHz peak for a tabletop interferometer it is of order unity.

| Inference for a common amplitude | No IR | Smooth IR at \(c/L\) |
|---|---:|---:|
| [Holometer 704 h](https://arxiv.org/abs/1703.08503), conservative 95% normal endpoint | 0.4488 | 0.5344 |
| [S5 H1–H2](https://dcc.ligo.org/LIGO-P1000112/public), projected published Bayesian 95% | 0.03874 | 23.39 |
| S5 direct fit, enlarged fixed error, conservative 95% | 0.03199 | 13.73 |
| Optional joint fit, same enlarged-error assumptions | 0.031911688 | 0.533978002 |
| O4b H1 total power, 95% conditional noise model | 1.024 | 7.348 |

The outward five-decimal bound for the joint no-IR endpoint is α < 0.03192. The S5 IR column uses the same angular frequency in auto and cross power, \(c/\sqrt{L_1L_2}\). The [fit report](HOLOMETER_LIGO_FIT.md) gives other choices, unfloored limits, calibration effects and the distinction between confidence and prior-dependent intervals. These rows overlap. The optional joint fit uses the first and third rows only.

**Does any of \([10^{-3},1]\) survive?** Yes. For example, \(\alpha=0.01\) is compatible with the laboratory fits in either column. The floored one-sided joint rules retain amplitudes up to roughly 0.032 and 0.534 respectively. Dropping inter-instrument coherence removes the corresponding cross limits. There is no measured GQuEST exclusion in the material located.

## Three results that affect interpretation

1. **The S5 weights are public.** A power-law sensitivity estimate only approximates them. The [file](https://dcc.ligo.org/public/0020/P1000112/027/Fig6Left_S5H1H2_highfreq_result.txt) contains 1,749 usable bins. Its weighted broadband estimate, environmental contribution and statistical error match the published summary. All 15 corresponding final sub-band entries also match. The direct no-IR fit gives \(-0.00897\pm0.01658\) before environmental enlargement. Applying a flat-spectrum limit to the weighted projection and fitting the shape answer different questions.
2. **The negative sign is real and already acknowledged.** [Lee, Zurek & Chen](https://doi.org/10.1103/PhysRevD.109.084005) obtain a negative finite part. Every common nonnegative finite angular window gives a nonnegative difference variance. The unwindowed difference diverges at fixed nonzero separation. Taking the absolute value cannot recover a unique covariance. The independent [angular audit](AUDIT_2312_06757.md) also finds a factor-of-four normalization mismatch in (8) that cancels from the later normalization when (9)–(13) are derived directly.
3. **The action discrepancy and the physical particle question have different answers.** The quadratic form in [Li et al.](https://doi.org/10.1103/PhysRevD.107.024002) equals −2 times the Einstein–Hilbert bulk restriction with the same positive tensor convention. The lapse constraint rules out a finite-wavenumber scalar wave of this ansatz in linearized vacuum GR. A separate scalar with the printed kinetic term has positive time kinetic energy. Neither the signature choice nor the Euclidean conformal contour supplies the missing dynamics. [Derivation and scope](PIXELLON_ACTION_SIGN.md).

## Why a universal optical exclusion is premature

If a homogeneous field fills the line of sight to PDS 456, follows the assumed flat-space ray model and has continuous support through 17 MHz, the fiducial visibility budget gives \(\alpha\lesssim6.15\,10^{-4}\). Taken literally this would remove the interval from 0.001 to 1. Reducing the projected separation to 30 m and the assumed squared visibility to 0.65 changes the scale to \(1.48\,10^{-3}\). Assuming just 20 kHz around 17.6 MHz instead gives 1.17 even for the first geometry. An angular cutoff can weaken the constraint by orders of magnitude.

The [VLTI paper](https://arxiv.org/abs/1910.00593) does not give the assumed baseline-specific lower confidence limit. The [GQuEST design](https://arxiv.org/abs/2404.07524) distinguishes tuning range, instantaneous bandwidth and signal bandwidth. HST and EHT offer useful checks under different instrument assumptions. None of these examples establishes a model-independent astronomical limit. No evidence here excludes holography as a general principle or establishes a discovery of quantum gravity.

[Prior work](PRIORITY.md) includes pre-existing objections to blurring and to a vacuum interpretation. The contributions of this analysis are the reproducible comparisons, checks and conditional recasts. No priority claim is attached.
