# Scope of the calculations

Earlier scale estimates motivated these comparisons. The data reduction and independent numerical tests used known benchmarks and were not statistically blinded.

## Transfer kernel

The [fit report](HOLOMETER_LIGO_FIT.md) derives the metric-to-spectrum normalization, the two angular separations, the one-sided convention and the low-frequency coefficients. The [bibliography](PRIORITY.md) checks the source identities. The [two-point and image calculation](AUDIT_2312_06757.md) and [action calculation](PIXELLON_ACTION_SIGN.md) separate postulated fluctuations from the vacuum equations. I find no significant positive amplitude in the principal cross fits. The headline confidence levels are conditional.

For the quantity \(R(x)=2\sqrt3 K(x)\) used here, the [Arb outputs](results/arm64.tsv) give \(K(.01)/.01^2=0.2499916668,\ R(1.62)=0.8968732\) and \(R(1.80)M_1(1.80)=0.6689693\). Local optimization by independent quadrature finds peaks at 1.62898 and 1.79030 with heights 0.896934 and 0.669032. Rounded peak positions are adequate for scale estimates. No interval proof of global optimality was attempted.

* Taking the peak factor as unity gives \(5.8507\,10^{-23}\) per square root Hz with the stated \(\ell_p\), or \(2.6131\,10^{-23}\) with \(\sqrt{\hbar G/c^3}\). Li et al.'s printed \(2.62\,10^{-23}\) is close to the latter (about 0.27% higher). The latter rounds to \(2.61\,10^{-23}\) at three significant figures. Their plotted LIGO model agrees with the former convention when the actual shape is included. This identifies a numerical mismatch, without establishing how the number was generated. With the full response the peak ASDs are \(5.5410\) and \(4.7856\) in \(10^{-23}/\sqrt{\rm Hz}\).
* The high-frequency claim can be checked analytically. With \(a=\sqrt3\), the parallel term reduces by \(h=|r-u|\) to
\[
 \int_0^1\!\operatorname{sinc}(axh)\left[(1-h)\cos(xh)
       +{\sin(2x-xh)-\sin(xh)\over 2x}\right]dh .
\]
The second term is \(O(\log x/x^2)\). The first gives \(\pi/(2ax)+O(x^{-2})\) by the two sine integrals with frequencies \(a\pm1>0\). For the crossed term, polar coordinates cancel the radial denominator. Each remaining radial oscillation has slope of magnitude at least \(a-\sqrt2>0\), giving \(O(x^{-2})\) including the prefactor. Thus \(R(x)\sim\pi/x\), also for the smooth IR version. A frequency-independent infinite-band variance normalization is untenable for this spectrum.
* In units \(\alpha\ell_p L/(4\pi)\), the integrated displacement variance through \(x=60\) is \(\int_0^{60}R\,dx/(4\pi^2)=0.24741\) or 0.23214 with IR. The finite integral and peak search use [numerical quadrature](results/independent.log). [PRX near Eq. 9](https://arxiv.org/pdf/2404.07524#page=5) already recognizes the ultraviolet divergence.

## Detector checks

| Calculation | Evidence and qualification |
|---|---|
| 4.1 and `psd.py` | O3 actual curves and four checksum-verified O4 files. Only auto spectra enter the O4 diagnostics. Median ratios reproduced, missing L1 file completed, explicit conditional scan correction added. Individual O3 ASD values differ slightly. The files cover two epochs only. |
| 4.2 and `digit.py` | Independent PDF path extraction from [Li](https://arxiv.org/pdf/2209.07543) and [Jia](https://arxiv.org/pdf/2404.14569). The ratios agree to the precision of tracing. No raw quantum-noise subtraction was reconstructed. See also [McCuller](https://arxiv.org/pdf/2105.12052). |
| 4.3 | Reproduced the \(f^{-4}\) estimate, then recovered the actual quarter-Hz spectrum and noise weights, the published stages' final broad and narrow statistics, five cross templates and a calibration sensitivity study. The flat bound is Bayesian. The direct fit uses additional residual-noise assumptions. |
| 4.4 | 71 real and imaginary 704-hour points, plotted errors, coincidence and translation, IR scan. Separate earlier numerical CSV with correlated errors. The figure is the best full-run input located. Exact pre-rebin likelihood, fine-band weights and calibration covariance remain unavailable here. |
| 4.5–4.6 | GEO600, Pathfinder, QUEST bin and design scales in [diagnostics](results/independent.log). For equal white displacement power \(S_n\), the ideal integration time used is \(9S_n^2/[2\alpha^2\int(L^2T)^2df]\). The thesis supplies a separate reported QUEST SR1 result. GQuEST forecasts and current hardware parameters are distinguished. |
| 4.7 | Band edges below. No massive-field likelihood is implied. |

Use \(p=2\pi\sqrt3 f/c\) in inverse metres and \(hf\) as energy in eV. The following entries are sufficient kinematic support conditions for a hard UV edge covering the top and a putative rest threshold below the bottom. They do not preserve the massless dispersion near threshold.

| Band | Maximum required \(p\) | \(hf_{\rm low}\) | \(hf_{\rm high}\) |
|---|---:|---:|---:|
| S5, 460–1000 Hz | 0.00003630 | 1.902 × 10⁻¹² | 4.136 × 10⁻¹² |
| O4 high slice, 2–4.9 kHz | 0.0001779 | 8.271 × 10⁻¹² | 2.026 × 10⁻¹¹ |
| Holometer plot, 1–8 MHz | 0.2904 | 4.136 × 10⁻⁹ | 3.309 × 10⁻⁸ |

For the full O4 scan use 500 Hz at the lower end. A gap above 8 MHz eliminates the chosen 704-hour plotted band, but **does not eliminate all measurements**. The first-run analysis extends to 10 MHz and QUEST used higher frequencies. A gap, frequency-dependent coherence, altered dispersion or changed cutoff requires recalculating the kernel, support and fit. The public 16 kHz sample rate cannot test the 37.5 kHz free spectral range suggested in section 7.

## Auxiliary estimates

**5.1 and `blur.py`.** The exact finite sum, sign, Abel regulator, hard cutoff and long-path approximation are separated in the [image audit](AUDIT_2312_06757.md). The assumed PDS inputs at the nominal \(x=1.62\) give 43.15, 0.9715, 0.004714, 0.000643 and 0.000432 for LIGO, GEO, Holometer, GQuEST and QUEST peak frequencies, respectively. Continuous-band endpoints for \(\alpha=1,0.5,0.1,0.03,0.01\) are 126.97, 179.62, 402.57, 740.05 and 1308.32 kHz. The first corresponds to \(1/p=217\) m. These are illustrative input choices. At 19.324 kHz the original HST proxy gives \(1.060\,10^5\). The extra appendix HST 12.1 Gly proxy gives 0.4062 and 0.1106 at 8 and 15.46 MHz. The appendix 3C 273 example assumes 2 Gly, 100 m, 2.2 μm and a phase-variance budget of 2.4, giving 0.00724 and 0.00555. No observational confidence is assigned to those choices. An earlier calculation uses a condition \(U<30\) that skips 3C 273 at 15.46 MHz. This analysis includes it. The unbounded asymptotic approximation used for large \(U\) in the earlier estimates is replaced by a series or an explicit error bound.

**5.2 and `action.py`.** The independent four-coordinate metric and a tensor polarization control give the free-action ratio of −2. Quantizing the isolated wrong-sign restriction as a physical GR particle would disregard the lapse equation. An independent effective scalar could have the printed kinetic sign. This restriction establishes no propagating scalar ghost in vacuum GR.

**5.3.** A thermal occupation with \(s<1\) singles out a frame. If one counts a single ordinary species with \(n_p=a/(\ell_p s p)\), the equivalent mass density is
\[
 \rho={1\over c^2}\int^{\Lambda}{d^3p\over(2\pi)^3}\hbar c s p\,n_p
 ={\alpha\hbar\Lambda^3\over36\pi^3\ell_p c}.
\]
It is \(6.87\,10^{-13}\) kg/m³ at 15.46 MHz for unity and \(9.14\,10^{-13}\) at 17 MHz. The critical-density benchmark \(3H_0^2/(8\pi G)\) for 68 km/s/Mpc is \(8.69\,10^{-27}\) kg/m³. The energy comparison assumes a real homogeneous gravitating population. An entanglement or modular state need not have that stress tensor. Li et al. discuss mean stress subtraction and the chosen frame around Eqs. 12–21.

**5.4.** For the assumed logarithmic autocovariance estimate \(\delta L=\sqrt{\ell_p D\log(\Lambda D)/(16\pi^2)}\) and \(\Lambda=1\,{\rm m}^{-1}\), the [GRB 221009A](https://arxiv.org/abs/2402.06009) example at 1.9 Gly gives \(2.32\,10^{-5}\) m or \(7.73\,10^{-14}\) s. For [GW250114](https://arxiv.org/abs/2509.08099) at the assumed \(1.25\,10^{25}\) m the corresponding 250 Hz phase is \(1.01\,10^{-10}\) rad. These reproduce timing proxies, without fitting photons or a waveform. LHAASO tests systematic energy-dependent propagation. No such law was specified for this stochastic mode. [Perlman et al.](https://arxiv.org/abs/1411.7262) use an exponent with constraints around 0.58, 0.67 and 0.72 in X-ray, GeV and TeV analyses. That exponent cannot be substituted for the occupation amplitude here.

**6–7 and `VZ.lean`.** The [proof report](PROOF.md) details fresh proofs and interval evaluations. The formalized results cover reduced identities. No proof of the whole Einstein field theory, stochastic wave optics, the validity of the likelihoods, detector calibration or uniqueness of the chosen regulator is claimed.

## Limits of completeness

There is no unique transfer for a theory that supplies only single-arm power, a scaling law or an unspecified joint state. This analysis covers the identified straight-arm Michelson responses for these instruments, multiple IR extensions, angular alternatives and two GQuEST configurations. It does not fit every imaginable transfer, bent-arm configurations or other proposed detector designs. The real-sky examples use published figures and tables, without a new reduction of VLTI, HST or EHT observations. No measured GQuEST likelihood was located. Exact experiment-wide confidence statements across all these cases would require data and model assumptions beyond those available.
