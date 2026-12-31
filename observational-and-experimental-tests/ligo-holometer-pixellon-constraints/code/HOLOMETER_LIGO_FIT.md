# Measured spectra, transfer functions and conditional limits



[Vector plots](panels.py) · [Arb enclosures](results/arm64.tsv) · [Independent quadrature and diagnostics](results/independent.log)

## Model and conventions

Use \(c=299792458\) m/s, \(\hbar=1.054571817\,10^{-34}\) J s, \(G=6.67430\,10^{-11}\) SI, \(\ell_p=\sqrt{8\pi G\hbar/c^3}=8.10270108\,10^{-35}\) m. Holometer units use \(t_P=\sqrt{\hbar G/c^5}=5.39124645\,10^{-44}\) s. For \(\omega=2\pi f,\ x=\omega L/c,\ s=1/\sqrt3,\ \alpha=2\pi a/s^2\), the one-sided **power** template per unit alpha is
\[
 T={\sqrt3\,\ell_p\over4\pi^2c}K(x),\qquad
 K=\int_0^1\!\!\int_0^1 dr\,du\,\cos[x(1-r)]\cos[x(1-u)]
 \{\operatorname{sinc}(\sqrt3 x(r-u))-\operatorname{sinc}(\sqrt3 x\sqrt{r^2+u^2})\}.
\]
Here \(\operatorname{sinc}z=\sin z/z\). The smooth IR prescription multiplies **power** by \(M_\xi(x)=x^2/(x^2+\xi^2)\). The cutoff at \(c/L\) is in angular frequency, with \(\xi=1\). This is not a step at \(f=c/L\).

[Li et al.](https://arxiv.org/pdf/2209.07543), Eqs. 30–35, 41, 44–47, 58–59, 63–65, and [Bub et al.](https://arxiv.org/pdf/2305.11224), Eqs. 14–17, 21–35, give the same equal-arm expression. Equation references here use arXiv numbering. Li’s IR multiplier and amplitude definition are (59) and (65) there, (61) and (67) in the journal. Each round trip averages outgoing and returning fields into a cosine. The angular integral of a plane wave is \(4\pi\,\mathrm{sinc}(pD)\). A two-sided single-arm correlation carries \(a\ell_p/(8\pi s^3 c)\) after normalization by length. Differencing produces twice the parallel-minus-orthogonal combination and one-sided conversion doubles it again. The model assumes the published cavity response in strain units, including Li's discussion after (65). No additional bounce-count multiplier was applied. This follows the later Li response. The earlier [Verlinde–Zurek discussion, Sec. 8](https://arxiv.org/pdf/1902.08207#page=5) envisaged uncorrelated successive crossings.

At unequal co-aligned lengths take \(x_1,x_2\) in the two cosines and use \(\sqrt3(x_1r-x_2u)\) and \(\sqrt{3(x_1^2r^2+x_2^2u^2)}\) in the sinc functions. The first nonzero difference is \(x_1x_2ru\), so \(K=x_1x_2/4+O(x^4)\). This yields \(\sqrt3\,\ell_p f^2 L_1L_2/(4c^3)\) before IR suppression. The next equal-length term is \(-x^4/12\). Equal-length strains at 1, 3.5 and 4.9 kHz for 4 km are \(4.5592,15.7477,21.7435\) in \(10^{-24}/\sqrt{\rm Hz}\), or \(0.38088,4.43376,8.2620\) with IR.

With a translated pair the four terms in Bub (30) have signs \(+,+,-,-\). For the equal diagonal offset in Chou Fig. 1 put \(d=0.63/39.06\). The squared distances in units of \(L^2\) reduce after integration to \((r-u+d)^2+d^2\) and \((r+d)^2+(u-d)^2\). The two equal-length parallel terms agree, as do the crossed terms. This uses the measured arm length from [the first run](https://arxiv.org/pdf/1512.01216) and the rounded schematic displacement of the later experiment. A real, isotropic stationary cross spectrum referenced to the same round-trip midpoint is assumed. The unequal light times, timing calibration, precise phase centers and actual optical readouts can introduce residual phase and gain effects.

## What “95%” means here

For real cross data \(y\), fixed covariance \(V\) and response \(T\),
\[
 \hat\alpha={T^TV^{-1}y\over T^TV^{-1}T},\qquad
 \sigma=(T^TV^{-1}T)^{-1/2},\qquad Z_1=(1-\hat\alpha)/\sigma .
\]
For a fixed template and selection with unbiased normal data of known covariance, \(U_G=\hat\alpha+z\sigma,\ z=\Phi^{-1}(0.95)\simeq1.644853627\) is the exact one-sided 95% construction. Truncate an empty physical interval at zero if needed. The main fit uses \(U_F=\max(0,\hat\alpha)+z\sigma\). With fixed errors this covers with probability one for \(0\le\alpha\le z\sigma\) and 95% above that threshold. The plug-in environmental enlargement below has no such unconditional guarantee. The floored rule differs from the nonnegative flat-prior posterior quantile \(U_B=\hat\alpha+\sigma\Phi^{-1}[1-0.05\Phi(\hat\alpha/\sigma)]\). The files give all three. No single method supplies exact unconditional coverage with unknown calibration, environment, covariance, stationarity or missing data. Quoted \(Z_1\) values test a fixed template at unity, without any scan over cutoffs.

## Fermilab

The [instrument paper](https://arxiv.org/abs/1611.08265) describes the apparatus. [Chou et al. 2017, Fig. 2](https://arxiv.org/pdf/1703.08503#page=4) is the 704-hour result. Its middle and bottom panels plot 100 kHz-scale, covariance-adjusted bins with quadrature-combined errors. The paper describes these rebinned estimates as independent. I used the real part from 1 to 8 MHz, above the region with strong laser correlations. The 75 plotted bars give 71 centers in this band, from 1.0412 to 7.9840 MHz. A path outside the plot at 8.083 MHz was discarded. Axis calibration used the actual PDF ticks, independently of earlier SVG coordinates. Weighted mean −0.003318 \(t_P\), population scatter 0.086319 \(t_P\), and \(\chi^2(0)=76.733\) reproduce the plot closely. The plotted ±0.086 is consistent with the bin scatter. I do not use it as an error on the mean.

I interpret the plotted positive-frequency power and the first-run CSV as one-sided following the [instrument paper, (3), Sec. 6 and (52)](https://arxiv.org/pdf/1611.08265) and Li (63)–(64). Chou (1) writes a full Fourier transform without a factor of two. If the plotted bins instead use that literal two-sided convention, the matching template halves, the translated floored endpoints double to 0.898 and 1.069, and \(Z_1\) falls to 2.26 and 1.80. This convention check matters for claims about unity. The primary fit evaluates the template at bin centers and treats the combined errors as independent and fixed.

| Geometry and model | Estimate | σ | \(Z_1\) | \(U_G\) | \(U_F\) | \(U_B\) |
|---|---:|---:|---:|---:|---:|---:|
| Coincident, no IR | −0.11655 | 0.27206 | 4.104 | 0.3310 | 0.4475 | 0.4621 |
| Coincident, IR | −0.08463 | 0.32370 | 3.351 | 0.4478 | 0.5324 | 0.5812 |
| Translated, no IR | −0.11699 | 0.27286 | **4.094** | 0.3318 | **0.4488** | 0.4634 |
| Translated, IR | −0.08492 | 0.32488 | **3.339** | 0.4495 | **0.5344** | 0.5833 |

The imaginary control gives −0.00554 and −0.0752 in the two translated fits. Omitting one real point at a time gives \(Z_1=3.75\)–4.51 and 2.95–3.71. The three-sigma IR statement is sensitive to individual points. A common 10% response loss would raise the limits by \(1/0.9\). The approximate 0.6/0.7 three-sigma estimates in Li Sec. IV D (repeated in Bub Sec. V A and PRX Sec. II C) are stronger than the plotted-band reconstruction. Chou et al. fit a different shear model. I cannot recover the exact pixellon likelihood or explain the full difference from the supplied figure. The primary numerical CSV on the [Fermilab site](https://holometer.fnal.gov/) pertains to the earlier run.

| \(\xi\) | 0 | 0.3 | 1 | 2 | 3 | 5 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Translated \(U_F\) | 0.449 | 0.459 | 0.534 | 0.690 | 0.875 | 1.370 | 3.506 |
| Floored 3σ | 0.819 | 0.836 | 0.975 | 1.258 | 1.596 | 2.498 | 6.395 |

At \(\xi=2\), \(Z_1=2.56\). Passing a 3σ test at this cutoff does not mean passing at 95%.

**Numerical first-run check.** The [145-hour CSV](https://holometer.fnal.gov/data/holo_data_PRL2016.csv) has 2,413 rows, with 2,343 from 1–10 MHz. I fit displacement power \(L^2T\) to its real cross spectrum. The CSV header gives a neighboring-bin coefficient. My tridiagonal covariance approximation uses the listed variances and adjacent correlation 0.0287 only across gaps below 0.005 MHz. Cholesky whitening gives \(-0.0160\pm0.5689\) and \(-0.0789\pm0.6549\), hence \(U_F=0.936,1.077\). These errors exclude any extra shared calibration nuisance. The 704 hours include the first 145, so I never multiply the two likelihoods.

## S5 Hanford H1–H2

The [official frequency file](https://dcc.ligo.org/public/0020/P1000112/027/Fig6Left_S5H1H2_highfreq_result.txt) supplies the per-bin weights. [Aasi et al.](https://arxiv.org/pdf/1410.6211), Eqs. 4–7, Tables II–III and V, give the estimator, masks and normalization. There are 2,161 quarter-Hz bins including endpoints. Removing only the 412 NaN/infinite-variance rows leaves 1,749. I use the real columns, with the imaginary parts retained as diagnostics. From the public file the weighted broadband \((\hat\Omega_3,\hat\Omega_{3,\rm PEM},\sigma) = (-1.29349,-2.38027,3.64142)\,10^{-4}\), agreeing with Table II. The null \(\chi^2=1742.57\), normalized residual scatter 0.998 and adjacent retained-row correlation 0.030 (0.033 for pairs exactly 0.25 Hz apart) are descriptive checks. They do not establish independence. The collaboration applied final cuts after unblinding. Its ±1 s shift test targets narrow correlations. A sufficiently broadband signal should be decorrelated at that shift, but the release cannot measure selection efficiency.

With \(H_0=68\) km/s/Mpc and \(\gamma\simeq1\), one unit of \(\Omega_3\) corresponds to \(C_3=3H_0^2/(10\pi^2\,900^3)\). The collaboration's **Bayesian** 95% bound \(7.7\,10^{-4}\) maps to \(1.55919862\,10^{-49}\ {\rm Hz}^{-1}\) for its flat-strain statistic. This calibration of the estimator makes no claim that the scalar energy is tensor-wave energy.

**Two different questions** explain the different numbers.

1. Project a template onto the existing statistic. Divide \(7.7\,10^{-4} C_3\) by the inverse-variance weighted mean of \(T\). The no-IR low-frequency continuous \(f^{-4}\) assumption gives 0.039413, and all weight at 460 Hz gives 0.070734. the earlier discrete grid gives 0.039427, 24.44 and an IR worst case 95.20. The actual released weights and full finite-arm kernel give **0.038743 and 23.385**. This transports a single published quantile through a positive linear response. It assumes the same nuisance treatment, selection and correspondingly mapped prior for the compressed statistic. The full spectral posterior could differ.
2. Fit \(T/C_3\) directly to the real, per-bin estimates. Project the PEM (physical environmental monitor) column in the same way, without subtracting it. Use \(\sigma_*^2=\sigma^2+\hat\alpha_{\rm PEM}^2\) as an enlarged error by analogy with the paper. Treating this estimated variance as fixed is an extra approximation.

| S5 cross-power prescription | \(\hat\alpha\) | σ | \(\sigma_*\) | \(U_G\) statistical | \(U_F\) enlarged | Projected published 95% |
|---|---:|---:|---:|---:|---:|---:|
| 0, no IR | −0.00897 | 0.01658 | 0.01945 | 0.01830 | 0.03199 | 0.03874 |
| 1, \(M_1(\sqrt{x_1x_2})\) | −4.268 | 7.618 | 8.347 | 8.263 | 13.73 | 23.39 |
| 2, \(\sqrt{M_1(x_1)M_1(x_2)}\) | −4.271 | 7.623 | 8.353 | 8.268 | 13.74 | 23.40 |
| 3, shared 2 km cutoff | −8.523 | 15.216 | 16.671 | 16.51 | 27.42 | 46.72 |
| 4, shared 4 km cutoff | −2.140 | 3.819 | 4.185 | 4.142 | 6.884 | 11.72 |

Bub (28) specifies the common modulation, without a unique unequal-length rule. Rows 1–4 are explicit choices. Row 2 multiplies each detector amplitude by the square root of its own power suppression, preserving the original response coherence, which is slightly below unity. Rows 1, 3 and 4 instead apply one shared factor to the whole two-detector spectral matrix. In particular, combining row 1 cross power with separate arm-specific auto factors would violate Cauchy–Schwarz. On the released bins \(|T_{12}|/\sqrt{T_{11}T_{22}}\) would be 1.00016–1.00075. The geometric choice uses the geometric mean length. An incoherent per-diamond theory has no such cross bound. For a common positive coherence multiplier \(r\), the limits scale as \(1/r\).

For rows 0 and 1 the PEM estimates are −0.01018 and −3.412. The imaginary estimates are +0.0132 and +0.461. Dropping \([628,733)\) Hz as a diagnostic moves the no-IR fit to \(+0.0111\pm0.0181\). Allowing an adversarial bias equal to the absolute PEM value in every bin gives 0.0976 instead of 0.0320. The Table III interval \((628,733]\) instead gives \(+0.01087\pm0.01807\). The PEM channel is **not** known to bound all residuals that way. Including the top endpoint of each band and putting shared endpoints in the lower band reproduces all 15 printed stage IV entries of Table III to rounding ([check](logs/release.log)). Combining just those rounded error weights with each band’s template average gives 0.03872 / 23.36. The release-wide results use all 1,749 individual weights. Putting all the weight on the smallest available finite-arm response instead gives 0.07076 / 95.23. [The digitization](logs/vectors.log) has 14 unresolved rows and one repeated grid position. There are no additional unique frequencies. It is superseded by the numerical release.

**Calibration sensitivity.** I tried independent mean-one lognormal amplitude gains with coefficients of variation 10.2% and 10.3%, a product gain multiplying the model, flat nonnegative amplitude prior and \(\sigma_*\). This gives posterior 95% quantiles near 0.03464 and 14.62. The same choice yields \(8.19\,10^{-4}\) for the flat statistic, about 6% above the official \(7.7\,10^{-4}\). It does not duplicate the collaboration's nuisance calculation. The published prior truncated at 0.35 is effectively very broad here. [Arb brackets](results/arm64.tsv) are deliberately wider than the [independent quadrature estimates](results/independent.log).

**Optional common-amplitude fit.** Combining the 704-hour translated estimate with the direct S5 estimate using the enlarged S5 error and independent Gaussian experiments gives \(-0.00951\pm0.01940\) and \(-0.0913\pm0.3246\). The unfloored 95% endpoints are 0.02240 and 0.44273. The floored endpoints are **0.031911688 and 0.533978002** to nine decimals. At five decimal places 0.03191 is a rounded display. An outward-rounded no-IR upper endpoint is 0.03192. S5 supplies 99.49% of the inverse-variance weight without IR, but just 0.15% with IR. Under the alternative two-sided plot reading above, doubling both the Holometer estimate and its error before recombining gives joint endpoints 0.03197 and 1.066. The IR conclusion about unity depends on that convention. They assume the same normalization over kHz and MHz, no extra gain error and the geometric unequal-arm IR rule. I do not combine this fit with O4 noise ceilings, optical examples, the earlier overlapping run or forecasts.

## LIGO auto spectra

I retrieved four [GWOSC](https://gwosc.org/data/) 16,384 Hz, 4,096 s strain files. The [O4a](search/O4a.md5) and [O4b](search/O4b.md5) published checksums match every file, including the Livingston O4b file included here. Each row links to the original. The GPS starts are 1376088064 and 1420877824 respectively. These are small, quality-selected portions of two epochs. Both O4b file intervals include GW250114. No event subtraction was used.

| File | Good whole seconds | ASD near 1 / 2 / 3 kHz in \(10^{-23}/\sqrt{\rm Hz}\) | Median ceiling | Simultaneous 95% model | Same model ≤2 kHz |
|---|---:|---|---|---|---|
| [O4a H1](https://gwosc.org/archive/data/O4a_16KHZ_R1/1375731712/H-H1_GWOSC_O4a_16KHZ_R1-1376088064-4096.hdf5) | 194 | 0.594 / 1.071 / 1.620 | 1.304 / 14.26 | 1.516 / 15.80 | 1.615 / 74.08 |
| [O4a L1](https://gwosc.org/archive/data/O4a_16KHZ_R1/1375731712/L-L1_GWOSC_O4a_16KHZ_R1-1376088064-4096.hdf5) | 4096 | 0.547 / 0.963 / 1.398 | 1.067 / 10.82 | 1.106 / 11.46 | 1.151 / 42.16 |
| [O4b H1](https://gwosc.org/archive/data/O4b_16KHZ_R1/1420820480/H-H1_GWOSC_O4b_16KHZ_R1-1420877824-4096.hdf5) | 1285 | 0.514 / 0.913 / 1.351 | 0.947 / 6.89 | **1.024 / 7.35** | 1.112 / 44.94 |
| [O4b L1](https://gwosc.org/archive/data/O4b_16KHZ_R1/1420820480/L-L1_GWOSC_O4b_16KHZ_R1-1420877824-4096.hdf5) | 1275 | 0.510 / 0.944 / 1.408 | 1.027 / 9.60 | 1.061 / 10.83 | 1.120 / 43.23 |

Pairs are no IR / IR. [Processing](src/psd.py) uses DQ bit zero, finite samples, mean subtraction and a periodic Hann window. A one-second transform gives \(P=2|\mathrm{FFT}|^2/(f_s\sum w^2)\) away from DC and Nyquist. For the descriptive statistic I take the median over 50%-overlapped windows divided by \(\ln 2\), then the median in a 63-bin window and the minimum ratio to the template at 500, 550, …, 4900 Hz. ASD triplets use 80-bin local medians. For overlapped segments the quality flag is tested at the start, together with a finite-sample check across the segment. This closely reproduces the earlier rounded values. The [independent file-format check](logs/mirror_check.log) matched all 67,108,864 L1 O4a strain samples bit for bit, all quality flags and the full saved PSD using the [Parquet mirror](https://huggingface.co/datasets/astro-legacy-archive/gwosc-o4a-strain). Both derive from the same observation.

**Conditional coverage.** For the inference columns use the **mean** of nonoverlapping integer-second periodograms at each frequency. Assume independent circular Gaussian Fourier amplitudes across these seconds, fixed quality selection, locally flat spectrum across the window, and a total mean power at least \(\alpha T(f)\) from independent signal and noise. With \(n\) seconds and common mean \(S\), \(n\bar P/S\sim\Gamma(n,1)\). If \(q\) is its lower \(0.05/89\) quantile, then \(\min_f n\bar P_f/[q T_f]\) has at least 95% coverage by the union bound. No independence across frequency is required. The ≤2 kHz column retains the same 89-trial correction. Coverage is per file and prespecified template, with no joint claim for picking the smallest file or model. The real periodograms may violate those hypotheses. The observed ratios, especially the minimum below unity, do not establish an O4 exclusion.

Calibration is another limitation. [Capote et al.](https://arxiv.org/abs/2411.14607) discuss a 10% scale over 20 Hz–2 kHz. A 10% upward ASD shift multiplies power limits by 1.21 and takes 0.947 to 1.146. Extrapolating that envelope higher is illustrative. No O4 H1–H2 pair exists. Using the separated H1 and L1 sites for this short-wavelength common field would require the corresponding overlap calculation. The LVK [O4a analysis, (2)–(8)](https://arxiv.org/pdf/2508.20721) and [update through April 2025, Secs. II–III](https://arxiv.org/pdf/2608.23477) use distinct baselines, vetoes and gravitational-wave templates. Even their scalar-polarization limits require a new mapping.

### Other noise curves

* With [DCC T2000012](https://dcc.ligo.org/LIGO-T2000012/public) O3 actual curves I obtain H1 5.055 / 39.05 and L1 2.284 / 21.66. The individual 1, 2 and 3 kHz values in the [check](results/independent.log) are H1 1.09, 2.07, 3.08 and L1 0.772, 1.393, 2.068 in the same units. The rounded extrema agree better than some individual ASDs.
* Tracing the LIGO curve in Li et al. Fig. 6 gives 0.117 / 2.365, with the first minimum near 2.73 kHz. Their printed order-of-magnitude 3σ estimates are 0.1 / 3. [Jia et al. Fig. 2](https://arxiv.org/abs/2404.14569) gives 0.128 / 19.95 at or near 960 Hz. These are classical residual curves with assumed quantum noise subtraction. [Bub et al. p. 11](https://arxiv.org/pdf/2305.11224#page=11) discuss the assumption. The ratios are diagnostics without the experimental subtraction covariance.
* The GEO600 trace gives \(1.02\,10^4 / 4.59\,10^6\). The [LISA Pathfinder](https://pure.mpg.de/rest/items/item_3309847/component/file_3309860/content) 32 fm amplitude scale divided by the simple length-response scale at 0.376 m gives a power ratio around \(1.22\,10^{18}\). This last estimate omits the detailed single-baseline transfer.

## QUEST and GQuEST

[QUEST](https://arxiv.org/abs/2410.09175) is the 1.83 m twin-interferometer experiment. For the \(10^4\) s example the assumed \(3\,10^{-20}\ {\rm m}/\sqrt{\rm Hz}\) level alone gives the earlier crude single-bin proxy \(8.76\,10^4\). I use the displacement number in the text accompanying Fig. 2a of the QUEST paper. Its sky-averaged GW strain sensitivity in Fig. 2b has different units. An idealized integrated design calculation gives 31.9 days for 0.6 and 3.15 years for 0.1 at 3σ. The proxy divides squared noise by the largest template displacement power on a 1 MHz grid from 13 to 80 MHz. The separate time calculation uses white displacement power \(4\,10^{-38}\ {\rm m^2/Hz}\), 400 equally weighted samples from 1 to 200 MHz and unit duty factor. The PRX comparison quotes about five months for 0.6.

A stronger **reported** result is in [Patra's March 2026 thesis](https://inspirehep.net/files/427994cc83c4c5004bde75b13ac4b091), [local copy](https://inspirehep.net/files/427994cc83c4c5004bde75b13ac4b091), pp. 71, 74, 93. For QUEST SR1 the text, conclusion and legend of Fig. 6.6 identify **61.2** as the no-IR 3σ scale. The caption refers to unity, which the text associates with design reach. I use the consistent text and legend, flag the conflict and have no independent SR1 likelihood reconstruction.

For [GQuEST](https://arxiv.org/pdf/2404.07524), the 5 m design and [2026 technical report](https://dcc.ligo.org/LIGO-T2600323/public) describing 7 m and roughly 17 MHz give the following predictions at \(\alpha=1\). Units are \(10^{-22}\ {\rm m}/\sqrt{\rm Hz}\) for \(L\sqrt{T}\).

| Arms | MHz | No IR | IR |
|---|---:|---:|---:|
| 5 m | 15.6 | 2.770 | 2.363 |
| 5 m | 17.6 | 2.718 | 2.389 |
| 7 m | 17 | 2.910 | 2.701 |

The PRX forecasts 0.6 in 60 hours and 0.1 in 2160 hours at 3σ concern the design assumptions in that paper. The sentence after PRX (19) associates 0.6 with IR, in tension with the 0.7 with IR and 0.6 without IR in Sec. II C and Li. I use Sec. II C for the older comparison. These predictions are not a measured GQuEST likelihood. [The end-mirror study](https://dcc.ligo.org/LIGO-T2600489/public) and [the May 2026 paper](https://arxiv.org/abs/2605.16710) provide additional development context. I found no public GQuEST science spectrum or achieved 95% alpha limit in the search. See the [angular analysis](AUDIT_2312_06757.md) for what can be inferred from assuming only a narrow band of modes.
