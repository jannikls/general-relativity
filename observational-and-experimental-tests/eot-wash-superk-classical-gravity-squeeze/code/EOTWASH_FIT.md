# A direct 95-run fit to the 2020 Eöt-Wash torques

**Newtonian χ² = 275.11015.** The Gaussian Δχ² = 3.84 crossing is **37.064 µm** in the four-epoch reconstruction. A normalized Gaussian likelihood gives 37.303 µm for the same threshold. Under the separately calibrated CLs rule, 37 µm survives. The construction of a limit matters more than the numerical integration error.

## Data and geometry

[Lee et al.](https://arxiv.org/abs/2002.11761) report 275.0 for 285 degrees of freedom. [Lee's dissertation](https://digital.lib.washington.edu/researchworks/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download) gives 274.99, together with the observations used here. The [2021 Fourier–Bessel paper by Lee et al.](https://doi.org/10.1088/1361-6382/abebf2) develops the geometry method. [Informatico.ai, T.05](https://informatico.ai/timegravity/t05/) already gives the Gaussian planar kernel and patterned-torque calculation. Its 33.1 µm estimate projects onto signed Yukawa limits from Table 11.4. Here every [Appendix A.1 row](data/torque.csv) contributes three residuals in order 120ω, 18ω and 54ω. The original collaboration used per-run lateral positions in its five-parameter simplified fit. Appendix A.1 omits those positions. Appendix A.2 gives centring scans with some shared run IDs. It does not supply the complete science-run position series. The centring reconstruction below changes the likelihood, even with nearly identical total χ².

Dimensions are in mm, mass in g, angle in degrees. The 54ω harmonic uses the 18-fold annulus.

| Pattern and foil | Thickness | Removed mass | Inner radius | Outer radius | Wedge |
|---|---:|---:|---:|---:|---:|
| 120 pendulum 2 | .05433 | .65749 | 13.0032 | 22.9971 | 1.4915 |
| 120 attractor 4 | .09858 | 1.19856 | 13.0046 | 22.9980 | 1.4895 |
| 18 pendulum 2 | .05413 | .22402 | 23.5052 | 25.9983 | 9.9809 |
| 18 attractor 4 | .09862 | .40955 | 23.5062 | 25.9997 | 9.9837 |

For overcut ε expand each annulus to $[u-\epsilon,v+\epsilon]$ and add $2\arctan(2\epsilon/(u+v))$ to its opening β in radians. With n wedges and resulting volume V, the density contrast is $\Delta\rho=M_\mathrm{removed}/V-0.001162$. Hold these geometry inputs fixed except for ε.

## From density to torque

Take $R_0$ as the per-axis standard deviation of **one** mass density, in the convention of [Braccini et al., Eqs. 8–9](https://arxiv.org/abs/2611.38148). For angular harmonic m, define

$$F_{jm}(k)=\Delta\rho_j\frac{n\sin(m\beta_j/2)}{\pi m}\int_{u_j-\epsilon}^{v_j+\epsilon}rJ_m(kr)\,dr.$$

The Fourier expansion of the periodic sectors gives the sine factor. Azimuthal integration selects equal harmonics, and differentiating the relative phase gives m. In fN m the centred amplitude is

$$T_m(s)=8\pi^2m\,G\,10^{12}\int_0^\infty F_{1m}F_{2m}\,[W(s)-W(s+h)-W(s+t)+W(s+h+t)]\,dk.$$

Here h,t are the two thicknesses and $W''=H$ in z. Newton has $W=e^{-kz}/k^2$. For the pair potential $-Gm_1m_2\,\mathrm{erf}(r/2R_0)/r$, convolution of the vertical exponential with a Gaussian of variance $2R_0^2$ and transverse factor $e^{-k^2R_0^2}$ gives, with $a=kR_0,\ b=z/(2R_0)$,

$$H=\tfrac12[e^{-kz}\mathrm{erfc}(a-b)+e^{kz}\mathrm{erfc}(a+b)],\qquad
W=H/k^2+\frac{e^{-a^2}}k\left(\frac{2R_0 e^{-b^2}}{\sqrt\pi}-z\,\mathrm{erfc}(b)\right).$$

For the pole families the pair form factor is $(1+Q^2/\mu^2)^{-n}$ at 3D wavenumber Q. Use $(n,\mu^2)=(4,4/R_0^2)$ for exponential density, $(2,2/R_0^2)$ for Yukawa density. Decomposing the potential into poles and differentiating the simple pole gives the following subtraction from Newton's W. With $q^2=k^2+\mu^2$, $u=qz$, $x=\mu^2/(2q^2)$, subtract

$$\frac{k e^{-u}}{q^3}\left[1+x(u+3)+\frac{x^2}{2}(u^2+7u+15)+\frac{x^3}{6}(u^3+12u^2+57u+105)\right].$$

Keep the first n terms. A separate $n=1,\ \mu=1/\lambda$ check is exactly the potential correction α = −1, with range λ. Confusing it with a Yukawa **density** changes the endpoint.

## Nuisance model and likelihood

Gap = tabular gap + (3.9 + 1.4 z) µm, ε = (0.2 + 0.4 e) µm, residual calibration = $1+0.005g$. Appendix A.1 is already calibrated. The gap prior assumes the tabulated values already include the screen and adds the two films. The paper-figure check is in [DATA_PROVENANCE.md](DATA_PROVENANCE.md). Four signed offset variables in units of 35 µm serve as proxies for centring. Group boundaries 6400, 6800 and 6900 give 14, 49, 13 and 19 runs. These are reconstruction choices. The groups represent assumed epochs, independent of the numbering of Lee’s Appendix A.2 scans. Apply Table 2.1's Newton response $c_0+(1-c_0)\cos[(c_1+c_2 e^{c_3s})r]$ to the entire amplitude. The estimated contribution to the standard deviation uses the derivative of the centred amplitude times this response, omitting its small derivative. Separate tilt and runout fits and the exact non-Newtonian off-centre response are absent.

Let μ denote the scaled off-centre prediction and $v_i=\delta s_i\,\partial_s\mu_i$ with that derivative convention. The reproduction score is

$$Q=\sum_i\frac{(T_i^\mathrm{obs}-\mu_i)^2}{\sigma_i^2+v_i^2}+\|p-p_\mathrm{aux}\|^2.$$

The observed auxiliary vector is zero. At each fixed width all seven components are refit. At Newton, torque residuals contribute 268.15554 and the penalties 6.95462. The gap shift is 5.515 µm, overcut 0.422 µm, scale 0.99885 and radial magnitudes about 32.5, 30.1, 55.6, 37.3 µm. [Residuals](results/newton.csv) are grouped by harmonic, then by input order. The score need not have the collaboration's reference distribution.

The variance depends on the fitted parameters. [likelihood.py](src/likelihood.py) separately minimizes the normalized Gaussian deviance, adding $\sum\log(1+v_i^2/\sigma_i^2)$ to Q. It also tests a common linearized position error for the three readings of each run, using the full covariance $\mathrm{diag}(\sigma_i^2)+vv^T$ and its log determinant. The normalized fits have different additive constants from the reported χ².

## Observed upper endpoints

Each entry is in µm. Profile differences reference the numerical minimum at the physical boundary $R_0=0$ within numerical tolerance. The search scans 0–70 µm for Q and a shorter grid to 42 µm for the normalized checks. A scalar root solve refits at each trial. The scan is evidence for the relevant minimum, without a global uniqueness proof. 2.70554 is the usual one-sided asymptotic 95% threshold. 3.84 approximates the upper edge of a one-parameter two-sided 95% set. Lee §11.4 uses the 6.17 surface for signed Yukawa limits and a separate central Gaussian integral for the absolute limit. Here 6.17 only compares thresholds. The quoted crossings use 3.84 exactly where indicated. Using 3.841459 instead moves the Gaussian Q crossing to 37.06593 µm, rounding to 37.07 µm. Flat sensitivity near zero and uncertain auxiliary measurements limit these interpretations.

| Kernel | Q at 2.70554 | Q at 3.84 | Q at 6.17 | Normalized 2.70554 | Normalized 3.84 | Shared gap 3.84 |
|---|---:|---:|---:|---:|---:|---:|
| Gaussian | 35.193 | 37.064 | 39.729 | 35.446 | 37.303 | 37.437 |
| Exponential | 32.945 | 34.899 | 37.699 | 33.197 | 35.138 | 35.294 |
| Yukawa density | 31.397 | 33.393 | 36.271 | 31.647 | 33.631 | 33.799 |
| α = −1 check | 29.334 | 31.384 | 34.372 | — | — | — |

[Unrounded scores](results/profiles.csv), [normalized evaluations](results/likelihood.csv), [profile log](logs/profile.txt) and [likelihood log](logs/likelihood.txt) give the full results. With both observations and auxiliaries at the fitted Newton means, the Gaussian 3.84 endpoint is 41.32 µm. An exploratory 43.3 µm estimate used different auxiliary centring and grid interpolation. The observed Gaussian endpoint is about 28.3 times smaller than the 1.05 mm sphere benchmark in [Braccini et al., Fig. 5](https://arxiv.org/abs/2611.38148). That benchmark uses a 9% force deficit, so the ratio compares lengths across different tests.

## Fixed-width calibration

[The 18-thread executable](src/toys.cpp) generates 64,000 pseudo-experiments **per hypothesis per row**, for 97 rows, including the 37 µm gap-only check. At each tested R the statistic is $T=Q_\mathrm{prof}(R)-Q_\mathrm{prof}(0)$ or its normalized analog. Both hypotheses refit all nuisances. This is a fixed-R versus Newton contrast. Its denominator is fixed at Newton even in toys preferring a positive width. The test differs from profiling a free nonnegative R in every toy.

Generate independent normal torque errors with the fitted hypothesis-dependent widths, and auxiliary data around the corresponding fitted parameters. Offset signs are profiled by symmetry. The `gap` row fluctuates only the gap auxiliary and uses squared offsets, retaining zero centring, scale and overcut penalty centres as in the original gap-only convention. The other rows treat every prior as a repeatable auxiliary measurement. Neither model supplies the missing metrology. Seeds are deterministic per kernel, grid point and trial. Comparisons across score definitions reuse streams. This counts 12,416,000 simulated dataset evaluations and 24,832,000 toy nuisance refits. Across definitions these reuse 48 kernel-width seed blocks (6,144,000 unique seeds), including shared torque draws for the gap check. They are paired comparisons.

Define $p_R=\Pr_R(T\ge T_\mathrm{obs})$, $p_0=\Pr_0(T\ge T_\mathrm{obs})$ and $\mathrm{CL_s}=p_R/p_0$. An ordinary pointwise test rejects at $p_R<0.05$. CLs additionally protects against small $p_0$. Plug-in nuisance generation gives conditional calibration. It cannot guarantee uniform coverage. Linear interpolation of the first downward 0.05 crossing gives the following approximate endpoints. No global tail probability for selecting a preferred kernel, threshold, statistic or subset was calculated. Inverting a prespecified family pointwise does not itself require a discovery trials factor.

| Density | Q, p test | Q, CLs | Normalized, p test | Normalized, CLs |
|---|---:|---:|---:|---:|
| Gaussian | 32.1 | 39.4 | 32.1 | 39.4 |
| Exponential | 30.9 | 37.4 | 30.9 | 37.4 |
| Yukawa | 30.2 | 35.7 | 30.2 | 35.7 |

For Gaussian Q at 37 µm, 1,160 signal and 9,334 Newton toys reach the observed contrast, giving **CLs = 0.1243**, pointwise Monte Carlo interval 0.114–0.136. Fluctuating only the gap auxiliary gives 365 and 3,734 hits, **0.0978** (0.084–0.114). One signal hit in 520 in an exploratory calculation was too sparse to stabilize that ratio. The normalized version with all auxiliaries gives 0.1241. CLs crosses 0.05 between 39 and 40 µm. The normalized ratios are 638/10,669 and 398/11,014. Linear interpolation gives 39.414 µm and log-linear interpolation gives 39.355 µm. No simulation was run at 39.4 µm in this grid. Independent finer-grid checks in the independent calculation put the normalized crossing near 39.2 µm. Use the 39–40 µm bracket for a stable comparison. No unique 95% rule follows from the data alone.

[Counts](results/toys.csv) and [intervals](results/calibration.csv) include slow exits. There were 1,741 of 24,832,000 refits meeting the iteration or large-damping guard. Their last accepted scores were retained. At 37 µm the Q ratio remains 0.123–0.126 even charging every flagged refit against the numerator and denominator in opposite directions. The gap-only ratio remains above 0.067 by this stress test. Pointwise Monte Carlo bounds use 97.5% Clopper–Pearson intervals on each probability and combine them by Bonferroni for at least 95% coverage of the ratio. These intervals omit model errors and do not form a simultaneous confidence band or an interval on the interpolated endpoint. The slow-exit test covers flagged fits only. Variation in alignment, response shape and auxiliary modelling remains outside this calibration.

See [PROOF.md](PROOF.md) for what Arb proves and [BREAKER.md](BREAKER.md) for the nuisance and validation tests.

The [coarse](logs/independent-toys.txt) and [fine](logs/fine.txt) independent normalized runs total 5,120,000 datasets and 43 guarded exits in 10,240,000 fits. Direct tests at 39.4 µm pool to 4,972 / 108,021 = 0.04603 (pointwise simulation interval 0.04431–0.04780). The [two interpolations](logs/calibration.txt) give 39.227 and 39.219 µm. The original grid has no point there. The high-precision figures describe numerical interpolation only.
