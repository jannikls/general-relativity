# EHT size summaries and conditional BHEX precision

## Observational inputs

Let $\delta_{\rm size}=d_{\rm sh}/(6\sqrt3\,\theta_g)-1$, with the diameter here angular. This use of $\delta$ is distinct from the critical rotation.

| Source and calibration | Published summary | Interval used | Nominal $\theta_g$ | Matched angular diameter |
|---|---|---|---:|---:|
| [M87* Paper VI, Eq. 32 and following text, stellar dynamics](https://arxiv.org/abs/1906.11243) | $-0.01\pm0.17$ | [−0.18, 0.16] | 3.62 µas | 36.22 µas |
| [Sgr A* Paper VI, Table 2 and § 5, VLTI](https://arxiv.org/abs/2311.09484) | $-0.08^{+0.09}_{-0.09}$ | [−0.17, 0.01] | 5.125 µas | 51.28 µas |
| [Sgr A* Paper VI, Table 2 and § 5, Keck](https://arxiv.org/abs/2311.09484) | $-0.04^{+0.09}_{-0.10}$ | [−0.14, 0.05] | 4.92 µas | 49.23 µas |

M87* VI defines its deviation as $\theta_{g,\rm EHT}/\theta_{g,\rm dyn}-1$ (Eq. 31). Using that calibrated scale ratio as a proxy for a fractional shadow-diameter shift assumes the same image-to-size conversion. For Sgr A* the two 68% intervals use the fiducial eht-imaging and GRMHD calibration with alternative priors on the same source. Applying any of these calibrations to a different metric is conditional. The last column multiplies a **chosen** dimensionless diameter by the nominal scale. It is not a measured image diameter. The shared $\delta_{\rm size}=-3.7095015311\%$ lies in every interval. Endpoint shifts for the static branches are −23.01996% (extremal RN), −5.37355% (extremal Hayward), −12.93448% (extremal Bardeen) and −7.10145% (inner-extremal slice at $u=0.1$). The latter three ranges fit these size screens. Extremal RN falls outside all three. No posterior is combined or recomputed here.

The measured bright ring can blend direct ($n=0$) and lensed emission. Its diameter, a calibrated shadow estimate and the vacuum critical-curve diameter are distinct quantities. Diameter agreement supplies one matching observable. Brightness, polarization, time dependence, a mass prior and image geometry can still differ. The EHT summaries do not report separate $W_1,W_2$ measurements. For the distinction see [Wielgus](https://arxiv.org/abs/2109.10840) and [the BHEX photon-ring science study](https://arxiv.org/abs/2406.09498). The latter targets $n=1$ in a regime where emission dependence remains important. [Farah et al.](https://arxiv.org/abs/2608.23672) use 17° for M87* and 30° for Sgr A* as fiducial angles. Neither angle is imposed as an exact measurement here.

## The finite $n=1,2$ problem with specified sources

Consider a transparent, arbitrarily thin equatorial annulus with nonzero emissivity over its full radial support, viewed on axis. Take the support of each separate image in impact radius. Assume no obscuration or plasma refraction. Use Boyer–Lindquist $r/M$ for Kerr and areal $r/M$ for the static metrics. Two common **coordinate** annuli A and B have endpoints $[2.16,2.40]$ and $[2.45,2.60]$. These illustrative inner sources lie outside the horizons and inside the respective outer photon radii. They need no circular matter orbit. They are not fits to the emitting plasma.

Let $\beta$ be screen radius, $y=1/r$, $s=a^2$. Equatorial crossing number $n$ (starting at zero) of a backward polar Kerr ray on the inward radial branch satisfies

$$
\int_0^{1/r_s}\frac{\beta\,dy}
{\sqrt{(1+sy^2)^2-(1-2y+sy^2)y^2\beta^2}}
=(2n+1)K(s/\beta^2).
$$

This follows by integrating the polar Mino equation with $\lambda=0$ and Carter constant $\eta=\beta^2-s$. In the static case the equation is

$$
\int_0^{1/r_s}\frac{\beta\sqrt{A/B}\,dy}{\sqrt{1-A y^2\beta^2}}
=(2n+1)\pi/2.
$$

Both left sides increase strictly in $\beta$ on these subcritical rays. The right side is constant or decreases. The roots are therefore unique. Define $W_n=\beta_n(r_{\rm out})-\beta_n(r_{\rm in})$ and $R=W_2/W_1$. These geometric support widths differ from FWHM or Gaussian model-fit widths. [The interval integrator](src/finite.hpp) certifies both endpoints by signs. Every printed figure below is rounded.

| Model | $R_A$ | Relative shift vs Kerr A | $R_B$ | Relative shift vs Kerr B | Fractional $1\sigma$ threshold on $R_A$, $R_B$ |
|---|---:|---:|---:|---:|---:|
| Kerr | 0.06596172 | 0 | 0.06372784 | 0 | — |
| RN | 0.05241821 | −20.532% | 0.05087950 | −20.161% | 8.612%, 8.417% |
| Hayward | 0.07204583 | +9.224% | 0.06914717 | +8.504% | 2.815%, 2.612% |
| Bardeen | 0.05944041 | −9.887% | 0.05753075 | −9.724% | 3.657%, 3.591% |
| Inner-extremal slice | 0.05738089 | −13.009% | 0.05558747 | −12.774% | 4.985%, 4.881% |
| Inner-extremal twin | 0.06682707 | +1.312% | 0.06449851 | +1.209% | 0.432%, 0.398% |

The last column assumes the same known annulus, exact circle and diameter, and model truth. It is $|R_K/R_m-1|/3$. Even Schwarzschild gives $0.04862081$ and $0.04727316$, versus $e^{-\pi}=0.04321392$. These two exact ray problems disprove universal finite equality. The twin's change between annuli is larger than its difference from Kerr at either annulus. With free source endpoints [both widths can match Kerr exactly](DISCOVERY.md).

For EFT, differentiate the two travel equations implicitly at Schwarzschild. At fixed $\beta$ put $F=1-2y$, $Z=1-Fy^2\beta^2$. The common derivative with respect to $\beta$ is $\int Z^{-3/2}dy$. The static coupling derivative of the left side is

$$\int\frac{\beta}{2\sqrt Z}\left(\frac{f-g}{F}+\frac{f y^2\beta^2}{Z}\right)dy.$$

The Kerr $s$ derivative of left minus right is $\int\beta y^2(y^2\beta^2-2)/(2Z^{3/2})\,dy-(2n+1)\pi/(8\beta^2)$. Subtract the Kerr contribution with $s'=-9\dot D$. Divide by the common derivative with a minus sign, difference the two endpoints, then difference the fractional changes of widths 2 and 1. This gives the following coefficients of $R_m/R_K-1$ per signed coupling at matched size, with conservative outward intervals.

| Theory | A | B |
|---|---:|---:|
| Cubic | [0.06194, 0.06206] | [0.08064, 0.08076] |
| Quartic | [−0.9569, −0.9567] | [−0.9523, −0.9521] |
| EdGB | [−0.7255, −0.7253] | [−0.6779, −0.6777] |
| Static dCS | 0 | 0 |

For a known source and exact circle, the leading fractional threshold on $R$ is the absolute coefficient times $|\epsilon|/3$. The [conventions and allowed matching signs](DEGENERACY_BREAKING.md) apply throughout.

## A reproducible precision question over the entire Kerr band

Assume exact $d_V/M$, model truth, and a common tolerance $\sigma$ on fractional error in $O=\gamma_{\rm top}$ or $O=e^{-\gamma_{\rm top}}$ and absolute error in $\mathcal A$. Use a rectangular three-error-bar test. Define

$$
\sigma_*=\frac13\min_{K:\,D_K=D_m}
\max\left(\mathcal A_K,\left|O_K/O_m-1\right|\right).
$$

Strictly below this threshold the ideal model-centered box excludes all allowed Kerr points. This definition has no implicit stochastic calibration. Requiring exact shape first gives the simpler $|O_K/O_m-1|/3$ at $p=0$. Changing the norm, allowing error on diameter, adding correlated uncertainties or changing which model is true changes the question.

At fixed $D$, $z$ and the top radius are fixed. Increasing $p$ increases $\mathcal A$ and decreases $\gamma_{\rm top}$ since $H$ decreases. For RN, Bardeen and the slice the closest point is polar. For the chosen Hayward case the signed discrepancy initially decreases, and its crossing with the increasing asymmetry is the unique optimum. The two roots are $p=0.2985682071\ldots$ and $0.3358093056\ldots$, respectively. Exact inclination instead gives $p=\sqrt z\tan i$ when the spin cap permits it. The twin uses the same fixed-angle entries that would follow for the Kerr baseline at $p=0$ compared with each tilted solution.

| Model | Any inclination, $\gamma$ / $w$ | M87* at 17°, $\gamma$ / $w$ | Sgr A* at 30°, $\gamma$ / $w$ |
|---|---:|---:|---:|
| RN | 2.630% / 9.095% | 2.966% / 10.424% | 3.806% / 13.932% |
| Hayward | 0.298% / 0.385% | 0.525% / 1.410% | 0.727% / 1.148% |
| Bardeen | 1.329% / 4.137% | 1.680% / 5.311% | 2.556% / 8.409% |
| Inner-extremal slice | 1.706% / 5.469% | 2.052% / 6.685% | 2.918% / 9.892% |
| Inner-extremal twin | exact overlap | 0.365% / 1.044% | 1.277% / 3.799% |

In this table $w$ means the **limiting** contraction, never an assumed $R$. At 17° and 30° the inclined comparators have $a=0.80394662,0.88775453$ and $\mathcal A=0.005400025,0.021814443$ respectively. The static model has no preferred axis. A fixed inclination is an extra Kerr prior. For the twin, if exact circle and diameter instead select polar Kerr, a rotation measurement has a model-centered threshold $|\delta_K/\pi-1|/3=11.2145\%$ and a delay measurement in known mass units has $|\tau_K/\tau_m-1|/3=0.19764\%$. The rotation fraction uses the specified lift with the static reference $\pi$. Equivalently, the angular tolerance is about $0.35231$ rad for the shortest phase gap modulo $2\pi$. Both tests require identifiable, correctly indexed repeating features and control of phase or time aliases.

For the infinitesimal EFT test put $c=C\,\mathrm{sgn}(\epsilon)$, $v=p^2/(18|\epsilon|)$. Expansion of $h$ gives $\mathcal A=p^2/18+o(|\epsilon|)$ and $\gamma_{\rm top}/\gamma_{\rm pole}=1-5p^2/36+o(|\epsilon|)$ for $p^2=O(|\epsilon|)$. Thus the threshold coefficient per $|\epsilon|$ is $\min_{v\ge0}\max(v,k|c+5v/2|)/3$, $k=1$ or $\pi$. The minimum is $k|c|/3$ for $c\ge0$ and $k|c|/[3(1+5k/2)]$ otherwise. At a fixed $i<\pi/2$ substitute $v=|\dot D|\tan^2 i/2$ instead. For $i=\pi/2$ the vertical diameter stays at its Schwarzschild value and cannot match a smaller target.

| Matching sign | Any angle, $\gamma$ / $w$ | 17°, $\gamma$ / $w$ | 30°, $\gamma$ / $w$ |
|---|---:|---:|---:|
| Cubic positive | 0.002874 / 0.003569 | 0.007922 / 0.024889 | 0.003048 / 0.007661 |
| Quartic negative in Cardoso convention | 0.028954 / 0.035958 | 0.098047 / 0.308024 | 0.089598 / 0.281480 |
| EdGB positive | 0.072436 / 0.227563 | 0.088096 / 0.276762 | 0.128283 / 0.403014 |
| Static dCS | 0 / 0 | 0 / 0 | 0 / 0 |

The entries give **fractions per unit coupling**. They follow from the leading derivatives and elementary trigonometry. The calculation assumes no numerical EFT couplings. The actual BHEX precision cannot be inferred from these numbers. It would require a visibility likelihood, baselines, noise, source variability, scattering, calibration and mass priors. If the angular mass scale is unconstrained, the four first examples can match even the full triplet exactly by rescaling, as [demonstrated here](DISCOVERY.md).
