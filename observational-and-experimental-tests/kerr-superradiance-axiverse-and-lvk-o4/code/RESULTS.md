# What the measured spins test

**The low effective spins do not give reproducible evidence for superradiant spin-down in the selected summaries.** High-spin measurements do identify regions where an initially small free scalar cloud would grow quickly on a fixed Kerr background. Whether that conflicts with a particular black hole depends on the spin fit, the time available and nonlinear evolution.


## Conditional timescale criterion

Let M be the numerical mass in solar units, g = (4.925490947 × 10⁻⁶ s) M, and u = g μ / (6.582119569 × 10⁻¹⁶ eV s). The frequency w = Mω is dimensionless. We use 31,557,600 s per year. The calculation treats those decimals as definitions at the precision given. The mode has ℓ = m and follows a numerical continuation from principal quantum number n = m+1. The proof of a fast mode is independent of the radial label.

A unit seed grows in **occupation** at rate 2 Im w / g. In [cases.csv](data/cases.csv), Δa = min(0.1, a/2, (1−a)/2) except for the Davoudiasl–Denton comparison using 1−a. The first rule leaves room for the assumed initial spin and caps the change at half the measured spin for a slow rotator. This gives Δa = 0.07 for MAXI J1820+070. A local angular-momentum budget, neglecting mass loss, gives NΔ = 8.35 × 10⁷⁵ M² Δa/m. This uses the approximate squared solar mass in unreduced Planck units. The [published occupation formula](https://arxiv.org/pdf/1904.09242) is itself an approximation. Our test requires both

    0 < Re w < min(u, m a / [2(1+√(1−a²))])
    Im w > g log(NΔ)/(2 T), with T in seconds.

This is the time to amplify at a constant rate. A literal exclusion additionally assumes that spin persisted long enough, extraction could proceed through the necessary spin range, and replenishment, mixing, damping and interactions did not intervene. No probability of exclusion is assigned. Small Δa may be observationally unresolved.

## Continuous intervals with a proof

There are **42 source-scenario and mode combinations with a certified fast interval** among 64 tested. The [interval table](results/certified_intervals.csv) gives inward-rounded mass bounds for every combination that passed. Each entry holds at every mass in that interval with fixed M and a. The table joins 242 verified pieces. Two examples combine 101 pieces each. The bounds below are shortened inward, with sufficient decay constants rounded up.

| System and mode | Certified μ subinterval in eV | Sufficient fₐ for no early collapse | Sufficient fₐ with repeated cycles |
|---|---|---|---|
| M33 X-7, 322 | [4.46245, 4.49694] × 10⁻¹² | 4.235 × 10¹⁶ GeV | 2.404 × 10¹³ GeV |
| Ark 564, 322 | [3.53773, 3.56120] × 10⁻¹⁷ | 4.203 × 10¹⁶ GeV | 1.100 × 10¹⁵ GeV |
| Cygnus X-1, 211 | [2.85384, 2.85390] × 10⁻¹² | 1.040 × 10¹⁶ GeV | 1.836 × 10¹¹ GeV |
| NGC 1365, 433 | [8.08925, 8.08951] × 10⁻¹⁸ | 2.925 × 10¹⁶ GeV | 2.580 × 10¹⁵ GeV |

The [232 witnesses](results/witnesses.csv) comprise 126 fast and 106 slow tests. Each has a local frequency rectangle and a nonzero α radius. The 84 nominal edges have [fast and slow witnesses on opposite sides](results/edge_tests.csv). The low sides were tested within about ±0.2% and the high sides within about ±0.02% of the numerical edge. These are sample separations, with no statistical interpretation. Associating both witnesses with one crossing requires branch continuation. The analytic proofs do not cover every point between distant witnesses or rule out reentry.

## Estimated windows from the exact equation

These endpoints are numerical estimates. Use the preceding table and its linked CSV for certified coverage. A dash means no fast mode found in the selected scan. The data do not establish an absence theorem. The search target was 10⁻²¹–10⁻¹⁰ eV. Some slow reference points, notably for OJ 287, can lie below the target range. The rows overlap, and alternative assumptions on the same hole are dependent.

| Stellar source | 211 | 322 | 433 | 544 |
|---|---:|---:|---:|---:|
| **Unit** | **10⁻¹² eV** | **10⁻¹² eV** | **10⁻¹² eV** | **10⁻¹² eV** |
| Cygnus X-1 | 0.1576–3.109 | 0.7695–6.560 | 2.016–10.26 | 3.950–14.09 |
| CygAlt | 0.1605–1.859 | 0.7931–3.757 | 2.095–5.675 | 4.133–7.602 |
| CygShort | 0.2494–1.684 | 1.068–3.404 | 2.626–5.141 | 4.970–6.886 |
| GRS 1915+105 | 0.1986–3.619 | 1.064–7.347 | 2.926–11.13 | 5.908–14.94 |
| M33 X-7 | 0.2224–2.349 | 1.097–4.740 | 2.896–7.152 | 5.716–9.573 |
| M33low | 0.2169–1.929 | 1.059–3.886 | 2.786–5.854 | 5.491–7.828 |
| LMC X-1 | 0.2857–4.113 | 1.435–8.350 | 3.821–12.65 | 7.567–16.98 |
| MAXI J1820+070 | 0.3815–0.5478 | — | — | — |

| Galactic nucleus | 211 | 322 | 433 | 544 |
|---|---:|---:|---:|---:|
| **Unit** | **10⁻¹⁸ eV** | **10⁻¹⁸ eV** | **10⁻¹⁸ eV** | **10⁻¹⁸ eV** |
| NGC 1365 | 0.6673–2.676 | 2.290–5.485 | 5.033–8.367 | 9.012–11.27 |
| Ark 564 | 4.472–18.47 | 16.52–37.42 | 37.68–56.59 | 68.63–75.40 |
| Sgr A*, spin 0.8 | 2.788–8.423 | 10.25–16.97 | 23.77–24.97 | — |
| M87*, spin 0.5 | — | — | — | — |
| Fairall 9 | — | — | — | — |
| OJ 287 | — | — | — | — |

The M87* alternative is given below. At Fairall 9's reference point the 211 growth is about 0.515 of the required rate. The simple leading prescription nevertheless gives a window. On MAXI the maximum candidate exceeds threshold by only a factor of 3.63 under a hypothetical 45 Myr clock. The Cygnus X-1 alternate fit lowers the estimated 211 upper edge by about 40%. The model uncertainty exceeds the rate correction there.

## How much does Detweiler change the answer?

We separate two effects. The first is a change in the growth law at fixed parameters. The second includes the original paper's input choices and rounding.

* [Davoudiasl & Denton, Eqs. 3–10](https://arxiv.org/pdf/1904.09242) use Γ g ≈ a u⁹/24 for occupation growth and a hard kinematic upper edge u = Ω_H. Their published M87* scalar window is **[2.9, 4.6] × 10⁻²¹ eV**. Their spin 0.9 ± 0.1 is an additional model input. They include a factor-two rate uncertainty. With spin 0.8, time 1 Gyr, Δa = 0.2, and the two mass endpoints 5.8 and 7.2 billion, the intersection of our two leading windows is [2.808, 4.640] in these units. The estimated continued-fraction intersection is **[3.262, 4.671]**. The matched shifts are **+16.18% and +0.67%**. Relative to the published rounded pair the shifts are +12.48% and +1.55%. The latter comparison includes differences in conventions and uncertainty treatment. We sampled two masses, without asserting uniformity in the intervening measurement box or reproducing a 1σ likelihood. [See the individual leading comparisons](results/leading_211.csv).
* For every m we also evaluate the expression for Im w printed in [Hoof et al., Eqs. 7–9](https://arxiv.org/pdf/2406.10337). With d = ma−2(1+√(1−a²))u and n=m+1 it is C d u^(4m+5) ∏_{j=1}^m [j²(1−a²)+d²], with C = 2^(4m+2) (n+m)! [m!/((2m)!(2m+1)!)]² / n^(2m+4). For m=1 this has leading **amplitude** coefficient a/24. We also evaluate half this expression, giving the leading **occupation** coefficient a/24. The factor matters. [Bao, Xu & Zhang](https://arxiv.org/abs/2201.10941) discuss the missing factor of one half in the older calculation. These two conventions are labeled printed and half, with 2 Im w used consistently throughout. Extrapolation to u of order one is a diagnostic.
* The [full table](results/bands.csv) uses 100 × (CF / comparator − 1) separately at each edge. Relative to the printed expression, the 544 edge shifts on Cygnus X-1 are +11.99% and +21.81%. M33's 544 shifts are −3.49% and +3.03%. NGC 1365's 433 shifts are −9.28% and +27.04%. For NGC 1365 and Ark 564 in 544, Sgr A* in 433 and CygShort in 544, the printed law yields no passing window while the exact equation gives a fast interval. Blank percentages avoid division by a nonexistent edge. The analytic comparisons use recursive Arb range and derivative tests over the entire positive superradiant domain. No single multiplicative correction works throughout the catalog.

Hoof et al. use a continued fraction in their actual analysis. [Witte & Mummery](https://doi.org/10.1103/PhysRevD.111.083044) include relativistic multilevel evolution. Their published posterior limits cannot be shifted by simply replacing a Detweiler rate.

## Decay constants

Using [Hoof et al., Eqs. 17–18](https://arxiv.org/pdf/2406.10337) as a phenomenological model, take Ncrit = 5 × 10⁷⁸ (M/10)² [fₐ / (1.22 × 10¹⁹ GeV)]² n⁴/u³, with the denominator interpreted as the **unreduced** Planck energy 1.22 × 10¹⁹ GeV. The no-collapse threshold solves Ncrit = NΔ. At smaller fₐ a repeated identical collapse prescription requires (2 Im w T/g) q > log(q NΔ), q=Ncrit/NΔ ≤ 1. Above the no-collapse threshold use the free test. The two columns give sufficient fₐ minima for those different prescriptions. They can differ by orders of magnitude. Neither describes a certified nonlinear instability. Equilibrium occupation, level mixing and depletion may preempt collapse. No axion abundance, QCD mass relation or compactification distribution was imposed.

## The LVK evidence test

[GWOSC selection](data/gwosc.csv) gives 64 through O3 and 84 in O4a using GWTC-4.1. The alternative 4.0 sample has 82. In the 148-event main set, the median χ_eff is 0.05, 94 medians lie within ±0.10, and 127 quoted intervals include zero. Of the 147 nonzero medians, 95 are positive. A descriptive two-sided sign test against equal signs gives p ≈ 0.00049. Positive asymmetry is compatible with formation or selection effects. The sign test cannot identify a depletion mechanism.

The effective spin is (m₁ a₁ cos θ₁ + m₂ a₂ cos θ₂)/(m₁+m₂). Tilt and cancellation allow small values for large spin magnitudes. Remnants inherit orbital angular momentum. Among the 116 paper-table rows with median secondary mass above five, the median remnant spin is 0.69. [GW250114](https://arxiv.org/pdf/2509.08054) has primary spin ≤0.24 at 90% and remnant spin 0.68 ± 0.01. [GW231123](https://arxiv.org/pdf/2507.08219) has primary 0.90 (+0.10, −0.19) and remnant 0.84 (+0.08, −0.16). These events illustrate why different observables require different clocks.

### Predictive check and failure to replicate

[The analysis code](code/gw.py) fits a Gaussian proxy for two independent projected component spins on the 64 earlier events. Fitted mean and dispersion are 0.0730 and 0.0455. With bᵢ = mᵢ/(m₁+m₂), the predicted effective spin has mean μ₀∑bᵢ and variance σ₀²∑bᵢ² + s². We use s = (upper−lower)/(2 × 1.64485) from the 90% posterior endpoints. Posterior widths are imperfect noise proxies and may double-count uncertainty. The normal distribution is unbounded. This is a deliberately simple description of the observed summaries.

The alternative reduces bᵢ by 25%, 50% or 75% for components in a mass-dependent susceptibility window. We use M33's numerical 211 α range as a fixed illustrative template on component masses. No binary age is inferred. We scan 221 logarithmically spaced μ values over 10⁻²¹–10⁻¹⁰ eV. There are 144 nonempty templates counting the contraction choices. The statistic is the largest gain in log predictive density over the fixed baseline, including zero. Each simulation repeats the full scan. With 20,000 draws and seed 20261230, tail fractions use the add-one correction.

| Check | Result | Interpretation |
|---|---:|---|
| O4a best scan | +3.245 nats at 3.55 × 10⁻¹² eV | 75% contraction in 14 events. GW230731_215307 supplies 1.334 nats. |
| Conditional Gaussian simulation | p = 0.0352 | The baseline predicts a central 95% range of 31–49 medians within ±0.1. Observed 56. This null is poorly calibrated. |
| Half-width noise proxy | p = 0.0584 | Sensitive to the error model. |
| GWTC-4.0 in place of 4.1 | p = 0.0349 | Overlapping data give no independent confirmation. |
| Remove p_astro cut within confident catalogs | p = 0.0193 | Exploratory change in training sample. |
| Shuffle medians within four error groups, repeat scan | p = 0.2117 | Preserves observed clustering, assumes exchangeability within each group. |
| Fixed O4a winner on [O4b](https://gwosc.org/eventapi/html/GWTC-5.0/) | **−4.838 nats**, p = 0.6252 | 97 other events, 27 affected. Formation baseline scores better. |

The fixed O4b score is sensitive to one event. The individual term for GW241011_233834 is −4.569 nats, leaving −0.269 nats on the other 96 events with both predictors fixed. These terms use the same event-wise log density difference as the O4a contributions. The cuts also remove 54 of 140 O4a and 64 of 161 O4b records for missing inputs alone. Detection, availability of parameter estimates and the prior on spin magnitude and orientation can all affect clustering near zero. Error quartiles cannot guarantee exchangeability at fixed mass ratio or signal strength.

The later check was added after examining O4a, with its winning model fixed. It is an exploratory replication. The conditional p-values ignore uncertainty in the training parameters, posterior priors, selection and the wider choice of analyses. [Machine-readable results](results/gw.json), [scan](results/gw_scan.csv) and [event contributions](results/gw_contributions.csv) preserve the unfavorable checks. **Zero discoveries are claimed.** No guarantee of a zero false-positive rate follows from this exercise.

## Population comparisons

The fixed score uses posterior summaries and lacks hierarchical parameter integration and selection normalization. [Ning, Safdi and Welch](https://arxiv.org/abs/2607.01317) find no evidence for axions in 257 mergers. [Kou, Mandic, Ding and Tian, Table I](https://arxiv.org/pdf/2609.02678#page=3) include environmental spin dispersion and report log Bayes factors of 9.1 for GWTC-4.0 and 7.8 for GWTC-5.0, rising to 9.5 after dropping both GW241011 and GW250114. The different models and baselines preclude interpreting a predictive difference as either of their evidence measures. [The LVK event analysis](https://arxiv.org/abs/2510.26931) discusses GW241011 and GW241110.
