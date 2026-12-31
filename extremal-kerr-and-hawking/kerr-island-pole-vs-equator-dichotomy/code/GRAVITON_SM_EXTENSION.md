# Field dependence of the Kerr switch

The calculation concerns free, massless fields on an uncharged Kerr background in an adiabatic Unruh-state model, on a constant advanced-time cut. Every nonzero spin below counts two physical states, including the particle and antiparticle of one Weyl field. The model assumes equal angular reflection weights for paired states. The free spin-two contribution uses the same packet entropy prescription, with gravitational constraints and edge degrees of freedom left open. The photon, graviton and three Weyl mixture is called **light**. The wider idealized high-temperature mixture used in both source notes is labeled **full**.

## Contact spins

The new scan uses the negative-spin radial equation, matrix moments and locally sampled spin knots. Here are the roots of the [Arb moment fits](evidence/linuxA.response.512), rounded to six decimal places. The [numerical CSV](evidence/numeric.csv) uses separate cubic splines of sampled observables. The two fits can differ beyond the displayed precision. Each AH–EH triplet follows the same column order as the QES–AH triplet. The middle entry measures the area equality.

| Content (scalar, Weyl, vector, graviton) | AH–EH pole / area / equator | QES–AH pole / area / equator | QES first |
|---|---|---|---|
| graviton (0,0,0,1) | .839978 / .840516 / .840695 | .854555 / .855073 / .855234 | pole |
| photon (0,0,1,0) | .908409 / .908316 / .908243 | .918479 / .918345 / .918253 | equator |
| photon + graviton (0,0,1,1) | .856862 / .858270 / .858933 | .871750 / .873093 / .873714 | pole |
| light (0,3,1,1) | .880143 / .882520 / .883713 | .895352 / .897547 / .898636 | pole |
| full (4,45,12,1) | .920194 / .920910 / .921252 | .931113 / .931551 / .931758 | pole |
| real scalar (1,0,0,0) | .943336 / .942788 / .942497 | .949248 / .948739 / .948472 | equator |

The change from the original coarse interpolation is most visible for scalar AH–EH contacts. The old pole estimate .94330 becomes .943336, and .94247 at the equator becomes .942497. The [appendix rerun](evidence/angular.txt) recovers the old values. The difference is a reason to avoid treating every printed digit as physical.

For photons plus gravitons the AH and EH areas agree near .85827. Positive area flux can therefore coexist with the QES still inside the AH. In the local fitted QES–AH interval, only part of the cut lies outside the AH between the polar and equatorial contacts. The distinction between the two transitions is larger than the width of either angular window.

## Size and origin of the effect

Pure spin two lowers onset by 0.01719 relative to the photon–graviton mixture, by 0.06370 relative to photons and by 0.09392 relative to the scalar. Adding three Weyl species raises the mixed onset by 0.02360. The near-extremal peak amplifications of roughly 0.4%, 4.4% and 138% are maxima over particular waves. A ratio of 345 between two rounded peaks has no direct role in the entropy integral. See [Teukolsky and Press](https://adsabs.harvard.edu/pdf/1974ApJ...193..443T) and [Brito, Cardoso and Pani](https://arxiv.org/abs/1501.06570).

The [higher-cutoff diagnostic](evidence/diagnostics.txt) separates the ordinary and negative co-rotating frequency bands. The entries are contributions to \(\kappa\mathcal A\). A negative entry drives outward displacement.

| Field and spin | Ordinary | Negative frequency in rotating frame | Lowest multiplet net | Total |
|---|---:|---:|---:|---:|
| graviton at .855 | .00469463 | −.00468974 | −.00054477 | +.00000489 |
| photon at .9184 | .00307566 | −.00307854 | −.00016209 | −.00000287 |
| Weyl at .897 | .00216482 | −.00080139 | +.00099687 | +.00136344 |
| scalar at .9488 | .00059751 | −.00059864 | +.00016493 | −.00000112 |

At .855 the higher graviton multiplets supply roughly +0.00054966, offsetting the \(\ell=2\) channel almost exactly. A Weyl field can contribute a negative band via occupation and Pauli blocking even though there is no classical reflected-wave amplification. The full answer depends on temperature, barrier transmission, both helicities and the area weighting.

At zero spheroidicity, the parity-summed \(\ell=m=2\) graviton density is proportional to \((1+x)^4+(1-x)^4\). It is eight times larger at a pole than on the equator. The photon result shows why this simple concentration argument cannot by itself predict the sign of a multiplet sum. The elliptic response also suppresses angular structure, by approximately \(s/(6+s)\) for a quadrupole when the weak angular dependence of the potential is omitted.

## What was added

The angular note §6.3 reports all six species combinations. The integrated note §4.2 reports five integrated switches and omits the photon-only row. The independent contributions here are the interval treatment of individual modes and discrete sums, a full-angle comparison for defined interpolants, the sensitivity example and a separate Page-time transport check. The light model omits massive particles, interactions and neutrino masses. The full model also neglects thresholds, confinement and greybody changes from interactions. Neither defines an exact matter model for arbitrary masses and environments.

## Direct finite checks of the split

These six rows use no interpolation in spin. Displayed digits are common to the entire interval for each value in the [central Arb sums](evidence/darwin.band.512). Each row has an interior angle with zero displacement by continuity. The sign of the endpoint difference does not by itself prove the order of the first crossing as spin varies.

| Fields | Spin | Pole \(D\) | Equator \(D\) | Sufficient density error budget |
|---|---:|---:|---:|---:|
| graviton | .8550 | +2.34505e−5 | −6.64725e−6 | 5.18e−6 |
| photon | .9184 | −5.8266e−7 | +9.74698e−6 | 3.46e−7 |
| photon + graviton | .8727 | +8.96293e−5 | −7.46165e−5 | 5.48e−5 |
| light | .8970 | +3.51514e−4 | −3.07594e−4 | 2.04e−4 |
| full | .9315 | +1.12315e−3 | −5.1414e−4 | 2.81e−4 |
| scalar | .9488 | −6.82730e−6 | +8.01791e−6 | 3.24e−6 |

The final column rounds down \(\pi q_{\min}\min(|D_{pole}|,|D_{eq}|)/2\) using conservative lower bounds on the magnitudes. It is an allowance for the **sum** of errors in the local density in sup norm. We have no proof that all physical errors meet it. The photon result has the least margin. The [additional direct endpoint sweep](evidence/darwin.end.512) gives two negative endpoint displacements at the lower spin and two positive at the upper spin in each of these finite calculations.

| Fields | Lower spin | Mixed diagnostic | Upper spin |
|---|---:|---:|---:|
| graviton | .8543 | .8550 | .8555 |
| photon | .9179 | .9184 | .9186 |
| photon + graviton | .8715 | .8727 | .8740 |
| light | .8951 | .8970 | .8989 |
| full | .9308 | .9315 | .9321 |
| scalar | .9480 | .9488 | .9496 |
