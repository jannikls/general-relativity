# What the second calculation changes

All comparisons use Wilson $\beta\,\operatorname{ReTr}/g$ at unit spacing. The conclusions have different quantifiers.

| Question | SU(2) | SU(3) | What certifies it |
|---|---:|---:|---|
| Every cube doubling, $L\ge2$ | $0<\beta\le0.610$ | $0<\beta\le0.507$ | Layer winding, charged comparison, endpoint bounds |
| One-box area and spectral trigger | $0<\beta\le1.016000$ | $0<\beta\le2.385391$ | $D_2\le.0543$ using upstream inputs and new propagation |
| Strict large-box growth | $n\ge44$ | $n\ge44$ | Requires $0<D_n<d(e^{-3.57})$ at that scale |
| First-step log purity ratio at scan end | $-3.128\pm.153$ at 2.6 | $-6.779\pm.443$ at 6.0 | Sampling errors only |

## Why there is a stronger flux estimate

The earlier prefix count paid a factor of five at essentially every new face. Charge conservation permits insertion of the same projector between **every** pair of time layers. Even for completely arbitrary spatial boundary fields, the resulting three-dimensional spin problem has to carry winding. Its cost repeats $N$ times on the $N^4$ cube. The exponent is then quadratic in the width.

The two difficult estimates are different. In SU(2), marking loops that detect the cut leaves a weighted sum with signs. An integral over site scalings returns the unmarked part to a positive partition function. In SU(3), a shortest active winding cycle has no active chord. Keeping the normalization of the exterior site fields reduces the denominator loss enough to pass 0.50. The lower bound on $z_L$ matters just as much. A winding trial controls period two, and a conditional adjoint moment tightens the charge-pair estimate at period three.

The result increases the SU(2) sufficient endpoint by a factor of 15.25 relative to earlier comparison. In both groups the certified contraction is 0.80. See [the full comparison](ALL_L_MONOTONICITY.md).

## Why purity reaches different couplings

The small seed controls the full excited spectrum by comparing a box to its time double. Increasing the finite table horizon from six to thirteen lets different orders of spatial and temporal growth reuse auxiliary boxes. The larger allowable defect accommodates another 92 SU(2) intervals. For SU(3), orientation monotonicity on the three-dimensional slice gives a direct plaquette bound. The square and $1\times2$ rectangle trials give another 31 intervals with the inherited numerator. The earlier intervals still need their own seed proofs. The changes in the bare endpoints are +0.000920 and +0.001291 respectively.

The strict growth theorem applies after entry into the large-box region. The small seed ensures eventual entry. For example $2\log(1+e^{-0.006\cdot1024})<d(e^{-3.57})$ guarantees it by $n=1024$ for the unit seed. It does not assert a favorable sign at every intermediate doubling.

## Distances to the requested windows

There is no canonical finite $\beta$ marking the start of continuum scaling. The following differences are exact in the stated convention. The two interior references are the high-coupling starts 2.3 and 5.7 of the supplied potential-moving comparison. A negative difference means that the certified interval already includes the reference.

| Reference | Reference minus flux endpoint | Reference minus purity-seed endpoint |
|---|---:|---:|
| SU(2) scan start 1.0 | 0.390 | −0.016000 |
| SU(2) layer construction start 2.3 | 1.690 | 1.284000 |
| SU(2) scan end 2.6 | 1.990 | 1.584000 |
| SU(3) scan start 4.0 | 3.493 | 1.614609 |
| SU(3) layer construction start 5.7 | 5.193 | 3.314609 |
| SU(3) scan end 6.0 | 5.493 | 3.614609 |

At the level of a proof the missing comparison has a precise form. For layer construction's exact decimated actions let $E_i(B)$ be the bulk upper log minus the physical log, and $B_i^+$ the time double. The identity
$$
 D_0=D_k+\sum_{i<k}[E_i(B_i^+)-2E_i(B_i)]
$$
still requires the signed sum to be at most $.0543-D_k$ for this seed test. With layer construction's terminal upper bounds, sufficient budgets are $0.054299999972308$ at SU(2) 2.3 and $0.0543-1.590\,10^{-21}$ at SU(3) 5.7. Neither budget has been proved. A nonnegative bulk error in each box does not determine the difference. Similarly the all-size flux proof lacks an estimate suppressing winding in arbitrary slice backgrounds at those couplings. These are separate missing steps.

The [four-theory data](CROSSOVER_4THEORY.md) give no reason to infer a universal sign from the first doubling. They also leave open how the sign changes at later scales. No construction at vanishing lattice spacing is obtained.
