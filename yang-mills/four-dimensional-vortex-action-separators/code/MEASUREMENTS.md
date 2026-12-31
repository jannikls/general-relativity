# Numerical comparison of the two partition functions

## What moved

Use the periodic $N^4$ Wilson box. Keep a negative 34 stack at the upper corner in **both** ensembles and vary one 12 stack at $(0,0)$. Write $R=Z_{12+34}/Z_{34}$ and $F=-\log R$. At $\beta=2.4$ the estimated **ratio rises** in pure SU(2) and falls in the controls. The estimated free energies move in the opposite directions. The classical theorem alone cannot determine this behavior.

The table reports means of negative log estimates with one empirical standard error across 12 separately seeded replica ladders where resolved. The ratios below are exponentials of those means with the sign reversed, so they are geometric means. For the frozen frame use $\kappa=8$ inside $\beta S$.

| $N$ | pure SU(2) $F$ | $\mathbb Z_2$ $F$ | two adjoints $F$ |
|---:|---:|---:|---:|
| 2 | 3.573 ± .010 | 17.814* | 16.727 ± .002 |
| 4 | 1.861 ± .020 | 74.027* | 69.590 ± .003 |
| 6 | .638 ± .024 | 169.216* | 159.235 ± .004 |
| 8 | .152 ± .055 | 303.041* | 285.309 ± .007 |

| $N$ | pure $e^{-\bar F}$ | sign $e^{-\bar F}$* | frame $e^{-\bar F}$ |
|---:|---:|---:|---:|
| 2 | .02808 | $1.835\,10^{-8}$ | $5.441\,10^{-8}$ |
| 4 | .1555 | $7.084\,10^{-33}$ | $5.988\,10^{-31}$ |
| 6 | .5283 | $3.238\,10^{-74}$ | $6.999\,10^{-70}$ |
| 8 | .8593 | $2.460\,10^{-132}$ | $1.236\,10^{-124}$ |

**\* The sign runs at 2.4 resolve only the flat-sheet contribution.** All sign replicas gave the same result at the displayed precision, matching $2\beta N^2-\log(N^2)+\log(1+(N^2-1)e^{-4\beta N^2})$ from the stack-translation orbit of a flat sheet. The vanishing empirical spread gives no uncertainty estimate for unsampled excitations. These tiny ratios come from bridge estimates in log space. No direct observation of events at probabilities like $10^{-132}$ is claimed.

### A second control measurement

To test the sign update in a regime with measurable fluctuations, repeat the two controls at $\beta=.8$ with eight independent ladders. The following run resolves differences from the flat-sheet value. For example that value at $N=8$ is about 98.241, versus 97.775 measured.

| $N$ | sign $F$ | frame $F$ | sign $F/N^2$ | frame $F/N^2$ |
|---:|---:|---:|---:|---:|
| 2 | 4.963 ± .001 | 3.721 ± .006 | 1.241 | .930 |
| 4 | 22.706 ± .002 | 17.877 ± .007 | 1.419 | 1.117 |
| 6 | 53.756 ± .002 | 42.955 ± .010 | 1.493 | 1.193 |
| 8 | 97.775 ± .003 | 78.614 ± .014 | 1.528 | 1.228 |

Four finite sizes are consistent with an area cost in the controls. The statistical errors omit common initialization bias, incomplete tunneling and finite-run bias of logarithms. Independent runs at $N=8$ in pure SU(2) ranged from $-.136$ to $.475$. A noisy negative estimate is possible. Replica exchange rates are not a proof of equilibrium. A hotter control run cannot calibrate all bias at the colder point.

## Algorithm

[ladder.cpp](code/ladder.cpp) in the historical experiment used 18 `std::thread` workers on an arm64 machine with no OpenMP. The shipped version uses three workers plus the main thread as in the selected replay. Each job runs a ladder, with independent deterministic seed in the output. The primary run used 33 values $t_j=1-2j/32$ multiplying the marked 12 plaquettes, 600 discarded sweeps and 2000 retained sweeps per value per ladder. The independent lower-coupling control used 21 values, 500 discarded and 1500 retained. One sweep visits every link followed by a translation heatbath, with one alternating parity of neighboring replica swaps each round. The main and supplementary runs took about 537 and 159 seconds respectively. The second started while the first was finishing.

* SU(2) uses the heatbath for the quaternion staple, with scalar density proportional to $\sqrt{1-s^2}\exp(\beta|\mathrm{staple}|s)$. For a large staple it proposes $1-s$ from a gamma law of shape $3/2$ and accepts with the remaining square-root factor. Small staples use rejection from Haar. The start has flat 34 flux.
* Discrete links use the exact heatbath for the sign. Frozen-frame links use isotropic, inversion-symmetric small quaternion proposals with a Metropolis decision including the hopping penalty, then a sign heatbath. Both controls start with identity links.
* For every plane location $j$ define $S_j$ to be minus the sum of the **fully twisted** signed 12 traces there, with normalized traces. In particular $S_0$ equals the unsigned sum on the marked stack. Translating a stack by a dual path flips central link signs, and translating the lattice back preserves the fully twisted measure. This operation also preserves the hopping term and the transverse stack. Choose location $j$ with probability proportional to $\exp[\beta(1+t)S_j]$ and shift it to the origin. Each shift $T_j$ is a measure-preserving bijection for the fully twisted law. It permutes the sums, taking $S_j$ to the new $S_0$ and the old $S_0$ to the new $S_{-j}$. With $c=\beta(1+t)$ the transformed weighted integrand therefore has factor $e^{cS_0} e^{cS_{-j}}/\sum_i e^{cS_i}$. Summing over $j$ recovers $e^{cS_0}$, proving invariance. Neighbor swaps use the ordinary log ratio $\beta(t_i-t_{i+1})(S_0^{i+1}-S_0^i)$.
* Use the invariant orbit statistic $l_t=\log\sum_j\exp[\beta(1+t)S_j]$. Against the final ensemble any orbit-invariant observable has unnormalized density $e^{l_t}/N^2$ by change of variables. Between two adjacent parameters $a,b$ estimate
$$
 \frac{Z_b}{Z_a}=
 \frac{\langle\exp((l_b-l_a)/2)\rangle_a}
 {\langle\exp((l_a-l_b)/2)\rangle_b}.
$$
Both numerators after multiplication by their partition functions are the same geometric-mean integral. Sum the negative logarithms. The identity has no thermodynamic-integration discretization error. Finite-sample error remains.

## Checks and raw output

[kernel.cpp](code/kernel.cpp) compares local score changes to a freshly evaluated full lattice score on 60 random modifications at each size, including the frame penalty. It verifies translation invariance in the final ensemble and the shift of score at general $t$. Maximum absolute discrepancies were below $10^{-9}$. The heatbath mean on 200000 draws was .580291 versus .580752 by one-dimensional quadrature. See [the kernel check](logs/kernel.txt).

[Primary data](logs/primary.txt) and [second run](logs/control.txt) start with an anonymized run label and the historical CPU count. Rows contain model (0 pure, 1 signs, 2 frame), $N$, replica, seed, $F$, swap acceptance, successive forward and reverse bridge means and finally the mean $S_0$ at every ladder point. [summary.py](code/summary.py) verifies the complete replica index sets, recomputes each $F$ from the stored bridge means and compares the pooled estimator. See [all summary statistics](logs/summary.txt).
