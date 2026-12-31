# Estimated first-step log purity ratios change sign in four scans

**The proposed separation fails this finite-size test.** On the measured $n=1\to2$ step the estimated log purity ratio turns negative in 4D SU(2) and SU(3), as well as in compact 4D U(1) and 5D SU(2). This is Monte Carlo evidence. The substantial 5D start dependence is consistent with slow mixing. Independent hot and cold starts alone do not establish hysteresis. No exact partition ratio, thermodynamic critical point or large-$n$ sign is inferred.

![Transfer-purity steps for four Wilson theories](data/steps.svg)

## What was measured

Let $\mathcal P_n=Z(2n,(2n)^{d-1})/Z(n,(2n)^{d-1})^2$. The exact identity for the observable is
$$
 \log\frac{\mathcal P_2}{\mathcal P_1}=D_1-D_2=:\Delta .
$$
Each $D$ includes **all** sectors. This is the first doubling of the earlier comparison's geometry. The minimum time length is one, with independent temporal self-links. In particular it samples $D_2$ in the actual seed geometry. It does not sample the next $D_4$ or test the large-box theorem at $n\ge44$.

The original $\Phi(D)$ is strictly decreasing. On its linear continuation, $\Phi_2-\Phi_1=\Delta$ when both defects are above $d(.02745)$. Elsewhere the signs still agree. The quotient $\Phi_2/\Phi_1$ can exceed one while $\Phi$ decreases because both values can be negative. Use the log purity ratio for sign tests. [All 113 points](data/scan.summary) give $D_1,D_2$, the original $\Phi_1,\Phi_2$, both differences, the defect and functional quotients, the estimated purity ratio and the eight replicate log ratios. The nonlinear plug-in values are particularly unreliable if $D_2$ is comparable with its sampling error. For example SU(2) at 1.0 gives $D_2=0.0494\pm0.0821$, which cannot certify entry into either small-defect region.

Each pair below shows the last positive and first negative reported points where **all eight replicate integrals agree in sign**. The brackets describe the sampled data only. Errors are descriptive pooled standard errors on the log scale. The points were selected after scanning correlated prefixes. The brackets and shading have no simultaneous coverage guarantee.

| Theory | $\beta$ | $D_1$ | $D_2$ | $\Delta$ | $\mathcal P_2/\mathcal P_1$ | $\Phi_2/\Phi_1$ |
|---|---:|---:|---:|---:|---:|---:|
| 4D SU(2) | 2.150 | 12.363 | 11.330 | $1.033\pm.124$ | 2.809 | .916 |
| | 2.250 | 12.643 | 13.962 | $-1.319\pm.120$ | .2674 | 1.105 |
| 4D SU(3) | 5.400 | 34.387 | 27.034 | $7.354\pm.282$ | 1562 | .786 |
| | 5.600 | 34.832 | 38.517 | $-3.685\pm.380$ | .02510 | 1.106 |
| 4D U(1) | .950 | 8.895 | 8.354 | $.540\pm.076$ | 1.717 | .939 |
| | .975 | 8.923 | 10.611 | $-1.688\pm.099$ | .1849 | 1.191 |
| 5D SU(2) | 1.575 | 34.584 | 25.059 | $9.525\pm.287$ | 13703 | .724 |
| | 1.600 | 34.739 | 38.736 | $-3.997\pm.304$ | .01837 | 1.115 |

At SU(2) 2.20 the mean is $-.373\pm.118$ and at SU(3) 5.50 it is $.361\pm.307$. These are poor choices for locating a zero precisely.

## Exact estimator identity and simulation design

Differentiate the unnormalized Wilson partition at fixed geometry. With $X_{t,L}$ the average normalized real plaquette (cosine for U(1)), summed over orientations and sites and divided by their count, one obtains
$$
 D_n(\beta)=d(d-1)n(2n)^{d-1}
 \int_0^\beta\big[\langle X_{n,2n}\rangle_s-
                         \langle X_{2n,2n}\rangle_s\big]\,ds.
$$
This follows by cancellation at zero with Haar probability. Even for time one the distinct temporal links at the ends of the spatial bond give zero mean at zero coupling. The integral identity uses thermal ensembles, with no truncation of the character expansion.

[nodeA code](src/mc.cpp) runs 18 C++ threads, assigning whole chains to workers. The [run log](logs/scan.log) records the hardware and elapsed time. The scan used 10,560 chains and 41,113,600 total sweeps including warmup. Each geometry and nonzero integration node has four identity and four disordered starts. SU(3) disordered links use nine embedded Haar SU(2) rotations. They need no claim of exact Haar initialization. Each chain has its own xoshiro256** stream initialized with four words from a seeded MT19937-64. [Job records](data/scan.in) fix seeds, thermalization and measurement lengths. The ranges use the following composite Simpson panels.

| Group | Preparation panel from zero | Reported panel endpoints and integration steps | Reported points |
|---|---|---|---:|
| 4D SU(2) | to 1.0 by .05 | 1.0–2.6 by .025 | 33 |
| 4D SU(3) | to 4.0 by .125 | 4.0–6.0 by .05 | 21 |
| 4D U(1) | to .8 by .025 | .8–1.3 by .0125 | 21 |
| 5D SU(2) | to 1.4 by .05 | 1.4–1.6 by .0125, 1.6–1.66 by .0025, 1.66–2.0 by .01 | 38 |

The output reports every two integration intervals plus the left endpoint. SU(2) uses a heat bath for the scalar quaternion coordinate, with the Haar square-root acceptance and uniform vector direction. U(1) uses rejection against a uniform phase. SU(3) sequentially refreshes the 01, 12 and 20 subgroups by the corresponding SU(2) heat baths. For time one, a spatial link occurs twice in its temporal plaquette. A symmetric Metropolis proposal uses the complete self term and the spatial staples. Temporal links still use their linear staples. The single-link sweeps preserve the desired measure in exact arithmetic. Period-two edges are distinct, and spatial and temporal plaquettes are counted once. Floating point updates include periodic reunitarization.

A pilot failed the SU(3) plaquette sanity check. The off-diagonal subgroup contraction was wrong. With $W$ the current link times the reversed staple and the quaternion matrix $Q(a,b)$ of the source, the change depends on
$\operatorname{Re}(a(W_{ii}+\bar W_{jj})+b(W_{ji}-\bar W_{ij}))$.
The corrected implementation verifies the subgroup scalar against direct multiplication on 200 random cases at startup. All four series were restarted. Only the corrected run enters the data.

## Diagnostics and limits

[Raw rows](data/scan.csv) are unordered and headerless. Fields are group number, dimension, spatial length, time, $10^4\beta$, replica, warmup, sample count, seed, first-half and second-half plaquette means and the mean of the squared per-sweep plaquette average. [Analysis](analyze.py) integrates each replica independently. The standard error is the sample standard deviation over eight integrated estimates divided by $\sqrt8$. Common integration prefixes correlate points at different $\beta$. The column seRatio is the linearized error and becomes uninformative for large log errors. Use the log scale.

[Diagnostics](data/diagnostics.csv) compare hot and cold starts, early and late halves, and every second integration node with a terminal trapezoid for an odd number of coarse intervals. The maximum absolute coarse-grid differences in table order were bounded above by .346, .353, .343 and .681. Comparing fine-grid trapezoids with Simpson gave .080, .076, .094 and .165 or less. Neither comparison is an error bound. Quadrature coarsening also changes sampling noise.

| Theory at upper endpoint | Hot $\Delta$ | Cold $\Delta$ | First half | Second half | Coarse |
|---|---:|---:|---:|---:|---:|
| 4D SU(2), 2.6 | −2.942 | −3.313 | −3.278 | −2.977 | −2.791 |
| 4D SU(3), 6.0 | −6.092 | −7.467 | −6.314 | −7.245 | −6.949 |
| 4D U(1), 1.3 | −1.520 | −1.197 | −1.303 | −1.414 | −1.695 |
| 5D SU(2), 2.0 | −34.672 | −25.104 | −30.274 | −29.502 | −29.302 |

The 5D discrepancy becomes large above roughly 1.63 and contaminates every later integral. Extra sweeps near the transition did not remove the split. Even in SU(3) the start dependence exceeds the quoted final standard error. No bound on mixing, tunneling, quadrature or systematic error has been proved. A first-step reversal is consistent with eventual strict growth after entry into the analytic basin. The available data do not establish that entry in the crossover.

There are four starts of each type per node. The pooled variance can contain between-start variation. With independent streams and fixed equal allocation the within-start estimate of the variance of the combined mean is $(s_{\rm hot}^2+s_{\rm cold}^2)/16$, with sample variances of the integrated log ratios. Neither estimate controls a common bias from incomplete equilibration. Exponentiating the mean gives a plug-in estimate. These data support a descriptive sign comparison only.
