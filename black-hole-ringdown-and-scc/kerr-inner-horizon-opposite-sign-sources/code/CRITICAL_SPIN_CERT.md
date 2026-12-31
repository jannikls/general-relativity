# A unique pole zero in a ten-decimal bracket

Let \(a\) here denote spin divided by mass. Write \(R(a)=C_{\rm opt}(a,0)-S(a,0)\), using the screen prescription normalization of [Proof](PROOF.md). Identifying \(R\) with the unaveraged IRG metric coefficient requires the metric hypotheses in [Scope](SCOPE.md) throughout the interval. The root result concerns this specified difference.

## Endpoint enclosures

All decimal endpoints in this table are outward bounds. The spin arguments are exact rationals. The right column is multiplied by \(10^{10}\).

| \(a\) | \(C_{\rm opt}\) | \(S\) | \(10^{10} R\) |
|---|---|---|---|
| 0.94921177946 | [0.38192636891230, 0.38192636891370] | [0.381926369244252, 0.381926369244254] | [−3.3195, −3.3076] |
| 0.94921177955 | [0.38192636901132, 0.38192636901268] | [0.381926368689509, 0.381926368689510] | [3.2198, 3.2317] |

The right column uses directed lower and upper endpoints of the internal Arb subtraction. Printing the two operands separately loses precision. Subtracting the printed intervals still proves each sign.

The [fine driver](src/fine.cpp) computes the soft term at each endpoint and builds a compact frequency cover with 259 numbered panels. Each positive-azimuth panel below \(X=32\) uses the exterior calculation. Above that cutoff the reflection estimate applies. The negative azimuth uses its squared integral bound. The initial ball includes all low, high and large-degree charges. Its radius is below \(3.59\times10^{-13}\). [Proof §§3–6](PROOF.md) give the approximation errors and both infinite tails. The [exact rational check](src/verify.py) checks the records, panel joins at print resolution, consistency of the sums and the directed endpoint signs for each run. The two large-degree charges in the fine calculation enter the initial radius without separate printed values. Exact partitioning and full inclusion of those charges require inspecting and rerunning the driver.

## Precise existence statement

Denote the table arguments by \(L,U\) in order. Then
\[
 R(L)<0<R(U),\qquad U-L=9\,10^{-11}.
\]
The optical integral is continuous under the uniform convergence hypotheses. For each fixed interior frequency away from the limiting thresholds, its summand is continuous by the angular and radial equations and real mode stability. The exceptional frequencies have measure zero. The common exponential bound permits passage to the integral and sum. For the soft series take the same common bound to the removable threshold, then use uniform summability in degree. Thus \(R\) is continuous. Its zero set in \([L,U]\) is nonempty and compact and lies in the open interval.

Define \(a_-\) and \(a_+\) as its least and greatest elements. By the intermediate value theorem again,
\[
 R<0\text{ on }[L,a_-),\qquad R>0\text{ on }(a_+,U].
\]
Both elements, and every zero between them, round to **0.9492117795**. The upper endpoint is exactly the upper rounding tie and is strictly excluded. The lower endpoint exceeds the lower tie. This is a ten-decimal localization of the transition. This part of the proof uses continuity and signs alone. In [Lean](lean/Screen.lean) see `crossing`, `ten_digit_root`, `rounding`, `extreme_zeros` and `signs_outside_extremes`.

## Strict monotonicity and uniqueness

The secant lies between 7.25 and 7.29, providing a check on scale. The proof of monotonicity uses two derivative enclosures valid on the whole bracket. They are
\[
 0.90<C_{\rm opt}'<1.30,\qquad -6.164<S'<-6.163,\qquad
 7.06<R'<7.47 .
\]
[Soft derivative](SOFT_DERIVATIVE.md) and [Monotonicity](MONOTONICITY.md) give the reductions. The latter holds \(a\omega\) fixed, bounds the complex transmission denominator and differentiates a 14-point interpolation formula with an explicit remainder. The high-frequency part has a separate Cauchy bound. Thus \(a_-=a_+=a^*\) and
\[
 R(a)<0\quad(L\le a<a^*),\qquad R(a)>0\quad(a^*<a\le U).
\]
The Lean declarations `certified_derivative`, `certified_monotonicity`, `unique_crossing` and `sign_change_at_root` check these implications with the real inequalities and continuity as hypotheses. The alternative Lean curvature criteria are unused.

The endpoints, the soft derivative, the uniform analytic tests and the Bernstein derivative arithmetic run on all three hosts at both precisions. The derivative arithmetic shares the outward node intervals in [monoreplay.cpp](src/monoreplay.cpp). The twelve supplementary node integrals come from [the left run](logs/nodes-left-linux-A.log) and [the right run](logs/nodes-right-linux-A.log) on linux-A. The [exact rational recomputation](src/monotone.py) verifies the source of the node intervals and repeats the derivative bound with each host's endpoints. Cross-host agreement on that arithmetic does not give three independent integrations at the twelve additional points.

The second Linux run independently integrated both sets of offsets at both precisions. The file ending in -256.log is a prefix of that record for the six-point consistency test. The complete comparison includes all twelve points.

## Twelve-place sign tests on both Linux systems

The [refinement log](logs/ties-linux-A.log) encloses the same full difference at the two rounding ties, at both 256 and 512 bits.

| Spin | \(10^{12}R\) |
|---|---|
| 0.9492117795055 | [−1.35, −0.16] |
| 0.9492117795065 | [5.91, 7.10] |

At the lower tie the ordinary printed ball centered at zero is too wide to decide the sign. Use the separately outward-rounded lower and upper endpoints. By continuity and the uniqueness just proved,
\[
 0.9492117795055<a^*<0.9492117795065 .
\]
Hence the rounded value is **0.949211779506** at twelve decimal places. The Lean implication is `twelve_digit_root`. Both Linux platforms also evaluate this pair. The uniqueness theorem is local to the stated bracket. The [broader sign survey](README.md) is a set of pointwise tests.
