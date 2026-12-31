# Interpretation of the certificates

## The observable in the determinant calculation

The weight integrates the fourteen free links per cell after tree fixing and prescribing the straight products. It is a density relative to coarse Haar. The background is a transverse direction-two cosine with nonzero momentum along axis one. With $W$ its squared coarse curl and $\mathcal H$ the free Hessian of $S=\sum_p(N-\operatorname{ReTr}U_p)$, the correction is
\[
 \kappa_{\rm UV}^{(1)}
 =\lim_{q\to0}\lim_{L\to\infty}
 \frac{N}{2W}\left.\partial_\epsilon^2\log\det\mathcal H(\epsilon;q,L)\right|_0 .
\]
Extract the expansion on each fixed compatible torus first. The density receives the factor $(\det\mathcal H)^{-1/2}$, so the negative logarithm receives a positive half log determinant. The real denominator starts with $q^2$. The Taylor variable $t=iq$ gives $-t^2$. A flat grid has $W=0$ and its volume-normalized holonomy response is excluded from this quotient.

| Group | Tree | Original 32 cubed interval | Refined 40 cubed interval | Signed iteration range | Wilson matching step |
|---|---|---|---|---|---|
| SU(2) | 1/2 | [−0.77504, −0.77353] | [−0.774288301, −0.774287903] | [−1.375, 1.375) | +0.31669 |
| SU(3) | 1/2 | [−1.92633, −1.92255] | [−1.924440396, −1.924439395] | [−2.17675, 2.17675) | +0.92089 |

The intervals include unsampled momenta. See Sections VII–IX of the manuscript for the signed color contraction, determinant degree and contour bound. The square of the multiplier at 32 points per axis times $4000^2$ is below one. For the 40-point grid, multiply the 32-point allowance per unit weighted norm by $(r^{32}-1)/(r^{40}-1)$ at $r=14/5$. The old grid gives conservative lower-floor margins of 0.59996 and 0.25042. No bound places the omitted terms inside those margins.

Bałaban's [ultraviolet stability result](https://doi.org/10.1007/BF01229380) motivates the constrained-background method. The numerical correction depends on this particular straight path and derivative. In [Moore, Eqs. (23), (25) and text after (30)](https://arxiv.org/pdf/hep-lat/9709053#page=8) delete both matter terms. With $\xi=0.152859325$ the pure-gauge specialization gives
\[
 A_N=\frac{2\pi(2N^2-3)}{9N}+N(37\xi/12-\pi/9),\qquad C_N=N A_N/(2\pi).
\]
Through this order $\beta_W(a)=2N/(aG)+C_N$, hence $\beta_W(2a)=\beta_W(a)/2+C_N/2$. The positive steps in the table are this latter correction. The [Moore–Tassler spacing conversion, Eq. (4.1)](https://arxiv.org/pdf/1011.1167#page=12) checks the sign separately. The matching integrals are external. The bare improved parameter differs at additive order one from the leading scale $2N/(aG)$. Remaining coarse loops can depend on the full tree action and vertices. The same small torus gives tree ratios 3/8 and 1/4 for different modes.

## Route A

Sections IV–V discuss the current, kinetic core, vacuum change and two magnetic curvature obstructions. Section VI defines the pinned retraced regulator and proves the two-sided gap estimate. The current restriction is discussed by [Nair](https://arxiv.org/pdf/2608.10133v2#page=8). The plane conventions follow [Karabali, Kim and Nair](https://arxiv.org/pdf/hep-th/9804132#page=3). The Gauss generator used here is half the generator in their Eq. (6).

In the one-block radial identity the exponent vectors are permutations of $\eta(N-1,N-3,\ldots,1-N)$. Their coordinate sum vanishes. This places them in the traceless hyperplane, and smoothness of the positive symmetric product extends the identity across collisions. There is no separate wall condition. The smooth confining scalar potential on connected Euclidean space gives a positivity-improving semigroup. Its simple positive ground state is fixed by simultaneous conjugation. A contracted pair supplies the first oscillator singlet. Subtracting opposite vacuum endpoints costs $O(\ell\log m)$ at fixed periods.

For $G=1$ and $X=Y=24$ the resulting limits are 0.824281755 and 1.089057542 to nine places. The limit is of excitation gaps in the specified family. The ambient kinetic norm and omitted transverse modes prevent a direct lower bound for full Yang–Mills. Earlier one-profile calculations had similar upper endpoints. Their auxiliary rows in the cutoff program are distinct from the increasing-dimensional strip calculation.

## Separate periodic cutoff argument

The fixed-loop probability law and the total-variation argument in Sections II–III arose in a separate supporting study. They were outside the independent examination of the strip and one-loop derivations. The paper includes the arguments in full. Independent symbolic and exact rational calculations support the constants. They do not formalize the gauge-theoretic probability proof.

For $h=2N/\beta$ and dyadic $L$ comparable to $\beta$, the maximum defect divided by $(h/N)\log(1/h)$ converges to one in probability. For each fixed dyadic factor at least two the infimum of total variation over all nonnegative retunings tends to one. The separating events depend on the cutoff. The statement has no uniformity for increasing blocking factor.

In the cutoff output, non-index scalar endpoints are integers in units of $10^{-12}$. The first field of budget and schedule is $10^4B$. Capacity rows contain the side, partial-sum floor, upper ceiling including tail, and tail ceiling. Separation rows give the floor of a lower margin computed before rounding the capacities. Budget gives a reference ratio, the two-block ratio, minus its log, and two conditional floors. Schedule lists the input coupling, number of doublings, factor, scalar slack and two conditional floors. The tolerances are illustrative inputs. Radial rows give the group rank parameter $N$, profile mesh count, two gap bounds and two vacuum bounds. Mesh count zero denotes the limiting single profile. Infrared rows give its large-period limits.

## Conditional inputs

The author's earlier directional comparison supplies the iteration and the fixed-grid hypothesis stated explicitly in Section XI. The earlier analysis already identified the negative SU(3) sign at width two. The present checks include larger widths and a pointwise SU(2) Bernstein comparison. With the stated asymptotics the SU(2) difference at width 16 is bounded above by −0.0011866 and the SU(3) difference at width 2 lies in (−3.30501, −3.30500). Fixed width is taken before weak coupling. Every bounded shift disappears from this test.

Jannik Schilling, *Certified Infinite-Volume Wilson Area Law and Mass Gap for Four-Dimensional SU(3) Lattice Yang-Mills Theory through β = 2.3841 via Exact Rational Recoupling*, 30 December 2026, supplies the three-dimensional SU(3) input and the trace schedule used conditionally. The SU(2) input is [Kévin Rémondière, Corollary 1, pp. 13–14](https://zenodo.org/records/25717783/files/gap-su2-three-dimensions-certified.pdf?download=1). [Francescato on rectangular slices](https://hexagonmath.org/pdf/2612.03348v3) is related fixed-spacing work. These external seed certificates and the trace schedule have not been independently reconstructed here.

The signed arithmetic condition is $-B/2\le\kappa<B/2$. The nonnegative specializations require $\kappa\ge0$. At the lower endpoint the preimage before passage is strictly above $B$. The upper endpoint would never reach $B$ from above. The conditional rate uses $\min(B,B-2\kappa)$ and is constant on the negative part of the range. Replacing a negative shift by zero would need an extra comparison.

The missing signed covariance estimate asks for one positive even $n\le R\beta$ with integral at most 0.238 for every sufficiently large real $\beta$. The identity gives twice the directional log defect. Assuming the trace implication with threshold 0.119, the single-step mass bound in physical units would be $0.070506201876 G/(2NR)$. This implication does not supply the required width. A nontrivial continuum reconstruction and convergence on a dense centered family are additional requirements.

