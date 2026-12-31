# Local uniqueness of the stationary polar transition

Here $a$ means spin divided by mass. The observable is the thermally subtracted stationary mode functional for a neutral, real, massless minimally coupled scalar. The sign of $T=M^4T^{\rm mode}_{vv}/\hbar$ is the sign of $F$, with
\[
 d=\sqrt{1-a^2},\quad g=\frac{d^2}{16\pi(1-d)^2},\qquad T=g F.
\]
The [included derivation](inputs/FLUX.md) fixes $u,v$, the two thermal banks, orientation, the exterior reflection phase and inner subtraction. With the angular function of unit $dx$ norm, interior event-minus amplitudes $(B_i,A_i)$ in plus, minus order, exterior reflection $\rho$ and $z_\pm=\exp[-2\pi(1/d\pm1)\omega]$, it gives
\[
 F=\frac{1-d}{\pi d^2}\sum_{\ell\ge0}\int_0^\infty
 S_\ell(1)^2\,2\omega\left(
 \frac{|\bar B_i+z_+\rho A_i|^2}{1-z_+^2}
 -\frac{z_-^2}{1-z_-^2}\right)d\omega .
\]
The currents from the radial equation give $|A_i|^2-|B_i|^2=1$ and $|\rho|^2+\tau=1$ with $\tau$ the transmitted intensity. Applying the estimates to the complete subtracted combination is essential.

## Result

Exactly one zero lies in $[.861969859496,.861969859554]$. It is strictly inside
\[
 \boxed{.861969859524786588 < a_* < .861969859524786802}.
\]
Rounding to 15 significant figures gives **0.861969859524787**. Rounding directly to 12 gives **0.861969859525**. The derivative below concerns the *sum*, without imposing a derivative sign on individual modes.

| Closed interval | Outward bound on $F'$ | Outward bound on $T'$ |
|---|---|---|
| $[.86196985951,.86196985954]$ | $[-.009682646,-.005005236]$ | $[-.000203660,-.000105277]$ |
| $[.8619698595246,.86196985952495]$ | $[-.007361916,-.007325977]$ | $[-.000154847,-.000154090]$ |

The wider two extra flanks use sign enclosures directly. The result requires neither a jointly regular horizon and coincidence limit nor an identification with a collapse-state flux. Either identification would need additional analysis.

## Point enclosures

[spin.py](spin.py) sums integer interval endpoints in units of $10^{-32}$ and adds rational error budgets. All input details for the old meshes are in [GRID](inputs/GRID.md). The new mesh includes $0\le\ell\le16$, with first panel indices
\[
 (16,16,16,27,34,38,41,44,44,47,47,49,49,51,51,51,51).
\]
The last included panel index is 96. The frequency edges are $10^{-10}(3/2)^j$ through 57, then seven equal intervals to $e_{64}=5/2$, then spacing $53/270$. Thus $W=e_{97}=404/45$. Use $N=17.5$, $n=\ell+.5$, $q=.515$, so $q(N-1)<W<qN$. For $n\ge N$ the omitted bands of $\omega/n\le q$ are covered by the high-degree and intermediate estimates. Above $W$ the remaining wedge has $\omega/n>q$. These regions and the low strips exhaust all omissions up to shared edges.

The 512-bit [worker](sample.cpp) uses the radial recurrences, geometric tails, cosine interpolation, real panel subdivision, Jost residual and current checks proved in [FLUX](inputs/FLUX.md). The exterior radius times lower frequency is $42+\ell$, with infinity order 76. Above $2.5$ use the unit reflection bound. A double-precision angular predictor supplies a trial center only. Each lower and upper inertia count is checked with a Schur bound for the infinite complement. The first run exposed an outgrown predictor at high frequency. The new source searches an interval of length 80 and retains angular indices through 76, preserving the original index, radius and gap tests. [The release guide](../README.md) records the split between the initial and resumed workers.

The center uses 977 new panels. At each inner flank 182 new panels extend the 795 stored original rows to the same mesh. The outer spins use the two original 735-panel meshes. All **new** contributions were recomputed on both architectures. The reductions use the hull of platform sums. The two outer point certificates and parts of the inner flank sums use the original finite enclosures. The [full transcript](verification.log) gives the following outward bounds after omissions.

| Spin | Lower $F$ | Upper $F$ |
|---:|---:|---:|
| .86196985951 | $1.06672\,10^{-13}$ | $1.10513\,10^{-13}$ |
| .8619698595246 | $1.37029\,10^{-15}$ | $1.37186\,10^{-15}$ |
| .8619698595247867 | $-8.182\,10^{-19}$ | $7.405\,10^{-19}$ |
| .86196985952495 | $-1.20009\,10^{-15}$ | $-1.19852\,10^{-15}$ |
| .86196985954 | $-1.13646\,10^{-13}$ | $-1.09805\,10^{-13}$ |

In particular the center has **no certified sign**. It locates the root through the derivative lower bound in magnitude.

## Sharpening the omissions

We use the self-contained scattering estimate of [TAILS](inputs/TAILS.md), with these modifications checked by [omissions.py](omissions.py). All budgets in this section are for the narrow spin bracket, which contains all five nodes. The [full derivative estimate](DERIVATIVE.md) uses its own larger domains.

1. For a finite low strip set $C=a^2\omega^2$ and $L_\ell=\ell(\ell+1)$. Write the unit angular mode as its unperturbed $\ell$ projection plus $w$ orthogonal to that mode. With $G=\max(2,2\ell)$ the unperturbed complementary gap, the projected equation gives $\|w\|\le C/(G-C)$ and $\|(1+L_0)w\|\le C+(1+L_\ell+C)C/(G-C)$. This uses the inverse of $L_0-E$ on the complement, $0\le E-L_\ell\le C$, and the unit multiplier bound for $1-x^2$. The endpoint functional composed with $(1+L_0)^{-1}$ has norm at most one by the telescoping sum in TAILS §2. The checker verifies the last bound is below $.048\sqrt n$ using the actual first edge. Thus $S_\ell(1)^2\le1.10n$. Apply this in the infrared and all new finite low strips. Retain the old $3n^2$ for the outer nodes' strips with $\ell\ge3$.
2. The real barriers in TAILS §3 allow large outer radii at very small frequency. [The low-strip list](omissions.py) sets $(u_L,u_0)$ from $(.99,532.8)$ at $\ell=3$ to $(.61,8.84)$ at $\ell=16$, with $u_R=u_0^2/u_L$. Each barrier height, logarithmic derivative sign, transfer exponent and arc bound is checked separately. For the infinite high-degree tail split each positive-start band of width $.02$ into eight equal subbands. Apply the same exponential majorant separately, keeping $s=0$ on the first full band. Recheck the intermediate concave exponents at the new $q$.
3. For the upper semicircle $r=1+d e^{i\phi}$ use the following upper bounds on the two ratios $|\Delta'A-4r\Delta|/|A|^3$, $|G_{\rm radial}|/|A|^3$ of TAILS §5. In order of increasing $\phi$ they are $(.26,.28),(.50,.45),(1,.75),(1.25,.85)$, split at $\cos\phi=.5,0,-.5$. The 512 boxes now use $x=d\cos\phi$ and $y^2=d^2-x^2$. All positivity and phase tests still hold. Weight the pairs by $(2,1,1,2)/6$, their exact angular fractions. This bounds the integrated logarithmic norm correction by $1.53$ rather than the old worst-case $2.52$. With $H=6.11$, $\alpha_+>18.67$ the completed-square estimate gives $|I_v|\le44\omega e^{-H\omega}$. The allowed angular span costs $11\omega^2$. Integration by parts yields the bound used in the checker.

The individual rounded-up contributions for the extended mesh are $156,1173,5,31,557$ in units of $10^{-22}F$, in the order infrared, low strips, high degrees, intermediate, ultraviolet. The **unrounded** sum is strictly below $1920$ units. The outer mesh is charged $1.68\,10^{-15}$ and the unextended refined mesh $5.17\,10^{-17}$ as a separate sign check. The $.90$ calibration uses [its own bounds](calibration.py).

## Interpolation without a sixth derivative

[DERIVATIVE.md](DERIVATIVE.md) proves $D_5=\sup|F^{(5)}|/5!<2.1\cdot10^{39}$ on $[.86196,.86198]$. The key steps are fixing $\chi=a\omega$ to eliminate all angular spin derivatives, using the forced exterior Wronskian to control reflection, canceling the zero-frequency determinant before division, and using small *real* values from the contour bounds to transfer exponential decay to derivatives. It covers the infinite complement, including the infrared limit.

Let $x_i$ be the five spins in the table, $p$ their degree-at-most-four interpolating polynomial using the true values and $Q_i(x)=\prod_{j\ne i}(x-x_j)$. Use divided differences, with repeated arguments interpreted by derivatives. The order-five difference is bounded by $D_5$ by subtracting the degree-five interpolant and applying Rolle's theorem five times, with repeated zeros counted by their multiplicities. For any fixed $i$,
\[
 (F-p)(x)=Q_i(x)\left(F[x_j:j\ne i,x]-F[x_j:j\ne i,x_i]\right).
\]
Here the notation means the four other nodes followed by the last argument. This is just interpolation first at the four other nodes. The bracket equals $(x-x_i)F[x_0,\ldots,x_4,x]$. Its derivative is the order-five divided difference at the four other nodes and $x,x$, by the same difference identity before taking the limit. Consequently
\[
 |F'-p'|(x)\le D_5\sum_i|Q_i(x)|,\qquad
 |F-p|(x)\le D_5\prod_i|x-x_i|.
\]
These formulas extend to the nodes by continuity. In particular differentiating an unknown remainder coefficient is unnecessary.

To reduce cancellation [spin.py](spin.py) removes the exact line $-.00734(x-x_2)$ before computing Lagrange interval products and adds its derivative back. It applies the derivative estimate on 64 closed subintervals of each bracket, and the value estimate on 64 closed subintervals of each extra flank. The respective additional left and right sign margins exceed $3.62\,10^{-14}$ and $3.42\,10^{-14}$. On each derivative bracket bound $F$ by its center value plus the derivative interval times displacement. Since $g'/g=-2a/[d^2(1-d)]$, the two derivative columns follow separately. Opposite endpoint signs give a zero by continuity. Strict decrease gives uniqueness. The mean value theorem now locates the zero in $x_2+F(x_2)/(-F'(I))$, using the derivative interval of the inner bracket $I$.

## Wider interval test

[WIDE.md](WIDE.md) and [grid.py](grid.py) give twenty nonzero neighborhoods from $.80$ to $.99$, each of radius $10^{-74}$. The very small radius follows from $|F'|<10^{69}$ and margins greater than $1.45\,10^{-5}$. The seven low-spin samples use only a one-sided omission estimate. Global strict decrease of $T$ is false by the three disjoint enclosures at $.87,.90,.95$. There is **no complete exclusion of additional roots** between the neighborhoods. [NEXT_LEMMA](QUESTIONS.md) gives a sufficient one-sided curvature test for every remaining interval.
