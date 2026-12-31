# Early comparison, cutoff product and an optical turn

Use Planck units. The spin for this test is $.90$, distinct from the stationary zero. The normalization is $M=10^{38}$, $L=2(1-\sqrt{.19})M/999$, $t=\lambda/L$, $h=.001$, $D(0)=1$, $D'(0)=-h$. Define $\beta=-F(.90)/M^2$. The [reference reduction](calibration.py) and [input tables](inputs/reference.tsv) give
\[
 -.000195634794739129 < F(.90)<-.000195634794739046 .
\]
The comparison uses this number to fix a scale. No time evolution is inferred from it.

## Geometry

Use signature $-+++$. Parallel transport an orthonormal frame with $\ell=U+e_1$ future null and $U$ its unit timelike observer. For a twist-free null normal congruence with tangent $k=L\ell$ take the screen Jacobi matrix $J$ in the parallel screen. Commutation of the two variation derivatives and the geodesic equation give $J''=-\mathcal R J$, $\mathcal R_{ij}=R_{ikjk}$, where the $k$ slots denote contraction with the tangent. The projected derivative $S=J'J^{-1}$ is symmetric since the null normal covector restricts to zero on the sheet and so does its exterior derivative. Before a caustic,
\[
 S'=-S^2-\mathcal R,\qquad D=\sqrt{\det J(t)/\det J(0)},\quad
 2D'/D=\operatorname{tr}S .
\]
The trace of $\mathcal R$ is $R_{kk}$ because terms along $k$ vanish by antisymmetry. Writing $S=(D'/D)I+\sigma_k$ and taking the trace yields
\[
 D''=fD,\qquad f=-L^2R_{\ell\ell}/2-\|\sigma_k\|^2/2.
\]
Rotation symmetry forces zero shear at a regular axial fixed point for an invariant sheet. Nonzero shear only lowers the upper bound. With $|R_{abcd}|\le\epsilon/N$ **componentwise in this frame**, each of the two screen contractions with $\ell,\ell$ costs at most four components. Therefore $f\le K=4\epsilon L^2/N$.

## What must be assumed early

Let $A\ge1,\ N\ge1,\ 0<\epsilon\le1$, $B=NA\beta$, $P=\sqrt{BK}=2L\sqrt{\beta A\epsilon}$. For a positive prefix ending at $T\le1$ require
\[
 (1-t)^2 f(t)\le B\quad\text{when}\quad t\le1-\sqrt{B/K}.
\]
If this comparison time is negative the requirement is empty. The cap then gives, on the **whole** prefix,
\[
 f(t)\le E(t)=\frac{B}{\max(B/K,(1-t)^2)},\qquad
 I=\int_0^1E=\begin{cases}2P-B&B\le K,\\ K&B>K .\end{cases}
\]
In the first case integration up to $1-B/P$ gives $P-B$ and the constant part gives $P$. The second case is constant throughout. Thus $I<2P$ for every count. The fixed reference throughout is $E_2=\operatorname{env}(100\beta,L^2)$ with the same definition of the envelope. At $A\epsilon\le117.2502$ one has $2P<.000684176612219<Q=.00068417663936$. Consequently every prefix integral of $f-E_2$ is below $Q$.

The alternative additive test in original also follows. Use the same cap and set $A=1$ in the envelope alone. The cumulative integral of $f-E$ cannot increase after comparison contact. If its early supremum is at most $.00062099201136$, then $I<.000063184628$ gives the same signed conclusion. This additive test and the multiplicative premise are separate sufficient conditions.

## No turn, including the endpoint

Suppose there is a first velocity zero $T_0\le1$ with $D>0$ up to that time. By continuity $D\le1$ on this prefix, so $D''=fD\le E$ even where $f<0$. Put $x=1-t$ and $c=10^{-80}$. We have $Kc^2\le B$ from the calibration, and $E x^2\le B,\ Ec^2\le B$. Since $2x(x+c)\le3x^2+c^2$,
\[
 xE\le\frac{2B}{c+x},\quad
 \int_0^1 xE\le2B\log((1+c)/c)\le400B.
\]
The last comparison uses $e>2.7$ by its power series. Twice integrating the acceleration bound gives $D(t)\le1-ht+400B$ because $t-s\le1-s$. Hence
\[
 V(T_0)=D'(T_0)\le-h+(1-h+400B)I+.4B .
\]
The integral argument for smooth data uses only upper derivative comparisons, which also follow by the mean value theorem as formalized in [Lean](../formal/Estimates.lean). If $2P\le1/999=h/(1-h)$ and $B\le K$, the last bound is at most
$-h+(1-h)2P-.198B<0$ by retaining the subtraction of $B$ in $I$. If $B>K$, directly $V(T_0)\le-h+K<-h+P<0$. Both contradict a zero. In particular $A\epsilon\le250.98407$ suffices. Everything is uniform in real $N\ge1$ and remains valid if the solution stops earlier.

## The signed comparison by a Wronskian

This proof works independently of the early hypothesis. Put $j=h-Q$, $p(t)=1-jt+10^{-12}$, $Y(0)=1$, $Y'(0)=-j$, $Y''=pE_2$. With $B_2=100\beta$, the preceding first moment bound gives
$1-jt\le Y\le1-jt+800B_2\le p$. Also
\[
 Y'\le-j+(1-j+10^{-12})\int_0^1 E_2+400j B_2<0
\]
since $\int E_2<.000315923136535$. On a contracting positive prefix write $C(t)=\int_0^t(f-E_2)$. Direct differentiation and cancellation give
\[
 H=YD'-Y'D+(Q-C)YD,\qquad H'=(Y-p)E_2D+(Q-C)(YD)' .
\]
If $C\le Q$ on every prefix then $H'\le0$ until a first zero of speed, with $H(0)=0$. At such a zero $H\ge-Y'D>0$, impossible even at $t=1$. The argument needs every prefix. A negative pulse after a zero can hide the earlier excess in a single terminal integral.

## Sharpness

In the comparison class let $A=250.98408$, $N=\epsilon=1$ and $f=E$. The integral equation
$D(t)=1-ht+\int_0^t(t-s)E(s)D(s)ds$ has operator norm for its linear part at most $I<.002$. The convergent nonnegative iteration gives $D\ge1-ht\ge.999$ and strictly increasing $V$. Through $.5$ one has $V<0$ by $\int_0^{.5} E=B<h$ until a hypothetical first zero. On the rest of the interval there can be no first return to 1, since the preceding distance estimate while $D\le1$ gives $D\le1-.5h+400B<1$. Thus for $m(t)=\int_0^t E$,
\[
 -h+.999m(t)\le V(t)\le-h+(.999+400B)m(t)+.4B .
\]
On the final constant segment $m(1-\delta)=2P-B-K\delta$. [Exact rational evaluation](optics.py) gives $V(1-1.7360\,10^{-82})<0<V(1-1.7356\,10^{-82})$ and narrows the turn to
\[
 1.7357833467554 < 10^{82}(1-t_*) < 1.7358239825591 .
\]
The [Lean proof](../formal/Sharp.lean) independently encloses it between the two wider offsets. The time $1-t_*$ must be kept separately to avoid loss in subtracting from one.

A geometric realization uses $ds^2=-dT^2+dZ^2+D((T+Z)/(2L))^2(dX^2+dY^2)$ on $T=Z$, with $\ell=\partial_T+\partial_Z$. For base indices $a,b$ and screen indices $i,j$ the only connections up to symmetry are $\Gamma^i_{aj}=D_a\delta^i_j/D$ and $\Gamma^a_{ij}=-D D^a\delta_{ij}$. Thus the normalized screen is parallel along the ray. Its intrinsic block of ambient curvature vanishes since $D_aD^a=0$. The mixed components in the parallel frame are $-D_{ab}\delta_{ij}/D=-E\delta_{ij}/(4L^2)$ and meet the cap. This realizes the optical envelope by a $C^2$ metric. A self-consistent quantum source is an additional condition.

For the infimum of products permitting a turn over the optical class define
\[
 A_0=1/(16\cdot999^2\beta L^2).
\]
Every product at most $A_0$ is excluded. Already $A=A_0+10^{-68}$, $N=\epsilon=1$, works, since rationalizing the change of $2P$ gives a gain $4(4\beta L^2)10^{-68}/(2P+1/999)>251\beta$ and then $.999(2P-B)>h$. The calibration uncertainty dominates this tiny offset. The infimum lies strictly between **250.98407555917 and 250.98407555928**. This gives a threshold for the chosen optical matching. Neither the cap nor this near-endpoint example identifies a collapse state.
