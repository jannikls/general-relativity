# Negative flux at low frequency and away from the inner threshold

Let $n=\ell+1/2$, $n_0=6.5$, $t=\omega/n$, $Y(n)=12+3\log(n/n_0)$. For the stationary subtracted scalar mode functional, the following bounds hold for the **integral of the negative part**, including angular weights and the factor $1/(16\pi^2 r_-)$. They apply to any subset of the union
\[
 \ell\ge6,\qquad -\ell\le m\le\ell,\qquad \omega>0,\qquad
 \big[t\le .18\quad\text{or}\quad |y|\ge Y(n)\big].
\]

| $a/M$ | Any colatitude | Equator |
|---:|---:|---:|
| .90 | $1.02\cdot10^{-7}$ | $5.5\cdot10^{-9}$ |
| .95 | $4.1\cdot10^{-9}$ | $2.9\cdot10^{-10}$ |
| .99 | $4.3\cdot10^{-11}$ | $2.5\cdot10^{-12}$ |

In the remaining region $x=y+4\pi\omega>(4\pi\cdot.18-12/n_0)n>.41n$, since $Y(n)/n$ decreases. All superradiance and both sides of the event threshold are included in these charges. An independent positive-$q$ estimate is needed on $t>.18,\ |y|<Y(n)$.

The starting equations and normalization are those of [DERIVATION](DERIVATION.md). The following argument specializes the lower continuation of [ANGULAR](ANGULAR.md). It derives a piecewise exterior comparison with an explicit onset degree. The derivations below are analytic. The program [smallq.cpp](../src/smallq.cpp) and [rational checks](../smallq.py) verify their numerical inequalities.

## 1. Signed loss and angular weights

Use $M=1$, $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $\Omega_\pm=a/(2r_\pm)$, $\alpha_\pm=2\pi r_\pm/d$, $p=\omega-m\Omega_-$, $q=\omega-m\Omega_+$, $x=\alpha_+q$, $y=\alpha_-p$, $z=e^{-x}$. The radial variable satisfies
\[
 (\Delta R')'+(K^2/\Delta-\lambda)R=0,\quad
 D=r^2+a^2,\quad\Delta=D-2r,\quad K=\omega D-am,\quad
 \lambda=E-2am\omega.
\]
Here $E$ is the eigenvalue of $-\Delta_{S^2}+a^2\omega^2\sin^2\theta$, so $n^2-1/4\le E\le n^2-1/4+a^2\omega^2$ by comparison with the unperturbed angular operator. Normalize waves using $Z=\sqrt D R$, with $dr_*/dr=D/\Delta$. Minus and plus mean phases $e^{\mp i q r_*}$ at the event root and $e^{\mp i p r_*}$ at the inner root. Suppress isolated frequencies $pq=0$ in integrations. Write $A,B$ for the inner minus and plus amplitudes of the event minus wave, and $1,\rho$ for the event plus and minus amplitudes of the infinity-outgoing up solution. For the two currents,
\[
 p(|A|^2-|B|^2)=q,\qquad j=q(1-|\rho|^2)=\omega |T|^2\ge0,
\]
by constancy of $\Im(\bar R\Delta R')$. The stationary integrand is
\[
 I_v=2\left[\frac{|X+zW|^2}{q(1-z^2)}-b_*(p)\right],
 \qquad X=p\bar B,\quad W=\rho p A,\quad
 b_*(p)=\frac{p}{e^{2\alpha_-p}-1}.
\]
Both signs of $q$ give a positive denominator. Exchanging $X,W$ subtracts $(|X|^2-|W|^2)/q=-p+j|p A|^2/q^2$ from the first quotient. Using both squares and $p+b_*(p)=b_*(-p)$ gives
\[
 I_v^-\equiv\max(0,-I_v)\le2 b_*(|p|).
\]

For real regular $S$ normalized by $\int S^2\sin\theta\,d\theta=1$, the angular equation gives $\int(S')^2\sin\theta\,d\theta\le E$. The function $\sin^2\theta\, S^2$ vanishes at both ends, hence is bounded by half its total variation, at most $1+\sqrt E$ by Cauchy–Schwarz. This gives the equatorial bound. Reflection symmetry of the angular operator gives zero at the equator when $\ell-m$ is odd. Indeed the parity of the simple eigenfunction cannot change under continuous bounded perturbation from the spherical operator, and simplicity follows from the vanishing endpoint Wronskian of two regular solutions.

At any one angle and fixed $\ell,\omega$ we also use
\[
 \sum_m |S_{\ell m}(\theta)|^2\le2(P+1),\qquad P=n^2+\omega^2.
\]
For a unit vector $u$ in the span of $S_{\ell m} e^{im\phi}/\sqrt{2\pi}$, the angular operator shifted by $-P/2$ and the multiplication potential shifted by $-P/2$ each have norm at most $P/2$ on $u$. Thus $\|(P-\Delta_{S^2})u\|\le2P$. Expansion in spherical harmonics and Cauchy–Schwarz bound $|u|^2$ by $(2P)^2\sum_{j\ge0}(2j+1)/(4\pi[P+j(j+1)]^2)$, using rotational invariance and integration for the spherical sum. The series without $4\pi$ is bounded by $(1+1/P)/P$ by telescoping differences of $1/(P+j^2)$. Take the supremum over $u$ and multiply by $2\pi$.

## 2. Outer strip

Write $s=|y|-Y(n)\ge0$, $A_0=\alpha_-$ and $W_0=\Omega_-+12/(A_0 n_0)$. Since $W_0 n_0/40>1/A_0$, the frequency is bounded by $n W_0(1+s/40)$. Thus each angular square is at most $L n^{5-k}(1+s/40)^2$, with
\[
 (k,L)=(3,2(1+W_0^2+1/n_0^2))
 \quad\text{or, at the equator,}\quad
 (4,1/n_0+\sqrt{1+W_0^2}).
\]
Paying both sides of the strip, $2n$ modes, $d\omega=|ds|/A_0$, and the square bound gives the total charge
\[
 \frac{4\cdot2\cdot .535\,L n_0^6}{(e^{24}-1)16\pi^2 r_- A_0^2}
 \left(\frac{12}{n_0^k}
 +\frac{12+3/(k-1)}{(k-1)n_0^{k-1}}\right).
\]
Indeed $1/(e^{2|y|}-1)\le (n_0/n)^6 e^{-2s}/(e^{24}-1)$, and
$\int_0^\infty(1+s/12)(1+s/40)^2e^{-2s}\,ds<.535$ by integrating polynomial terms. The parenthesis is the first term plus integral bound for $\sum Y(n)/n^k$.

## 3. Uniform derivative control on the exterior

In the rest of the proof $0<t\le.18$ and $|y|\le Y(n)$. Start with an unnormalized nonzero infinity-outgoing solution, event amplitudes $C,F$ on plus and minus, and $j=\omega |T|^2=q(|C|^2-|F|^2)$. A solution exists by the outgoing sine-kernel integral equation since the potential below is integrable at infinity. For fixed $\omega>0$ the $j$-fold integral in that iteration is bounded by $(\int |V|\,dr_*/\omega)^j/j!$ on a right half-line, with differentiated estimates by the cosine kernel. At the event end $V-V(r_+)$ decays exponentially, giving both independent waves for $q\ne0$ by the same construction. Use
\[
 \mathcal D^2=\max(2q^2(|C|^2+|F|^2),\,2\omega j).
\]
Direct substitution gives $Z_{**}=(V-\omega^2)Z$, with a star denoting $d/dr_*$ and
\[
 V=\frac{E\Delta+4am\omega r-a^2m^2}{D^2}+\frac{\Delta G}{D^4},
 \qquad G=2r(r^2-a^2)+a^2\Delta .
\]
This potential has one exterior maximum. In fact, for $b=am/n$ and $H=D^3 V'$,
\[
 H=E(-2r^3+6r^2-2a^2r-2a^2)+4am\omega(a^2-3r^2)+4a^2m^2r+H_0,
 \qquad H_0=(\Delta G)'/D-8r\Delta G/D^2.
\]
At $r_+$, $H\ge4r_+(d\lambda-2r_+amq)$ since the geometric term is nonnegative. Dividing the parenthesis by $n^2$ gives at least $d(1-1/(4n^2))-(1+2d)^2 t^2>0$ by completing the square in $b$, using $.14<d<.436$.

The sharper geometric inequality $H_0''\le12$ follows by expanding $D^4(12-H_0'')$ in powers of $u=r-1-d\ge0$. For each nonzero coefficient polynomial in $d$, factor its smallest power of $d$. Keeping its constant term, dropping other positive terms and substituting $d=1/2$ in negative terms leaves a nonnegative number. The finite polynomial expansion and these comparisons are in the exact checker. When $b<0$, $2r_- t+|b|\le12d/(\pi n_0)$ gives $|b|t<.015$. Consequently
\[
 H''/n^2\le-12d(1-1/(4n^2))+24\cdot.015+12/n^2<0.
\]
As $H$ tends to $-\infty$, this proves the claim.

The energy $Q=|Z_*|^2+(\omega^2-V)|Z|^2$ has $Q_*=-V_*|Z|^2$ and both limiting values are at most $\mathcal D^2$. Thus $|Z_*|\le\mathcal D$ wherever $V\le\omega^2$. In the bounded interval $V>\omega^2$, if present, $|Z|^2$ is convex and $(|Z_*|^2)_*=(V-\omega^2)(|Z|^2)_*$. This gives the same derivative bound throughout.

## 4. A piecewise comparison inside the centrifugal barrier

Set
\[
 r=1+d\cosh\xi,\quad u=d e^\xi,\quad B_0=d\sinh\xi,\quad M_0=D/B_0,
 \quad f=\sqrt{B_0}R=Z/\sqrt{M_0},\quad \nu^2=\lambda+1/4 .
\]
On the exterior $\xi>0$. Differentiation gives
\[
 f_{\xi\xi}=(\nu^2-U)f,\quad U=(K^2+d^2/4)/B_0^2,\qquad
 f_\xi=c f+\sqrt{M_0}Z_*,\quad c=(r-1)/(2B_0)-r B_0/D .
\]
Use either one $n=N$ or the range $n\ge N$. In each box the bounds $v_l\le\nu/n\le v_u$ use $1-2bt\le(\nu/n)^2\le1-2bt+a^2t^2$. For the grid $\xi_i=i/20$, $1\le i\le94$, lower-bound $(\nu^2-U)/n^2$ on every grid cell using
\[
 \frac{K}{nB_0}=t\left[B_0+2\tanh(\xi/2)\right]+\frac{2r_+ q/n}{B_0}.
\]
The bracket and $B_0$ increase, so endpoint ranges suffice, taking account of either sign of $q$. Use $N$ in the geometric penalty $d^2/(4n^2 B_0^2)$. Keep a longest consecutive run of positive lower bounds $k_j^2$.

Take a center grid point strictly inside this run and travel toward either endpoint $e$, in direction $\epsilon=\pm1$ with distance parameter $s$. Project $f$ onto a fixed complex phase to get a real solution $v$ with $v(0),v'(0)\ge0$. It remains nonnegative and nondecreasing. Over each cell of length $h=1/20$, the pair $(v,v'/n)$ at the exit dominates the following matrix applied to its value at entry, componentwise,
\[
 T_j(n)=\begin{pmatrix}
 \cosh(nk_jh)&\sinh(nk_jh)/k_j\\
 k_j\sinh(nk_jh)&\cosh(nk_jh)
 \end{pmatrix}.
\]
Indeed the residual in $v''-n^2 k_j^2 v$ is nonnegative, and its contribution uses the positive second column at the remaining distance. Write $P$ for the product from center to endpoint, with the last factor on the left. Also $v'(e)\ge n(P_{21}/P_{11})v(e)$, since the Wronskian $w v'-w'v$ with the piecewise comparison solution $w$, initial data $(1,0)$, has nonnegative derivative and starts nonnegative. The quantity $nP_{21}/P_{11}$ increases with $n$ by the same Wronskian comparison of two such $w$.

At the endpoint $v'(e)\le(\epsilon c_e)_+v(e)+\sqrt{M_e}\mathcal D$. Evaluate $P$ at $N$ and put
\[
 L=P_{21}-(\epsilon c_e)_+P_{11}/N,\qquad
 a_e=\frac{\sqrt{M_e}}{L},\qquad b_e=\frac{\sqrt{M_e}P_{21}}{L P_{22}}.
\]
Only centers with both margins $L>0$ are used. Since each positive matrix entry at $n$ dominates its value at $N$ multiplied by $\exp[(n-N)k_jh\tanh(Nk_jh)]$ by logarithmic differentiation, the product dominates $P(N)e^{(n-N)g_e}$, $g_e=\sum_j k_j h\tanh(Nk_j h)$. The endpoint comparison thus implies
\[
 n v(0)\le a_e\mathcal D e^{-(n-N)g_e},\qquad
 v'(0)\le b_e\mathcal D e^{-(n-N)g_e}.
\]
For $|f|$ project on its phase, choosing the travel direction for nonnegative derivative. For $|f_\xi|$ project on the derivative phase and reverse both the projection and travel direction if needed for a nonnegative initial value. Using $a_c=\max_e a_e$, $b_c=\max_e b_e$, $g=\min_e g_e$ gives the same bounds on $n|f|$ and $|f_\xi|$.

In particular $j=\Im(\bar f f_\xi)\le a_c b_c\mathcal D^2/n$. With $\bar q\ge |q|/n$, $\bar t\ge t$, let $\delta=1-2(\bar t+\bar q)a_c b_c$. From
\[
 \mathcal D^2=\max(4q^2|C|^2-2qj,\ 2\omega j)
\]
we get $\mathcal D^2\le D_c q^2 |C|^2$, $D_c=4/\delta$ when $\delta>0$. If $\delta$ is not positive, use the alternative $q/n\ge\underline q>0$ and $j\le q|C|^2$, giving $D_c=\max(4,2\bar t/\underline q)$. Reject the center if neither test succeeds. This proves $C\ne0$ in the comparison region and we now scale to $C=1$.

## 5. Lower continuation and the surviving sign

At the chosen center continue along $u=u_c e^{-i\varphi}$, $0\le\varphi\le\pi$. The only finite singularities for $R$ are the roots of $\Delta$, so this is continuation below both roots. Set $J=\Im(\bar R\Delta R')$ on the final real interval. At the endpoint $B_0$ is real negative and $|J|=|\Im(\bar f f_\xi)|$. Throughout the arc $\mathcal E=(|f_\xi|^2+\nu^2 |f|^2)/(2\nu)$ satisfies $|\partial_\varphi\mathcal E|\le |U|\mathcal E/\nu$, by differentiating with $\partial_\varphi=-i\partial_\xi$ and cancelling the constant oscillator terms. On the arc $|B_0|\ge B_c=(u_c-d^2/u_c)/2$ and
\[
 D=2-d^2/2+\sum_{w\in\{u,d^2/u\}}(w+w^2/4).
\]
Cosine orthogonality eliminates the cross terms in the integral of $|tD-b|^2$. The growth exponent is at most $\pi n\mathcal C$, where
\[
 \mathcal C=
 \frac{\sup|t(2-d^2/2)-b|^2+d^2/(4N^2)
  +\bar t^2\sum_{w\in\{u_c,d^2/u_c\}}(w^2+w^4/16)}{v_l B_c^2}.
\]
The supremum is bounded over the entire box. Thus
\[
 |J|\le \frac{q^2}{n}\frac{D_c}{2}
 (b_c^2/v_l+v_u a_c^2)e^{\pi n\mathcal C-2g(n-N)} .
\]

The event plus and minus Frobenius powers acquire factors $e^{x/2},e^{-x/2}$ when passing below $r_+$. At $r_-$ the inner plus and minus powers acquire $e^{-y/2},e^{y/2}$. These follow from the $-\pi$ changes in arguments with real phase origins matched on the real intervals. Write $X_0=|\bar B+z\rho A|^2$, $W_0'=|\bar A+z\rho B|^2$. Then
\[
 z J=p(e^{-y}W_0'-e^y X_0),\qquad W_0'-X_0=(q/p)(1-z^2|\rho|^2).
\]
Substitution into the signed square in §1 gives
\[
 I_v=\frac{p}{2q\sinh x\sinh y}(z e^{-y} j-J).
\]
Here $q\sinh x>0$, $p/\sinh y>0$ and $j\ge0$. Only an upper bound on $J$ is needed for loss. The two powers of $q$ in our estimate remove the apparent event singularity and $p/\sinh y$ stays finite at the inner threshold. Use $|s/\sinh(\alpha s)|\le(2|s|+1/\alpha)e^{-\alpha|s|}$ from $e^{2u}\ge1+2u$.

For $\bar p\ge|p|/n$ and a lower bound $\mathcal K\le(|x|+|y|)/(\pi n)=\max(4t,2|2t-b|/d)$, let $D_*=\pi(\mathcal K-\mathcal C)$. We obtain
\[
 I_v^-\le n\,C_* e^{-(D_*+2g)(n-N)},\quad
 C_*=\frac{D_c}{4}\,(b_c^2/v_l+v_u a_c^2)e^{-D_*N}
 (2\bar p+1/(\alpha_- N))(2\bar q+1/(\alpha_+ N)).
\]
The worker may select any successful center, and takes the smaller charge when strict interval comparison proves it smaller.

## 6. Boxes, sums and replay

For $\ell=6,\ldots,21$ take $N=n$ separately at every signed $m$. Divide $[0,.18]$ in $t$ into steps of $1/400$ for $\ell<10$ and $1/200$ otherwise. Skip only panels proved disjoint from $|y|\le Y(n)$ by the endpoint test on $\pi n(2r_-t-b)$. Use $n\,dt=d\omega$ and §1, charging the full panel even for a partial intersection. For the equator include only even $\ell-m$. The exterior estimates are needed just on the intersection. There are 3,120, 2,139 and 972 retained boxes respectively.

For $\ell\ge22$ take $N=22.5$. Use the coordinates $t,\ h_0=y/(\pi n)$, so $b=2r_-t-dh_0$, $2r_+q/n=d(4t+h_0)$, $2r_-p/n=dh_0$. The box $[0,.18]\times[-.24,.24]$ covers the strip by the check at $N$ and monotonicity of $Y(n)/n$. Subdivide into $36\times24$ equal cells, with $\mathcal K$ bounded using $\max(4t,|4t+2h_0|)$. Require $D_*+2g>1$ in every cell. The maximum $C_*$ over these cells, the full width $.18 n$ and the simultaneous angular sum $\le3n^2$ give the charge
\[
 \frac{.18\cdot 3 N^4 \max C_*}
 {16\pi^2r_-(1-e^{-1}(1+1/N)^4)}
\]
by geometric comparison of successive degrees. For the three spins the charges are below $5.3\cdot10^{-20},5.7\cdot10^{-24},2.4\cdot10^{-32}$ respectively. The table at the start includes all three regions.
