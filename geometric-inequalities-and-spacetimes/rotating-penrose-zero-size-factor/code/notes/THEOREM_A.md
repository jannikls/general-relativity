# Theorem A. A universal spin term without a size parameter

On the [specified exterior](SCOPE.md), put $m=M/R$, $j=|J|/R^2$. The written proof gives
\[
 m\ge\tfrac12+0.622j^2,\qquad
 m^2\ge\tfrac14+0.6401j^2,\qquad
 m\ge0.9503\sqrt{\tfrac14+j^2}.
\]
It verifies the three earlier bounds separately. The final estimates in §5 of [Theorem B](THEOREM_B_SMALL_SPIN.md) and [the synthesis](PROOF.md) describe the small additional gain. All decimals used as targets are exact rationals.

## 1. Flux and time integral

Use the notation of [the weak-flow proof](WEAK_IMCF.md). Outward minimization gives stability of the horizon, since a negative first Jacobi eigenvalue would give an outward decreasing variation by the positive first eigenfunction. [Dain–Reiris, Theorem 1](https://arxiv.org/pdf/1102.5215) yields $0\le j\le1/2$ in vacuum. In the matter case use the explicit area assumption in SCOPE. We use $J=(8\pi)^{-1}\int K(\eta,\nu)dA$ as in BKS (1.8). In Dain–Reiris v2 use the twist jump $|\Delta\omega|=8|J|$ after (35). Indeed their (4)–(5) give $|\Delta\omega|=2|\int \lambda K(\eta,\nu)\,ds|$. Their display (3) omits the normalization factor. We treat $j>0$, with $j=0$ immediate from HI. Work in units $R=1$. Put
\[
 \rho=e^{-3t/2},\qquad X=\langle x^2\rangle,\qquad N=2X=\int x^4\,d\zeta .
\]
By the constraints and Killing equation the current $K(\eta,\cdot)^\sharp$ is divergence free. The divergence theorem between homologous $C^1$ surfaces conserves its flux $8\pi J$. Using $R_g\ge|K|^2\ge 2K(e_\phi,\nu)^2$ gives
\[
 \int R_g dA\ge\frac{128\pi^2 j^2}{\int\lambda^2 dA},
 \qquad \int\lambda^2dA=2\pi r^4 N,\qquad
 S\ge\frac{16j^2}{r^4 N}.
\]
Thus (W2a) gives [Anglada's flux estimate](https://arxiv.org/pdf/1708.04646) and the two terms we retain,
\[
 m-\tfrac12\ge j^2 L+\tfrac18\int_0^\infty r(2V+a)dt,
 \qquad L=\int_0^\infty\frac{\rho}{X}dt=\int_0^\infty\frac{2\rho}{N}dt.       \tag{A1}
\]

## 2. Weighted growth and squares

Take $p=-h_w\ge0$, $h>0$ bounded. Write $\mathcal R$ for the right side density of (W3). On finite intervals with generic endpoints the integral of $\rho(\mathcal R-3Q/2)$ is bounded below by the endpoint difference of $\rho Q$. Its lower-end contribution vanishes at zero and the upper one is favorable. On $[\epsilon,T]$ subtract $j^2\int_\epsilon^T\rho(\mathcal R-3Q/2)dt$ from the truncated (A1) right side and **add** $j^2[\rho Q]_\epsilon^T$. The resulting expression is still a lower bound. Discard its nonnegative terminal term and let $\epsilon\downarrow0$ through generic endpoints. The remaining scalar term $h R_g$ is nonnegative. Put $u=j^2 e^{-2t}$. Inside $j^2\rho\ell(\cdot)$ the two remaining forms, apart from $-2h\mathcal K$, are bounded below by
\[
 \begin{aligned}
 &2hH^2+\tfrac12 pH\sigma+(h/2+1/(16u))\sigma^2,\\
 &(1/(4u)+2h)|v|^2+2Dh\cdot v\ \ge\
 -\frac{4u}{1+8uh}|Dh|^2 .
 \end{aligned}
\]
Indeed $|B|^2=H^2/2+|B^0|^2$ and $|B^0|^2\ge\sigma^2/2$. Multiplying the first form by $32h$ gives $(8hH+p\sigma)^2+(16h^2+2h/u-p^2)\sigma^2$. It suffices to check $p^2\le16h^2+2h/J_*^2$ for the largest covered $j=J_*$. By (W1), $-2\ell(h\mathcal K)=-2h(0)+\int p w'^2d\zeta$. Also $\ell(|Dh|^2)=\frac12\int p^2 w'^2d\zeta$. We obtain
\[
 \begin{aligned}
 K_u^2&=p-\frac{2u p^2}{1+8uh},\qquad D_u=\int K_u^2 w'^2d\zeta,\\
 m-\tfrac12&\ge j^2\int_0^\infty\rho\left(\frac2N+D_u-2h(0)\right)dt .    \tag{A2}
 \end{aligned}
\]
We check $K_u^2\ge0$ below. This justifies exhaustion by monotone convergence after moving the integrable constant to the other side. There is no assumption of a pointwise upper bound for $D_u$. A single fixed weight is used in each integration over time.

## 3. All leaf profiles

Let $F=\max x$ and let $K(x)\ge0$ be any lower bound for $K_u(x)$. Write
\[
 T(F)=\int_0^F K(x)\sqrt{F^2-x^2}\,dx,\qquad
 B(F)=\frac{1+\sqrt2 T(F)}F .
\]
The two paths from a maximum to the two poles each cover $(0,F)$. Applying the chain rule to a primitive, then Cauchy, gives
\[
 2T\le\int K(x)|x'|\sqrt{F^2-x^2}\,d\zeta
 \le \sqrt{D_u(2F^2-N)} .
\]
Here $0<N<2F^2$ by $\int x^2=2$ and continuity at the poles. Engel's form of Cauchy with numerators $\sqrt2,2T$ gives $2/N+D_u\ge B(F)^2$. Hence
\[
 B(F)\ge s_c=\sqrt{3c/2+2h(0)}\quad (F>0)                              \tag{A3}
\]
suffices for a linear coefficient $c$ after integration, since $\int\rho=2/3$. For a lower bound used only during part of the time the pointwise contribution in (A2) is at least $3c/2$ there.

## 4. Finite, reproducible proof of (A3)

Each [weight](../weights/) is three lines of integers. Divide all entries except the count $n$ by $10^9$. The first line is $J_*,c,h_n,n$, then $x_0,\dots,x_n$ and $p_0,\dots,p_{n-1}$. On $x\ge30=x_n$ set $h=h_n(30/x)^2$. For $1\le i<n$ set $h(x)=h_{i+1}+p_i\log(x_{i+1}/x)$ on $[x_i,x_{i+1}]$, recursing from the right. It is constant up to $x_1$ and $p_0=0$. Trace slopes satisfy the requirements of (W3). On the tail $p=2h$ gives both positivity tests directly. On other cells check the shear condition at $h_{i+1}$ and take
\[
 K_i=\sqrt{p_i-\frac{2q^2p_i^2}{1+8q^2h_{i+1}}}
\]
whenever $u\le q^2$. At the knots set the comparison kernel to zero if necessary. Only the product with the tangential derivative enters the path integral. The kernel decreases in $u$ and increases in $h$. The zero-parameter test in §6 uses $q=0$ with a separate loss inequality. Set the test kernel to zero beyond 30.

[The interval checker](../src/profile.py) uses a concavity argument. For a closed box $a\le F\le b$, truncate the integral in $B(F)$ at $x=a$. As a function of $v=1/F$ the result is
\[
 v+\sqrt2\int_0^a K(x)\sqrt{1-v^2x^2}\,dx .
\]
It is concave, so its minimum is bounded below by the smaller of its endpoint values. Both endpoints use **the same cutoff $a$**. On a cell use the primitive $F(z\sqrt{1-z^2}+\arcsin z)/2$ with $z=x/F$, or $F\pi/4$ at the endpoint. Integer comparisons handle coincident endpoints exactly. Bisect until both lower bounds exceed $s_c$ in Arb. For $F\le0.7$ use $1/F$ alone. For $F\ge30$ discard $1/F$ and use the integral at 30 by monotonicity. There is no interpolation across an unchecked tail. The lower-bound comparisons use balls throughout. Floats in the logs only display accepted margins.

## 5. Original tables and independent checks

The six earlier tables are included as integer data. The three further profiles were optimized separately. Both precisions passed on all three remote hosts. See the [first](../logs/studio.profile), [second](../logs/nodeb.profile) and [third](../logs/nodec.profile) transcripts.

| Table | Upper $j$ | Linear $c$ | Lower $j$ for the original square | $c+c^2j_{\min}^2$ |
|---|---:|---:|---:|---:|
| legacy0 | .1 | .581 | 0 | .581 |
| legacy1 | .15 | .577 | .1 | .58032929 |
| legacy2 | .2 | .573 | .15 | .5803874025 |
| legacy3 | .25 | .5675 | .2 | .58038225 |
| legacy4 | .305 | .5605 | .25 | .580135015625 |
| legacy5 | .5 | .533 | — | — |
| full | .5 | .5801 | — | — |

The Dain mass estimate in this boundary problem follows from [BKS Theorem 1.1(i)](https://arxiv.org/pdf/1806.10526) with zero fields, giving the stronger $m^2>j$ for this compact boundary. We only need $m^2\ge j$. On $[.305,.5]$ the concave function $j-1/4-.58j^2$ is positive at both ends. This completes the original .58 proof. Relative to $\sqrt{1/4+j^2}$, the quadratic ratio decreases and the BKS ratio increases up to $j=1/2$. Their crossing at $j=1/[2(1+\sqrt{.42})]$ gives a floor $0.9417960223897\ldots>0.9417$.

## 6. A stronger quadratic estimate

[The optimizer](../src/optimize.py) varies $\sqrt{p_i}$ and a common lower height $s$ by sequential least squares programming, minimizing $2h(0)-s^2$ on trial values of $F$. Extending the knots toward the axis materially improves the result. No convergence or optimality of the optimizer is used.

For [new.txt](../weights/new.txt), check the shear condition up to $j=1/2$ and use (A3) for $K_0=\sqrt p$ up to 30 with $c=.6401$, $s=s_c$. The finite slopes satisfy $p\le.47$. For $0\le z\le.47/4$, squaring gives $\sqrt{1-2z}\ge1-1.07z$. Thus $K_u\ge\sqrt p(1-1.07pu)$ there. Omitting the nonnegative tail and using $\sqrt{1-x^2/F^2}\le1$ bounds the true $B$ below by
\[
 s-\Lambda u,\qquad
 \Lambda=1.07\sqrt2\sum_{i=1}^{n-1}(x_{i+1}-x_i)p_i^{3/2}.
\]
Arb gives $s>1.3857$, $\Lambda<.30716$, $s-\Lambda/4>0$ and $4s\Lambda/7<.245$. Square, discard the positive last term and use $\int\rho e^{-2t}=2/7$. This proves
\[
 m-\tfrac12\ge(.6401-.245j^2)j^2\ge .57j^2,\qquad
 m^2\ge\tfrac14+\big[.6401+(.57^2-.245)j^2\big]j^2.                 \tag{A4}
\]
It is essential that the derivative cost in (A2) uses $j^2e^{-2t}$. This quadratic estimate does not need BKS.

## 7. A stronger linear estimate and mass share

For $j\le.316$ use [timed.txt](../weights/timed.txt) and divide $z=e^{-3t/2}$ uniformly into ten intervals. In bin $i=1,\ldots,10$ take $q_i=.316(i/10)^{2/3}$ so $u\le q_i^2$. In order of increasing $z$, (A3) passes with the following numerators over $10^4$,
\[
 6332,\ 6314,\ 6293,\ 6270,\ 6246,\ 6220,\ 6193,\ 6163,\ 6116,\ 6068 .
\]
Since $\rho\,dt=-2dz/3$, the arithmetic mean is $.62215$. The weight itself never changes at bin boundaries. For $j\in[.316,.5]$, $j-(1/2+.622j^2)^2$ is concave and positive at both ends. Apply BKS to obtain the uniform $.622$.

On $0\le j\le .316$ the ratio $(1/2+.622j^2)/\sqrt{1/4+j^2}$ decreases, as $.622(1+2(.316)^2)<1$. On the upper interval $\sqrt{j/(1/4+j^2)}$ increases. At the split the two sides exceed $.9503355$ and $.9503834$, respectively. The rational floor $.9503$ follows. The [constant checks](../logs/studio.constants) and [Lean source](../formal/Certificate.lean) give independent arithmetic checks of these last deductions.
