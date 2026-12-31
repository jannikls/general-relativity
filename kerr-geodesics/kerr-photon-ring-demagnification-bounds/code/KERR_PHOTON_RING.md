# Kerr critical curve and half-orbit laws

Use $G=c=M=1$, $0\le a\le0.9999$ and a distant observer at $i\in[0,\pi/2]$. Angles are in radians except where degrees are indicated. Each step counts a **polar half-period**, from one turning point of $\theta$ to the next in Mino time. At constant equatorial latitude use the limit of vanishing polar amplitude. Reflection covers the other hemisphere for the scalar bounds. The dimensionless exponent here is distinct from an instability rate per unit Boyer–Lindquist time or per azimuthal turn. The starting equations follow [Gralla & Lupsasca, 1910.12873, especially Eqs. 38–52](https://arxiv.org/abs/1910.12873) and their [geodesic solution](https://arxiv.org/abs/1910.12881).

## Position and diameter

Set $b=a^2,\ x=r-1,\ H=x^3+1-b,\ \Delta=r^2-2r+b$. The exterior spherical null solutions of $\mathcal R=\mathcal R'=0$ have

$$
\mathcal R(R)=(R^2+b-a\lambda)^2-(R^2-2R+b)[\eta+(\lambda-a)^2],\qquad
\lambda=-\frac{r^2(r-3)+b(r+1)}{ax},\qquad
\eta=\frac{r^3[4b-r(r-3)^2]}{b x^2}.
$$

The expressions with $1/a$ or $1/\sin i$ are used away from those zeros. The support formulas below provide the limits. The Bardeen screen is $X=-\lambda/\sin i$, $Y=\pm\sqrt{\eta+b\cos^2i-X^2\cos^2i}$. For interferometric widths use the **outward normal angle** $\varphi$, with $u=\cos\varphi$ measured from positive $X$. To use the sky position angle instead, evaluate $\operatorname{atan2}(Y,X)$ at the same orbit. Define

$$
p=a\sin i,\quad z=b-p^2,\quad J=r(r^2-z),\quad N=r^2(r-3)+z(r+1),
\quad f=N/(2\sqrt J).
$$

Solve $f(r)=pu$ outside $1+\sqrt{1-b}$. Then, with $c=p(r+1)/x,\ R=2\sqrt J/x$,

$$
(X,Y)=(c+Ru,R\sin\varphi),\quad h(u)=R+cu,\quad
d(u)=h(u)+h(-u),\quad d_V=d(0),\quad d_H=d(1),\quad \mathcal A=1-d_H/d_V.
$$

These formulas include $p=0$. In that case $N=0$ gives the same radius for every angle. The Schwarzschild limit is $r=3$.

**Why the branch and extrema are unique.** For $p>0$, substitution gives $(X-c)^2+Y^2=R^2$ and $X'=2H/(p x^2)>0$. With $U_r=(X-c)/R=f/p$, $R'=-c'U_r$, so $U_r'=[X'-c'(1-U_r^2)]/R>0$ whenever $|U_r|\le1$. At the horizon the continued squared screen height is negative because $Y^2=4r^2\Delta/x^2-(X+p)^2$ there and $X+p\ne0$. Also $X=-2r/p$ there, hence $U_r<-1$. At infinity $U_r>1$. Every relevant level is therefore crossed exactly once. For $p=0$, $z=r^2(3-r)/(r+1)$ decreases strictly from 1 to 0 on $[1+\sqrt2,3]$ and yields the unique exterior root (on the lower branch below $\sqrt3$, the function exceeds 1 for $r>1$). The tangent is perpendicular to $(u,\sin\varphi)$ by $R'=-c'u$. The sign of $X'$ fixes the support side.

Stationarity gives $dh/du=c$. Thus $d'(u)=c(r(u))-c(r(-u))<0$ for $p>0,\ u>0$. In particular **zero diameter asymmetry implies a circle** within this Kerr family, exactly when $p=0$. At fixed $z$ the derivative of $d_H$ in $p$ is $(r_++1)/(r_+-1)-(r_-+1)/(r_--1)<0$, where $r_\pm=r(\pm1)$ denote the screen ends here. The vertical radius $r_0$ solves $N=0$, so

$$D\equiv\bigl[d_V/(6\sqrt3)\bigr]^2=\frac{8r_0^3}{27(r_0^2-1)},\qquad z=\frac{r_0^2(3-r_0)}{r_0+1}.$$

$D$ increases with $r_0$. With known mass scale $d_V$ determines $z$, then $d_H$ determines $p$, hence $a,i$ except the meaningless spin direction at $a=0$. This proof uses two exact widths. [Johnson et al., Fig. 7](https://arxiv.org/pdf/1907.04329) plot this diameter and asymmetry map. [Paugnat et al., p. 7](https://arxiv.org/pdf/2206.02781) discuss inversion from both extrema. Here the two derivative signs give a global proof on the chosen parameter domain. See [prior work on uniqueness](PRIORITY.md).

**Sharp bounds on every projected diameter.** At fixed $b$ vary $p$ with $z=b-p^2$. Stationarity removes the moving radii from the first derivative. At each end $N=\pm2p\sqrt J$ and $N/(r^2-z)=r-3+2z(r-1)/(r^2-z)$. Hence

$$
\left.\frac{dd_H}{dp}\right|_b =
\sum_{\pm}\frac{2pr_\pm}{(r_\pm-1)\sqrt{J_\pm}}+
\frac{r_++1}{r_+-1}-\frac{r_-+1}{r_--1}
=2z\left(\frac1{r_+^2-z}-\frac1{r_-^2-z}\right)\le0 .
$$

At fixed spin the smallest horizontal diameter is therefore equatorial. On the equator $z=0$, so the earlier fixed-$z$ derivative places the minimum at maximum spin. The maximum vertical diameter occurs at $z=0$. Both are simultaneously attained on the cap's equatorial screen, in orthogonal directions. For all requested parameters,

$$
9.024395009351040416\ldots\le d(\varphi)\le6\sqrt3,\qquad
0\le\mathcal A\le0.131627185346276916\ldots .
$$

The exact lower endpoint is $h(1)+h(-1)$ at $(a,i)=(9999/10000,\pi/2)$ and the asymmetry endpoint follows by division by the vertical maximum. The enclosures are under `sky/9999/90` in [the common table](data/bounds.tsv).


## Three critical parameters

Write $\kappa^2=\mathcal R''(r)/2=4rH/x^2$, $S=\eta+\lambda^2-b=2r(2b+r^3-3r)/x^2$, $P=b\eta$ and

$$
A=(S+\sqrt{S^2+4P})/2,\quad T=A-S,\quad m=-T/A,\quad n_\theta=T/b,\quad
G_\theta=2K(m)/\sqrt A.
$$

Use Legendre **parameter** $m$, with $\Pi(n_\theta\mid m)$ the complete third kind. One half-libration gives

$$
\begin{aligned}
\gamma&=\kappa G_\theta,\\
\tau&=r^2(r+3)G_\theta/x+2\sqrt A\,[E(m)-K(m)],\\
\delta&=a(r+1)G_\theta/x+2\lambda\Pi(n_\theta\mid m)/\sqrt A
       +2\pi\,{\bf1}_{\lambda<0}.
\end{aligned}
$$

The continuous lift at $\lambda=0$ replaces the last two rotation terms together by $\pi$. Here $\delta$ is a continuous lift of the Boyer–Lindquist azimuthal advance along the ray. On axis it gives the asymptotic rotation of matched equatorial source images modulo $2\pi$ in the stated orientation. At general inclination it enters a source-azimuth relation at fixed critical position. It need not be a rigid rotation of the screen image. Neither $\varphi$ nor an interferometric visibility phase is $\delta$. At $a=0$, $(d,\gamma,\tau,\delta)=(6\sqrt3,\pi,3\sqrt3\pi,\pi)$. At a pole write $B=d_V/2$, then $\tau=2BE(b/B^2)$ and $\delta=\pi+2a(r+1)K(b/B^2)/(xB)$. These are limiting parameters of near-critical propagation. For equatorial emission the limiting normal-distance ratio at fixed critical position is $e^{-\gamma}$. Generic source latitudes can give alternating offsets. Advancing by two matched orders gives $e^{-2\gamma}$ within each parity family [Gralla & Lupsasca, Eqs. 108–130](https://arxiv.org/pdf/1910.12873). Image brightness and the first finite widths require a source prescription.

## Sharp global bound

Eliminate both orbital constants in the exponent. Put $y=rx^2/H,\ q=3y/2-1$. Direct expansion gives

$$
S/\kappa^2=q,\qquad P/\kappa^4=(q^2-1)/12,\qquad
2H(q-1)=4b-r(r-3)^2.
$$

Consequently $q\ge1$ throughout the shell. Let $v=\sqrt{(4q^2-1)/3},\ V=(v+q)/2,\ W=(v-q)/2$. The entire exponent is a strictly decreasing function of $q$,

$$
\Gamma(q)=2K(-W/V)/\sqrt V
=2\int_0^{\pi/2}\frac{dt}{\sqrt{[v(1+\sin^2t)+q\cos^2t]/2}}.
$$

The denominator increases pointwise. At either equatorial endpoint $q=1$ and $\Gamma=\pi$ by continuity, including the prograde end. For the cap $a_*=9999/10000$, let $t>0$ be the unique root $t^3=(1-a_*^2)(3t+2)$. The right comparison follows immediately from

$$
(3t+2)\left[x^3+\frac{t^3}{3t+2}\right]-3t(x+1)x^2=(x-t)^2(2x+t).
$$

Indeed $4/3\le y\le(3t+2)/(3t)$, with upper equality only at $a=a_*,x=t$. This is an exterior shell orbit since $t>\sqrt{1-a_*^2}$ and $t<2$ gives $q>1$. It is visible to an equatorial observer. Thus

$$
\boxed{0.807067135593501380\ldots=\Gamma(1/2+1/t)\le\gamma\le\pi},
\qquad r_{\min}=1.076392546306888612\ldots .
$$

The same construction works for any positive subextremal cap, with a different lower endpoint. In particular $0.807067$ is a rounded-down bound for the specified cap, with no positive lower bound uniform up to extremality. As $a_*\uparrow1$, $t\sim[2(1-a_*^2)]^{1/3}$ and the infimum tends to zero like $(1-a_*^2)^{1/6}$. The degenerate extremal horizon requires separate coordinates. Taking an equatorial endpoint first keeps the exponent at $\pi$. [Pan](https://arxiv.org/abs/2611.41131) obtains the leading crossover scale and minimum of the scaled radial function in and after Eq. 13.

On axis $y=(r_0^2-1)/(r_0^2-3)$ with derivative $-4r_0/(r_0^2-3)^2$, while $db/dr_0=-2r_0(r_0^2-3)/(r_0+1)^2$. Hence $\gamma_{\rm pole}$ decreases strictly with spin from $\pi$ to $2.431157706912835767\ldots$ on the requested interval.

## Shape residual

[Gralla & Lupsasca](https://arxiv.org/abs/2007.10336) use a circlipse. Here the trial **full width** is $C(u)=c_0+\sqrt{X_0^2u^2+Y_0^2(1-u^2)}$. At a knot let $m_d=d(1/\sqrt2)$ and set

$$
c_0=\frac{d_V^2+d_H^2-2m_d^2}{2(d_V+d_H-2m_d)},\quad
X_0=d_H-c_0,\quad Y_0=d_V-c_0.
$$

If $c_0\ge d_H$, use $c_0=d_H-(d_V-d_H)/1000$ before setting the axes. Circles are exact. This reproducible interpolation gives a specific sup residual $\epsilon=\max_{0\le u\le1}|C(u)-d(u)|/d_V$. It also upper-bounds the optimal sup error. The lower endpoints below apply only to this construction. They do not measure noncircularity or reproduce a least-squares fit.

| Spin | Inclination | $d_H/M$ | $d_V/M$ | $\mathcal A$ | Outward enclosure of $\epsilon$ |
|---|---:|---:|---:|---:|---:|
| 0.99 | 17° | 9.62052 | 9.75584 | 1.3871% | $[1.398,1.434]\,10^{-6}$ |
| 0.9999 | 17° | 9.59498 | 9.73927 | 1.4815% | $[1.250,1.296]\,10^{-6}$ |
| 0.9999 | 30° | 9.46460 | 9.88256 | 4.2293% | $[5.296,5.443]\,10^{-5}$ |
| 0.9999 | 50° | 9.15069 | 10.13376 | 9.7009% | $[1.841,1.858]\,10^{-3}$ |
| 0.9999 | 90° | 9.02440 | 10.39230 | 13.1627% | $[5.588,5.718]\,10^{-3}$ |

For **all** spins from zero to the cap, interpolating the fit coefficients between knots gives $\epsilon<2.4\times10^{-6}$ at 17° and $\epsilon<10^{-4}$ at 30°. See [the interval proof](PROOF.md). The [sky table](data/sky.tsv) includes other inclinations and the angle-dependent rotation, delay and exponent. The analytic laws above cover the continuous sky. The two uniform residual constants have only been certified at the two stated inclinations.
