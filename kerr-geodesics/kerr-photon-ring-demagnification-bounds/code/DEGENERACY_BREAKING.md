# What an equal diameter determines

Compare a static metric and a Kerr hole at the **same angular gravitational radius** $\theta_g=GM/(c^2D_{\rm dist})$. Use $D=\bigl[d_V/(6\sqrt3)\bigr]^2$ in mass units, $U=(\gamma_{\rm top}/\pi)^2$ at the vertical support point, and $\mathcal A=1-d_H/d_V$. For a circle every orientation gives the same width. Equality of the triplet forces Kerr to be circular. The [support argument](KERR_PHOTON_RING.md) leaves only one polar comparator, or no comparator if $D\notin[D_*,1]$, where $D_*=0.863506446434186878\ldots$.

## A dimensionless separating inequality

For every rotating polar Kerr solution define $L=(1-U)/(1-D)$. Then

$$\boxed{21/10<L_{\rm Kerr}<3.}$$

For the proof put $q=(r^2+3)/(2(r^2-3))$ and use $v,V,W$ from the [integral reduction](KERR_PHOTON_RING.md). The uniform angular mean gives $U=(\langle(V+W\sin^2t)^{-1/2}\rangle)^2$. Jensen's inequality and the minimum denominator imply $1/(V+W/2)\le U\le1/V$. Since $1\le q\le2$,

$$
q+(q-1)/6\le v\le q+(q^2-1)/(6q).
$$

For the lower bound rationalize $v-q=(q^2-1)/(3(v+q))$ and use $v\le2q$. For the upper use $v\ge q$. Thus

$$
\frac1{q+(q^2-1)/(8q)}\le U\le\frac1{q+(q-1)/12}.
$$

Substitution of $D=8r^3/[27(r^2-1)]$ proves the strip by rational inequalities. [Exact signed polynomial checks](src/algebra.py) remove the common $3-r$ factor and work even on the larger interval $2.41\le r\le3$.

## Static models

For $ds^2=-A\,dt^2+dr^2/B+r^2d\Omega^2$ use the exterior unstable maximum of $A/r^2$. The null potential gives $(dr/d\phi)^2=r^4B(1/b_{\rm imp}^2-A/r^2)/A$. Expanding at the maximum and advancing by $\pi$ gives

$$
2A-rA'=0,\quad D=\frac{r^2}{27A},\quad U=\frac BA(A-r^2 A''/2),\quad
\tau=\pi r/\sqrt A,\quad \delta=\pi.
$$

All entries use metric null propagation with a distant observer. Here $\gamma=\pi\sqrt U$ is dimensionless. A static coordinate-time Lyapunov rate instead equals $\gamma/\tau$. In the first three families $B=A$.

| Family | $A$ | Parameter $t$ at photon radius | Radius | $U$ | Result for nonzero charge or length |
|---|---|---|---|---|---|
| RN | $1-2/r+Q^2/r^2$ | $Q^2/r^2$ | $3/(1+2t)$ | $1-2t$ | $L<2.1$ |
| Hayward | $1-2r^2/(r^3+2\ell^2)$ | $2\ell^2/r^3$ | $3/(1+t)^2$ | $1-6t/(1+t)$ | $L>3$ |
| Bardeen | $1-2r^2/(r^2+g^2)^{3/2}$ | $g^2/r^2$ | $3/(1+t)^{5/2}$ | $1-5t/(1+t)$ | $L<2.1$ |

For RN $D^{-1}=(1+2t)^2(1-t)$, and for Hayward and Bardeen $D^{-1}=(1+t)^m(1-2t)$ with $m=4,5$. The outer branch is the one connected to $r=3$ with increasing squared coupling. It covers $Q^2\le1$ at $t\le1/4$ and $\ell^2,g^2\le16/27$ before $t=0.064,0.112$ respectively. These last rational limits conservatively extend beyond extremality. The rational checks certify the parameter derivatives, $D'<0$, and both sides of the comparison. The optical maximum is exterior by continuity from zero coupling. It could meet an event horizon only at $A=0$, excluded by $A=(1-t)/3$ or $(1-2t)/3$. Larger $r$ would give smaller $t$ at fixed coupling, excluded by strict parameter monotonicity.

**Consequence.** The three nontrivial static ranges are disjoint from the entire Kerr surface in $(D,U,\mathcal A)$. Each fixed point has positive distance by compactness of the Kerr image. The infimum of those distances over each family is zero at the Schwarzschild limit.

### Two distinct outcomes within the inner-extremal family

Use [Carballo-Rubio et al., JHEP 09 (2022) 118, Eqs. 12–18](https://arxiv.org/abs/2205.13556) with $u=r_-$, $h=r_+$, $b_2=-u$, zero redshift function,

$$
N=(r-u)^3(r-h),\quad F=N+2r^3-u r^2,\qquad A=B=N/F.
$$

This is one allowed choice of $b_2$. With $a_2=3u(u+h)-u$, the sufficient denominator condition is

$$a_2>(2-3u-h)^2/4+u(3h+u)^2/(4h).$$

It follows by completing squares in the quartic $F$. The center has $A=1+O(r^2)$, with finite curvature. There is a triple inner horizon and a simple outer horizon. Regularity here means a pole-free metric function with finite central curvature. No dynamical stability or matter realization is implied. See [McMaken](https://arxiv.org/abs/2303.03562) for the semiclassical caveat.

* On the slice $h=2-3u,\ 0<u\le1/10$, the [exact check](evidence/replay.log) gives a positive denominator, unique exterior photon radius $3-3.5u<r<3-3.3u$, decreasing $D$, $0<U<1$ and $L<2.1$. For the monotonicity, $\partial_u A>0$ at fixed $r$ in the photon-radius bracket along the slice, while $\partial_r D=0$ at the photon radius. The root count uses signs of $(2A-rA')F^2/[2(r-u)^2]$ expanded in $r-h$. There is one sign change. The two-endpoint bracket and all inequalities are tested as polynomials with rational coefficients.
* With $h$ free there is an **exact simultaneous match** to polar Kerr at $r_K=27/10$, $a_K^2=2187/3700$, $D=8r_K^3/[27(r_K^2-1)]$. The solution has
  $u=0.134495603396743145\ldots$, $h=1.768656561158667164\ldots$, $r=2.773878899950534758\ldots$. The equality includes the full circular curve, all its projected widths, $\gamma$ everywhere and $e^{-\gamma}$. The [interval contraction](PROOF.md) proves existence rather than inferring equality from rounded digits. The remaining clock and rotation distinguish this pair as shown [here](DISCOVERY.md).

## Identical size with different exponents

Every row below has $d_V=d_H=10.006802138056227\ldots M$, or $\sqrt D-1=-0.037095015310985\ldots$. The Kerr baseline is the polar comparator above. Relative shifts are model divided by Kerr minus one. Set $w=e^{-\gamma}$.

| Model | Input in $M=1$ units | $\gamma$ | $\Delta\gamma/\gamma_K$ | $w$ | $\Delta w/w_K$ |
|---|---|---:|---:|---:|---:|
| Kerr | $a^2=0.5910810811$ | 2.81690407 | 0 | 0.05979076 | 0 |
| RN | $Q^2=0.2129133773$ | 3.05817095 | +8.5650% | 0.04697353 | −21.4368% |
| Hayward | $\ell^2=0.4370241818$ | 2.74283034 | −2.6296% | 0.06438785 | +7.6886% |
| Bardeen | $g^2=0.2074733355$ | 2.93390856 | +4.1537% | 0.05318874 | −11.0419% |
| Inner-extremal slice | $u=0.05176049466$ | 2.96883879 | +5.3937% | 0.05136292 | −14.0956% |
| Inner-extremal twin | $u,h$ above | 2.81690407 | exactly 0 | 0.05979076 | exactly 0 |

## Local EFT discriminators

Use areal radius, fixed ADM mass, minimally coupled photons and $A=f_0+\epsilon f+\ldots,\ B=f_0+\epsilon g+\ldots,\ f_0=1-2/r$. The derivatives are at Schwarzschild. With $y=1/r$ the three conventions are as follows.

* **Cubic.** Use the local contraction in [Calmet & Kuipers, Eqs. 11–15](https://arxiv.org/abs/2108.06824). For a Lagrangian proportional to $R+\alpha_3\,{\rm Riem}^3$ with their contraction, $\epsilon=\alpha_3/(G_N M)^4$, $\alpha_3=16\pi G_N^2 c_6$ in natural units. Then $f=40y^7$, $g=8y^6(27-49y)$.
* **Quartic.** Use [Cardoso et al., Eqs. 1, 5–6](https://arxiv.org/abs/1808.08962) with $R-(R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma})^2/\Lambda^6$. Then $\epsilon=(M\Lambda)^{-6}$ in geometric mass units, $f=-1024y^9+1408y^{10}$, $g=-4608y^9+8576y^{10}$. A **plus** coefficient $c_4$ for this contraction means $\epsilon=-c_4/M^6$. Other independent contractions need their own mapping.
* **EdGB.** Use the leading small-coupling, nonspinning dynamical quadratic solution [Yunes & Stein, Eqs. 10–11](https://arxiv.org/abs/1101.2921), $\epsilon=\zeta=\alpha_3^2/(\beta\kappa M^4)$ in their notation, where $\alpha_3$ here denotes the scalar coupling. On the Ricci-flat background this gives the leading Gauss–Bonnet scalar response. The functions are $f=y^3(1+26y+66y^2/5+96y^3/5-80y^4)/3$ and $g=y^2(1+y+52y^2/3+2y^3+16y^4/5-368y^5/3)$. This uses the inverse radial metric to the same order.
* **dCS.** A constant scalar on spherical Schwarzschild with identically zero potential solves the standard dynamical Chern–Simons equations. The Pontryagin source and the derivative-dependent metric correction vanish. Thus this static branch has an exact GR overlap. Generic rotating dCS does not inherit the Kerr separation formulas.

Stationarity cancels the displaced photon radius from $D'$, and background $U=1$ identically as a radial expression. With dots for coupling derivatives,

$$
\dot D=-3f(3),\quad \dot U=[3(g-f)+f-r^2 f''/2]_{3}.
$$

Polar Kerr has $D=1-b/9+O(b^2)$, $U=1-5b/18+O(b^2)$. These follow from the integral above by differentiation at $q=1$. So exact matching in a differentiable family with $\dot D\epsilon<0$ selects $b=-9\dot D\epsilon+o(\epsilon)$. Define $C=(\dot U-5\dot D/2)/2$. The leading shifts at equal size are $C\epsilon+o(\epsilon)$ in $\gamma$ and $-\pi C\epsilon+o(\epsilon)$ in $w$.

| Operator | $\dot D$ | $\dot U$ | $C$ | $-\pi C$ |
|---|---:|---:|---:|---:|
| Cubic | $-40/729$ | $-16/81$ | $-22/729$ | +0.0948080 |
| Quartic | $1664/19683$ | $1792/2187$ | $5984/19683$ | −0.955103 |
| EdGB | $-4397/10935$ | $-416/729$ | $1901/8748$ | −0.682689 |
| Static dCS | 0 | 0 | 0 | 0 |

Nonzero $C$ proves separation in a sufficiently small punctured neighborhood for a differentiable branch with these coefficients. The other sign $\dot D\epsilon>0$ already exceeds the Kerr size ceiling. In particular **positive** $\epsilon$ in the quoted quartic convention cannot be matched to physical polar Kerr near zero at fixed scale. The table gives derivatives, with the size-matching interpretation only on the allowed side. No remainder bound at a finite Wilson coefficient, operator-independent separation, or joint multi-coefficient exclusion follows. Linear combinations can cancel $C$. See [the finite-order calculation](EHT_BHEX_CONSTRAINTS.md) for what the first two widths do.
