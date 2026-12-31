# Checking the tube geometry from coupled spherical sources

Here is an alternative sufficient test for the geometric jet assumptions in [SCALE.md](SCALE.md). It distinguishes rapid null flux from a particular combination of mixed and angular stress. This test is conditional too. It uses all independent spherical Einstein equations and does not assume any bound on the sign of the quantum component.

## Coordinates and source hypotheses

Use Hubble units and let $\mathscr S_{ab}=8\pi g(T_{ab}-G_{ab}\operatorname{tr}_G T/2)$, with $G$ the metric and $T$ the full classical plus effective quantum tensor. Thus $\mathrm{Ric}=\mathscr S$. Parameterize the central past ray by $x$, the given affine distance. At each point of it launch the other radial null direction $L$ with $L\cdot\partial_x=1$ and use its affine parameter $v$ with $v=0$ on the ray. Require this chart to be available on a strip $|v|\le w_0\sqrt\lambda$ with the endpoint padding and causal and state conditions of the scale proof. We do not infer global injectivity. Since $\nabla_L L=0$ and the coordinate fields commute, $\partial_v(L\cdot\partial_x)=\partial_x(L^2)/2=0$. Hence
\[
 b=2\,dx\,dv+F\,dx^2,\quad L=\partial_v,\quad P=\partial_x-FL/2,\qquad
 F(x,0)=F_v(x,0)=0.
\]
The last derivative vanishes by affinity of the central ray. The pair $P,L$ is null with product one.

Assume $r,r^{-1}$ bounded for area radius $r$. In the $P,L$ and unit angular frame assume all components of $\mathscr S$ are bounded, with coordinate derivatives of total order $j$ bounded by $C_j\lambda^{-j}$ for $1\le j\le100$. Write $\mathscr S_\Omega$ for a unit angular diagonal and set
\[
 Z=\mathscr S_{PL}-\mathscr S_\Omega
   =8\pi g(T_{PL}-T_\Omega).
\]
The trace term cancels. Impose just the following additional **longitudinal moment** estimates for $1\le j\le100$:
\[
 \left|\int_0^v\partial_x^j Z(x,z)\,dz\right|\le C_j\lambda^{1-j},
 \qquad
 \left|\int_0^v(v-z)\partial_x^j Z(x,z)\,dz\right|\le C_j\lambda^{2-j}. \tag{1}
\]
For example $|\partial_x^j Z|\le C_j\lambda^{1-j}$ suffices by the strip width. Pure null fluxes $\mathscr S_{PP},\mathscr S_{LL}$ require no such improvement. Estimates (1) are not assumed for curvature itself.

## Calculation

The only possibly nonzero base Christoffels are
\[
 \Gamma^x_{xx}=-F_v/2,\quad \Gamma^v_{xx}=(F_x+FF_v)/2,\quad
 \Gamma^v_{xv}=\Gamma^v_{vx}=F_v/2 .
\]
They give base Ricci $K_b b$ with $K_b=F_{vv}/2$. Write $p=Pr$, $q=Lr$. The sphere and base contractions computed in [the spherical derivation](foundations/CENTER.md) yield
\[
 B:=\frac{1-2pq}{r^2},\qquad
 \nabla^2_{PL}r=\frac r2(B-\mathscr S_\Omega),\qquad
 K_b=B+Z.
\]
Indeed the angular equation is $\mathscr S_\Omega=(1-|dr|_b^2-r\Box_b r)/r^2$, where $\Box_b r=2\nabla^2_{PL}r$. The mixed equation is $\mathscr S_{PL}=K_b-2\nabla^2_{PL}r/r$. The pure null Hessians are $-r\mathscr S_{PP}/2$ and $-r\mathscr S_{LL}/2$. Consequently, with $D=r(B-\mathscr S_\Omega)/2$,
\[
 \begin{aligned}
 r_v&=q,& r_x&=p+Fq/2,\\
 p_v&=D,& p_x&=-r\mathscr S_{PP}/2+FD/2-F_v p/2,\\
 q_v&=-r\mathscr S_{LL}/2,& q_x&=D-Fr\mathscr S_{LL}/4+F_v q/2 .
 \end{aligned} \tag{2}
\]
In fact $\nabla_v P=\nabla_v L=0$, $\nabla_x P=-F_vP/2$ and $\nabla_x L=F_vL/2$ by the displayed coefficients.

At the cut $p=-\sqrt3$ and $q=\sqrt3/2$ from the areal normalization. Along $v=0$ integrate $p_x$ first and then $q_x$, a linear equation in $q$ with bounded coefficients. On each transverse segment integrate $q_v$ first and then $p_v$, linear in $p$. Integrating factors give uniform bounds for $p,q$. Hence $B$ is bounded, $F_v=O(|v|)$ and $F=O(v^2)$ by two integrations. First derivatives of $p,q,r$ are now bounded.

## Closing the derivative estimates

Inductively $p,q$ have derivatives of order $j\ge1$ bounded by $C_j\lambda^{1-j}$. To check the order of the argument, suppose this holds through $j$ and the same (or stronger) bounds hold for $r$. Then $B$ has these bounds through $j$ by the product rule and $r>c>0$. For pure $x$ derivatives of $F_v,F$ integrate $F_{vv}=2(B+Z)$ once and twice, respectively. The contribution of $\partial_x^j B$ is at most $C|v|\lambda^{1-j}$ and $Cv^2\lambda^{1-j}$. Together with (1) these give
\[
 |\partial_x^j F_v|\le C\lambda^{1-j},\qquad
 |\partial_x^j F|\le C\lambda^{2-j}.
\]
Derivatives with at least two $v$ indices follow directly from the equation for $F_{vv}$ and the original source bounds. Thus $F$ through order $j$ and $F_v$ through order $j$ are available for the next differentiation of (2). Taking $j$ derivatives there gives $C\lambda^{-j}$ for order $j+1$ of $p,q$ and $C\lambda^{1-j}$ for order $j+1$ of $r$. This starts at $j=1$ by the preceding bounds and proves the induction. In particular $F$ and $r^2$ obey (2) of the scale proof.

Finally put $x=s-t,\ v=t$. Along $t=0$ the chart still uses the original affine distance, and at fixed $s$ the future timelike tangent is $L-\partial_x$ with norm squared $-2+F$, uniformly negative after a fixed narrowing. All metric and inverse bounds hold in this chart on the required strip. Therefore (1) of [SCALE.md](SCALE.md) follows.

This source test makes the remaining problem concrete. For example $Z$ varying like $\cos(x/\lambda)$ with no $v$ dependence would give a double primitive of the longitudinal second derivative of order $\lambda^{-1}$ at $|v|\sim\sqrt\lambda$, violating (1). This is a test of the hypothesis, not a proposed stress tensor. No conservation, positivity or existence assertion follows from prescribing that one combination. Failure of this particular gauge test need not imply failure of every admissible chart.

