# Local laws and the Bessel clock

## Free fall and the two legs

All energy densities here are contractions on a specified worldline. Use \(ds^2=-f dt^2+dr^2/f+r^2 d\Omega^2\), \(s'=1/f\), \(u=t-s, v=t+s\). The future in the trapped strip has decreasing r. Take \(x=r-r_->0\), \(f=-c x^p(1+o(1)), c>0\), with integer \(p\ge1\) for the finite jets below. In the outgoing chart the quotient metric is \(-f du^2-2du\,dr\). Both radial Christoffel symbols with lower indices rr vanish. So x is remaining affine distance on a fixed-u ray, \(x_v=f/2\), and the tangent \(-\partial_x\) has unit absolute Killing pairing. Consequently
\[
 T_{xx}=4T_{vv}|_u/f^2,\quad x^{2p}T_{xx}\to4C/c^2,\qquad
 x^{1-p}\sim (p-1)cv/2\quad(p>1).
\]
The last relation follows by differentiation and integration at large v. The exponent in v of the same affine component is \(2p/(p-1)\). For a smooth positive lapse N the outgoing metric has cross coefficient \(-2N\) and \(\Gamma^r_{rr}=N'/N\). Use \(x=\int_{r_-}^r N\,dr\), effective function \(N^2 f\) and \(c\mapsto cN_-^{2-p}\).

Let \(E=-\xi\cdot U\ne0\) for a radial unit timelike U. Normalization gives \(\dot r=-W=-\sqrt{E^2-f}\), \(f\dot u=E+W, f\dot v=E-W\).

* For \(E<0\), \(\dot u=1/(E-W)\) stays finite and \(f\dot v\to2E\). This is the v-infinite branch from the trapped side.
* For \(E>0\), \(\dot v=1/(E+W)\to1/(2E)\) and u goes to negative infinity. This is the finite-v leg. Future infall from the usual static exterior has this sign.
* A future increasing-r trajectory from a static core has the other root for \(\dot r\). If it actually reaches the same radius with \(E>0\), then \(f\dot v\to2E\). Its limiting stress needs independent data.

Assume **along the first approach** \(T_{vv}\to C, T_{uv}\to0, T_{uu}\) bounded. Multiplying \(\rho=T_{uu}\dot u^2+2T_{uv}\dot u\dot v+T_{vv}\dot v^2\) by \(f^2\) gives limit \(4E^2 C\). The mixed term even tolerates bounded \(T_{uv}\). Proper time remaining is
\[
 t=\Delta\tau=\int_0^x(E^2-f(z))^{-1/2}dz
 =x/|E|-\frac{c x^{p+1}}{2(p+1)|E|^3}+o(x^{p+1}).
\]
Thus
\[
 \boxed{\lim t^{2p}\rho=4C |E|^{2-2p}/c^2}.
\]
For nonzero C this gives the stated equivalent, \(\rho\sim E^2 T_{xx}\), and integrated dose with leading factor divided by \(2p-1\) and power \(1-2p\). At \(p=1\) the coefficient is \(C/\kappa_-^2\) with \(\kappa_-=c/2\). At 3 it is \(4C/(c^2 E^4)\). A Killing rescaling by \(\lambda>0\) takes \((x,v,E,c,C)\) to \((\lambda x,v/\lambda,\lambda E,\lambda^{2-p}c,\lambda^2 C)\) and preserves the scalar coefficient. The tensor limit on a fixed-u ray must also hold along the observer. For a stationary spherical tensor its double-null entries depend only on r. Without this symmetry, pointwise convergence at fixed u need not suffice. A mere relabeling of a null coordinate has no effect on a timelike contraction.

The existence of a smooth extension inside a globally hyperbolic collapse development with Hadamard data implies local regularity at its finite-v points. It gives no uniform bound up to infinite v. The diagram, passage through a core and identification of the two one-sided limits do not follow from the static jet. For example a radial trajectory can asymptote to a double turning point \(f=E^2\) at a local maximum. Even \(f=1-kr^2+\cdots\) and \(E=1\) give infinite proper time to a de Sitter type centre. Also \(T(\xi,\xi)=T_{uu}+2T_{uv}+T_{vv}\) in the double-null chart. It cannot simply be substituted for \(C\). One needs regularity in a specified chart and an appropriate limit. In particular a stationary two-sided state and a collapse in-state generally differ. The conserved-current obstruction excludes simultaneous regularity under its hypotheses without selecting a leg.

## Polyakov comparison

For one 2D conformal scalar with vanishing incoming state function, \(\partial_v=f\partial_r/2\) at fixed u gives
\[
 -\frac{|f|^{1/2}}{12\pi}\partial_v^2|f|^{-1/2}
 =\frac{2ff''-(f')^2}{192\pi},\qquad
 T_{xx}=\frac{2ff''-(f')^2}{48\pi f^2}=\frac{g''}{12\pi g},\qquad f=-g^2 .
\]
These identities are exact for general positive g. The sole inverse-square term requires an additional restriction. Write \(g=\sqrt c\,x^{p/2}h(x)\), with h positive, twice differentiable with bounded derivatives, \(h(0)=1\). Then **exactly**
\[
 T_{xx}=\frac{p(p-2)}{48\pi x^2}
       +\frac{p}{12\pi x}\frac{h'}h+\frac{h''}{12\pi h}.
\]
For the leading scaled limit it suffices to have the corresponding jets of f through derivative two. A bare function equivalent alone cannot be differentiated twice. For \(f=-cx^p(1+d x+\cdots)\) the second term starts with \(pd/(24\pi x)\). Thus at p=2 the result is \(d/(12\pi x)+O(1)\) under the stated stronger smoothness. At p=3 the leading term is \(1/(16\pi x^2)\), proportional to v. In general the power is \(2/(p-1)\) when the coefficient survives. For p=1 the leading term is negative. At a flat zero \(-\exp(-a/x^k)\) the exact answer is
\[
 \frac{a^2 k^2}{48\pi x^{2k+2}}-\frac{ak(k+1)}{24\pi x^{k+2}} .
\]
In this example \(v\sim2x^{k+1}e^{a/x^k}/(ak)\), so the squared boost scales as \(v^2(\log v)^{2(k+1)/k}\), with a **positive** log power. The free-fall leading term for nonzero C is \(4CE^2 e^{2a/(|E|t)^k}\) for this exact profile. Smooth flat functions need not share that particular equivalent.

Adding \(t_v\) adds \(4t_v/f^2\). In the eternal outgoing Unruh sector take \(t_u=\kappa_+^2/(48\pi)\). The opposite leg then has leading coefficient \(\kappa_+^2/(12\pi c^2)\) at order \(x^{-2p}\) for \(p\ge2\), or \((\kappa_+^2-\kappa_-^2)/(48\pi\kappa_-^2)\) at order \(x^{-2}\) for p=1. These are 2D units. The dichotomy concerns specified states and the potential \(ff'/r\) in the 4D monopole. Neither dimension by itself fixes C. In particular an added 2D incoming constant reproduces the strong law and a vanishing 4D limit removes its leading coefficient.

## Exactly soluble focusing model

Take a twist-free null pencil, affine remaining distance x and area proportional to \(R^2\). The expansion term cancels in Raychaudhuri, giving \(R''+Q R=0\), with \(Q=(R_{kk}+\sigma_{ab}\sigma^{ab})/2\) where \(R_{kk}\) denotes Ricci contraction. In spherical Einstein gravity \(Q=4\pi G T_{kk}\) with total source. Impose on the **whole** positive half-line
\[
 Q=q x^{-2p},\quad q=16\pi GC/c^2>0,\quad
 R(\infty)=R_0>0,\quad R'(\infty)=0,\qquad
 v=2/(mc x^m),\quad m=p-1>0 .
\]
The last equality fixes a model clock and its additive constant. Substitute \(z=\sqrt q/(m x^m), R=\sqrt x J(z)\). Then
\[
 R''=\frac{\sqrt x}{x^2}\left[m^2(z^2 J''+zJ')-J/4\right].
\]
The resulting Bessel order is \(\nu=1/(2m)\). The normalized solution is
\[
 R=R_0\Gamma(1+\nu)(2m/\sqrt q)^\nu\sqrt x\,J_\nu(z).
\]
The other independent solution grows linearly at infinity. The regular series has the required derivative limit. As x decreases, z increases from zero, hence the first positive zero gives
\[
 x_*^m=\frac{\sqrt q}{m j_{\nu,1}},\qquad
 \boxed{v_* = \frac{j_{\nu,1}}{2\sqrt{\pi GC}}}.
\]
An explicit c cancels for fixed C, which itself can depend on the geometry. The equation for \(C=0\) has the unique static-start solution \(R=R_0\), hence infinite first-zero time. A negative source need not focus. The orders p=2 and \(p\to\infty\) are controls. The latter is a limit of orders and does not solve the exponential-flat problem.

### Root and ODE certificates

**Independent numerical check.** We bracket the first positive zero by 170 Arb bisections. On \(0<z\le13/4\) the normalized \(J_{\nu+1}\) is positive by retaining four alternating terms. With \(w=z^2/4,\ h=\nu+2\), the lower cubic \(1-w/h+w^2/[2h(h+1)]-w^3/[6h(h+1)(h+2)]\) decreases and is positive at the endpoint. The derivative of \(z^{-\nu}J_\nu\) is negative there by the [Bessel derivative identity](https://dlmf.nist.gov/10.6). The verifier independently checks each printed endpoint by rational alternating sums through terms 64 and 65. At half order the bracket encloses \(\pi\).

We change the ODE scale to \(q=(2m)^2\) and the start to \(X=4\). Volterra iteration from infinity multiplies successive terms by \(-qX^{-2m}/[2mj(2mj+1)]\). Values and differentiated terms alternate with decreasing magnitude there. We charge term 38 and the corresponding derivative bound with index 39. In each **affine** step \(s=1-x/X\), the acceleration is \(-qX^{-2m}(1-s)^{-2p}R\). We convolve the binomial series with R and integrate twice. For \(|s|\le r=1/(4p)\) the first-order matrix has infinity norm at most \(K=1+qX^{-2m}(1-r)^{-2p}\). Cauchy bounds for both components give a degree-88 error below
\[
 (|R|+X|R_x|)e^{rK}8^{-88}
\]
when the relative step is below \(r/8\). Both endpoint signs at \(z_{\rm mid}\pm10^{-36}\) are strict in both precisions. This uses a Bessel seed to **choose** the two affine endpoints. The integration itself calls no Bessel function. Four \(c\)'s from \(10^{-24}\) to \(10^{24}\) test conversion back to time. No claim of 36-digit knowledge of a physical lifetime follows.


## Dependence on the initial conditions

A static background with \(R=r_-+x\) has \(R''=0\). It cannot satisfy the projected equation with this uncompensated source. Even a persistent leading jet by itself gives no exact first time. At p=2, writing \(s=\sqrt q/x\), a finite start with zero derivative at \(s_0>0\) gives \(R/R_0=[s_0\cos(s-s_0)+\sin(s-s_0)]/s\). The first zero is \(s_0+\pi-\arctan s_0\), so the elapsed phase is \(\pi-\arctan s_0\). This differs even with the same power-law source. Subleading corrections to the peeling clock also matter.

For p=1, trial powers obey \(d(d-1)+q=0\). At \(q>1/4\) log oscillations give finite zeros, for example \(\sqrt x\sin\log x\) at \(q=5/4\). The half-line static data do not apply. For p=3 the first Born zero overestimates \(x_*\) by \((4j^2/20)^{1/4}-1\simeq11.52\%\). The \(1024h^4\le A\) criterion follows from \(Q\ge16/h^2\) on \([h,2h]\) and Sturm comparison. It is sufficient even with other asymptotic data. A caustic is not by itself a curvature singularity.
