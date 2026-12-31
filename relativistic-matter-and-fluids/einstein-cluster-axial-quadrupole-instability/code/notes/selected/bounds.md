# Explicit sufficient conditions for the packet estimate

**Analytical proposal, supplementary only.** The arguments in this directory are conditional and await specialist review. They are outside the evidence for the simulated single band. The lettered tags refer to the equations local to these notes.

This is a deliberately conservative bound for [the sequence note, §§5–10](sequence.md). The constants are upper estimates from the continuum equations in the norm specified below. They do not use fitted rates. The static existence and local regularity inputs are the construction in §§1–4 of that note. The sufficient conditions on a given star are spelled out separately, so that a result on an eventual tail cannot be read as a width-only criterion for an arbitrary star.

## 1. Statement

Use $G=c=1$, the mass and radius units of [the cold problem](../operator.md), and time normalized at infinity. Use the actual smooth metric's proper distance $x$, $y=xn$, canonical Cartesian spatial covector $P$, and the Euclidean norm of the six components of the phase tangent in $(y,P)$. The metric norm in (S9) uses all Cartesian tensor entries with ordinary sums of squares in $dy$. The particle measure is $dN=f\,dy\,dP$. The number of each label is fixed. Write $\|\cdot\|_j$ for this (S9) norm on star $j$ and $\mathscr Z,\mathscr Q$ for the two outputs in (S14) and its surrounding discussion, using $dx\,d\omega$ and the unit sphere fiber norm on $3\le r\le4$.

One explicit set of constants is
\[
 C_{\rm energy}=10^{32},\qquad C_{\rm packet}=10^{600},\qquad
 c_1=(8\cdot10^{32})^{-1},\qquad \sigma_{\rm dbl}=\exp(-10^{36}).
\]
Here $C_{\rm energy}$ is the exponent in Gronwall's inequality. $C_{\rm packet}$ is a separate prefactor. The large overestimates allow a direct component proof without optimizing a symmetrizer. [budget.py](budget.py) checks the outer arithmetic with integers and rationals, using the coefficient estimates below as inputs.

For each smooth star in §2 below **with those background bounds**, of width $0<\sigma\le \sigma_{\rm dbl}$, there are smooth constrained data $U$ supported initially on $3<r<4$, in the odd degree-two Hamiltonian class, zero initial exterior field and unit (S9) norm. With the actual local frozen rate $\lambda$ defined below,
\[
 \|e^{-\lambda t}S(t)U-U\|_j\le
 C_{\rm packet}\,e^{C_{\rm energy}t}\sigma^{1/4},\qquad t\ge0.              \tag{Q1}
\]
For $0\le t\le c_1\log(1/\sigma)$ each of $O=I,\mathscr Z,\mathscr Q$ satisfies
\[
  \|OS(t)U\|\ \ge\ 0.9\,e^{\lambda t}\|OU\|,\qquad
  \|OU\|\ge 10^{-470}.                                                 \tag{Q2}
\]
The end time is then at least $1250$. At the upper edge $\lambda\ge0.0035$, and at $t=300$ the factor exceeds two. At $11/3$ the weaker $\lambda\ge0.0017$ works at $t=600$. The conditions below and proof cover both packet centers. In particular these are ratios to the initial output of the *same* data.

For the diagonal construction, choose a seed sequence tending to zero, interior cutoffs exhausting $(1,5)$ and tolerances tending to zero as in the sequence note §4. For each fixed target decrease the allowed widths far enough for the fixed point, support localization and pressure bounds in that section. Take a sequence of such widths tending to zero. For every sufficiently large index $j$ the additional tests in §2 and the numerical width bound hold. For each such $j$ there exist data as above and rates $\lambda_j\to\Lambda(r_*)$ for which (Q1) and (Q2) hold at all the indicated times. In particular $\Lambda(r_*)=\Lambda_c$ when the packet is centered at its maximizer. For any fixed $0<\lambda'<\Lambda(r_*)$ the rate in the *lower bound* can be replaced by $\lambda'$ after discarding finitely many more indices. The convergence of $\lambda_j$ alone does not permit replacing the rescaling in (Q1) by its limit on the growing window.

The static construction supplies no numerical onset index, uniqueness of the fixed point, or continuity of the selection. The numerical width bound alone does not guarantee that an independently constructed gas satisfies §2. One may discard preliminary indices, or decrease width ceilings and select a fixed point in each successive band as in the sequence note §10. All conclusions quantify over the resulting sequence or selection. At each fixed width the estimate on the rescaled error eventually loses its force. There is no inference here of a positive spectral value at that width. The sufficient width has $\log_{10}\sigma_{\rm dbl}\simeq-4.34\cdot10^{35}$. It gives no prediction at $0.03,0.01,0.003,0.001$.

## 2. Numerical hypotheses and eventual validity

Use the two-component stationary construction, including the seed. Let $p=n\cdot P$, $L=|y\times P|$, $e=\sqrt{1+\gamma^{ij}P_iP_j}$, $\beta=p/e$, $z=\log r$, $u=m/r$, $d=m_r$, $\Pi=4\pi r^2p_{\rm rad}$, $k=\sqrt{1-2u}$ and $w=(u+\Pi)/(1-2u)$. The letters $Y$ and $X=n\cdot Y^y$ denote the full tangent and its radial position component. Require the following bounds.

* Globally $u\le1/5$, $1/2\le\alpha\le1$, $0\le d\le1$, $0\le\Pi\le1/10$, $|\Pi_z|\le1$. The matter is in $1/10\le x\le10$ with $e\le2$, $|p|\le1/4$. The spatial number density $\int f\,dP$ is at most 10. Each Cartesian first and second spatial derivative of $\alpha,\gamma,\gamma^{-1},g,g^{-1}$ is bounded respectively by $10^3,10^6$.
* On $3\le r\le4$ require $10^{-5}\le\rho=d/(4\pi r^2)\le1$, $\Pi+|\Pi_z|\le\epsilon$ with $\epsilon=\sigma^{1/4}$. Set $L_c=\sqrt{\ell(z)}$ for the true squared circular angular momentum in (S5), and $z_0=\ell^{-1}(L^2)$ where occupied. Require
\[
 |p|+|z-z_0|+|L-L_c|\le10^4\sigma,\quad
 1/10\le L_c\le10,\quad 10^{-6}\le\ell_z\le10^6 .
\]
  For the coefficient $B_f=A_0/\ell_z$ of (S5) require $10^{-15}\le B_f\le10^{10}$ and $|\partial_z B_f|\le1/\sigma$. Bounds on functions of $z_0$ apply also at the occupied orbit centers just outside the test annulus.
* Fix $r_*=11/3$ or the [cold maximizing radius](../../cold/edge.py) in $[3.94,3.96]$, with $x_*=x(r_*)$. Require $|d(x)-d(x_*)|\le\epsilon$ on $|x-x_*|\le\eta=\sqrt\sigma$. Freeze the quantities
\[
 \widehat w=\frac{u_*}{1-2u_*},\qquad
 \widehat e=(1-\widehat w)^{-1/2},\qquad
 \widehat\Omega=\alpha_*\sqrt{\widehat w}/r_*,\qquad
 \widehat A=\alpha_*/\widehat e,\quad
 b_*=1-6u_*+d_*/u_*+2d_*,\quad c_*=1-6u_*+d_*/u_*-d_*\widehat w/2 .
\]
  Take the positive root of $(s^2+b_*-1)(s^2+c_*-1)+4s^2=0$, $\lambda=s\widehat\Omega$. Require $0.1\le\widehat w\le0.25$, $0.01\le s\le0.1$, $0.05\le b_*-1\le0.3$, $c_*<1$ and $\lambda\ge0.0035$ at the maximizer or $\lambda\ge0.0017$ at $11/3$.

Here is why these tests are eventual on the sequence specified in §1. The seed occupies $0.99/8<r<5/8$ with mass and density tending to zero. The remaining support is in $3/4<r<6$. The bounds on $u,d,\Pi,\Pi_z,\alpha$ follow from (S2), the fixed point accuracy, support and pressure limits of the sequence note §4 and the cold lapse floor $3/5$. Moment localization at the circular graph and the seed estimates give $e\le2$, $|p|\le1/4$. Since $r/x\in[\sqrt{3/5},1]$ and $r\ge0.99/8$ on the matter, $\int f\,dP\le \rho\sqrt{\det\gamma}\le10$. The Cartesian derivative bounds follow from $\gamma=nn^T+(r/x)^2(I-nn^T)$ and its inverse, $r_x=k,\ r_{xx}=(u-d)/r,\ \alpha_x=\alpha kw/r$ and
\[
 w_z=(1+2\Pi)(d-u)/(1-2u)^2+\Pi_z/(1-2u).
\]
In particular $|w|\le1/2$, $|w_z|\le6$, $|\partial_i n_j|\le1/x$, $|\partial_{ik} n_j|\le6/x^2$, and the inner core has constant coefficients. For the tangential metric factors $|(r/x)^{\pm2}{}'|\le 10/x$ and the corresponding second derivatives cost at most $100/x^2$ by these formulas. For $g^{tt}$ use $|(\log\alpha)_x|\le1/(2r)$ and $|(\log\alpha)_{xx}|\le8/r^2$.

On a fixed buffer $2.9\le r\le4.1$ the target cutoffs are eventually one. Substitution of the cold profile in (S3) gives $0.1<u<0.14$, $0.07<d<0.15$, $1<\ell_0<6$, $0.5<\ell_{0,z}<12$ in the limit. The strict bounds persist with slightly enlarged endpoints for the actual profiles by $C^1$ convergence of $\ell$. Thus $C(s,y)\ell_z$ in the localized integral (S4) is eventually greater than $10^{-3}$ there, using $C(s,y)=e^{2s}/[(e^{2s}+\ell(s))(e^{2s}+\ell(y))]$. Global localization puts all contributing centers inside the buffer. This yields $|z-z_0|\le 50\sigma$ and $|p|\le4\sigma$ from the cutoff, and the bound on $L-L_c$ by the mean value theorem. The pressure derivative is $O(\sigma)$ there. The bounds on $B_f$ follow from (S3)–(S5), $\pi e^{-2}\le I_\chi\le2\pi$, and the interior boundedness of $\ell_{zz}$ proved in the sequence note §4. The local Lipschitz bound on $d$ there implies the required oscillation since $\eta=\epsilon^2$. No numerical value of that Lipschitz bound is used in the conditional estimate. The frozen tests are strict in the limit by the cold determinant and rates, hence hold eventually by continuity.

## 3. An explicit Gronwall exponent in (S9)

Use the reduced metric notation of [Framework §§1–2](../operator.md). In this odd sector $H=b$ has zero trace. Let $V^0=H_t/\alpha$, $W_i^0=\partial_i H$. The Cartesian mass-shell weight in (F2) is
\[
 W_{\mu\nu}^{\rm part}=p_\mu p_\nu/(e\sqrt{\det\gamma}),\quad
 p_\mu=(-\alpha e,P),\qquad
 M(a)=16\pi\int a\, W^{\rm part} X f\,dP .
\]
This is (S10) since $dP=\sqrt{\det\gamma}\,d^3p_{\rm orth}$. In this section abbreviate the weight by $U_p$. Let $\mathfrak D$ denote the full material derivative on Cartesian phase components. Put $c=(1-\beta^2)^{-1}$ and set
\[
 V=V^0+M(\beta c),\qquad W_i=W_i^0-n_i M(c).
\]
Use the enlarged norm $\mathcal N$ given by the square root of the sum of $\|H\|_2^2,\|V\|_2^2,\int\gamma^{ij} W_j\overline W_i\,dy,\|Y\|_{L^2(dN)}^2$. The following bounds use $\mathcal N_0=\|(H,V^0,Y)\|_j$.

### Component estimates

Here are details to make the large integer allowances reproducible. Coefficient bounds in this paragraph apply to a single component. For operator estimates below the sums over components are included.

1. For a spatial function the map into particle $L^2$ costs $\sqrt{10}<4$. A momentum integral of a scalar with bounded multiplier costs at most 4 times its supremum multiplier norm from particle to spatial $L^2$. This is Cauchy–Schwarz at fixed $y$. For a spatial tensor flux with up to three free Cartesian indices in total degree two, each Cartesian component has orbital spherical degrees at most five, by coupling at most three vector indices to degree two. Thus the spatial divergence of a flux tangential in the derivative index costs at most $10^3$ on the support. Indeed differentiating $n_iF_i=0$ radially removes the normal derivative, and the sphere gradient costs $\sqrt{5\cdot6}$ with $1/x\le10$. The same bounds apply to individual tangential derivatives. They hold also in angular $L^2$ at fixed $x$. To pass to a pointwise angular bound for any such finite expansion one can multiply the angular $L^2$ bound by 10 by the sphere addition formula.

2. The eigenvalues of $\gamma$ lie in $[1/2,1]$, $\sqrt{\det\gamma}=(r/x)^2\ge1/2$, and $|P|\le2$. Each first and second phase derivative of $e$ costs at most $10^5,10^{11}$ respectively. For instance differentiate $e^2=1+\gamma^{ij}P_iP_j$, with $e\ge1$ and at most nine summands. The corresponding bounds for $\mathcal H_0=\alpha e$ are $10^6,10^{12}$. For $\beta$ the first derivative costs $10^6$. For $a=1,c,\beta c,\beta^2 c$ we have $|a|\le2$, $|U_p|\le8$, and $|\partial_{y,P}(aU_p)|\le10^{10}$ per component. This follows by the product rule using $\sqrt{\det\gamma}=(r/x)^2$ and $|\beta|\le1/4$. Thus $\|M(a)\|_2\le10^5\|Y\|_{L^2(dN)}$, including the 16 tensor entries. The inequalities in both directions between $\mathcal N$ and $\mathcal N_0$ cost at most $10^6$.

3. The variation of $U_p$ is computed at fixed $P$. The odd spatial volume variation vanishes and $\delta p^t$ includes the change in $p_t$. In the general expression $p_\mu p_\nu/(\sqrt{-g}\,p^t)$ use $p^t=e/\alpha\ge1$, $|\delta p_t|=|\delta\mathcal H|$, $\delta g^{-1}=-g^{-1} b g^{-1}$, and $\delta p^t=(\delta g^{t\mu})p_\mu+g^{tt}\delta p_t$. These give $|\delta_g U_p|\le10^6 |H|$ per entry. For the Hamiltonian variation use $-\alpha H_{\mu\nu}p^\mu p^\nu/(2e)$, $p^t\le4$, $|\gamma^{ij}P_j|\le4$. Its coefficients and their first phase derivatives are at most $10^{10}$ per entry by item 2 and the first metric derivative bounds. Consequently
\[
 \|\mathfrak D Y\|_{L^2(dN)}\le10^{15}\mathcal N_0
\]
for the homogeneous equation, by the six by six Hessian bound and spatial evaluation. This inequality bounds the right side of the material equation, leaving the measure-preserving transport on the left.

4. In Cartesian components the decomposition of (F2) is
\[
 \begin{split}
 \delta T&=-\partial_i(n_i M(1))/(16\pi)+T_0,\\
 T_0&=\int ((d_{y,P}U_p)Y+\delta_g U_p)f\,dP
          -\partial_i\int U_p(Y^{y_i}-n_iX)f\,dP .
 \end{split}
\]
Items 1–3 give $\|T_0\|_2\le10^{15}\mathcal N_0$. With $v^i=\partial_{P_i}\mathcal H_0$ one has $v^i n_i=\alpha\beta$. Applying full transport to the tested moment gives
\[
 \partial_t M(a)=-\partial_i[\alpha n_i M(\beta a)]+R_a ,
\]
\[
 R_a/(16\pi)=\int\left[X\,\mathfrak D(aU_p)+aU_p\,\mathfrak D X\right]f\,dP
       -\partial_i\int(v^i-\alpha\beta n_i)aU_p X f\,dP .
\]
Here $a=c$ or $\beta c$. The first multiplier derivative is bounded componentwise by $6\cdot10^{16}$ by item 2. In $\mathfrak D X$ the derivative of $n$ costs at most $10^3$ against $Y$ since $|v|\le4$. Use item 3 for the rest and item 1 for the tangential divergence. This gives $\|R_a\|_2\le10^{22}\mathcal N_0$. An added material residual of particle norm $b_p$ costs at most $10^5 b_p$ in each moment equation. No derivative of the concentrating density occurs in these bounds.

5. For the lower order geometric term $\mathcal R$ in the framework, $\|\mathcal R\|_2\le10^{22}\mathcal N_0$. To see the coefficient count, the Christoffel formula gives $|\Gamma|\le10^5,\ |\partial\Gamma|\le10^9$ per entry, using four choices of the contracted index, and hence $|\mathrm{Ric}|\le10^{12}$, $|R|\le10^{14}$. In the displayed formula for $Q^\ell_{\mu\nu}$ in the framework each covariant derivative costs at most $|\partial H|+8\cdot10^5|H|$. The resulting component bound is $10^8(|\partial H|+|H|)$. Its ordinary derivative, omitting second derivatives of $H$, costs $10^{13}(|\partial H|+|H|)$ by the product rule. Each covariant derivative then costs at most $10^{15}(|\partial H|+|H|)$ including the connection contractions. This gives at most $10^{16}$ for the two contracted derivatives in $S$. The same bounds apply to $c_\nu=\nabla^\mu H_{\mu\nu}$ and $\nabla c$ with its contractions (at most 16 terms for $c$). Scalar trace rows vanish in this odd degree. The second derivatives cancel exactly as in the framework, leaving the divergence coefficient derivative bounded by $10^3$ per entry as well. Here $\partial H$ includes $H_t=\alpha V^0$. Summing all entries gives the stated allowance.

### Evolution and forcing

With these definitions the exact enlarged equations include
\[
 \begin{aligned}
 H_t&=\alpha(V-M(\beta c)),\\
 (W_i)_t&=\partial_i(\alpha V)-(\delta_{ik}-n_i n_k)\partial_k(\alpha M(\beta c))
           +(2/x)n_i\alpha M(\beta c)-n_i R_c,\\
 V_t&=\alpha\partial_i(\gamma^{ij}W_j)+\alpha(16\pi T_0-2\mathcal R)
           -(\partial_x\alpha) M(\beta^2 c)+R_{\beta c}.
 \end{aligned}
\]
The term in $V_t$ uses $c-1=\beta^2 c$, including the derivative of the volume factor through the Cartesian divergence. The radial derivatives of the kinetic unknowns have canceled. The principal metric block is the skew-adjoint pair of Lemma 2 in the framework. The particle component is pullback of six scalar components under a measure-preserving flow and is unitary. Both commute with projection. The five estimates above and $\mathcal N_0\le10^6\mathcal N$ bound the remaining operator by $10^{31}$ in $\mathcal N$. Compatibility of $W$ propagates by the moment equation. The proof by Duhamel iteration in the framework thus applies with exponent $10^{31}$.

In particular, if $b_w$ is the spatial $L^2$ residual of the wave equation with principal part $\alpha^{-2}H_{tt}-\partial_i(\gamma^{ij}\partial_j H)$, the difference between an exact solution and a trial history with its true metric velocity satisfies
\[
 \mathcal N_{0,\mathrm{diff}}(t)\le 10^{20}
 \left[e^{10^{31}t}\mathcal N_{0,\mathrm{diff}}(0)
 +\int_0^t e^{10^{31}(t-s)}(b_w(s)+b_p(s))\,ds\right].                    \tag{Q3}
\]
This includes both norm conversions and the residual moments. At each fixed width the gauge and Hamiltonian constraints propagate as in the sequence note §5. In particular (F2) and the weak geodesic test still hold with the invariant full measure, and the axial gauge wave has smooth bounded potential for that fixed star. Energy uniqueness with an added squared field norm suffices even without a sign on this potential.

## 4. Packet prefactor

Here are choices and bounds for the packet in (S12). Details matter because an explicit exponential coefficient alone would give only a necessary time-window condition. Throughout this section assume $\sigma\le \sigma_{\rm dbl}$, so for example $\epsilon<10^{-10000}$. Use $|T|_{\rm Frob}=1$, trace free and symmetric, in the angular columns $D,E$ of the framework. Let $\varphi$ be the unit $L^2$ normalization of $\exp[-1/(1-s^2)]$ on $|s|<1$, extended by zero. Its derivatives through order two are bounded by $10^5$, by $t^m e^{-t}\le m!$ and the unnormalized lower bound $e^{-4/3}$ on $[-1/2,1/2]$. Use nested smooth cutoffs within $|x-x_*|<0.03$, with successive supports separated by $10^{-3}$, through second derivative bounded by $10^{20}$. For example integrate and normalize that same bump rescaled to a transition of length $10^{-3}$. Its unit-integral rescaling also supplies the radial bump for the constraint correction. All these supports fit since $k\le1$ and the center is at most $3.96$ in areal radius. Phase cutoffs can be constant one near the occupied patch and avoid $L=0$.

Put $\varphi_\eta=\eta^{-1/2}\varphi((x-x_*)/\eta)$ and
\[
 X=\varphi_\eta[2sD+(s^2+b_*-1)E],\quad
 P_0=\widehat A^{-1}(\lambda+\widehat\Omega J)X,\quad
 Z=(\lambda+\widehat\Omega J)^{-1}B_* X .
\]
Here $P_0$ denotes a radial momentum shift, and $B_*=\mathcal H_{0,Lx}$ at $x_*,p=0,L=L_c(x_*)$. Use the actual Hamiltonian generator
\[
 G=\vartheta(x)\int_{x_{\rm left}}^x\big((L_c)_x Z-P_0\big)(y)\,dy
            +pX+(L-L_c)Z
\]
with $\vartheta$ one on the packet. Write $Y=X_G$ and $Y_0$ for the leading shift with radial parts $X,P_0$ and angular part $Z X_L$. For pointwise estimates set
\[
 E_0(x)=\epsilon^{-1}{\bf1}_{|x-x_*|\le\eta}
                         +\epsilon{\bf1}_{|x-x_*|\le0.03}.
\]
It has $L^1(dx)$ norm at most $3\epsilon$, and spatial and particle $L^2$ norms at most $10^4$, by $x\le10$ and the number density bound.

### 4.1 Particle estimates

The following pointwise budgets apply on the occupied patch, including the angular components in the embedded $(n,\pi)$ description, $\pi=p_A^\sharp$, or in Cartesian coordinates. A bound for angular derivatives refers to the first derivatives along rotations of the frame.

* The leading $X,P_0,Z$ and their first two $x$ derivatives of order $m=0,1,2$ cost at most $10^{20}\eta^{-m}\epsilon^{-1}{\bf1}_{|x-x_*|\le\eta}$ including two frame derivatives. Indeed $\widehat A^{-1}\le4$, $\|(\lambda+\widehat\Omega J)^{-1}\|\le1/\lambda<10^3$, and $|B_*|\le10^6$ by differentiating $\mathcal H_L=\alpha L/(er^2)$. Frame rotations of $D,E$ up to order two cost at most 4. Also $|(L_c)_x|\le10^7$ by §2.
* The integral term of $G$ and its first two angular derivatives are bounded by $10^{30}\epsilon$. In proper spherical canonical variables
\[
 Y^p=P_0-pX_x-(L-L_c)Z_x
       -\vartheta'\int_{x_{\rm left}}^x[(L_c)_x Z-P_0]\,dy .
\]
  The angular difference from $Z X_L$ is the angular Hamiltonian field of the integral term plus $pX_X^{\rm ang}+(L-L_c)X_Z^{\rm ang}$, with angular derivatives of $X,Z$ at fixed $x,p,L$. For a scalar angular function the horizontal derivatives use the two rotations of $n$ towards $l,n\times l$, and the vertical derivatives are $\partial_L$ and $L^{-1}\partial_\theta$. Replacing a covariant momentum shift by the embedded shift adds the normal term $-(\pi\cdot\delta n)n$. Here $1/L\le20$ and $L\le11$. Conversion between the embedded variables and Cartesian variables uses $y=xn,\ P=pn+\pi/x,\ \pi=x(P-pn)$, with first derivatives bounded by $10^5$ per entry on the patch. It follows that
\[
 |Y|\le10^{80}E_0,\qquad
 |Y-Y_0|\le10^{80}\left[\epsilon{\bf1}_{|x-x_*|\le0.03}
                         +(\sigma/\eta)E_0\right]                              \tag{Q4}
\]
  also after a frame rotation derivative. In particular $X$ is exactly the radial displacement.
* In embedded variables the radial material derivative at fixed $L$ and frame is $(\alpha p/e)\partial_x-\mathcal H_{0,x}\partial_p$. Its two coefficients are bounded by $10^{15}\sigma$, using the exact circular cancellation at $p=0,L=L_c$ and
\[
 \mathcal H_{0,x}=\mathcal H_0(k/r)
             [w-L^2/(r^2(1+p^2)+L^2)] .
\]
  Differentiating the preceding formulas for $Y$ once bounds $|\partial_xY|+|\partial_p Y|$ by $10^{100}[(1+\eta^{-1}+\sigma\eta^{-2})E_0+\epsilon {\bf1}_{|x-x_*|\le0.03}]$. In particular differentiating the radial momentum expression uses only $(L_c)_x$, since the integrated correction canceled that term before differentiation. The product with the two radial coefficients therefore costs at most $10^{120}\epsilon E_0$ since $\sigma/\eta=\epsilon^2$.
* On the packet the coefficients of the free tangent and angular transport differ from those of the frozen circular equations by at most $10^{50}\epsilon$ per component in embedded variables. For explicit control, the background vector field there has rows
\[
 \alpha p/e,\quad -\mathcal H_{0,x},\quad
 \alpha\pi/(e r^2),\quad -\alpha L^2 n/(e r^2)
\]
  in the order $x,p,n,\pi$. Differentiate these once at fixed ambient phase coordinates for the tangent matrix, taking $L^2=\pi\cdot\pi$, $r_x=k,\ k_x=(u-d)/r$, $\alpha_x=\alpha kw/r$ and $w_x=kw_z/r$ from §2. To see the size of the Lipschitz bound, take independent inputs $r,\alpha,u,d,\Pi,\Pi_z,p,n,\pi$ on $3\le r\le4$, $0\le u\le1/5$, $|\pi|\le11$ and the ranges in §2. Each of $e,1/e,k,1/k,1/r$ and its first two input derivatives costs at most $10^4$ by direct differentiation. Each of $w,w_z$ and its first derivatives costs at most $10^3$. For example in differentiating $1/e$ in $x$ one can use $(1/e)_x=L^2 k/(e^3r^3)$, bounded with its first input derivatives by $10^6$. The other needed derivatives are $(1/e)_p=-p/e^3$, $(1/e)_{\pi_i}=-\pi_i/(e^3r^2)$. With these replacements the four differentiated rows and one further input derivative have fewer than $10^4$ terms, each bounded by $10^{30}$ by the product rule (undifferentiated $r^{-1},k,e^{-1},\alpha$ are at most one). This also bounds the phase speed $\alpha L/(e r^2)$ and its first derivatives away from $L=0$. Vary $r,\alpha,u$ by at most $10^3\eta$, $d,\Pi,\Pi_z$ by at most $\epsilon$ each, and $p,\pi$ at fixed frame by at most $10^8\epsilon$ from the frozen values. The last bound follows from $L_c=r\sqrt{w/(1-w)}$ and §2. This gives the stated allowance with room for summing the input derivatives.

### 4.2 Metric and kinetic residuals

Use Cartesian metric components and a radial primitive along each ray. At time dependence $e^{\lambda t}$ the reduced equation after multiplying by the sign giving $+H''$ is
\[
 H''-16\pi F'+B_1H'+B_0H+B_2Y=0,\qquad F=M(1)/(16\pi).
\]
Here $B_1,B_0$ are the lower metric rows and $B_2$ contains the regular particle stress and volume terms. In particular the radial principal divergence is $H''+2H'/x+r^{-2}\Delta_{\mathbb S^2}H$ and the moment divergence is $F'+2F/x$. At each $x$ the pointwise angular costs of $B_i$ are at most $10^{40}$ times the supremum of the input over angles and occupied momenta. This uses exactly items 1–5 of §3 with $|\lambda|\le1$, the momentum integral bounded by 10 times a supremum, and angular derivatives of degree at most five bounded by the sphere eigenvalues and addition formula. For $F$ alone $10^4$ suffices. No radial derivative of the particle profile enters $B_2$.

Let $I_1,I_2$ be primitives cut off outside successively larger patches as in Lemma 12 of the framework. Define
\[
 D_1=-I_1(16\pi B_1F+B_2Y),\quad
 H=I_2(16\pi F+D_1),\qquad H_t=\lambda H .
\]
To track the errors, $16\pi B_1F+B_2Y$ costs at most $10^{130} E_0$ by (Q4). For $If$ on a patch the primitive is bounded by the integral of the angular supremum of $|f|$, and both $(If)'-f$ and its first derivative by $10^{20}$ times that integral since cutoff derivatives only occur outside the support. Thus $|D_1|\le10^{132}\epsilon$, $|D_1'+16\pi B_1F+B_2Y|\le10^{152}\epsilon$. The second primitive and its derivative errors give
\[
 |H|+|H_t|+|H'-16\pi F|\le10^{180}\epsilon,\qquad
 b_w(0)\le10^{250}\epsilon .
\]
For the last estimate differentiate the second primitive once more. The terms $16\pi F',16\pi B_1F,B_2Y$ cancel, leaving only cutoff errors, $B_1(H'-16\pi F)$ and $B_0 H$. The support and finite angular norms are included in the allowance.

In the metric forcing, the terms with undifferentiated or angularly differentiated $H$ and the derivative error just estimated have particle norm at most $10^{220}\epsilon$ by item 3 of §3 and the frame conversions in §4.1. Only the radial force retains $\alpha e\,16\pi F(K,K)/2$ with $K=p^\sharp/e$ (trace reversal is the identity here). To freeze it, write $F=\int e K_\mu K_\nu X f\,d^3p_{\rm orth}$. The momentum direction is uniform and $\int ef\,d^3p_{\rm orth}=\rho$. On the packet replace $K$, the force prefactor and $\rho$ by their circular values at the center, with error at most $10^{50}\epsilon$ per coefficient. This follows by the same input variation as §4.1 using $K=(1/\alpha,\ p n/e+\text{tangential part})$ in the spatial orthonormal frame, with tangential magnitude $L/(re)$, and $\rho=d/(4\pi r^2)$. The changes between coordinate and orthonormal frame cancel in the contraction at the same point. Multiplying by the bound on $X$ and integrating costs at most $10^{100}\epsilon$ in particle norm.

For clarity, the leading angular shift $Z X_L$ obeys the phase equation because $[\omega X_L,Z X_L]=\omega(JZ)X_L$ for $\omega=\mathcal H_{0,L}$ and $X_L\omega=0$. The source is $(\omega_x X+\omega_p P_0)X_L$. Freezing $\omega_x$ at its true center value $B_*$ and $\omega_p$ at zero costs the errors already bounded in §4.1. The frozen radial equation uses
$\widehat A\mathcal H_{xx}=\widehat\Omega^2(1-6u_*+d_*/u_*)$ in the zero-pressure coefficients. The feedback calculation of Lemma 6 supplies the stiffness corrections $+2d_*,-d_*\widehat w/2$. Consequently $X,P_0,Z$ cancel the frozen equations exactly. Combining §4.1 with the metric errors gives
\[
 b_p(0)\le10^{300}\epsilon .
\]
In this combination the free coefficient errors multiply at most $10^{80}E_0$, the free matrix multiplying (Q4) costs at most $10^{40}$, and the conversion back to Cartesian tangents costs at most $10^7$. Under a coordinate change the residual of a tangent equation transforms by the first derivative of the change, since the connection terms from differentiating that derivative cancel on the two sides. Both residuals at $t$ acquire the factor $e^{\lambda t}$.

### 4.3 Constraints and normalization

The ADM correction in Lemma 12 of the framework applies also to the smooth momentum distribution. In that formula
\[
 j_A^X=\int p_A X f\,d^3p_{\rm orth}=-F_{tA}/\alpha,\qquad
 F_{xA}=\int p\,p_A X f\,d^3p_{\rm orth}/e=0 .
\]
The second equality to zero uses that $X$ is independent of $p$ and each background is even in $p$. The undifferentiated remainder $j_A^{\rm lo}$ in the momentum constraint is the angular divergence of the angular flux and the angular covector shift. Its angular $L^2$ norm costs at most $10^{110}E_0$ by (Q4), bounded density, the sphere divergence estimate and the first coordinate conversion. Thus its radial $L^1$ norm is at most $10^{112}\epsilon$. In proper spherical components
\[
 \|K^s_{AB}\|_2+\|K^s_{xA}+8\pi j_A^X\|_2\le10^{210}\epsilon .
\]
This follows from the primitive estimates since the leading term in $K^s_{xA}$ is $16\pi F_{tA}/(2\alpha)$. For these conversions each derivative of the angular coordinate basis is taken covariantly on the unit sphere, so the factors are just $x$, $1/x$, $r$, $1/r$ and bounded first derivatives, with no polar denominators. The displayed $10^{30}$ margin over the primitive bound covers these factors, $\alpha^{-1}\le2$ and angular derivatives.

Add the unit-integral bump correction to $K^s_{AB}$ and the radial primitive correction to $K^s_{xA}$ exactly as in Lemma 12, then solve for the spatial velocities and impose the harmonic gauge condition on the time-angular velocity. The gauge derivative term is small by $F_{xA}=0$. Each of these four operations costs at most $10^{30}$ in the indicated estimates. The bump and sphere divergence inverse cost at most $10^{20}\cdot10^3$, the radial integral costs its $L^1$ input, and both velocity operations involve only bounded first metric jets, the angular derivative and the lapse or its inverse. No derivative of the newly assigned velocities occurs. This gives a corrected datum $U_0$ with
\[
 \|U_0-\widetilde U(0)\|_j\le10^{400}\epsilon,\qquad
 10^{-6}\le\|U_0\|_j\le10^{450},
\]
where $\widetilde U$ is the exponential trial history. The upper bound follows from (Q4), $H'=16\pi F+$ error, and the correction. For the lower bound use the unchanged radial $X$, $r^2\int f\,d^3p_{\rm orth}\ge9\cdot10^{-5}/2$ and the orthogonal columns $D,E$ with squared norms $4\pi/10$ each in $d\omega\,d\theta/(2\pi)$ from the angular projector in the algebra record.

Apply (Q3) at these initial errors, subtract the initial correction once more when comparing to $e^{\lambda t}U_0$, and normalize by $\|U_0\|_j$. The bound for the relative error is at most $10^{450}(1+t)e^{10^{31}t}\epsilon$. Since $1+t\le e^t$ this proves (Q1).

## 5. Output norms and the doubling condition

For the unnormalized datum the two leading output terms are
\[
 \begin{split}
 \mathscr Z_A(U_0)&=-16\pi\alpha_*\rho_*\sqrt{\widehat w}\,
                              \langle l_A X\rangle/r_*+\mathrm{err}_1,\\
 \mathscr Q_A(U_0)&=\rho_*r_*\sqrt{\widehat w}\,
                              \langle l_A P_0\rangle/\widehat e+\mathrm{err}_2 .
 \end{split}
\]
Both errors have annular $L^2$ norm at most $10^{440}\epsilon$. Indeed the first formula uses the radial metric primitive, the small velocity and metric, and the same frozen moment estimate from §4.2. In the second use the pushforward rule directly. The radial test derivative vanishes by $F_{xA}=0$, the radial momentum derivative of $p p_A/e$ is $(1-p^2/e^2)p_A/e$, and other particle terms and angular fluxes carry $p$. Thus the remaining costs consist of the small factor $10^4\sigma$ against (Q4), the error in replacing $Y^p$ by $P_0$, the metric error and the same freezing errors. The largest initial correction bound $10^{400}\epsilon$ times $10^{40}$ covers the coordinate, moment and annular norms. The $D$ coefficients of the two particle columns divided by $\varphi_\eta$ are $2s\ge0.02$ and $(\widehat\Omega/\widehat A)(s^2-b_*+1)$ of magnitude above $10^{-3}$. Now $\langle l D\rangle=(Tn\times n)/2$ has squared sphere norm $\pi/5$ and $\langle l E\rangle=0$. The frozen coefficient bounds of §2 give both leading norms above $10^{-10}$. After the errors and normalization each initial output norm is at least $10^{-470}$.

To propagate this comparison one needs an operator bound on *all* Hamiltonian errors. For a smooth Hamiltonian tangent $Y$ the canonical phase change is $\delta f=-df[Y]$ by Liouville divergence. At fixed spatial position in the annulus, write $f=\sigma^{-2}B_f(z_0)\chi(S)$ as in (S5), $a=L^2$. The numerical assumptions of §2 imply
\[
 |\partial_{y,P} S|\le10^{30}/\sigma,\qquad
 |\partial_{y,P} B_f(z_0)|\le10^{12}/\sigma .
\]
Here is a direct check. The derivative of $z_0$ in $a$ costs $10^6$. In the difference of log energies
\[
 \sigma^2 S=\mu(z)+\tfrac12\log(1+p^2+a/r^2)
             -\mu(z_0)-\tfrac12\log(1+a e^{-2z_0})
\]
the coefficient of the center derivative is zero by circularity. The $p$ derivative is bounded by $|p|$, the $z$ derivative by $|w-a/(r^2(1+p^2)+a)|\le10^8\sigma$ by localization, and the $a$ derivative by $10^8\sigma$ from the difference of $1/[2(r^2(1+p^2)+a)]$ and $1/[2(e^{2z_0}+a)]$. Derivatives of $a,p,z$ with respect to Cartesian phase entries cost at most $10^4$ on this annulus. With $\chi'^2/\chi\le100$ from $t^4e^{-t}$, §2 now gives
\[
 |df|^2/f\le10^{80}\sigma^{-4},\qquad
 \int_{\{f>0\}} p^2 |df|^2/f\,d^3p_{\rm orth}\le10^{105}.
\]
Indeed the momentum volume is at most $10^{12}\sigma^2$ using $\pi\,dp\,da/r^2$, and $|p|\le10^4\sigma$. Cauchy–Schwarz against the weight $p p_A/e$ thus gives an operator bound of $10^{70}$ for the shear, including the bounded metric variation and $p_T b_{xA}$. The curl has the same loose bound immediately from (S9). The shear estimate extends by density to the Hamiltonian closure since convergence in (S9) implies distributional convergence under the pushforward rule. At fixed width the same calculation without the factor $p^2$ permits a loss of order $1/\sigma$ in the weighted phase-density norm. A unit displacement is not a uniform smallness condition on $\delta f/f$.

Finally (Q1) on the stated window bounds the relative output error, after division by the initial output norm, by $10^{600+70+470}\sigma^{1/8}$. This is less than $0.1$ for $\sigma\le\exp(-10^{36})$, proving (Q2). The explicit exponent and prefactor were chosen for verification, with no claim of optimality. This argument addresses the logarithmic-time packet only. It does not depend on the longer-time expansion or spectral persistence proposals for selected backgrounds.
