# Absolute spectral bounds for the polar functional

**Theorem T.** In the conventions of T1, let $N=15.5$, $W=6.2$ and $\epsilon=10^{-10}(3/2)^{16}$. Write $n=\ell+1/2$, $t=\omega/n$, and integrate the nonnegative function
\[
 D_\ell(\omega)=\frac{r_-}{\pi d^2}|S_\ell(1)|^2|I_v|
\]
on the following sets. These are bounds in $F$ units. Shared edges are null sets.

| Set | Upper bound in units of $10^{-21}$ | Proof |
|---|---:|---|
| $n\ge N$, $0<t\le.18$ | 2700 | T2–T4 |
| $n\ge N$, $.18<t\le.4$ | 10 | T2–T4 |
| $\omega\ge W$, $t>.4$ | 11000 | T5 |
| $n<N$, $0<\omega<\epsilon$ | 20 | T6–T8 |

These four sets partition the complement of the computed rectangle. In fact $.4N=W$, and the greatest retained $n$ is $14.5$. The total charged for all omissions is $13730\cdot10^{-21}$. In addition
\[
 \sum_{\ell\ge0}\int_0^\infty \|S_\ell\|_\infty^2|I_v|\,d\omega < \infty . \tag{T}
\]
The proof of (T) at the end distinguishes two different angular norms. This distinction matters for passage from distributions to continuous kernels.

The companion implements the constants in pole.py using Arb and symbolic polynomial checks.

## Lemma T1. Conventions, flux identity and evaluation bound

Use $M=1$, $a=0.9$, $d=\sqrt{0.19}$, $r_\pm=1\pm d$, $A=r^2+a^2$, $A_\pm=2r_\pm$, $\Delta=(r-1)^2-d^2$, $\kappa_\pm=d/A_\pm$, and $dr_*/dr=A/\Delta$. Use the primitive with real absolute logarithms on each real interval and the same additive constant. Use $\omega=M\omega_{\rm phys}>0$. Set $\alpha_\pm=\pi/\kappa_\pm$, $z=e^{-\alpha_+\omega}$, $h=e^{-\alpha_-\omega}$ and $N_+=z^2/(1-z^2)$, $N_-=h^2/(1-h^2)$. Here $h$ is a thermal factor.

Only the axisymmetric harmonics survive on the regular pole. With $x=\cos\theta$, $L_0=-\partial_x((1-x^2)\partial_x)$, use unit norm in $dx$ and the regular angular problem
\[
 (L_0+a^2\omega^2(1-x^2))S_\ell=E S_\ell,\quad
 \ell(\ell+1)\le E\le\ell(\ell+1)+a^2\omega^2.
\]
The eigenvalue bounds follow by min-max. The radial function and its rescaling $Z=\sqrt A R$ satisfy
\[
 (\Delta R_r)_r+(\omega^2 A^2/\Delta-E)R=0,\qquad
 Z_{**}+(\omega^2-V)Z=0,\quad
 V=\frac{E\Delta}{A^2}+V_g,\quad
 V_g=\frac{\Delta}{A^4}\left[(\Delta+r\Delta')A-3r^2\Delta\right]
\]
where stars mean $r_*$ derivatives. All horizon amplitudes refer to $Z$ and use the waves $e^{\pm i\omega r_*}$. For each fixed $\omega>0$ the two real scattering problems have integrable potentials, exponentially decaying at the horizons. At infinity $V=O(r^{-2})$. The usual boundary solutions exist by iterating the sine kernel bounded by $1/\omega$ against these potentials, with factorial bounds from ordered integrals. Nonresonant Frobenius expansions apply at both simple roots since the indicial differences are nonzero and imaginary.

Use the exterior up solution, with amplitudes $1,\rho$ for the plus and minus waves at the event root and only the plus wave at infinity. Its transmission probability is $\tau=1-|\rho|^2$. The unit outgoing solution at infinity can always be so normalized because current conservation makes its incident amplitude nonzero. Continue the *unit minus basis* from the event root along the real interior, obtaining coefficients $A_i,B_i$ of the minus and plus waves at the inner root. Then $|A_i|^2-|B_i|^2=1$. The event plus basis is its complex conjugate.

Define
\[
 X=\frac{\overline B_i+z\rho A_i}{\sqrt{1-z^2}},\qquad
 Y=\frac{\overline A_i+z\rho B_i}{\sqrt{1-z^2}} .
\]
Expanding the right-branch integrand in DERIVATION gives exactly
\[
 I_v=2\omega(|X|^2-N_-),\qquad |Y|^2-|X|^2=1+N_+\tau .
 \tag{2}
\]
For example, the interference term in $I_v/\omega$ is $4z\Re(\rho A_i B_i)/(1-z^2)$. The stationary functional $4\pi C_{\rm mode}$ is the sum of integrals of the signed density obtained by replacing $|I_v|$ with $I_v$ in the definition of $D_\ell$. The prefactor is below one and $\alpha_+>20.6$, $\alpha_->8.12$.

### Angular estimate used in both regions

For any group of harmonics at fixed $\omega$ with $E\le\Lambda$, put $P=\Lambda+a^2\omega^2>0$. Each unit vector $f$ in the span satisfies $\|(1+L_0/P)f\|_2\le2$. In the orthonormal Legendre basis the squared endpoint values are $(2j+1)/2$. Cauchy–Schwarz gives
\[
 \sum_{E\le\Lambda}|S_\ell(1)|^2
 \le 4\sum_{j\ge0}\frac{(2j+1)P^2}{2(P+j(j+1))^2}\le 2(P+1).
 \tag{3}
\]
The left side is the squared evaluation norm. For the last bound use $(P+j^2)(P+(j+1)^2)=(P+j(j+1))^2+P$ and telescope differences of $1/(P+j^2)$. The series represents evaluation because the same majorant gives uniform convergence using $|P_j(x)|\le1$ for the usual Legendre polynomials.

## Lemma T2. Lower continuation of the up solution and the subtraction

Let $J=\Im(\overline R\Delta R_r)$ on the real interval $r<r_-$ after analytically continuing the **exterior up solution** through the lower half of the complex $r$ plane. Only the simple roots are finite singularities of the equation for $R$. The continuation is an ODE construction and makes no demand on a physical extension of the spacetime. The current is constant on this real interval.

Crossing $r_+$ below it multiplies the plus and minus waves by $1/\sqrt z,\sqrt z$, respectively, since the logarithmic residue is $1/(2\kappa_+)$. The analytic factors in the Frobenius solutions have the same limits on both sides. Immediately inside, the field is therefore the event plus basis plus $z\rho$ times the event minus basis, all divided by $\sqrt z$. The residue at $r_-$ is $-1/(2\kappa_-)$, so crossing it below multiplies the plus and minus waves by $\sqrt h,1/\sqrt h$. Evaluating $J$ at that endpoint yields
\[
 J=\omega\frac{1-z^2}{z}\left(h|Y|^2-h^{-1}|X|^2\right),\qquad
 { I_v=\frac{zh\,\omega\tau-J}{2\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)}.}
 \tag{4}
\]
This identity is sensitive to the bank, both residues and the finite $N_-$ subtraction. Dropping the $N_-$ in (2) adds $2\omega N_-$ per mode. At any fixed $\omega>0$ its angular sum diverges. Indeed, if the squared evaluation norms were uniformly bounded as the angular cutoff increases, endpoint evaluation would extend boundedly to $L^2$. Regular polynomials are in the angular operator domain, their partial sums converge in graph norm, and the argument of (3) gives pointwise convergence there. The polynomials $((1+x)/2)^j$ have value one and $L^2$ norm tending to zero. This also explains why an estimate of the two uncancelled tails by separate absolute values cannot establish Theorem T.

## Lemma T3. Exterior derivative bound

For real $r>r_+$, $V_g>0$ since its bracket equals $2r(r^2-a^2)+a^2\Delta$. The potential rises to a single maximum and falls to zero. To verify this, write $V=F/A^4$ and expand $F'A-4FA'$ at $r=1.4+y$. The coefficients in descending powers $y^7$ through $y^0$ are
\[
 \begin{split}
 &-2E,\quad-13.6E-6,\quad-36.78E-37.64,\quad-41.6E-62.78,\\
 &6.5354E-.1928,\quad66.534E+70.06844,\\
 &63.221926E+45.996332,\quad18.2921936E+7.2589436 .
 \end{split}
\]
Descartes' sign rule gives a single positive root, with the derivative positive at the event root.

The energy $|Z_*|^2+(\omega^2-V)|Z|^2$ has derivative $-V_*|Z|^2$. Its limits at the two ends are at most $4\omega^2$, so it is bounded above by this throughout. In the allowed regions $|Z_*|\le2\omega$. In the forbidden interval $|Z|^2$ is convex and $(|Z_*|^2)_*=(V-\omega^2)(|Z|^2)_*$, so the derivative norm has its maximum at an endpoint. This proves
\[
 |Z_*|\le2\omega \qquad(r>r_+). \tag{5}
\]
This argument works also at $\ell=0$. For fixed degree and small enough $\omega$ a fixed interval, say $2\le r\le3$, has $V-\omega^2\ge c>0$. As $\tau>0$, $Z$ cannot vanish there. Its modulus obeys $(|Z|)_{**}\ge c|Z|$. Integration and (5) imply $|Z|=O(\omega)$ on this fixed interval. Thus $\omega\tau=O(\omega^2)$, and continuation along a fixed compact path avoiding both roots gives $J=O(\omega^2)$ by bounded ODE coefficients. Equation (4) makes $I_v=O(1)$ as $\omega\downarrow0$ for each retained degree. Away from zero all the amplitudes are continuous by the same integral equations and regular angular spectral dependence. This proves integrability on the finite rectangle without a quadrature error estimate.

## Lemma T4. Large degree and low or intermediate frequency

Write $n=\ell+1/2$, $\nu=\sqrt{E+1/4}$, $t=\omega/n$, with $n\ge15.5$ here. In this section $t$ is a spectral ratio. Use the coordinate $\xi$ with
\[
 u=d e^\xi,\qquad r=1+(u+d^2/u)/2,\qquad
 H=d\sinh\xi=(u-d^2/u)/2,\qquad f=\sqrt H\,R .
\]
On the positive real exterior $g=\sqrt{H/A}$, $f=g Z$, $f_\xi=(g_\xi/g)f+Z_*/g$. Direct differentiation gives
\[
 f_{\xi\xi}=(\nu^2-U)f,\qquad
 U=\frac{\omega^2 A^2+d^2/4}{H^2}.
\]
Fix a positive exterior $\xi_0$ with $u=u_0$. Continue along $\xi_0-i\varphi$, $0\le\varphi\le\pi$. Its $r$ path lies strictly below the real axis except at the ends. At its starting point $\Im(\overline f f_\xi)=\omega\tau$, and at its endpoint this current is $-J$ since $H$ is negative there. With
\[
 \mathcal E=\frac{|f_\xi|^2+\nu^2|f|^2}{2\nu},\qquad
 G=\int_0^\pi |U(\xi_0-i\varphi)|d\varphi,
\]
write $g_1=f_\xi$. Then $\dot f=-i g_1$ and $\dot g_1=-i(\nu^2-U)f$. Since $2\nu |f g_1|\le |g_1|^2+\nu^2|f|^2$, the leading oscillator terms cancel in $d\mathcal E/d\varphi$ and the remaining term has magnitude at most $|U|\mathcal E/\nu$. At both real endpoints $|\Im(\overline f f_\xi)|\le\mathcal E$. The minus sign at the far end comes from $|H|H=-\Delta$ there, the logarithmic derivative of $\sqrt H$ being real at both ends. Integrating the differential inequality and using $zh\le1$ in (4) gives
\[
 |I_v|\le\mathcal E(0)\frac{1+e^{G/\nu}}{2\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)}. \tag{6}
\]
Use $|H|\ge H_0$ and integrate $|A|^2$ exactly. The Laurent coefficients are real, so different powers contribute cosines of nonzero integer frequency which integrate to zero. Thus
\[
 G\le\frac\pi{H_0^2}\left[\omega^2
 \left(1.905^2+u_0^2+(d^2/u_0)^2+\frac{u_0^4+(d^2/u_0)^4}{16}\right)+d^2/4\right].
\]

### Nine bands for $0<t\le.18$

Band $j=1,\dots,9$ uses $(j-1)/50\le t\le j/50$ and $\omega>0$. Let $u_R=u_0^2/u_L$, $M=\max_{u_L,u_R} A/H$. The function $A/H$ decreases and then increases since the sign of its derivative in $r$ is that of $r^3-3r^2+a^2r+a^2$, negative at $r_+$ and increasing after its unique exterior minimum. Therefore $M$ bounds it throughout. The two endpoint signs of $g_\xi/g=(r-1)/(2H)-rH/A$ are positive on the left and negative on the right. The checker verifies each row, with $G\le30\omega^2+.1$,
\[
 \delta<\log(u_0/u_L),\qquad
 0<b^2\le1-M^2(j/50)^2-\frac{d^2}{4H_L^2\,15.5^2},\qquad
 b\delta\cdot15.5>1.
\]

| $j$ | $u_L$ | $u_0$ | $b$ | $\delta$ |
|---:|---:|---:|---:|---:|
|1|.64|4.25|.928|1.893|
|2|.74|4|.849|1.687|
|3|.84|3.75|.767|1.496|
|4|.99|3.5|.730|1.262|
|5|1.19|3.25|.711|1.004|
|6|1.29|3.25|.611|.924|
|7|1.54|3.25|.537|.746|
|8|1.79|3|.483|.516|
|9|2.14|3|.374|.337|

On this real interval $\nu^2-U\ge b^2n^2$. To bound $|f(\xi_0)|$, project on its complex phase so the real projection at the center is positive, and choose the direction toward the endpoint with nonnegative initial projected derivative. The projection stays positive and, by the positive hyperbolic sine kernel, its outward derivative at the endpoint is at least $bn\sinh(bn\delta)|f(\xi_0)|$. By (5) and the sign of $g_\xi/g$, that derivative is at most $2\omega\sqrt M$. For $|f_\xi(\xi_0)|$, project in the phase of the derivative and choose right or left, reversing the sign of the projection for left, so the initial value is nonnegative and outward derivative equals its modulus. This time the lower bound is $\cosh(bn\delta)|f_\xi(\xi_0)|$. Trivial zero cases need no projection. Explicitly, in outward distance $s$, the projected scalar $y$ satisfies $y''-b^2n^2y=(\nu^2-U-b^2n^2)y$. Its initial nonnegative data and the nonnegative integral kernel $\sinh(bn(s-s'))/(bn)$ preserve positivity and give the stated derivative comparisons. Since $x=bn\delta>1$, $\cosh x\ge e^x/2$ and $\sinh x\ge e^x/3$. Since $n\le\nu\le1.02n$,
\[
 \mathcal E(0)\le P_j\frac{\omega^2}{n}e^{-2b\delta n},\qquad
 P_j=2M\left(9(1.02/b)^2+4\right).
\]

Throughout $t\le.4$, (3) gives $|S_\ell(1)|^2\le3n^2$. In band one use $\sinh x\ge x$ and in all other bands $\sinh(\alpha_\pm\omega)\ge.47e^{\alpha_\pm\omega}$. Write $s=(j-1)/50$, $T=j/50$ and $L_p(k)=\sum_{n=15.5,16.5,\ldots} n^p e^{-kn}$. From (6) and $e^{.1/15.5}<1.02$ the bounds after integration and summation are
\[
 \begin{array}{ll}
 j=1 & 3(T-s)P_j\frac{1.02}{8.12\cdot20.6}L_2(2b\delta-30T^2),\\
 j>1 & 15(T-s)P_j T^2 L_4(2b\delta+28.7s-30T^2).
 \end{array}
\]
The ratio of successive terms in $L_p$ decreases. A geometric series with the first ratio bounds the sum. All nine bands together contribute less than $2.7\cdot10^{-18}$.

### Intermediate ratio $.18\le t\le.4$

Use $u_0=3$, giving $G\le26\omega^2+.1$. At $u=1$, $V\le(E+3)\Delta/A^2<\omega^2/2$ by the explicit potential and the ratio range. The exterior energy bound gives $|Z|<3$ there. The tortoise length to $u=3$ is below $8.3\log 3<9.5$ by the bound on $A/H$. At $u=3$ one obtains $|Z|\le3+19\omega\le21\omega$, $|f|\le10.5\omega$, $|f_\xi|\le6\omega$, $\nu\le1.07n$, and $\mathcal E(0)\le70n\omega^2$. Since $(28.7-26t)t\ge4.32$ by checking the two endpoints of this concave quadratic, (6) gives an integrated bound
\[
 3\cdot 5\cdot70\cdot .4^2\cdot .22\ L_6(4.32)<10^{-20}.
\]

## Lemma T5. Large frequency across all degrees

The remaining omitted modes have $\omega\ge6.2$ and $t\ge.4$. Indeed $t>.4$ for $n\ge15.5$ implies $\omega>6.2$, while $\omega\ge6.2$ for $n\le14.5$ implies $t>.4$. Then $\beta=E/\omega^2\le7.1$.

Use the upper arc $r=1+d e^{i\varphi}$ from event to inner root and $p=\omega\sqrt{1-\beta\Delta/A^2}$. The wave is the unit minus solution on the interior segment analytically continued onto this arc. Use the branches of $r_*$ real on that segment. On the arc write $x=d\cos\varphi$, $y=d\sin\varphi$. Then
\[
 \Re(\Delta\overline A^2)
 =-(100x^2-19)(1900x^2+3800x-4661)/125000\le0 .
\]
Thus $|p|\ge\omega$ with branch equal to $\omega$ at the endpoints. Also $dr_*/d\varphi=A/(2d\sin\varphi)$ and $\Im(p\,dr_*/d\varphi)\ge0$. Indeed $\Re A=1.62+2x+2x^2>|\Im A|$ and $\Re\Delta\le0$. The imaginary part of $A^2-\beta\Delta$ is $2y(2(1+x)\Re A-\beta x)\ge0$, fixing the square-root quadrant by continuity. For $x>0$ the expression in parentheses is at least $3.24-7.1(.436)>0$. For $x\le0$ both terms have the desired sign. To compare the real and imaginary parts of $A$, use $|\Im A|\le .872$ on the left half, and $|\Im A|\le .872(1.436)$ on the right half where $\Re A\ge1.62$. The radial equation for $R$ is regular away from the endpoints and $A$ has no zero on the closed half disc.

Set $v=(\sqrt p\, Z,Z_*/\sqrt p)$. Its derivative in $\varphi$ is given by the sum of $p(dr_*/d\varphi)\begin{pmatrix}0&1\\-1&0\end{pmatrix}$, a diagonal matrix with entries $\pm\partial_\varphi\log p/2$, and a lower-left entry $(V_g/p)dr_*/d\varphi$. The Hermitian part of the first matrix has top eigenvalue $\Im(p\,dr_*/d\varphi)$. The integral of this eigenvalue equals $\omega\Im[r_*(\pi)-r_*(0)]$ in endpoint limits. To see the equality, the differential $(p-\omega)dr_*$ is regular at both roots and has a real integral on the real segment. The inequality $\Re(\Delta/A^2)\le0$ extends from the arc and segment to the half disc by the maximum principle, so the analytic branch exists throughout.

The remaining integrated norm is at most
\[
 \int_{\rm arc}\left[
 \frac\beta4\frac{|\Delta' A-4r\Delta|}{|A|^3}
 +\frac1\omega\frac{|(\Delta+r\Delta')A-3r^2\Delta|}{|A|^3}
 \right]|dr|\le\pi d(.75\cdot7.1/4+.55/6.2)<2.1 .
\]
For the bound, the squared numerators reduce respectively to $-19(40000x^3+21900x^2-27600x-16061)/62500$ and $19(4760000x^3+16863900x^2+18135600x+5500259)/25000000$. The checker compares them on 872 rational cells to $.75^2$ and $.55^2$ times $|A|^6$, using $|A|^2=(18100x^2+20000x+8461)/2500$.

At each root the limiting two amplitude directions of $v$ are orthogonal. The incident norm is asymptotic to $\sqrt{2\omega}e^{\omega\Im r_*(0)}$. The terminal norm bounds $\sqrt{2\omega}|B_i|e^{-\omega\Im r_*(\pi)}$ in the limit. Grönwall and $\Im r_*(\pi)=-\pi/(4\kappa_-)$ therefore give
\[
 |B_i|\le e^{2.1-\alpha_-\omega/2}.
\]
Using $|A_i|^2=1+|B_i|^2$, $|\rho|\le1$ and (2) gives $|I_v|\le150\omega e^{-8.12\omega}$. Indeed $|B_i|<1/2$, so $|A_i|<2$. The ratio of $2z$ to $e^{2.1-4.06\omega}$ is below $2\cdot10^{-6}$ and $h<10^{-6}$. Thus $|X|\le1.01 e^{2.1-4.06\omega}$ and $N_-\le.001 e^{-8.12\omega}$. The sum of angular weights is at most $17\omega^2$ by (3). For $W=6.2$, $\omega^3\le W^3 e^{3(\omega-W)/W}$, giving
\[
 17\cdot150\frac{W^3e^{-8.12W}}{8.12-3/W}<1.1\cdot10^{-17}.
\]



For clarity, $\log(r_+-r)$ and $\log(r-r_-)$, real inside, acquire endpoint imaginary parts $-\pi/2$ at the start and $+\pi/2$ at the end respectively. Hence the incident exponent is $-\omega\pi/(4\kappa_+)$ and the integrated principal growth is $\omega\pi(1/\kappa_+-1/\kappa_-)/4$. After division by the terminal outgoing factor the resulting exponent is $-\omega\pi/(2\kappa_-)$. No real-axis cancellation of the incoming and outgoing amplitudes is used to get this inequality. On the lower path in T2 it is the full logarithmic jump through $-\pi$ that is relevant.

## Lemma T6. Exterior normalization at \(r=2\)

Set \(L=\ell(\ell+1)\), \(A=r^2+.81\), \(\Delta=(r-1)^2-.19\), \(y=r_*(r)-r_*(2)\) and \(Z=\sqrt A\,R\) for the exterior up solution of unit incident amplitude. Then \(L\le E\le L+.81\omega^2\). On the exterior,
\[
 Z_{yy}=(V-\omega^2)Z,\qquad
 V\,dy=\left(\frac E A+\frac{2r(r^2-.81)+.81\Delta}{A^3}\right)dr.
\]
Throughout T6–T8 let \(0<\omega\le.005\). We use (5) of T3. In detail the single maximum of \(V\) follows from the sign variation of its derivative polynomial on \(r>1.4\), with derivative positive at the event root. The energy \(|Z_y|^2+(\omega^2-V)|Z|^2\) decreases then increases, with limiting values at most \(4\omega^2\). This controls \(|Z_y|\) outside the forbidden interval. Inside, \((|Z_y|^2)'=(V-\omega^2)(|Z|^2)'\), and \(|Z|^2\) is convex. Hence the maximum of \(|Z_y|\) there is at a boundary.

On \([1.45,2]\) and \([2,4]\) one has \(V>\omega^2\) by using the lower endpoint in \(2r(r^2-.81)\Delta\) and upper endpoint in \(A^4\). Both tortoise lengths are below 212 and both integrals of \(dr/A\) exceed .114. Put \(H(r)=r^2/A^2\). Each integral of \((V-\omega^2)\,dy\) exceeds
\[
 m_\ell=H(1.45)-H(2)+.114 L-212(.005)^2
\]
since \(-H'=2r(r^2-.81)/A^3\) and \(H(2)-H(4)>H(1.45)-H(2)\). Project \(Z\) on its phase at \(r=2\), choosing the side on which the initial outward projected derivative is nonnegative. The projection stays positive and nondecreasing. Integrating its second derivative shows \(m_\ell |Z|_{r=2}\le 2\omega\), also true for zero initial value. Therefore
\[
 |Z|_{r=2}\le B_\ell\omega,\quad (B_0,B_1,B_2,B_3)=(28.8,6.8,2.7,1.4),\quad B_\ell=18/L\quad(4\le\ell\le14).
\]

## Lemma T7. Transmission without resolving the exterior phase

For \(r\ge2\) use \(dy/dr=1+2r/\Delta\le1+5/(r-1)\). In particular \(y(10)<20\), \(\omega y(.75/\omega)<1\) and \(\omega y(.5/\omega)<.65\). For the latter bounds, \(\omega\log(c/\omega)\) increases through .005 for both \(c=.75,.5\).

**Monopole.** Let \(g(y)\) be the outgoing unit solution with free term \(e^{i\omega y}\). Set \(T=1/\omega\), \(R_0=.75/\omega\). Then
\[
 g(y)=e^{i\omega y}+\int_y^\infty \frac{\sin(\omega(s-y))}{\omega}V(s)g(s)\,ds,
 \quad
 K=\omega^{-1}\int_T^\infty V\,dy\le
 \frac{(2+.81/R_0)/(2R_0^2)+.81\omega^2/R_0}{\omega}.
\]
The bound uses \(r(T)>R_0\) and the displayed potential measure. It is largest at the frequency endpoint. The ordered Volterra series gives \(\int_T^\infty V|g|\,dy/\omega\le e^K-1\le K/(1-K)<.01\). On \([0,T]\) split this tail out of the equation. The remaining real kernel is nonnegative, and the real forcing exceeds \(\cos(\omega y)-.01>0\). Iteration yields \(\Re g(y)\ge\cos(\omega y)-.01\). Differentiating at zero and using only \(2\le r\le10\) in the nonnegative cosine integral up to \(T\), with \(c=1-(20\cdot.005)^2/2\), gives
\[
 -\Re g_y(0)\ge c(c-.01)(H(2)-H(10))-.01\omega>2/13.
\]
Since \(Z\) is an outgoing multiple of \(g\) with modulus \(\sqrt\tau\), the derivative bound implies \(\tau\le169\omega^2\).

**Higher modes.** For \(\ell\ge1\) put \(r_b=.5/\omega\), \(Y=y(r_b)\). Let \(s\) solve the real \(Z\) equation from \(s(0)=0,s_y(0)=1\). On this interval \(V-\omega^2\ge0\), since \(\Delta/A\) increases and \(2\Delta(2)/A(2)>.25+.81\omega^2\). For \(E=2,\omega=0\) its analogue is
\[
 s_0(y)=\sqrt{A(r)A(2)}(r-1)\int_2^r\frac{du}{\Delta(u)(u-1)^2}.
\]
This follows by reduction of order with static \(R=r-1\). It is positive and increasing for \(y>0\). With \(q=1-\omega^2y^2/2>0\) one has
\((q s_0)_{yy}-(V-\omega^2)q s_0\le0\), using \(E\ge2\), \(q'\le0\), \(q''=-\omega^2\). The initial data agree. The integral equation for the difference with kernel \((y-u)(V(u)-\omega^2)\) gives \(s\ge q s_0\). Replacing \(\Delta(u)\) by \((u-1)^2\) in the integral yields
\[
 s(Y)\ge \left(1-.65^2/2\right)\sqrt{A(2)}\,r_b(r_b-1)\,
             \frac{1-(r_b-1)^{-3}}{3}>.13/\omega^2.
\]
By real linearity \(\Im(\overline{Z(0)}Z(Y))=s(Y)\omega\tau\), with \(0,Y\) denoting tortoise arguments. The derivative bound gives \(|Z(Y)|\le B_\ell\omega+1.3\), hence
\(\tau\le B_\ell(.005 B_\ell+1.3)\omega^2/.13\).

## Lemma T8. Cancellation using a static basis on the lower arc

Continue the **up** solution on \(r=1+e^{-i\varphi}\), \(0\le\varphi\le\pi\), below both roots. This ODE is for \(R\), regular away from the two roots. Use the static pair \(P,Q\) solving \((\Delta f')'=L f\), each normalized to one at \(r=2\), with \(P\) polynomial and \(Q\) decaying at infinity. Write \(x=r-1\), \(d^2=.19\). For degrees zero through three the polynomials are
\[
 1,\quad x,\quad (3x^2-d^2)/(3-d^2),\quad (5x^3-3d^2x)/(5-3d^2).
\]
For all retained degrees generate $P$ before normalization by setting $p^{(0)}_\ell=1$ and descending by two with
\[
 p^{(0)}_j=\frac{d^2(j+1)(j+2)}{j(j+1)-L}p^{(0)}_{j+2}.
\]
This solves the polynomial equation by coefficient comparison. Divide by the sum of coefficients, checked positive. Let \(p_\ell\) be their coefficient 1-norm. The decaying solution is a positive normalization of \(x^{-\ell-1}\sum_{k\ge0}a_k x^{-2k}\) with \(a_0=1\). For \(n=\ell+1+2k,\ k\ge1\),
\[
 [n(n-1)-L]a_k=d^2(n-2)(n-1)a_{k-1}.
\]
All coefficients are nonnegative, with ratio tending to \(d^2\). Both solutions and their derivatives are real at **both** endpoints. Along the arc \(|P|\le p_\ell\), \(|Q|\le1\). Set \(u=(\Delta P')(2)\), \(v=-(\Delta Q')(2)\), \(W=u+v\). The formulas give \(u\ge.81\ell\), \(v\ge.81(\ell+1)\). The determinant of the basis columns in \((R,\Delta R')\) is the constant \(-W\).

Use \(F=R/\omega\), \(G=\Delta R'/\omega\) and define varying coefficients \(c,b\) by
\[
 (F,G)=c(P,\Delta P')+b(Q,\Delta Q').
\]
At the start \(G=D-\mu F\) with \(D=\sqrt{A(2)}Z_y/\omega\), \(\mu=2\Delta(2)/A(2)\). Thus \(c=((v-\mu)F+D)/W,\ b=((u+\mu)F-D)/W\). For \(N=p_\ell|c|+|b|\), weighted Cauchy–Schwarz with weights \((v-\mu)/W,(u+\mu)/W\) cancels the mixed term, giving
\[
 N(0)^2\le p_\ell^2\left(\frac{B_\ell^2}{A(2)}+
          \frac{4A(2)}{(.81(\ell+1)-\mu)(.81\ell+\mu)}\right).
\]
The perturbation is \(H=E-L-\omega^2 A^2/\Delta\) with \(|H|\le30\omega^2\) on the arc. Differentiating the decomposition with respect to \(r\) gives \(c'=Q H F/W\), \(b'=-P H F/W\), and \(|F|\le N\). Since \(|dr/d\varphi|=1\), \(N(\varphi)\le N(0)e^{2p_\ell 30\omega^2\varphi/W}\).

Compare the physical currents only at the two real endpoints, where \(\Im(\bar F G)=-W\Im(\bar c b)\). The derivative in \(\varphi\) of the latter expression has magnitude at most \(|H|N^2\) throughout. The exterior current is \(\omega\tau\), the continued current \(J\). We obtain
\[
 \frac{|J-\omega\tau|}{\omega^2}\le
  30\pi\omega^2 N(0)^2 e^{4\pi p_\ell 30\omega^2/W}.
\]
The program pole.py bounds the exponential by \(1/(1-x)\) at its upper exponent \(x<1\). The static basis includes both logarithmic residues through the convergent exterior Laurent series. Using real data at only one endpoint would leave the constant term uncontrolled.

Finally \(1-zh\le(\alpha_++\alpha_-)\omega<29\omega\). Subtract first, so that
\[
 \left|\frac{zh\,\omega\tau-J}{\omega^2}\right|
 \le(j_\ell+29t_\ell)\omega^2,\qquad
 |I_v|\le\frac{(j_\ell+29t_\ell)\omega^2}{2(20.6)(8.12)} .
\]
This uses T2 (4) and \(\sinh u\ge u\) for \(u\ge0\). To check angular evaluation separately, write $\bar E=L+.81(.005)^2$ and use the residual equation $(L_0-E)S=-.81\omega^2(1-x^2)S$. Separating the ordinary Legendre coefficient at $\ell$ and applying Cauchy–Schwarz gives
\[
 \|S_\ell\|_\infty\le\sqrt{n}+.81\omega^2
 \left(\sum_{j\ne\ell}\frac{j+1/2}{\mathrm{dist}(j(j+1),[L,\bar E])^2}\right)^{1/2}.
\]
Here $\bar E<22\cdot23/2$, so the sum from 22 onwards costs at most $2/22^2$ by telescoping $2/j^2-2/(j+1)^2$. Checking all smaller terms gives a total below one. Thus $\|S_\ell\|_\infty^2<\ell+.5002$.
The resulting bounds for $D_\ell/\omega^2$, rounded up for degrees zero through fourteen, are
\[
 (50,19,12,9,8,7,7,7,7,7,7,7,8,8,9).
\]
Multiply their sum by $\epsilon^3/3$. This estimates the full strip starting at zero. The proof also gives the individual bounds $j_\ell$ and $t_\ell$ defined by $|J-\omega\tau|\le j_\ell\omega^4$ and $\tau\le t_\ell\omega^2$.

## Lemma T9. Summability and continuity

The bound (3) is uniform for a **common** angular argument, by $|P_j(x)|\le1$. In T4 a one-mode application already bounds the supremum squared, so the same integrable majorants apply. For T5 one must distinguish the supremum of a sum from the sum of suprema. Apply (3) **separately** to each degree, with $P\le(7.1+.81)\omega^2$. There are at most $1+2.5\omega$ eligible degrees. Thus for (T) only, multiply the integrable majorant $17\cdot150\omega^3e^{-8.12\omega}$ by $1+2.5\omega$ and divide by the fixed normalization if necessary. For the numerical budget at the common pole, (3) applies once to the whole group. T8 covers zero for the finite degrees. The remaining compact positive-frequency bands have finitely many continuous eigenprojections and continuous scattering data with nonvanishing denominators. For the real outgoing solution this follows by uniform convergence of the Volterra series locally in frequency, with integrable tail dominated by a constant times $r^{-2}$ at infinity, and the conserved current. This proves (T). In particular $S_\ell(x)S_\ell(x')\cos(\omega(t-t'))I_v$ has an absolutely integrable majorant independent of $x,x',t,t'$. The limiting difference kernel is continuous, also at the axes.
