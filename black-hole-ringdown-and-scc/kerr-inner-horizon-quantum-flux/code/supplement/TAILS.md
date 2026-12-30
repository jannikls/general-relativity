# Uniform polar flux omissions at the spin bracket

For the stationary **mode functional** defined below the total absolute contribution from outside the panel mesh is less than $2.16505\,10^{-15}$ in $F$ units, uniformly for
\[
  0.86196985951\le a\le0.86196985954,\qquad M=1 .
\]
bracket.py checks the scalar inequalities using rational intervals. The total allowance is $2.2\,10^{-15}$. This proof rederives the two contour estimates and static comparison used in the earlier the polar calculation analysis with a different mesh and different constants. The sign of one high-frequency arc expression actually changes here. Section 5 replaces the sign argument.

## 1. Functional and partition

Use $\omega>0,\ d=\sqrt{1-a^2},\ r_\pm=1\pm d,\ A=r^2+a^2,\ \Delta=A-2r$, and
\[
 r_* = r+c_+\log|r-r_+|-c_-\log|r-r_-|,\quad
 c_\pm=(1\pm d)/d,\quad dr_*/dr=A/\Delta .
\]
Set $n=\ell+1/2,\ L=\ell(\ell+1),\ C=a^2\omega^2$. The regular axisymmetric angular eigenproblem and the radial equation are
\[
 [L_0+C(1-x^2)]S=ES,\qquad L_0=-\partial_x[(1-x^2)\partial_x],
 \qquad (\Delta R')'+(\omega^2 A^2/\Delta-E)R=0 .
\]
Normalize $\int_{-1}^1 |S|^2 dx=1$. The ordered eigenvalue satisfies $L\le E\le L+C$, by the Rayleigh quotient on the span of the first $\ell+1$ Legendre modes and the complement of the first $\ell$. Put $Z=\sqrt A\,R$, with a star subscript for the tortoise derivative. Differentiating gives
\[
 Z_{**}=(V-\omega^2)Z,\qquad V=\Delta E/A^2+\Delta G/A^4,\qquad
 G=(\Delta+r\Delta')A-3r^2\Delta=2r(r^2-a^2)+a^2\Delta.
\]
Use unit plus and minus waves $e^{\pm i\omega r_*}$ for $Z$. The exterior up solution has event amplitudes $(1,\rho)$ in that order and only an outgoing wave at infinity. Its transmitted intensity is $\tau=1-|\rho|^2$. In the interior, let the event minus wave have inner amplitudes $(B_i,A_i)$. Then $|A_i|^2-|B_i|^2=1$. Both identities follow by differentiating the current $\Im(\bar R\Delta R')=\Im(\bar Z Z_*)$. Existence and continuity of the scattering data are detailed in §7.

Write $\alpha_\pm=2\pi c_\pm,\ z=e^{-\alpha_+\omega},\ h=e^{-\alpha_-\omega}$. Define
\[
 X=\frac{\bar B_i+z\rho A_i}{\sqrt{1-z^2}},\quad
 I_v=2\omega\left(|X|^2-\frac{h^2}{1-h^2}\right),\quad
 F=\frac{1-d}{\pi d^2}\sum_{\ell=0}^\infty\int_0^\infty |S_\ell(1)|^2 I_v\,d\omega .
\]
Only this subtracted combination is estimated. Put $H=6.11$, $K=18.67$ and $D_f=.611$. On our interval
\[
 .5069595262<d<.5069595263,\quad
 \alpha_->H,\quad \alpha_+>K,\quad \alpha_++\alpha_-<25,\quad (1-d)/(\pi d^2)<D_f.
\]

For $n<N=15.5$ the panel union per degree is $[e_{j_\ell},W]$, where $W=7.8$, $e_j=10^{-10}(3/2)^j$ for $j\le57$ and
\[
 (j_0,\dots,j_{14})=(20,20,20,31,38,42,45,48,48,51,51,53,53,55,55).
\]
Set $t=\omega/n$. The complement splits as follows, disregarding shared endpoints. The final row works because $.51(N-1)<W<.51N$.

| Omitted region | Upper bound in units $10^{-20} F$ |
|---|---:|
| $\ell=0,1,2$ and $\omega<e_{20}$ | 4308 |
| $3\le\ell\le14$ and $\omega<e_{j_\ell}$ | 161808 |
| $n\ge N$ and $0<t\le.18$ | 14461 |
| $n\ge N$ and $.18<t\le.51$ | 216 |
| All $n$, $\omega\ge W$ and $t>.51$ | 35714 |

The total reported above rounds the exact upper bounds after summation. The individual rows are rounded separately.

## 2. Angular and exterior estimates

For a unit vector $f$ in the span $E\le\Lambda$ at common frequency, set $P=\Lambda+C>0$. Then $\|(P+L_0)f\|_2\le2P$. The unit Legendre endpoint squares are $(2j+1)/2$. Cauchy–Schwarz bounds the squared norm of endpoint evaluation on that span by
\[
 4P^2\sum_{j\ge0}\frac{2j+1}{2[P+j(j+1)]^2}\le 2(P+1).
\]
Indeed $(P+j^2)(P+(j+1)^2)=[P+j(j+1)]^2+P$ allows telescoping the differences of $1/(P+j^2)$ with a factor $1+1/P$. In an orthonormal basis the squared norm equals the sum of endpoint squares. Use $3n^2$ per mode in rows 2–4 by $\Lambda=L+C$ and the corresponding $n,t$ ranges. Use $16$ per mode in row 1 and $11\omega^2$ for the **whole** eligible span in row 5 by $\Lambda=4.60\omega^2$.

On the real exterior $V>0$. Write $V=(E B_1+B_0)/A^4$ with $B_1=\Delta A^2,\ B_0=\Delta G$. The checker expands $B_i'A-4B_i A'$ in $r-r_+$ by polynomial multiplication. For both $i$ the first three coefficients are positive and those from degree four on are negative. Dividing the combined polynomial by $(r-r_+)^3$ gives a strictly decreasing function from positive to negative infinity. Thus $V$ has a single maximum. The energy
\[
 Q=|Z_*|^2+(\omega^2-V)|Z|^2,\qquad Q_*=-V_*|Z|^2
\]
is bounded by its two end values, both $\le4\omega^2$. This gives $|Z_*|\le2\omega$ wherever $V\le\omega^2$. In between, $(|Z|^2)_{**}=2|Z_*|^2+2(V-\omega^2)|Z|^2\ge0$ and $(|Z_*|^2)_*=(V-\omega^2)(|Z|^2)_*$. Consequently the maximum of $|Z_*|$ there is at an endpoint. This proves the derivative bound on the entire exterior.

## 3. Lower continuation and the barrier

On continuation of the exterior up solution below both horizons, denote its current on the final real interval by $J$. The radial equation for $R$ has only the two roots as finite singularities. The local waves times $1/\sqrt A$ have analytic prefactors from Frobenius expansion with exponent difference purely imaginary and nonzero. The logarithm at $r_+$ changes the plus and minus multipliers by $1/\sqrt z,\sqrt z$, respectively, at the lower crossing. At $r_-$ the corresponding factors are $\sqrt h,1/\sqrt h$. The interior plus basis is the conjugate of the minus basis. Hence with $Y=(\bar A_i+z\rho B_i)/\sqrt{1-z^2}$ we obtain
\[
 J=\frac{\omega(1-z^2)}z(h|Y|^2-h^{-1}|X|^2),\qquad
 |Y|^2-|X|^2=1+\frac{\tau z^2}{1-z^2}.
\]
Eliminating $Y$ gives the cancellation used below,
\[
 I_v=\frac{zh\,\omega\tau-J}{2\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)} .
\]

Let $r=1+d\cosh\xi,\ u=d e^\xi,\ B=d\sinh\xi=(u-d^2/u)/2$. On the exterior put $m=A/B,\ g=1/\sqrt m,\ f=\sqrt B R=gZ$. Continue $f$ from $\xi_0$ to $\xi_0-i\pi$ along a straight segment, corresponding to a lower half ellipse in $r$. At the start $u=u_0>d$. The equation after differentiation is
\[
 f_{\xi\xi}=(\nu^2-U)f,\quad \nu=\sqrt{E+1/4},\qquad
 U=(\omega^2 A^2+d^2/4)/B^2.
\]
Under $\xi=\xi_0-i\phi$ the energy $\mathcal E=(|f_\xi|^2+\nu^2|f|^2)/(2\nu)$ obeys $|\partial_\phi\mathcal E|\le |U|\mathcal E/\nu$ by cancellation of the oscillator terms and $2\nu |f_\xi f|\le2\nu\mathcal E$. At the endpoints $\Im(\bar f f_\xi)=\omega\tau,-J$, since $\sqrt B$ acquires an imaginary phase and $B$ changes sign. Both currents are bounded by the endpoint energies. The modulus of $B$ along the arc is at least $B_0=B(u_0)$. In the Laurent expansion of $A$ the constant is $2-d^2/2$ and the remaining terms are $v+v^2/4$ for $v=u,d^2/u$. Cross powers in $|A|^2$ integrate to zero by the integer cosines. Thus
\[
 \int_0^\pi |U|\,d\phi\le C_{u_0}\omega^2+.1,\qquad
 C_{u_0}=\frac{22}{7B_0^2}\left[(2-d^2/2)^2+
 \sum_{v\in\{u_0,d^2/u_0\}}(v^2+v^4/16)\right],
\]
where $\pi d^2/(4B_0^2)<.1$ at every chosen center. Using $\nu\ge n$ and $zh\le1$ gives
\[
 |I_v|\le
 \frac{\mathcal E(0)\exp[(C_{u_0}\omega^2+.1)/n]}
      {\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)} . \tag{1}
\]

For $s\le t\le T\le.18$ and $n\ge n_0$ choose $u_L<u_0$, $u_R=u_0^2/u_L$, and $m_0=\max(m(u_L),m(u_R))$. This bounds $m$ on the whole interval since its radial derivative has the sign of $r^3-3r^2+a^2r+a^2$, which starts negative at $r_+$ and has strictly increasing derivative on the exterior. Take lower bounds $b,\delta$ for
\[
 \sqrt{1-m_0^2T^2-\frac{d^2}{4B(u_L)^2n_0^2}},\qquad \log(u_0/u_L).
\]
The checks give $b\delta n_0>1$, $\nu^2-U\ge b^2n^2$ on the real interval and $\nu\le1.02n$. The logarithmic derivative $g_\xi/g=(r-1)/(2B)-r/m$ is positive at the left endpoint and negative at the right.

Project $f$ onto its phase at the center and choose the outward direction with nonnegative projected derivative. A real projection with nonnegative initial value and derivative stays nonnegative by the real equation. Its endpoint derivative is at least $bn\sinh(bn\delta)|f(0)|$ by integrating the nonnegative residual against the hyperbolic sine kernel for the constant coefficient $b^2n^2$. To bound $|f_\xi(0)|$, project on its derivative phase, reversing both the projection and direction if the projected value starts negative. This gives an endpoint derivative at least $\cosh(bn\delta)|f_\xi(0)|$. Zero initial quantities need no estimate. On the other hand $f_\xi=(g_\xi/g)f+Z_*/g$, and the outward logarithmic derivative is negative at both ends. Each projected outward derivative is therefore at most $2\omega\sqrt{m_0}$. Using $\sinh x\ge e^x/3$ for $x\ge1$ yields
\[
 \mathcal E(0)\le P_b\,\frac{\omega^2}n e^{-2b\delta n},\qquad
 P_b=2m_0[4+9(1.02/b)^2].
\]

For a single degree put $L_p(k)=n_0^p e^{-kn_0}$. For a full tail beginning at $n_0=N$ use the same expression divided by $1-(1+1/N)^p e^{-k}$, a majorant by decreasing consecutive ratios. Set $k=2b\delta-C_{u_0}T^2$. Integrate (1) with width $n(T-s)$ and the angular bound. When $s=0$, use $\sinh x\ge x$. In all other bands $\omega\ge N/50$ and $\sinh(\alpha_\pm\omega)\ge.47e^{\alpha_\pm\omega}$. Since $e^{.1/n}\le1.03<5(.47)^2$, the two bounds are respectively
\[
 3D_f P_b(T-s)\frac{1.03}{HK} L_2(k),\qquad
 15D_f P_b(T-s)T^2 L_4(k+(H+K)s).
\]
For row 2 use the first bound with $n_0=n,\ T=e_{j_\ell}/n$ and the following pairs $(u_L,u_0)$ in order from $\ell=3$ to $14$,
\[
 (.91,200),(.82,60),(.76,30),(.76,20),(.73,12),(.67,12),
 (.67,7),(.64,7),(.67,5.2),(.64,5.6),(.76,4.4),(.76,4.4).
\]
For row 3 use the tail formula on $[j/50,(j+1)/50]$, $j=0,\ldots,8$, with
\[
 (.67,5.2),(.76,4.4),(.94,3.8),(1.06,3.6),(1.27,3.4),
 (1.39,3.4),(1.63,3.2),(1.87,3.2),(2.23,3.2).
\]

## 4. Intermediate ratios

For $.18\le t\le.51$, $n\ge N$, start at $u=1$. Here $V\le(E+3)/m^2<\omega^2/2$ by $G/A^2\le2/r+a^2/r^2<3$ and the tested lower bound for $m(1)$. The exterior energy bound gives $|Z|<3$. The tortoise length to $u=3$ is at most $\max(m(1),m(3))\log3<10.2$, by $dr_*/d\xi=m$. Thus $|Z|\le 3+20.4\omega<23\omega$ there. Using $4<m(3)<2.3^2$ and the evaluated logarithmic derivative of $g$ gives
\[
 |f|<11.5\omega,\quad |f_\xi|<6\omega,\quad
 \mathcal E(0)<81n\omega^2,
\]
where $\nu^2/n^2\le1+a^2(.51)^2$. Apply (1) centered at 3. For each adjacent interval $[s,T]$ from $.18,.19,.21,.30,.51$, concavity of $(H+K-C_3 t)t$ bounds it below by the smaller endpoint value $k$. The contribution is at most
\[
 15D_f\cdot81(T-s)T^2 L_6(k).
\]

## 5. Upper semicircle for the high-frequency wedge

Here $\beta=E/\omega^2\le1/.51^2+a^2<4.60$. Use the interior event minus wave and $r=1+d e^{i\phi}=1+x+i y$ on the **upper** arc. Then $y^2=d^2-x^2$, $A=2(1+x+x^2-d^2)+2iy(1+x)$, $\Delta=-2y^2+2ixy$. In particular
\[
 \Re(\Delta\bar A^2)=8y^2(1-d^2+dx+d)(d^2+dx+d-1).
\]
This becomes positive close to $x=d$. Checking 512 equal rational boxes covering $[-.507,.507]$ with the common $d$ interval gives, on the arc,
\[
 \Re(1-\beta\Delta/A^2)>.98,\qquad
 2(1+x)\Re A-\beta x>0,\quad
 \frac{|\Delta' A-4r\Delta|}{|A|^3}<1.25,\quad
 \frac{|G|}{|A|^3}<.85 .
\]
The checks multiply pairs representing $u+i y v$ and compare squared norms. The first inequality extends to the half-disk by the harmonic minimum principle, since $A$ has no zero there and $\Delta\le0$ on the diameter. Choose $p=\omega\sqrt{1-\beta\Delta/A^2}$ with positive real part, so $p=\omega$ at both ends. Along the arc $dr_*/d\phi=A/(2y)$, and
\[
 \Im(A^2-\beta\Delta)=2y[2(1+x)\Re A-\beta x]>0
\]
on its open part. Continuity from the positive real endpoint gives $\Im(p\,dr_*/d\phi)\ge0$.

Differentiate the column $(\sqrt p Z,Z_*/\sqrt p)$. Its matrix is the sum of the skew rotation matrix with upper-right entry $1$ times $p\,dr_*/d\phi$, the diagonal with entries $\pm(\partial_\phi\log p)/2$, and the lower-left correction $(\Delta G/(A^4p))dr_*/d\phi$. The leading Hermitian part has largest eigenvalue $\Im(p\,dr_*/d\phi)$. Its integral is $\omega\Im[r_*(\pi)-r_*(0)]$ since $(p-\omega)dr_*$ is regular at the endpoints and its integral can be deformed to the real diameter. The remaining integrated norm is at most
\[
 \int\left[
 \frac{\beta|\Delta' A-4r\Delta|}{4\cdot .98|A|^3}
 +\frac{|G|}{.98\omega |A|^3}\right]|dr|
 \le\frac{\pi d}{.98}\left(\frac{4.60\cdot1.25}{4}+\frac{.85}{W}\right)<2.52 .
\]
The square-root bound $|p|\ge.98\omega$ used here is slightly weakened.

At each root the limiting plus and minus directions $(1,\pm i)$ are orthogonal. Apply the norm inequality first away from the endpoints and then take the Frobenius limits. The initial norm is $\sqrt{2\omega}\exp(\omega\Im r_*(0))$. The terminal norm dominates $|B_i|\sqrt{2\omega}\exp(-\omega\Im r_*(\pi))$. With the branches real on the interior segment, $\Im r_*(\pi)=-\pi c_-/2=-\alpha_-/4$ from the argument of $r-r_-$. Thus
\[
 |B_i|\le e^{2.52-H\omega/2},\qquad |A_i|<2.
\]
Using $e^{(K-H/2)W}>10^6$ and $e^{HW}>10^6$, obtain $|X|\le1.01 e^{2.52-H\omega/2}$ and $h^2/(1-h^2)\le.001 e^{-H\omega}$. It follows that $|I_v|\le320\omega e^{-H\omega}$. Multiply by the angular sum and integrate by parts to get the upper bound
\[
 D_f\cdot 11\cdot320\, e^{-HW}(W^3/H+3W^2/H^2+6W/H^3+6/H^4).
\]

## 6. The three lowest degrees at zero frequency

Here $0<\omega\le e_{20}<w=10^{-6}$ and $\ell=0,1,2$. Use $y=r_*(r)-r_*(2)$ and $H_0(r)=r^2/A^2$. The potential measure satisfies
\[
 V\,dy=(E/A+G/A^3)\,dr\ge(L/A-H_0'(r))dr .
\]
On each of $[1.52,2]$ and $[2,4]$, $V>w^2$, the tortoise length is below 180, $\int dr/A>.1$, and the endpoint drop of $H_0$ exceeds $.069$. For example, on $[l,r]$ use $2l(l^2-a^2)\Delta(l)/A(r)^4$ as a lower bound for $V$. Project $Z$ onto its phase at $r=2$, choosing the direction in which the projected derivative starts nonnegative. The projection is increasing and convex, giving
\[
 (.069+.1L-180w^2)|Z(2)|\le2\omega,\qquad
 |Z(2)|\le B_\ell\omega,\quad (B_0,B_1,B_2)=(30,8,4).
\]
Here and below $Z(2)$ denotes evaluation at radius 2.

**Transmission.** We need $\tau\le T_\ell\omega^2$. For $r\ge2$,
\[
 dy/dr=1+2r/\Delta\le1+6/(r-1)
\]
since $\Delta\ge a^2(r-1)^2$ and $4/a^2<6$. Hence $y(10)<23$, $\omega y(.75/\omega)<1$ and $\omega y(.5/\omega)<.65$ using $\omega\log(1/\omega)\le w\log(1/w)<14w$.

For $\ell=0$ let $g$ be the unit infinity solution in the coordinate $y$,
\[
 g(y)=e^{i\omega y}+\int_y^\infty \frac{\sin(\omega(s-y))}{\omega}V(s)g(s)\,ds .
\]
Beyond $y=1/\omega$ the radius is larger than $R_b=.75/\omega$. The integral of $V\,dy/\omega$ on this tail is bounded by
\[
 b=\left[\frac{2+a^2/R_b}{2R_b^2}+\frac{a^2\omega^2}{R_b}\right]/\omega
\]
from the potential measure and $E\le a^2\omega^2$. This increases with $\omega$. Ordered Volterra iteration gives $\int_{1/\omega}^\infty V|g|dy/\omega\le e^b-1\le b/(1-b)<.01$. The remaining sine kernel on $[0,1/\omega]$ is positive for $s>y$. Iteration therefore gives $\Re g\ge\cos(\omega y)-.01>0$. Differentiating the integral at zero, using only $2\le r\le10$ for the positive part and charging the same tail, yields
\[
 -\Re g_y(0)\ge c_0(c_0-.01)(H_0(2)-H_0(10))-.01w>1/7,\quad
 c_0=1-(23w)^2/2.
\]
Since $Z$ is a multiple of modulus $\sqrt\tau$ of $g$, $T_0=196$ follows.

For $\ell=1,2$ take $R_b=.5/\omega$ and $Y_b=y(R_b)$. On $[0,Y_b]$, $V-\omega^2\ge0$ since $\Delta/A$ increases and $2\Delta(2)/A(2)>.25+a^2w^2$. Let $s$ solve $s_{yy}=(V-\omega^2)s$ with data $0,1$ at $y=0$. The static $E=2$ solution with these data is
\[
 s_0=\sqrt{A(r)A(2)}(r-1)\int_2^r\frac{du}{\Delta(u)(u-1)^2},
\]
by reduction of order with $R=r-1$. It is increasing and nonnegative. The trial function $(1-\omega^2y^2/2)s_0$ has nonpositive residual under $\partial_y^2-(V-\omega^2)$ by the product rule and $E\ge2$. The difference from $s$ has zero initial data and the comparison follows by iterating the integral equation with kernel $y-s'$ for the integration variable $s'$. Thus $s(Y_b)>.13/\omega^2$ by replacing $\Delta(u)$ by $(u-1)^2$ in the denominator and using $\sqrt{A(2)}>2.17$. The current then gives
\[
 s(Y_b)\omega\tau=\Im(\overline{Z(2)}Z(R_b))
 \le B_\ell\omega(B_\ell w+1.3),
\]
where the final estimate integrates $|Z_*|\le2\omega$. Take $T_\ell=B_\ell(B_\ell w+1.3)/.13$.

**Static continuation and the cancellation.** Traverse $x=r-1=e^{-i\phi}$ from 1 to $-1$. Use two real static basis solutions of $(\Delta R')'=LR$ normalized at $x=1$. The polynomial $P$ is $1,x,(x^2-d^2/3)/(1-d^2/3)$ respectively. The other solution $Q_s$ before normalization is $x^{-\ell-1}\sum_{k\ge0}a_k x^{-2k}$, where $a_0=1$ and
\[
 [m(m-1)-L]a_k=d^2(m-2)(m-1)a_{k-1},\qquad m=\ell+1+2k .
\]
Substitution verifies both. The positive series has ratio tending to $d^2<1$, hence $|Q_s|\le1$ after normalization. Both static columns are real at both endpoints. Let $p$ be the sum of absolute coefficients of $P$. Set $u=\Delta(2)P'(2), v=-\Delta(2)Q_s'(2)$ in radial arguments. Then $u\ge a^2\ell,\ v\ge a^2(\ell+1)$ by the coefficients. Put $W_s=u+v\ge W_0=a^2(2\ell+1)$.

Write $(F_0,G_0)=(R,\Delta R')/\omega$ in the two static columns $(P,\Delta P')$ and $(Q_s,\Delta Q_s')$ with coefficients $c,b$. Their determinant is $-W_s$. Initially $G_0=D_0-\mu F_0$ with $D_0=\sqrt{A(2)}Z_*/\omega$ and $\mu=2\Delta(2)/A(2)<v$. Therefore $c=((v-\mu)F_0+D_0)/W_s,\ b=((u+\mu)F_0-D_0)/W_s$. For $\mathcal N=p|c|+|b|$ the initial bound is
\[
 \mathcal N(0)^2\le 2p^2[B_\ell^2/A(2)+16 A(2)/W_0^2]=:D_\ell .
\]
Along this circle $L_1=E-L-\omega^2 A^2/\Delta$ satisfies $|L_1|\le32\omega^2$ since $|\Delta|\ge a^2$ and $|A|\le A(2)$. Variation of constants gives $dc/dr=Q_s L_1 F_0/W_s$ and $db/dr=-P L_1 F_0/W_s$. Thus
\[
 |F_0|\le\mathcal N\le\mathcal N(0)e^{2p\,32\omega^2\phi/W_s}.
\]
At either real endpoint the current divided by $\omega^2$ is $-W_s\Im(\bar c b)$. The derivative of this coefficient expression along the arc is bounded by $32\omega^2\mathcal N^2$. Consequently
\[
 |J-\omega\tau|\le J_\ell\omega^4,\qquad
 J_\ell=32\pi D_\ell\exp(4\pi p\,32w^2/W_0).
\]
Using $1-zh\le25\omega$ in §3 gives $|I_v|\le (J_\ell+25T_\ell)\omega^2/(2HK)$. Sum with angular cost 16 and integrate $\omega^2$ to $e_{20}$ for row 1.

## 7. Why endpoint signs can bracket a zero

For fixed $\ell,\omega>0$ the angular eigenvalue is simple. The weighted Wronskian of two regular solutions is constant and vanishes at an endpoint, so they are proportional. In the Legendre basis $L_0$ is diagonal with eigenvalues diverging to infinity. Its resolvent is a norm limit of finite rank cuts. Adding the bounded potential preserves this property by the inverse identity at a sufficiently negative spectral parameter. The spectral projection about an isolated eigenvalue varies continuously by a small resolvent circle and the geometric inverse series. Locally one can thus choose a continuous normalized eigenvector. The equation gives continuity also in the norm of $(1+L_0)S$, sufficient for endpoint evaluation by §2 with the shifted denominator. The squared endpoint is independent of phase.

For the radial equation the two horizon tails of $V$ decay exponentially in $r_*$ by the simple roots and the infinity end is $O(r_*^{-2})$. These bounds are uniform on the closed spin interval, locally in positive frequency for each fixed degree. One can also use $\lvert V\,dr_*\rvert=|E/A+G/A^3|\,|dr|$ directly. At each end construct the required unit waves by the sine-kernel integral of §6 or its reflected form. The $j$th iterate is bounded by $(\int |V\,dr_*|/\omega)^j/j!$ from ordering the variables. Differentiating once merely replaces the outer kernel by a cosine. Thus values and derivatives at interior match points vary continuously, by uniform convergence and continuous dependence of the integrals. The tortoise coordinates are monotone on each open radial interval with the explicit primitive of §1. The determinant of the local opposite horizon basis has modulus $2\omega$. The incident coefficient of the unit infinity wave has modulus at least one by current conservation. Hence none of the scattering divisions obstruct continuity.

The estimates above give spin-independent integrable majorants. In rows 2–4 one may take the constant bound on each indicated $t$ band at each $n$ before summing the exponential moments. Row 1 has the explicit quadratic bound and row 5 a finite eligible sum at each frequency dominated by a cubic times an exponential. The remaining finite panel intervals have positive lower frequency. Dominated convergence therefore gives continuity of the entire $F(a)$ on the bracket. Opposite endpoint signs imply at least one interior zero of $F$ and of $d^2 F/(16\pi(1-d)^2)$. This argument supplies neither monotonicity nor uniqueness.

**Arithmetic conventions.** The checker uses rational endpoint operations and exact integer square roots. The alternating expansion for $\arctan(1/2)+\arctan(1/3)=\pi/4$ encloses $\pi$. For a lower bound on $\log x$ divide by powers of two to reduce to $1\le v\le2$ and use the first 16 terms of $2\operatorname{atanh}((v-1)/(v+1))$ for each logarithm. Round $b,\delta$ downward at 12 decimal places. For $0\le x\le256$, round the argument outward at 14 decimal places, evaluate the exponential series at $x/256$ through power 24, add twice the first missing term for an upper bound and square eight times with directed rounding. These operations cover constants in the written estimates. They do not verify the finite frequency workers or identify the functional with a point-split stress on a reacting spacetime.
