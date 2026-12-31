# Differentiating the complete polar sum

On the entire real interval $[.86196,.86198]$ the stationary functional of [FLUX](inputs/FLUX.md) satisfies

\[
 F\in C^5,\qquad \boxed{\displaystyle\frac{\sup|F^{(5)}|}{5!}<2.1\cdot10^{39}}.       \tag{1}
\]

In a five-node interpolation this constant multiplies a product of four spin distances. All frequencies and all degrees enter (1). The calculation may use **different** real meshes and omissions at the five spins. Differentiating a panel truncation, or treating a uniform bound on the omitted values as a derivative bound, would give no such result.

[derivative.py](derivative.py) checks scalar estimates by rational arithmetic. The analytic argument uses the equations, contours and elementary comparisons rederived in the included [TAILS](inputs/TAILS.md), abbreviated T below. We give the changes of range, complex estimates and convergence argument here. All normalizations use $M=1$.

## 1. Freeze the angular problem

Change variables in the defining integral to $\chi=a\omega$. Thus $C=\chi^2$, and $E$ and $S_\ell(1)^2$ are independent of spin. Write

\[
 n=\ell+\tfrac12,\quad h=\sqrt{n^2+\chi^2+3},\qquad
 f_{n,\chi}(a)=\frac{1-d}{\pi d^2 a}\,S_\ell(1)^2 I_v(a,\chi/a),\quad
 F=\sum_n\int_0^\infty f_{n,\chi}\,d\chi .
\]

Here $d=\sqrt{1-a^2}$. The symbol $h$ in this proof denotes the size of the spectral parameters. Write $z_\pm=\exp[-2\pi(1/d\pm1)\chi/a]$ for the thermal factors. T §§1–2 give $\ell(\ell+1)\le E\le\ell(\ell+1)+\chi^2$ and $S_\ell(1)^2\le 2(E+\chi^2+1)$. Angular perturbation estimates and small gaps between angular branches are thereby avoided altogether.

Set $b_n=\max(1.2,.441n)$ and call $\chi\ge b_n$ the upper region. Define

\[
 C_0=1.42+1.75h,\quad
 K=1.05(125+4h)(3+4.6h C_0)(4+1.5C_0)
\]

outside the upper region. In the upper region use $C_0=1.42$ and $K=5000h^2$. Both choices give $K>20000$ and $K\ge5000h^2$. We prove a modewise disk estimate

\[
 |a-a_0|\le R=1/K,\qquad
 f_{n,\chi}\text{ holomorphic},\qquad |f_{n,\chi}|\le M_h=10^{19}h^7             \tag{2}
\]

for every real $a_0\in[.86196,.86198]$. The real diameters lie inside $[.86191,.86203]$, where $.5068<d<.5071$. Small real values on those diameters will supply the decay missing in (2). The disk radii shrink at high labels. No common complex neighborhood for the sum is assumed.

## 2. An outgoing solution estimate on the real exterior

Use $x=r-r_+$, $g=2d$, $c=1+1/d$, $m=1/d-1$, and the scaled tortoise coordinate

\[
 s=\frac{x+c\log x-m\log(1+x/g)}a.
\]

This is $r_*/a$ up to an additive constant. Primes in this section denote $s$ derivatives. With $A=r^2+a^2$, $G=2r(r^2-a^2)+a^2\Delta$ and $\Delta=x(x+g)$, the forced equation for $Z=\sqrt A R_{\rm radial}$ is

\[
 Z''=(V-\chi^2)Z+P,\qquad
 V=a^2\frac{\Delta}{A^2}(E+G/A^2),\qquad V\,ds=\frac aA(E+G/A^2)dx .
\]

The coefficient signs in the two polynomials expanded in [GRID](inputs/GRID.md) and the decreasing quotient in T §2 apply on this full range. Thus $V>0$ has one maximum. Also $0<G/A^2<3$ and $A>4\sqrt\Delta$ since $\sqrt\Delta\le x+d$ and $A-4(x+d)$ has minimum $a^2$.

The following bounds hold with $u=\chi/h$.

* $\int V\,ds\le .58h^2$ by $A\ge r^2$.
* The interval $V\ge \chi^2/2$ has length at most $3.5h/\chi$.
* $\int \min(V,\chi^2)ds\le4.6h\chi$.

Indeed if $u\ge.31$ the interval is empty by $A>4\sqrt\Delta$, and the integral follows from the first bound. Otherwise $V/h^2\le .09 x$ by the decreasing function $(x+g)/A^2$, and $V/h^2\le a^2/r^2$. Thus the interval lies between $x_l=5.5u^2$ and $x_r=1.23/u-1.5$. Since $ds/dx\le1.17+3.46/x$, multiplying this length estimate by $u$ gives at most
$1.17\cdot1.23-1.755u+3.46u\log(.224/u^3)<3.5$.
For the integral add the two tails using $V\,ds$, at most $1.755u$ and $a/1.23$ in units of $h\chi$. The scalar checks maximize $u\log(b/u^3)$ at $b^{1/3}/e$.

For a solution with scattering asymptotes set

\[
 J=\int |P|\,ds,\quad Q=|Z'|^2+(\chi^2-V)|Z|^2,\quad
 D_0=\max(\|Z'\|_\infty,\sqrt{\sup Q}),\quad I=\int V |Z|\,ds .
\]

Off the indicated interval $\chi|Z|\le\sqrt2 D_0$. On it, integrate the derivative from the nearer endpoint. Thus $\chi\|Z\|_\infty\le C_0D_0$. In the upper region $h\le2.9\chi$ so the interval is empty. Furthermore on $V>\chi^2$,

\[
 (|Z|)''\ge (V-\chi^2)|Z|-|P|.
\]

This follows by differentiation and Cauchy–Schwarz, or by regularizing to $(|Z|^2+\delta^2)^{1/2}$ and passing to the limit. Integration, adding the truncated part of $V$, gives

\[
 I\le (2+4.6h C_0)D_0+J.                                                \tag{3}
\]

In the upper region directly $I\le .58h^2 C_0D_0/\chi\le2.4hD_0$.

For a unit incident free scattering solution from either end $D_0\le2\chi$. Current conservation controls both end energies, and $Q'=-V'|Z|^2$ bounds $Q$ by its end values. In $V>\chi^2$ project along the phase of $Z'$ at the point of interest, reversing both the projection and direction if necessary to start with nonnegative projected value. While the outward derivative stays positive the projected second derivative is nonnegative. This controls the derivative by one at an endpoint, completing the estimate.

For the purely outgoing response to $P\in L^1$, each outgoing amplitude times $\chi$ is bounded by $C_0 J$. To see this, integrate the derivative of the Wronskian with the homogeneous unit incident wave from the same end. The opposite-end Wronskian vanishes, and at the chosen end its modulus is $2\chi$ times that amplitude. The outgoing response exists by variation of parameters with outgoing waves at opposite ends. Their determinant cannot vanish by current conservation, and their boundedness and scattering asymptotes follow from the integrable-potential Volterra series in T §7. Now $Q'=-V'|Z|^2+2\Re(\bar Z'P)$ gives $\sup Q\le2C_0^2J^2+2D_0J$. The previous outward projection works whenever the initial derivative exceeds $J$, since the total loss from $P$ is at most $J$. Hence

\[
 D_0\le\sqrt{2C_0^2J^2+2D_0J}+J
 \quad\Longrightarrow\quad D_0\le(4+1.5C_0)J .                           \tag{4}
\]

This uses no inverse transmission bound, which would be very costly under a high barrier.

## 3. Varying the exterior at fixed $s$

Here the background spin is real $a_0$. The radial coordinate must move to keep $s$ fixed. Denote the continued potential by $V_a$ and write $V=V_{a_0}$. With $t_0=\log x$ at $a_0$ and $L=(-t_0)_+$ we use

\[
 |V_a-V|\le |a-a_0|(85+3.5L)e^{|a-a_0|(85+3.5L)} V .                   \tag{5}
\]

Continue $t=\log x$ via the implicit equation for $s$. A dot denotes a complex spin derivative at fixed $s$. Then

\[
 \dot t=\frac{x/a+(c/a-\dot c)t-(m/a-\dot m)\log(1+x/g)
                  -m(\dot g/g)x/(x+g)}{x+2+mg/(x+g)} .
\]

Even on $|a-a_0|\le10^{-4}$ one has $|1/a|<1.17$, $|\dot d|<1.71$, $|\dot g/g|<3.4$, $|m|<.98$, $|c/a-\dot c|<3.3$, $|m/a-\dot m|<5.7$ by $\dot d=-a/d$, $\dot c=\dot m=a/d^3$ and the small disk about the real values. For $|\Im t|\le.1$ the denominator has real part at least $.99|x|+1.99$. If $|x|\le1$ use $|\log(1+x/g)|<.72$ and $|x/(x+g)|<.51$. If $|x|\ge1$ use $\log(1+x/g)=t+\log(e^{-t}+1/g)$ with the latter logarithm of modulus below $.72$. These follow from the moduli and arguments of the two terms in each sum. In the latter case the coefficient of $t$ reduces to $2/a$. The resulting bound is $|\dot t|\le4+1.7(-\Re t)_+$, using $\log |x|\le |x|-1$ in the second case. Integration along radii of the disk gives $|t-t_0|\le |a-a_0|(4.1+1.71L)$ for $L\le250$. This stays below $.05$, closing the continuation. Local uniqueness of the implicit root gives a holomorphic branch, equivalently continue on radial segments with analytic dependence on their complex endpoint.

For $L>250$ instead iterate
$t=(a/c)s-e^t/c+(m/c)\log(1+e^t/g)$.
On the unit disk about $(a/c)s$ the exponential terms and their derivatives have modulus below $10^{-90}$ because $|(a/c)/(a_0/c_0)-1|<.001$. This is a contraction. The same implicit derivative then has $|\dot t|<2L$.

Bounds for the potential's logarithmic derivative can be checked directly on

\[
 A=x^2+2r_+x+2r_+,\qquad
 G=2(x+r_+)(x^2+2r_+x+g r_+)+a^2 x(x+g),\qquad
 V_a=a^2 x(x+g)(EA^2+G)/A^4 .
\]

At fixed $t$ the absolute logarithmic derivative is below 17. In fact the coefficient costs for $A,G,x+g$ are at most $1.16,5.8,3.4$ respectively by the product rule, plus $2.34$ for $a^2$. The coefficients at real spin are positive. On the enlarged disk their phase changes are at most $10^{-4}$ times these costs. For $L\le250$ monomials through degree four then have phases of absolute value below $.202$. Replacing sums by sums of moduli costs at most $1/\cos(.202)$ for those polynomials. For $L>250$ terms with positive powers of $x$ are negligible beside the constants after removing the single leading $x$.

If $L\le2.4$ the $t$ logarithmic derivative has modulus at most $8.1$. Indeed the numerator and denominator degrees are 6 and 8. Cross multiply the two logarithmic derivatives. Each difference of degrees is at most 8 in modulus and $|\Im t|<.001$, so the two phase factors cost less than $1.01$ together. For $L>2.4$ one has $|x|<.1$ and the bound is 2. Explicitly $|x/(x+g)|<.11$, $|A_t/A|<.11$, $|(EA^2+G)_t/(EA^2+G)|<.34$ by the displayed polynomials. The last estimate also follows by bounding the numerator by the sum of absolute nonconstant coefficients times their powers and degrees and using the nearly positive phases above. For $L>250$ these same three nonconstant costs are each below $.001$ by $|x|<10^{-90}$, so $|\partial_t\log V_a|<1.01$. For $L\le250$ reinsertion of the displacement estimate into the differential inequality gives $|\dot t|\le4.1+1.71L$. Combining with the bound $|\dot t|<2L$ in the far tail gives $|\dot V_a/V_a|\le85+3.5 L$ (for the first range use $17+8.1(4.1+1.71\cdot2.4)<85$). Integration proves (5).

For $L\le9+h$ the multiplier of $|a-a_0|V$ in (5) is below $122+4h$ since $R\le1/(5000h^2)$. In the remaining tail it is below $100(1+L)e^{.002L}$. To integrate the tail without inverse powers of $\chi$, first note that $\int_{.5}^1 V\,ds\ge .0045(E+3)$ in the $x$ variable. Choose a point there with $|Z|\le225 I/(E+3)$ by averaging, then integrate $|Z'|$ to $x=e^{-L}$. Thus $|Z|\le225I/(E+3)+3.5(1+L)D_0$ there. Using $V\,ds\le.3(E+3)dx$, this tail costs at most

\[
 30\int_{9+h}^\infty (1+L)e^{-.998 L}
       [225 I+3.5(1+L) h^2 D_0]\,dL\le3I+4D_0
\]

in units of $|a-a_0|$. The checker uses $h^2\le9\exp(2(h-3)/3)$ and bounds the polynomial growth from the lower limit by an exponential. By (3) and (4), for an outgoing response to $P$,

\[
 \|(V_a-V)Z\|_1\le |a-a_0|\, B_0(4+1.5C_0)\|P\|_1,\qquad
 B_0=(125+4h)(3+4.6h C_0),
\]

with $B_0=(125+4h)3h$ in the upper region. For the incident solution the corresponding right side is $|a-a_0| B_0\,2\chi$. In either case $R B_0(4+1.5 C_0)\le20/21$.

Start with that incident solution and add successive outgoing responses to the potential difference times the preceding term. The forcing series converges geometrically in $L^1$, and the waves and derivatives converge uniformly by (4). The estimates in (5) supply an integrable parameter-independent bound at fixed $n,\chi$ for the potential differences, giving holomorphic dependence term by term and in the limit. At real spins the resulting solution has exactly the required incoming amplitude and outgoing condition. By the Wronskian estimate the total change of the reflection coefficient in the $s$ basis is at most $42C_0 R B_0<27$. In particular its complex modulus is below 28.

## 4. Interior transfer, including zero frequency

Put $r=1+d\tanh\eta$. The radial equation for $Y=R_{\rm radial}$ becomes

\[
 Y''+\Omega^2Y=0,\qquad
 \Omega^2=\chi^2 k^2+E\operatorname{sech}^2\eta,\qquad
 k=\frac{2(1+d\tanh\eta)-d^2\operatorname{sech}^2\eta}{a d}.
\]

The prime here means $\eta$ derivative. At either end use minus waves $e^{i\chi k_\pm\eta}/\sqrt{2r_\pm}$ with $k_\pm=2r_\pm/(ad)$, and plus waves of opposite phase. The determinant of the inner pair is $-2i\chi/(ad)$. The two transfer coefficients are determinants of event and inner waves at zero divided by this determinant, up to sign. Near the event horizon $as\sim c\log g-2c\eta$ on using the absolute radial difference. The reflection coefficient to use in this basis is consequently the preceding one times $\exp[-2i\chi c\log g/a]$. This phase has modulus below 2 on the disk by $|\partial_a(c\log g/a)|<20$ and $\chi R\le1/(5000h)$. The arbitrary inner phase cancels from the mixed term, as in FLUX.

Write $T=\log(100h^2)\le4h$. For $\chi\ge1/(20T)$ use the displayed equation. For $0<\chi<1/(20T)$ first vary an auxiliary complex frequency $v$ on $|v|\le1/(20T)$, replacing $\chi$ by $v$ and $E$ by
$E_v=\ell(\ell+1)+(E-\ell(\ell+1))v^2/\chi^2$. This gives the desired equation at $v=\chi$. In the first case let $v=\chi$. Both cases have $|\Im(v k_\pm)|\le.1$ and $|\Im(v k_\pm)|T\le.4$ by $|k|<7.1$, $|\dot k|<60$ on the spin disks. These estimates follow by the displayed formula with $-1\le\tanh\eta\le1$ and $|\dot d|<1.71$.

At $|\eta|\ge T$ the potential difference from $v^2k_\pm^2$ is bounded by $150h^2\operatorname{sech}^2\eta\le .06h^{-2} e^{-2(|\eta|-T)}$. Indeed $|\tanh\eta\mp1|\le\operatorname{sech}^2\eta$ on the corresponding half-line. Solve by the Volterra integral from that end after stripping the phase. The stripped sine kernel at separation $y\ge0$ is bounded by $ye^{.2y}$, its derivative by $e^{.2y}$, by integrating the exponential. The kernel norm is at most $.06/(1.8^2 h^2)$ and the differentiated cost at most $.06/(1.8h^2)$. This proves holomorphy including $v=0$ and gives $|Y(\pm T)|\le2$ and $|Y'(\pm T)|\le20\chi_0+2/T$, where $\chi_0=\chi$ in the first case and zero in the auxiliary case. For the derivative use $T\le4h$ to absorb the stripped derivative.

On each remaining segment let $\lambda=(\Omega_0^2+T^{-2})^{1/2}$, where $\Omega_0$ is the real coefficient at $a_0,\chi_0$ using $E$ in the first case and $\ell(\ell+1)$ in the second. For $(\lambda Y,Y')$ the logarithmic norm growth in the direction toward zero is at most

\[
 (\partial_{\rm path}\log\lambda)_+
       +\frac{|\lambda^2-\Omega^2|}{2\lambda}.
\]

This follows by differentiating the squared norm and applying $2|uv|\le |u|^2+|v|^2$. The second term integrates to at most $.5+250\chi R T\le.7$ in the first case since $|\partial_a(k^2)|<1000$ and $\lambda\ge2\chi$. In the second it is at most $.5+52/800$. For the first term the growth factor is at most $\lambda(0)/\sqrt{4\chi_0^2+T^{-2}}$. On the inner side $k$ and $\operatorname{sech}^2$ are increasing toward zero. On the event side the $k$ term decreases, so only the positive derivative of the angular term need be retained, replacing the radial part in the denominator by $4\chi_0^2$. The initial norm at either end of the segment is below $30\sqrt{4\chi_0^2+T^{-2}}$ since $\operatorname{sech}T\le.02/h^2$. Thus the endpoint norms at zero are below $90\lambda(0)$ and the determinant is bounded by $90^2\lambda(0)<70000h$.

At $v=0$ both horizon solutions are proportional to $P_\ell(\tanh\eta)$ by the Legendre equation and endpoint regularity. Their determinant vanishes exactly. The complex disk estimate and the maximum principle applied after division by $v$ therefore bound the determinant by $70000h\cdot20T\chi$ at the desired small frequency. For $\chi\ge1/(20T)$ the same bound holds directly. With the inner determinant this proves $|A_i|,|B_i|<2\cdot10^6 h^2$ throughout the spin disk. This cancellation prevents a nonintegrable small-frequency derivative majorant.

On the real axis a useful additional bound is $|A_i|,|B_i|\le 4h/\chi$. Indeed take $\lambda=\Omega$ with no regularization. The norm growth estimate from an end is at most $\lambda(0)/(\chi k_-)$ by the same monotonicity argument. The event and inner initial norms are $\sqrt2\chi k_\pm/\sqrt{2r_\pm}$, so the two norms at zero are bounded by $2.7\lambda(0),1.5\lambda(0)$ respectively. Use $\lambda(0)\le4.2h$ and the determinant quotient.

Finally the holomorphic continuation of a real conjugate $w$ is $\overline{w(\bar a)}$. In the completed square of T §1 replace moduli squared by these products. We have $|z_+|\le e^{-20\chi}$ and $|z_-|\le e^{-6\chi}$ on the disks. Using $\chi/(1-e^{-12\chi})\le\chi+1/12$, the angular bound $4h^2$, reflection bound 56, and the two transfer bounds proves (2). Neither the complex reflection nor the complex angular weights require a denominator test on an infinite grid.

## 5. Real-axis envelopes for the same integrand

For every real diameter in §1 we prove
\[
 |f_{n,\chi}|\le S =
 \begin{cases}
 40000 & n=.5,\quad \chi<b_n,\\
 8000 & n=1.5,2.5,\quad\chi<b_n,\\
 110\,n^5 e^{-3n} & n\ge3.5,\quad\chi<b_n,\\
 10^5\chi^3 e^{-7\chi} & \chi\ge b_n .
 \end{cases}                                                            \tag{6}
\]
The following bounds refer to the unscaled radial and frequency variables in T. In particular $|Z_*|\le2\omega$ in the exterior. Put $t=\omega/n$, $H=6.1$, $J=18.6$, so $\alpha_-\ge H$, $\alpha_+\ge J$. The angular-normalization multiplier is at most $.72\cdot2(n^2+2\chi^2+1)$.

**Large degrees below $b_n$.** Here $t\le.512$ and the multiplier is at most $.72\cdot3.1n^2$. Use the lower continuation inequality (1) of T §3. It first eliminates the two horizon currents exactly, bounding the residual by the energy transported down the lower ellipse. This step keeps the angular sum integrable at small $t$. For $s\le t\le T_1\le.145$ use the real barrier in that section with $n_0=3.5$. For adjacent bands with endpoints $0,.02,.04,\ldots,.14,.145$, use the ordered pairs $(u_L,u_0)$

\[
 (.81,5.75),(.81,4.2),(.93,3.85),(1.08,3.6),
 (1.23,3.45),(1.38,3.35),(1.56,3.3),(1.63,3.3).
\]

The checker recomputes $b,\delta,P_b,C_{u_0}$ as there, verifies the signs and $b\delta n_0>1$, and finds
$2b\delta-C_{u_0}T_1^2+(H+J)s>3$.
For the first band use $\sinh y\ge y$. Elsewhere use the exponential formula for each hyperbolic sine. Consequently $|I_v|$ is at most $P_b e^{.1/n_0} n e^{-3n}$ times either $1/(HJn_0^2)$ or
$4T_1^2/[(1-e^{-2Hsn_0})(1-e^{-2Jsn_0})]$.
This fits (6).

For $.145\le t\le.512$ start at $u=.85$ in T §4. There $(E+3)/m^2<\omega^2/2$, so $|Z|\le3$. The tortoise length to $u=3$ is below 15. Thus $|Z|\le36\omega$ there and the two components $|f|,|f_\xi|$ in T §3 are at most $18\omega,5\omega$. The energy $\mathcal E$ is at most $210 n\omega^2$. On this band $(H+J-C_3 t)t>3$ by concavity, increasing the lower bound to 4 on $[.21,.512]$. Therefore the factor $t^2\exp[-(H+J-C_3t)tn]$ is bounded by $.21^2e^{-3n}$ even in the second part since $.512^2e^{-3.5}<.21^2$. Using the same exact exponential denominators at the lower endpoint proves the stated bound.

**Three low degrees below $b_n$.** When $\chi\ge.441n$ simply use the real transfer bound $4h/\chi$, reflection modulus at most one, and $z_+<.02$ in the completed square. For smaller $\chi$ apply the lower continuation at $u=3$. Here $t\le.512$ and
\[
 \frac{\omega^2 e^{C_3\omega^2/n}}{\sinh(H\omega)\sinh(J\omega)}
 \le .1 .
\]
Indeed $C_3t\le13.4$. Below $\omega=.1$ use the two linear lower bounds. Above, the ratio is at most $6\omega^2 e^{-11\omega}$.

At $n=.5,\omega\le .01$ the projection of T §6 at radius 2 on $[1.52,2],[2,4]$ has integrated coefficient above $.05$ in either direction. The checker verifies positivity by ten radial subintervals on each side and uses the drop of $r^2/A^2$ for the integral. Thus $|Z(2)|\le40\omega$. The tortoise distance to $u=3$ is below 10. For $\omega\ge.01$ start at $x=r-r_+=10^{-5}$, where $V\le\chi^2/2$ in §2 units. Thus $|Z|\le3$ there. The unscaled tortoise distance to $u=3$ is at most $1.05+3\log(1.05\cdot10^5)<40$. Combining gives $|Z|\le380\omega$ at $u=3$ and $\mathcal E\le22500 n\omega^2$.

For $n=1.5,2.5$ use the projection directly at $u=3$, a radius in $(2.5,2.55)$. For $\omega\le.11n$ the interval $[2,3.5]$ has $m=A/\sqrt\Delta\le5.6$ by the endpoint bounds and the single minimum from T §3. Its radial-to-tortoise derivative is at least 2, so the distance on either side is at least 1. The unscaled coefficient $V_{\rm T}-\omega^2$ is at least $n^2[(8/9)/5.6^2-.11^2]>.016n^2$, implying $|Z|\le2\omega/(.016n^2)$. Otherwise start at $u=.65$, where $(E+3)/m^2<\omega^2/2$. The tortoise length is below 14 by the logarithmic primitive. Hence in both cases $|Z|\le56\omega$, so $|f|,|f_\xi|\le28\omega,6\omega$ in the lower-ellipse coordinates and $\mathcal E\le480 n\omega^2$. The energy bounds and the hyperbolic-sine estimate establish the first two lines of (6), including the infrared endpoint by a uniform majorant.

**Upper region.** Here $t>.51$ and $\omega\ge1.2$. Use T §5 with $\beta\le4.60$. The 512 rational arc boxes are recomputed for the enlarged range of $d$. The same four arc inequalities hold and the integrated correction to the logarithmic norm is below 4. Thus $|B_i|\le e^{4-3.05\omega}$ and $|A_i|\le2$ by the current identity. The completed square gives $|I_v|\le7000\omega e^{-6.1\omega}$ by the thermal estimates checked in the script. Now $S_\ell(1)^2\le16\chi^2$ and $6.1/a>7$, proving (6).

## 6. Transfer of exponential decay to derivatives

For a fixed label rescale the disk by $w=(a-a_0)/R$. If $|f|\le S$ on the real diameter and $|f|\le M_h$ on the disk, choose $B\ge\log(M_h/S)$, $B\ge 50$. In the upper half-disk multiply $f$ by
\[
 \exp\left[\frac{2iB}{\pi}\log\frac{1+w}{1-w}\right].
\]
The modulus of this multiplier is one on the diameter and $e^{-B}$ on the circular arc. It is at most one inside, including as the corners are approached, where $f$ itself is continuous. The maximum modulus principle and the analogous lower half-disk estimate show on $|w|=\rho=1/(.26 B)$ that
\[
 |f|\le S \exp\left[\frac{2B}{\pi}\arctan\frac{2\rho}{1-\rho^2}\right]
     \le S e^5 .
\]
Indeed the angle is at most $2\arctan \rho\le2\rho$. Cauchy's formula now gives for $0\le j\le5$
\[
 |f^{(j)}(a_0)|/j!\le S e^5(.26 B K)^j .                                 \tag{7}
\]

Below $b_n$ take $B=55$ for $n<3.5$ and $55+4n$ otherwise, bounding $h$ at the upper frequency endpoint. The script integrates by multiplying (7) by $b_n$. It sums the first 45 labels exactly up to outward bounds, then uses a geometric series starting at $n=45.5$. The consecutive ratio is at most $(1+1/n)^{31} e^{-3}$, since $h/n$ decreases and the factors aside from the exponential grow at most as $n^{1+5+5(4+1)}$. The bound on $B$ persists using $h\le 2n$ and the decrease of $n^2e^{-n}$.

For the upper region use unit intervals $[l,x]$ beginning at $l=1.2,2.2,\ldots$ with $x=l+1$, $B=50+11x$, $h\le2.9x$, and $S\le 10^5 x^3 e^{-7l}$. There are at most $3x$ eligible labels. The inequality for $B$ follows by bounding $M_h/S$ using the actual $\chi$ and then increasing $\chi$ to $x$ in its polynomial and exponential upper bounds. The consecutive ratio beyond 20 intervals is bounded by $(1+1/x)^{19}e^{-7}$, and the comparison of $B$ with the logarithm persists by the decrease of $x^4e^{-4x}$.

These bounds give integrable majorants for every derivative through order five, uniform in the indicated real spin interval. Differentiation under the sum and integral is therefore justified by dominated convergence at every order, establishing (1). The certificate applies to the prescribed stationary mode functional. A stress defined by a joint horizon and coincidence limit or by a reacting collapse state would require a separate identification.
