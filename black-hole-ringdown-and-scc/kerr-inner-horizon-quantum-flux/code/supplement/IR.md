# The full infrared strip and the retained degrees at infinity

Use the notation of [ANGULAR](ANGULAR.md), especially the exterior potential, current and lower ellipse, and set $w=.004$. The first two steps enclose every positive frequency through $w$ for the computed degrees. Step 3 covers all higher degrees on the same strip at every angle. [tail arithmetic](../tails.py) checks the scalar budgets.

## 1. A cone at a finite radius

Take the infinity-outgoing solution $Z$ of unit amplitude. For $r\ge5$, $V$ decreases. Indeed the $E$ term in $D_r^3 V'$ is at most $-.8 E r^3$, with $D_r=r^2+a^2$. The terms involving $m$ explicitly are at most $12|m|wr^2+4m^2r$ and are absorbed since $E\ge\ell(\ell+1)$. For the positive term $\Delta G/D_r^4$, the logarithmic derivatives of $\Delta$ and $2r(r^2-a^2)$ are at most $8/(3r)$ and $3.1/r$, respectively. Thus $G'/G\le3.1/r$ and the derivative of the positive term is negative since $8r/D_r\ge 8/(1.04 r)$.

On $[R,R_1]$ use these lower bounds.

| Degree | $R$ | $R_1$ | Lower bound for $V$ |
|---|---:|---:|---:|
| 0 | 5 | 20 | $.98/r^3$ |
| at least 1 | 55 | 200 | $1.88/r^2$ |
| at least 4 | 192 | 500 | $18.8/r^2$ |

The first uses $\Delta\ge.6 r^2$ and $G\ge1.92r^3$. For the others use $E\ge L=\ell(\ell+1)$, $m^2,|m|\le L$ to get $.94 L/r^2$. In each case $V>w^2$ there and $\int_R^{R_1}(V-w^2)dr>2w$.

There is a turning point farther out. There $|Z_*|\le\sqrt2\,\omega$ by monotonicity of $|Z_*|^2+(\omega^2-V)|Z|^2$ and its value at infinity. Write $y=|Z|$, positive because the current is $\omega>0$. Then $y_{**}=(V-\omega^2)y+\omega^2/y^3$. If $y_*\ge0$ at the left endpoint, $|Z_*|$ increases to the turning point by $(|Z_*|^2)_*=(V-\omega^2)(y^2)_*$. Consequently $y(R)\ge1/\sqrt2$ by the current. Integrating the inequality for $y_{**}$ using $dr_*\ge dr$ contradicts the turning point bound. Thus $y_*<0$ at $R$ and at any earlier point in the same forbidden interval.

## 2. Low-degree impedance calculation

[infrared calculation](../src/ir.cpp) uses the first two radii. Let $e$ be the physical unit event minus wave for $Z$ at $R$, and $L_o$ the logarithmic tortoise derivative of the outgoing wave there. With $P=\Re(\bar e e_*)>0$ certified at every frequency, $\Re L_o<0$ implies $|e_*-L_o e|\ge P/|e|$. In particular the scattering determinant cannot vanish. Eliminating the outgoing multiple from $\bar e+\rho e$ gives
\[
 |\rho+\bar e/e|\le 2|q|/P
\]
by the event current. For stripped radial data $(y,d_y)$ as in [PANELS](PANELS.md), $P=\Re\{\bar y(d_y+r\Delta y/D_r)\}$. This is the lower gap in the infrared rows. Using $-\bar e/e$ as trial reflection costs at most $2g|U|/P$ in the divided column, where $g$ is the multiplier of $\rho U$. Ellipse interpolation uses finite data only, and the event-threshold identity for this trial numerator also holds at $q=\omega=0$. Bounds on $(0,w]$ suffice for the integral.

## 3. Infrared at every omitted degree

Here $n=\ell+1/2\ge4.5$. We improve the long barrier in [ANGULAR §2](ANGULAR.md) by using the sign at 192. First $H=D_r^3 V'>0$ up to $r=2.1$. The concave $h_1$ there is above $.63$ up to $1.5$ and above $1.73$ thereafter. On these two parts $\Delta/D_r<.08,.225$ respectively. Use $G/D_r\le2r+\Delta/D_r$, the nonnegative $(\Delta G)'$, and the square completion $-9 w^2r^3$ of ANGULAR §1. With $E\ge20$ this gives the claim. On $[2.1,5]$ and $[5,500]$ the potential is greater than $.03L/r^2$ and $.54L/r^2$ respectively by dropping $a^2(E-m^2)$ and bounding $4|am|w/L\le w$. Both exceed $w^2$. There is therefore just one left turn before $2.1$ for $q\ne0$, and the modulus decreases from that turn through $192$ by §1.

Keep arbitrary event coefficients $C,F$ and set $D^2=2q^2(|C|^2+|F|^2)$. The near-horizon monotonicity of the energy up to the left turn gives $|Z_*|\le D$ there. It remains so through $r(380)=1+(380+d^2/380)/2<192$ by decreasing modulus. Use $u=d e^\xi$, $B=(u-d^2/u)/2$, $M_0=D_r/B$, $f=Z/\sqrt{M_0}$ as in ANGULAR. On $5\le u\le380$ we have $.99 n<\nu<1.01n$ and $\nu^2-U_{\rm arc}>(.89 n)^2$, where $U_{\rm arc}=((\omega D_r-am)^2+d^2/4)/B^2$. Indeed split at 20, use $M_0<14,194$ by the convex rational upper bound in the checker, and use $|\omega D_r-am|/(nB)\le w M_0/n+1/B$. Also $M_0(5)<7$.

At 380 the real part of $\bar f(-f_\xi)$ is nonnegative, since $M_0$ is increasing there by differentiation. Both phase projections of ANGULAR §2 can now be taken **toward 5**. Projection on $f$ gives a nonnegative derivative and projection on $-f_\xi$ gives a nonnegative value. At 5 the modulus of the logarithmic derivative of $1/\sqrt{M_0}$ is below one and the same hyperbolic comparison bounds the projected derivative by $2\sqrt7D$. The distance is $\log76>4.33$. Hence
\[
 \mathcal E(380)\le260 D^2 e^{-7.7n}/n.
\]
The current $j$ is bounded by this expression. From $D^2=4q^2|C|^2-2qj$ and $|q|<.525n$ absorb the second term to give $D^2\le5q^2|C|^2$, proving $C\ne0$. Normalize $C=1$.

Continue on the lower ellipse at $u=380$. The bound in ANGULAR §4 costs less than $.1n$ in the exponent by putting $w/n$ for $1/40$ and $.99$ for $.97$ there. The bounds on $j$ and $|J|$ are both $1300 q^2 e^{-7.6n}/n$. ANGULAR §5 gives $|I_v|\le3000 n e^{-7.6n}$, using $|p|<1.36n$ and both signed hyperbolic factors. The angular sum, width and flux measure cost at most $3n^2 w/40$. Summing the decreasing ratios bounds the infrared remainder by **$1.2\,10^{-13}$ from degree 4 and $9\,10^{-20}$ from degree 6**, uniformly in colatitude.

## 4. Closing the high-frequency end for each retained degree

For each positive $m$, or for the whole group $m\le0$ indexed by $m_0=0$, let $m_0=\max(m,0)$ and let $W$ be the actual last edge from [edge formula](../tails.py). Use $g(\omega)=\omega-m_0/\eta$ in [UV](UV.md). The proof there through $|I_v|\le20\omega N^2(\omega/g)^4e^{-Kg}$ uses only $g\le\omega$, $Kg\ge9$, $m\le\eta(\omega-g)$ and $n\le3\omega$. All hold on $\omega\ge W$ for these modes. Since $\omega/g$ decreases weakly and $\omega^3\le W^3 e^{3(\omega-W)/W}$, charge each group
\[
 11 N^2 (W/g(W))^4 W^3 e^{-Kg(W)}/(K-3/W).
\]
[tail arithmetic](../tails.py) sums these upper bounds with rational arithmetic. The exponential lower bounds use only positive terms of the series. These costs say nothing about intermediate frequencies at uncomputed degrees.
