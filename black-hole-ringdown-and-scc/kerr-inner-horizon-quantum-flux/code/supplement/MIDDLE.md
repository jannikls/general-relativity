# An intermediate region including the high-degree superradiant tail

Use [ANGULAR.md](ANGULAR.md) throughout for the variables, exterior energy, lower continuation and current identity. The following **additional region** has absolute contribution below **$5\times10^{-33}$** in $M^4 T_{vv}^{\rm mode}/\hbar$, for every angle and $.70\le a\le.99$,
\[
 n\ge5400,\qquad t=\omega/n\ge1/40,\qquad
 \left[t\le.40\quad\text{or}\quad q\le.001n\right]. \tag{1}
\]
Here $q=\omega-ma/(2r_+)$ can be negative. The second alternative implies $t<.44$ since $.99/(2\cdot1.14)+.001<.44$. Together with ANGULAR.md this covers **all frequencies with $q\le.001n$ at $n\ge5400$**, and all $m$ for $0<t\le.4$ at those degrees. UV.md covers an overlapping region at higher frequencies. These estimates alone leave an unbounded gap, including positive $m$, $q>.001n$ and $t>.4$ near the inner shifted-frequency threshold and beyond it. [ELLIPSE](ELLIPSE.md) closes the asymptotic gap beyond a much larger cutoff. These estimates leave a large finite computation as well.

## 1. Exterior derivative

Write $b=am/n$. In ANGULAR.md, §2, we have
\[
 v^2:=\nu^2/n^2\ge\max\{1-2bt,\ (b-a^2t)_+^2/a^2\},
 \qquad .2<v^2\le1.44^2.
\]
The second lower bound follows from the angular square $(m/\sin\theta-a\omega\sin\theta)^2$ when $b>a^2t$, and from nonnegativity otherwise. If $b\le.89$ the first bound exceeds $.2$, and otherwise $(b-t)^2>.2$. Here $x_+=\max(x,0)$.

The exterior $H=D_r^3 V'$ from ANGULAR.md can now be negative at the event horizon. With $L=\Delta G$,
\[
 H_0''=\frac{L'''}{D_r}-\frac{12rL''+18L'}{D_r^2}
 +\frac{72r^2L'+96rL}{D_r^3}-\frac{192r^3 L}{D_r^4}\le1440.
\]
Indeed $G,G',G''$ are positive and bounded by $3r^3,8r^2,14r$ respectively, giving $L\le3r^5$, $L'\le14r^4$, $L'''\le144r^2$. Thus
\[
 \frac{H''}{n^2}\le -12(r-1)(1-1/(4n^2))-24bt+1440/n^2.
\]
For $b\ge0$ this is strictly negative. For $b<0$ it is strictly negative for $r\ge2$, and on $[r_+,2]$ we have $H>0$ using $h_1>.63$ as in ANGULAR.md. Thus the set $H>0$ is an interval if present, with $H$ ultimately negative. When $q\le.001n$ we have $b>0$ and $H(r_+)>0$ from
\[
 H(r_+)\ge4r_+(d\lambda-2r_+ amq),\qquad
 \lambda\ge.2n^2-1/4 .
\]
So $|Z_*|\le D$ by the same exterior energy argument as before for this entire sector.

If $q>.001n$ and $V$ decreases initially, $Q_*= -V_* |Z|^2$ implies on the first decreasing interval
\[
 \left(\frac{Q}{\omega^2-V}\right)_*
 =\frac{V_* |Z_*|^2}{(\omega^2-V)^2}\le0 .
\]
Here $\omega^2-V\ge q^2$, and everywhere
\[
 \omega^2-V=(\omega-am/D_r)^2-\Delta(\lambda+G/D_r^2)/D_r^2<n^2 .
\]
Consequently $Q\le10^6 D^2$ through that initial interval. After that, $Q$ can only decrease and then increase toward its infinity value. As in ANGULAR.md, convexity handles any interval with $V>\omega^2$. We have thus obtained $|Z_*|\le1000 D$ everywhere in (1).

## 2. Transmission, including negative $q$

When $q\le.001n$, put $P(\xi)=tD_r-b$ on the exterior. This is increasing. Let $\xi_c$ denote its root if present, zero otherwise. Choose $\xi_0=\max(.27,\xi_c)$ and $|\xi-\xi_0|\le.07$. We claim
\[
 \left|\frac{P}{B_0}\right|<.388,\qquad B_0=d\sinh\xi,\qquad M_0=D_r/B_0<2000 .
\]
Here $B_0>.028$. If $\xi_0=.27$, then $r<1.76$. For $P\ge0$, use $P(0)\le2(1+.715)\cdot.001$ and
\[
 \frac{P(\xi)-P(0)}{B_0}\le 2t\cdot 1.76\tanh(\xi/2)\le 2t\cdot1.76\cdot.17 .
\]
For $P<0$ compare to $P(\xi_c)=0$, giving $|P|/B_0\le2t\cdot1.76(\cosh(.27)-1)/.20$. If $\xi_0>.27$ then $r(\xi_0)\le1/\sqrt{t}$. The logarithmic derivative of $r$ is below one and the ratio of largest to smallest $B_0$ is at most $\sinh(.34)/\sinh(.20)<1.75$ by monotonicity of $\coth$. Hence $|P|/B_0\le2\sqrt t e^{.07}\cdot.07\cdot1.75$ by integrating $P'=2tr B_0$. These bounds also give the stated $M_0$ estimate.

It follows that $\nu^2-U\ge(.215n)^2$ using $d^2/(4n^2 B_0^2)\le1/(4n^2\cdot.20^2)$. The logarithmic derivative coefficient of $f$ in the expression for $f_\xi$ in ANGULAR.md, §2, has modulus below $4$ since $\xi\ge .20$. In the real projection proof there, $k=.215n$ and $k\tanh(.07 k)>8$, so the endpoint projected derivative is at most $2\sqrt{2000}D$. The same center estimate gives
\[
 j=\omega|T|^2\le\mathcal E_0\le 4\cdot10^6 D^2 e^{-.03 n}/n.
\]
Since $D^2\le4q^2|C|^2+2(\omega+|q|)j$ and $|q|<.94 n$, this proves $C\ne0$ and $D^2\le5q^2$ after incident normalization. As before, individual frequencies $p q=0$ may be omitted in integrating.

For $q>.001n$ we can normalize immediately by the current, giving $0\le j\le q$ and $D^2\le4q^2+2\omega q<1000q^2$. In that case $2x=4\pi c_+q>.03n$. With $x=2\pi c_+q$, $y=2\pi c_-p$, the two sectors therefore satisfy
\[
 D^2\le1000q^2,\qquad e^{-x-y-|x|-|y|}j\le 2\cdot10^7 q^2 e^{-.03n}/n. \tag{2}
\]

## 3. Ellipse choice

For any $u\in[.85,16]$ the exterior starting point satisfies $r<10$, $r-r_+\ge(.85-.715)^2/(2\cdot .85)>.01$, $B_0\ge.125$, $1<M_0<900$. The logarithmic derivative coefficient of $f$ has modulus below $4$. At $r=100$ use the explicit potential to get $V<\omega^2/2$ from $t\ge1/40$. Thus $|Z(100)|\le1000\sqrt2 D/\omega<11D$. The tortoise distance to the chosen point is below $100+(1+1/.14)\log(100/.01)<200$ by the logarithm formula, dropping the negative term. Hence $|Z|,|f|<210000D$, $|f_\xi|<10^6D$ and
\[
 \mathcal E_0\le2\cdot10^{11} n D^2.
\]

The [rational checker](../uv/middle.py) chooses a lower ellipse from a finite list in $[.85,16]$. On it, ANGULAR.md, §4, bounds the energy exponent by $\pi n\mathcal C(u)$ with
\[
 \mathcal C(u)=
 \frac{[t(2-d^2/2)-b]^2+t^2\sum_{z\in\{u,d^2/u\}}(z^2+z^4/16)+d^2/(4\cdot5400^2)}
 {v[(u-d^2/u)/2]^2}.
\]
At the same time
\[
 (|x|+|y|)/(\pi n)=\max(4t,2|2t-b|/d)=:\mathcal K.
\]
The checker proves $\mathcal C<\mathcal K-.01$ throughout (1). Thus (2) and the continued energy give
\[
 e^{-|x|-|y|}|J|\le2\cdot10^{14} n q^2 e^{-.03n}.
\]

For reproducibility, subdivide $(d,t,b)$ with $d\in[.14,.715]$, $b\in[-1,1]$ and $t\in[1/40,.4]$ or $[.4,.44]$. The latter range only needs $b\ge2(1+d)(t-.001)$ since the entire shared face is covered by the first range. Discard boxes violating this condition or $b^2+d^2\le1$ throughout. With subscripts $0,1$ indicating lower and upper endpoints, use
\[
 v^2\ge\max\left(1-2\max(b_1t_0,b_1t_1),
 \frac{(b_0-(1-d_0^2)t_1)_+^2}{1-d_0^2}\right),\quad
 \mathcal K\ge\max(4t_0,2\max(2t_0-b_1,b_0-2t_1)/d_1).
\]
The numerator of $\mathcal C$ uses the maximum modulus of the endpoint bounds on $t(2-d^2/2)-b$, then $d_1,t_1$ on the remaining terms. Cross-multiply and square using positive sides. If the box fails for every ellipse, bisect the coordinate of largest width with $t$ width weighted by five. The two trees terminate with 455 and 45 leaves including discarded boxes.

## 4. Absolute sum

Use $1/|\sinh x|\le(2+1/|x|)e^{-|x|}$ and similarly for $y$ in the last current formula of ANGULAR.md. Using $|p|<1.78 n$, $|q|<.94 n$,
\[
 |I_v|\le\frac{(2|p|+.4)(2|q|+.1)}2
 \left(2\cdot10^{14} n+2\cdot10^7/n\right)e^{-.03n}
 \le 2\cdot10^{15}n^3 e^{-.03 n}.
\]
The angular sum at each degree costs at most $3n^2$ by UV.md, §4. With frequency width at most $.44n$ and measure factor below $1/40$, the bound per degree is $10^{14}n^6 e^{-.03n}$. Sum from $5400.5$ using the initial consecutive ratio as a geometric majorant. Run `python3 -B uv/middle.py` for the subdivision, scalar inequalities and sum. All numerical comparisons use integer fractions. These estimates give asymptotic control, with no assertion that the intervening degrees or remaining infinite region were computed.
