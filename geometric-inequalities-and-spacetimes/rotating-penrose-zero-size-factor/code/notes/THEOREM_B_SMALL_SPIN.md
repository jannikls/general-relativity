# Theorem B. Uniform small-spin gain with explicit constants

Under [the hypotheses](SCOPE.md), write $m=M/R$, $j=|J|/R^2$. The estimates hold simultaneously as follows.
\[
 m\ge\tfrac12+j^2\max\{1-19j^{1/3},\ 1-130j^{1/2},\ 1-6000j^{2/3}\}.
\]
The exponents bound a one-sided deficit in the coefficient. For $j=0$ the displayed bound is the HI inequality. None is claimed optimal. In the proof below the new steps are a ramp with squared derivative controlled by its value, a single cubic test for both the high and low curvature contributions, and a second use of the energy remaining after the flux estimate.

## 1. Dichotomy and energy

Use [W1–W4](WEAK_IMCF.md) and [A1](THEOREM_A.md). The letters $a,V,S,D$ denote the normalized shear integral, gradient integral, scalar integral and positive time measure there. We may assume $j>0$ and $m-1/2<j^2$ since the other cases are immediate. For $X=\langle x^2\rangle$, $\rho=e^{-3t/2}$ put $L=\int\rho/X$ and $\gamma=1-L$. We have
\[
 0\le L\le 1,\qquad
 \int r\,dD\le8j^2,\qquad
 \int r(a+V)\,dt\le8j^2\gamma.                                          \tag{B1}
\]
Indeed $\int rS\,dt\ge8j^2 L$, and $dD\ge(S+a+V)dt$. We can use $\gamma\le1$ until the last refinement. All unmarked time integrals are from zero to infinity. Estimates with finite endpoints are taken at common Lebesgue points avoiding atoms. Subsequent exhaustion uses positive measures. The elliptic limit has already been taken for each fixed data set.

## 2. A small tail with a squared-spin bound

**Return times.** Take $h=(1+z^2)^{-1}$, $z=x/(5/2)$ and $p=-h_w$. Drop the nonpositive scalar term from (W3), use $p\le2h$ to absorb $pH\sigma/2$ against $h(H^2+\sigma^2)/2$, and maximize $-2h|v|^2-2Dh\cdot v$. By (W1)
\[
 dQ\le(2-D_0)dt,\qquad
 D_0=\int k^2 w'^2d\zeta,\qquad k^2=p-p^2/(4h)=z^2(2+z^2)/(1+z^2)^3 .
\]
As $0\le Q\le4$, the integral of $D_0$ over any unit interval is at most 6, by approximation with generic endpoints. For $F_*=\max x$, §3 of Theorem A gives
\[
 D_0\ge2\left(\int_0^{F_*}k(x)\sqrt{1-x^2/F_*^2}\,dx\right)^2.
\]
At $F_*=5$ the right side exceeds 7.05 by a lower sum of 256 cells. On cell $[a,b]$ in $z$ take $a\sqrt{2+a^2}(1+b^2)^{-3/2}\sqrt{1-b^2/4}$ times $5/256$. The integral is increasing in $F_*$. Consequently every unit interval has a positive measure set of times with $F_*<5$.

**Tail.** Let $f_0=\min(1,\max(0,\log(x/5))^2)$, understood as zero for $x\le5$, $p_0=(f_0)_w$, $q=\langle f_0y\rangle$, $I=\int p_0 w'^2d\zeta$, with $y=r^2H^2/4$. We have $0\le p_0\le2$, $p_0^2\le4 f_0$. Apply (W4) with $F=f_0 y$. The first and third terms there sum to
\[
 \tfrac14\int p_0(w'^2-w'l)d\zeta\ge I/8-V/2.
\]
The transport cost is at most $\sqrt{qa}\le(q+a)/2$. The other two costs are $q/2$ and $dD/2$. Therefore, using $(V+a)dt\le dD$,
\[
 dq+q\,dt\ge(I/8)\,dt-\tfrac32 dD .                                     \tag{B2}
\]
This is where using an estimate independent of $q$ would lose one power of spin. For each generic starting time choose a common Lebesgue point in the next open unit interval with $F_*<5$ and no endpoint atom. The positive-measure return set permits this choice. Integrating with factor $e^t$ forward to that time where $q=0$ gives
\[
 0\le q(t)\le(3e/2)\,D([t,t+1]).
\]
For $b(t)=e^{t/4}$, Tonelli gives $\int bq\le(3e/2)\int b\,dD$. Also $b(t)q(t)\to0$ at generic late times by (B1). Integrating (B2) with $b$ leaves $\int(b-b')q=(3/4)\int bq$ on the upper-bound side. Use $3/4\le1$ and drop the favorable lower-end term to obtain
\[
 \int b I\,dt\le 12(1+e)\int b\,dD<360j^2 .
\]
On $6<x<12$, $p_0\ge2\log(6/5)>.36$. Whenever $F_*>6$ the level band $5.5<x<6$ is crossed twice. There $\int|x'|d\zeta\ge1$ and $\int x^2d\zeta\le2$, so $\int w'^2d\zeta\ge1/2$ on the band. Also $p_0>.19$ there. Thus for $U=\int_{6<x<12}w'^2d\zeta$,
\[
  \int b U\,dt\le1000j^2,\qquad
  \int_{\{F_*>6\}} b\,dt\le4000j^2 .                                     \tag{B3}
\]
This uses a space-time estimate. There is no uniform equator bound on all leaves.

## 3. A truncated second moment

Fix $\delta_0>0$, set $\delta=\delta_0/b$ and define
\[
 f=\begin{cases}x^2&0\le x\le6,\\ 6(12-x)&6<x<12,\\0&x\ge12,\end{cases}
 \quad g(z)=1-(1-z)_+^3,\quad
 F=f g(y/\delta),\quad G=\langle F\rangle,\quad
 \theta=\frac3\delta(1-y/\delta)_+^2 .
\]
Write $\hat x=\min(x,6)$, $P=\int_{x<6}\theta x'^2d\zeta$. Then $f\le\hat x^2\le36$, $|f_w|\le72$, $F_t\ge0$. Individually $\theta\le3/\delta$ and $|2y\theta_y|\le3/\delta$. We bound their sum more closely below.

The curvature and gradient cross terms sum by (W1) with $\Psi=f\theta$ to
\[
 \tfrac14\int\{f_w\theta w'^2+
                  (2fy\theta_y-f_w\theta)w'l\}\,d\zeta .
\]
On $x<6$ their contribution is at least $P/4-(108/\delta)\int_{x<6}l^2d\zeta$. Indeed $(y\theta_y-\theta)^2\le12\theta/\delta$ and $x\le6$ in the mixed term $x x'(y\theta_y-\theta)l/2$. On $6<x<12$ the loss is bounded by
\[
 \delta^{-1}\int(54w'^2+81|w'l|)d\zeta
 \le\delta^{-1}\left(95U+41\int_{6<x<12}l^2d\zeta\right).
\]
Since the regions are disjoint, the total $l^2$ cost is at most $216 V/\delta$. Corners cause no extra term by the approximation in (W4). The normalized transport cost is at most $36\sqrt{3a/\delta}$ since $g(z)\le\min(3z,1)$ for $z\ge0$.

**Low mean curvature.** Put $u=\hat x\sqrt\theta$. It vanishes at both ends. The chain rule and $y'=2yl$ give
\[
 \|u\|_2^2\le6/\delta,\qquad
 \|u'\|_2^2\le2P+1728 V/\delta .
\]
In fact $|(\sqrt\theta)'|\le2\sqrt{3/\delta}|l|$, and $\int l^2=2V$. Integrating $(u^2)'$ from both ends gives $\sup u^2\le\|u\|_2\|u'\|_2$. Hence
\[
 (\delta\sup u^2)^2\le12\delta P+10368V,\qquad
 \tfrac12\langle yf\theta\rangle\le\tfrac\delta2\sup u^2
       \le P/8+6\delta+51\sqrt V.
\]
Moreover $1-g(y/\delta)\le\delta\theta/3$. With $d_0=\langle\hat x^2(1-g(y/\delta))\rangle$ we obtain
\[
 d_0^2\le\tfrac43\delta P+1152V,\qquad
 X\le G+d_0\quad\text{when }F_*\le6 .                                   \tag{B4}
\]

**Joint cost.** For use in (W4) we can sharpen $M_F$ before combining terms. For $0\le z\le1$ one has
\[
 \delta(\theta+2|y\theta_y|)=3(1-z)^2+12z(1-z)=3+6z-9z^2\le4 .
\]
Thus $M_F=144/\delta$ suffices. Together with the disjoint-region bound this costs at most $(72+216)dD/\delta\le301\,dD/\delta$. Inserting the estimates into (W4) now gives
\[
 dG\ge\left(P/8-6\delta-51\sqrt V-36\sqrt{3a/\delta}
                 -95U/\delta\right)dt-301\,dD/\delta .                 \tag{B5}
\]
In particular the large factor $f$ in the quadratic graph error has been included.

## 4. All time estimates

At infinity $\limsup G\le2/3$ by $f\le x^2$ and HI (7.5). Integrate (B5) from any generic $t$ to a sequence tending to infinity. (B1)–(B3), $\int b^{-1}=4$, $\int r^{-1}=2$ and $\int b/r=4$ imply
\[
 \begin{aligned}
 G(t)+\tfrac18\int_t^\infty P&\le2/3+E,\qquad \int P\le8(2/3+E),\\
 E&=24\delta_0+204j+\frac{97500j^2}{\delta_0}
                  +\frac{353j\sqrt\gamma}{\sqrt{\delta_0}} .           \tag{B6}
 \end{aligned}
\]
Here $301\cdot8+95\cdot1000=97408$, and $36\sqrt{3\cdot8\cdot4}<353$. The second estimate follows by sending $t$ down to zero using $G\ge0$. All singular costs are already in $dD$.

Set $d\omega=\frac32\rho\,dt$, a probability. From (B4) and Cauchy, with $B_*=\int d_0\,d\omega$,
\[
 B_*^2\le16\delta_0(2/3+E)+13824j^2 .
\]
Use $1/X\ge3-9X/4$ on the good times and zero as lower bound on the others. Since their bad probability is at most $6000j^2$, $L=\tfrac23\int X^{-1}d\omega$ gives
\[
 \gamma\le12000j^2+\tfrac32(E+B_*).                                    \tag{B7}
\]
No convergence of the untruncated moment on the bad set was used.

## 5. Explicit constants

* **Square root.** Take $s=\sqrt j\le1/340$, $\delta_0=50j$. Using $\gamma\le1$ gives $E\le3354s^2+50s\le60s$. Then $B_*^2\le s^2[800(2/3+60/340)+13824/340^2]<26^2s^2$. Equation (B7) gives $\gamma\le130s$. For $s\ge1/340$, $1-130s\le.622$. Hence the bound on mass extends via A. The displayed $60s$ estimate uses $3354/340+50<60$ and the final absorption uses $12000/340^3+129<130$. The extension claims nothing about $L$ outside the small-spin branch.
* **Cube root.** The coefficient loss in the mass estimate is at most $\min(.378,130\sqrt j)$. This is bounded by $(.378\cdot130^2)^{1/3}j^{1/3}<19j^{1/3}$ for $j>0$, by taking the weighted geometric mean.
* **Two thirds.** Keep the spare energy factor in (B6). For $z=j^{2/3}\le1/12000$ set $\delta_0=100z^2$. Then $E\le978z+35.3\sqrt{z\gamma}\le.404$ using $\gamma\le1$ in the last step. Indeed $2400z+204\sqrt z+975<978$ on this range. Consequently $B_*^2/z^2\le1600(2/3+.404)+13824/12000<44^2$. Substitution in (B7) gives
\[
 \gamma\le1535z+53\sqrt{z\gamma},\qquad \gamma\le6000z .
\]
Indeed the positive root of $p^2=1535+53p$ is below $\sqrt{6000}$, with $p=\sqrt{\gamma/z}$. For larger $z$ use $.622$ again.

In the nontrivial branch $m-1/2\ge Lj^2$ by (A1), which proves the three conclusions. In particular
\[
 M\ge R/2+(1-19j^{1/3})\,J^2/R^3 .
\]
All numerical upper bounds used here are reproducible in [constants.py](../src/constants.py). The scalar checks include the return-time lower sum, the shell thresholds, the integrated costs and the final absorptions. The proof of the PDE inequalities and the choice of constants remain mathematical arguments.
