# Large angular momentum at small frequency-to-degree ratio

A second estimate, disjoint from [UV.md](UV.md), covers **all** $m$ in
\[
 n=\ell+\tfrac12\ge80,\qquad 0<\omega\le n/40,\qquad .70\le a\le.99 .
 \tag{1}
\]
For every angle the sum of absolute contributions from this region is below **$2.3\times10^{-27}$** in $M^4 T_{vv}^{\rm mode}/\hbar$. It includes superradiant modes. The bound is uniform up to the two shifted-frequency thresholds, so no excision of intervals about them is needed in this region. Intermediate ratios remain outside these two estimates.

Use $M=1$, $D_r=r^2+a^2$, $\Delta=D_r-2r$, $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $c_\pm=r_\pm/d$, $p=\omega-ma/(2r_-)$, $q=\omega-ma/(2r_+)$ and the angular conventions of UV.md. We allow either sign for $p,q$. Work initially off their zeros. Set $\lambda=E-2am\omega$, with $\ell(\ell+1)\le E\le\ell(\ell+1)+a^2\omega^2$ by the min-max principle. Write
\[
 (\Delta R')'+\left[\frac{(\omega D_r-am)^2}{\Delta}-\lambda\right]R=0,\qquad
 Z=\sqrt{D_r}R,\qquad \partial_*=\frac{\Delta}{D_r}\frac d{dr}.
\]
This estimate extends the lower continuation and barrier method in the polar calculation, §§2–3 of `TAILS.md`. The current normalization below allows negative $q$ and the barrier need not straddle the maximum of the exterior potential.

## 1. Exterior derivative with an initially unknown normalization

Direct differentiation gives $Z_{**}=(V-\omega^2)Z$,
\[
 V=\frac{E\Delta+4am\omega r-a^2m^2}{D_r^2}+\frac{\Delta G}{D_r^4},
 \qquad G=2r(r^2-a^2)+a^2\Delta.
\]
The potential has exactly one exterior maximum in (1). Indeed $D_r^3 V'=H$ where
\[
 H=E h_1+4am\omega(a^2-3r^2)+4a^2m^2r+H_0,\qquad
 h_1=-2r^3+6r^2-2a^2r-2a^2,\qquad
 H_0=(\Delta G)'/D_r-8r\Delta G/D_r^2.
\]
On $[r_+,2.3]$ concavity gives $h_1>.63$ by its endpoints ($h_1(r_+)=4dr_+$). The two terms containing explicit $m$ together are at least $-9\omega^2r^3$ by completing the square. Since $G,G'>0$ and $G\le2r^3+r^2$, $H_0\ge-24r^2$. Thus $H>0$. On $r\ge2.3$,
\[
 H_0'\le(\Delta G)''/D_r+32r^2\Delta G/D_r^3\le126r,
\]
using $G\le2.5r^3$, $G'\le7r^2$, $G''\le13r$ there. With $e=1-1/(4\cdot80^2)$,
\[
 H'/n^2\le e[6-6(r-1)^2]+(4-2e)+(24/40+126/80^2)r<0 .
\]
The right side is negative at $2.3$ and decreasing. Also $H\to-\infty$.

Take a nonzero pure outgoing infinity solution with infinity amplitude $T$ and event coefficients $C,F$ on $e^{iqr_*},e^{-iqr_*}$ respectively. Existence was explained in UV.md, §1. We first keep $C$ arbitrary, since $q<0$ prevents deducing $C\ne0$ immediately from the current. Put
\[
 D^2=2q^2(|C|^2+|F|^2)+2\omega^2|T|^2,\qquad
 Q=|Z_*|^2+(\omega^2-V)|Z|^2.
\]
Then $Q_*=-V_*|Z|^2$, so $Q$ is bounded above by the larger of its two end values and hence by $D^2$. This gives $|Z_*|\le D$ where $V\le\omega^2$. The set $V>\omega^2$ is a bounded interval if present, since $V(r_+)=\omega^2-q^2$ and $V(\infty)=0$. There $(|Z|^2)_{**}\ge0$ and $(|Z_*|^2)_*=(V-\omega^2)(|Z|^2)_*$. Thus $|Z_*|$ attains its maximum at an endpoint, giving the same derivative bound throughout.

## 2. Interior of the exterior barrier

Use $r=1+d\cosh\xi$, $u=d e^\xi$, $B_0=d\sinh\xi=(u-d^2/u)/2$, $M_0=D_r/B_0$, $f=\sqrt{B_0}R=Z/\sqrt{M_0}$. On the real exterior $B_0^2=\Delta$. The equation is
\[
 f_{\xi\xi}=(\nu^2-U)f,\quad \nu=\sqrt{\lambda+1/4},\quad
 U=\frac{(\omega D_r-am)^2+d^2/4}{B_0^2}.
\]
In particular $.97n<\nu<1.03n$. On $4\le u\le25$ the upper bound
\[
 M_0\le \frac{(1+u/2+.51/8)^2+1}{(u-.51/4)/2}
\]
is convex by polynomial division. Endpoint checks give $M_0<7$ on $[4,8]$ and $M_0<15$ on $[8,25]$. On each interval with left endpoint $u_L$, use $|\omega D_r-am|/(n B_0)\le M_0/40+2/(u_L-.51/u_L)$. This gives $\nu^2-U\ge b^2 n^2$ with $b=.68$. The two endpoints are at equal $\xi$-distance $\log(5/2)>.91$ from $u=10$.

Project $f$ on any complex phase to get a real solution $v$ and choose either direction of travel $s$ from the center. If $v(0),v'(0)\ge0$, then $v$ and $v'$ stay nonnegative. For $k=bn$,
\[
 v'(s)\ge k\sinh(ks)v(0)+\cosh(ks)v'(0),\qquad
 v'(s)\ge k\tanh(ks)v(s).
\]
The first follows by integrating the nonnegative residual $v''-k^2v$ against the constant coefficient solution kernel. For the second, differentiate $v'\cosh(ks)-kv\sinh(ks)$. At either endpoint
\[
 f_\xi=\left(\frac{r-1}{2 B_0}-\frac{r B_0}{D_r}\right)f+\sqrt{M_0}Z_*.
\]
The modulus of the coefficient of $f$ is below one, since both nonnegative summands before subtraction are below one. Thus $v'\le v+\sqrt{15}D$ at the endpoint in the chosen direction. Since $k\tanh(ks)>2$ there, $v'\le2\sqrt{15}D$.

To bound $|f|$ at the center, take its own phase and choose direction giving nonnegative projected derivative. For $|f_\xi|$, project onto the derivative's phase, reversing both the projection and the direction if necessary to make the value nonnegative. Zero initial targets are immediate. Using $\sinh x\ge e^x/3$ for $x\ge2$ gives the respective center bounds $6\sqrt{15}D e^{-.91k}/k$ and $4\sqrt{15}D e^{-.91k}$. Hence
\[
 \mathcal E_0=\frac{|f_\xi|^2+\nu^2|f|^2}{2\nu}\Big|_{u=10}
 \le 800 D^2 e^{-1.23n}/n.
\]

## 3. Normalizing the up wave

At the center the current $\Im(\bar f f_\xi)=\Im(\bar R\Delta R')$ equals $j=\omega|T|^2=q(|C|^2-|F|^2)$ and is bounded by $\mathcal E_0$. Thus
\[
 D^2=4q^2|C|^2+2(\omega-q)j
 \le 4q^2|C|^2+2(\omega+|q|)\mathcal E_0.
\]
Here $|q|\le .525 n$. The second term is below $D^2/5$ by (1). This proves $C\ne0$ even for $q<0$. Scale to $C=1$ and write $\rho=F$. Then
\[
 D^2\le 5 q^2,\qquad 0\le j=q(1-|\rho|^2)\le 4000 q^2 e^{-1.23n}/n. \tag{2}
\]
The quadratic vanishing is useful below.

## 4. Lower continuation

Continue to $u=10 e^{-i\varphi}$ for $0\le\varphi\le\pi$, a lower ellipse around both radial roots. Since the only finite singularities of the equation for $R$ are the roots, the resulting wave on the final real interval agrees with continuation just below those roots. Put $J=\Im(\bar R\Delta R')$ at the endpoint. There $B_0$ is real negative, so $\Im(\bar f f_\xi)=-J$. The energy $\mathcal E$ of §2 on this contour satisfies $|\partial_\varphi\mathcal E|\le |U|\mathcal E/\nu$ by differentiating and canceling the $\nu^2$ terms. On the contour $|B_0|\ge(10-.51/10)/2$ and
\[
 D_r=2-d^2/2+\sum_{v\in\{u,d^2/u\}}(v+v^2/4).
\]
The coefficients of the powers of $e^{i\varphi}$ are real. In the integral of $|\omega D_r-am|^2$ the cross terms vanish by cosine orthogonality. Consequently
\[
 \int_0^\pi \frac{|U|}{\nu}\,d\varphi\le
 \frac{\pi n}{.97[(10-.51/10)/2]^2}
 \left[(1+2/40)^2+
 \frac{\sum_{v\in\{10,.051\}}(v^2+v^4/16)}{40^2}
 +\frac{.51}{4\cdot80^2}\right]<.21 n.
\]
It follows from §2 and (2) that $|J|\le4000 q^2 e^{-1.02n}/n$.

## 5. The cancellation keeps both signs of the shifted frequencies

Define $x=2\pi c_+ q$, $y=2\pi c_- p$, $z=e^{-x}$, $h=e^{-y}$. Let $A,B$ be the inner coefficients of the unit event minus wave, on $e^{-ipr_*},e^{ipr_*}$ respectively. The plus wave has the conjugate coefficients in reverse order. Going below $r_+$ multiplies the event plus and minus waves by $1/\sqrt z,\sqrt z$. Going below $r_-$ multiplies the inner plus and minus waves by $\sqrt h,1/\sqrt h$. This follows from the $-\pi$ changes of logarithmic arguments in the Frobenius powers, with real logarithms of absolute values used on each real interval. The analytic prefactors continue unchanged. Therefore, with
\[
 X=|\bar B+z\rho A|^2,\qquad Y=|\bar A+z\rho B|^2,
\]
the current and Wronskian identities give
\[
 J=p(hY-h^{-1}X)/z,\qquad Y-X=(q/p)(1-z^2|\rho|^2).
\]
No inequality uses positivity of $1-z^2$ or of $1-h^2$. Expand the subtracted flux as in UV.md, then eliminate $Y$ and $X$ to obtain
\[
 I_v=\frac{2p^2 X}{q(1-z^2)}-\frac{2p h^2}{1-h^2}
     =\frac{p}{2q\sinh x\sinh y}(zh j-J).
\]
For $s\ne0$ use $1/|\sinh s|\le 1/|s|$ and $e^{-s}/|\sinh s|\le2+1/|s|$. Since $(2\pi c_+)^{-1}<.1$, $(2\pi c_-)^{-1}<.4$ and $|p|<1.36 n$, the estimates on $j,J$ give
\[
 |I_v|\le\frac{2000}{n}e^{-1.02n}
 [(2|p|+.4)(2|q|+.1)+.04]
 \le8000 n e^{-1.02n}.
\]
This bound applies on both sides of each threshold. The values exactly at isolated frequencies do not affect the integral.

At fixed $\ell,\omega$ the angular evaluation bound from UV.md, §4, with $P=n^2+a^2\omega^2$ gives $\sum_m |S_{\ell m}(\theta)|^2\le 2(P+1)\le3n^2$. Using the measure factor below $1/40$ and width $n/40$ leaves $15 n^4 e^{-1.02n}$ per degree. Sum from $n_0=80.5$ using the decreasing ratio bounded by $(1+1/n_0)^4e^{-1.02}$. The checker proves the stated upper bound by rational inequalities. It uses $\log(5/2)=2\operatorname{atanh}(3/7)$ truncated after the fifth power for a lower bound. The differential and contour estimates are analytic.
