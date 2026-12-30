# A uniform angular estimate for one infinite frequency region

For each row, **the absolute contribution of the region (1) is less than $10^{-20}$** in $M^4 T_{vv}^{\rm mode}/\hbar$, for every angle and every spin from $a_0$ through $0.99$. Here $M=1$, $n=\ell+1/2$ and
\[
 g(\omega)=W+\frac9K\log(\omega/W),\qquad
 \omega\ge W,\quad n\le 3\omega,\quad -\ell\le m\le\min\{\ell,\eta[\omega-g(\omega)]\}. \tag{1}
\]
All $m$ occur when $n\le3\omega$ and $\ell\le\eta[\omega-g(\omega)]$. The wider region also covers every negative $m$ and $m=0$ for $n\le3\omega$. At $a=0.90$ the allowed positive $m/\omega$ approaches $1.253$, close to $1/\Omega_-$.

| $a_0$ | $\eta$ | $K$ | $N$ | $W$ | Absolute upper bound in $10^{-24}$ |
|---:|---:|---:|---:|---:|---:|
| .70 | .685 | 2.515 | 2233 | 31 | 6996 |
| .80 | .975 | 4.188 | 678 | 18 | 969 |
| .8619 | 1.143 | 6.107 | 349 | 12 | 414 |
| .90 | 1.253 | 8.131 | 226 | 8.5 | 2830 |
| .95 | 1.447 | 13.839 | 130 | 4.8 | 1398 |
| .99 | 1.735 | 38.257 | 71 | 1.7 | 27 |

These are alternative bounds for overlapping regions. The complement includes arbitrarily high frequencies with $n>3\omega$ or sufficiently large positive $m$. In particular **the superradiant sector is outside this estimate**. No finite truncation error or complete flux follows from this lemma alone.

The argument adapts the complex upper semicircle in the polar calculation, §5 of `TAILS.md`. The unscaled radial equation below reduces its norm error to the variation of a quartic. It allows $m\ne0$ and a frequency-dependent margin above the inner threshold. The rational checker verifies the constants, without any upstream code.

## 1. Normalizations and positive frequencies

Put $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $D_r=r^2+a^2$, $\Delta=D_r-2r$, $c_\pm=r_\pm/d$, $\Omega_\pm=a/(2r_\pm)$ and $p=\omega-m\Omega_-$, $q=\omega-m\Omega_+$. Write
\[
 w=\min(d,1/2),\quad s=2w(1-w),\qquad
 \eta_*(a)=\frac{2a^2-s}{a}.
\]
This last function increases. It is $2a-1/(2a)$ for $d\ge1/2$ and $2a/(1+d)$ otherwise. Since $s\ge2d(1-d)$, $\eta_*\le1/\Omega_-$. The checker gives $\eta\le\eta_*(a_0)$ and $K\le2\pi c_-(a_0)\le2\pi c_-(a)$. Also $WK\ge9$, so $W\le g\le\omega$ by differentiation. Consequently (1) implies
\[
 p,q\ge g,\qquad p<5\omega,\qquad c_+q-c_-p=2\omega.
\]
Here $\Omega_-=(1+d)/(2a)<4/3$ and $|m|\le3\omega$.

Let $E$ be the eigenvalue of $-\Delta_{S^2}+a^2\omega^2\sin^2\theta$ at fixed $m$ and rank $\ell-|m|$ starting from zero. The harmonics are $S(\theta)e^{im\phi}/\sqrt{2\pi}$ with $\int_0^\pi |S|^2\sin\theta\,d\theta=1$. The min-max bound $E\le\ell(\ell+1)+a^2\omega^2$ follows by testing the spherical modes through degree $\ell$. Define
\[
 b=am/\omega,\qquad c=2a^2-b,\qquad
 \beta=(E-2am\omega)/\omega^2.
\]
Completing the square $(m/\sin\theta-a\omega\sin\theta)^2$ in the angular energy gives
\[
 0\le\beta\le9+a^2-2b=9-3a^2+2c,\qquad
 c-s\ge(2a^2-s)g/\omega>0,\qquad c\le5.
\]

The interior equation and our convention for the unit event minus wave are
\[
 (\Delta R')'+\omega^2 D R/\Delta=0,\quad
 D=(D_r-b)^2-\beta\Delta,\quad Z=\sqrt{D_r}R,\quad
 Z\sim e^{-iqr_*}\ (r_+),\qquad Z\sim A e^{-ipr_*}+B e^{ipr_*}\ (r_-).
\]
Here $r_*=r+c_+\log|r-r_+|-c_-\log|r-r_-|$. For the exterior up wave $\rho$ is the reflected amplitude at $r_+$. Current conservation $\Im(\bar R\Delta R')=\Im(\bar Z\partial_* Z)$ gives
\[
 p(|A|^2-|B|^2)=q,\qquad q(1-|\rho|^2)=\omega |T|^2,
\]
where $T$ multiplies the outgoing infinity wave. For clarity, unit waves at either simple root exist by Frobenius expansion with imaginary nonzero exponent difference. At infinity $\partial_*^2 Z+\omega^2 Z=O(r^{-2}) Z$ with continuous coefficient for fixed mode, by substitution. The integral against $\sin(\omega(t-r_*))/\omega$ from $r_*$ to infinity applied iteratively to $e^{i\omega r_*}$ converges by the exponential series for the integral of the absolute coefficient divided by $\omega$. Its differentiated equation fixes the derivative asymptote. The incident event coefficient of this unit infinity solution is nonzero by the positive current, so $|\rho|\le1$.

## 2. The quartic avoids zero

Follow $r=1+z$, $z=d e^{i\varphi}=x+iy$, $0\le\varphi\le\pi$. On the arc
\[
 D_r-b=U+iV,\quad U=c+2x(1+x)\ge c-s,\quad V=2(1+x)y,\quad
 \Delta=-2y^2+2ixy.
\]
Set $f=2(1+x)U-\beta x$, so $\Im D=2yf$. For $x\le0$, $f>0$ immediately. For $x\ge0$,
\[
 f\ge 2c+(3a^2-5)x+8x^2+4x^3
 \ge 2c-(5-3a^2)^2/32.
\]
The loss is below $.39$ and below $.24$ if $d\le1/2$. In the first case $d>1/2$ one has $c>s=.5$. For $d\le1/2$, $s>.24$ since $d>.14$. Thus $f>c$ on $x\ge0$. The harmonic function $\Im D$ is positive in the open upper half-disk by the minimum principle, and $D>0$ on the diameter because $D_r-b>0$, $\Delta\le0$ there. Hence the square root positive on the diameter continues to the arc with nonnegative imaginary part.

On the arc we claim
\[
 L(c)=\min\{(c-s)^2,c^2/2\}\le|D|\le
 H(c)=[c+2d(1+d)]^2+2d^2(9-3a^2+2c).
\]
For the upper bound use $D_r-b=c+d^2+2z+z^2$ and $|\Delta|\le2d^2$. For the lower bound on $x\le0$, if $V\le U$ both components of $(U+iV)^2$ are nonnegative and subtracting $\beta\Delta$ increases each weakly. Otherwise $\Im D\ge2UV>2U^2$. On $x\ge0$, if $V^2\le U^2/2$ use $\Re D\ge U^2/2\ge c^2/2$. Otherwise
\[
 |D|\ge 2yf>\frac{\min(c,2)}{\sqrt2}f
\]
since $U/(1+x)=c/(1+x)+2x\ge\min(c,2)$. This exceeds $c^2/2$ for $c\le2$ by $f>c$, and for $2<c\le5$ by $f>1.8c$.

The ratio $H(c)/L(c)$ decreases with $c>s$. In fact $H$ is a quadratic with positive coefficients, and division by $c^2$ or $(c-s)^2$ gives a decreasing function. For $c\ge c_0=2a^2$ use the ratio at $c_0$. For $c<c_0$ use $H(c)\le H(c_0)$ and $L(c)\ge(g/\omega)^2 L(c_0)$ by the bound on $c-s$. At fixed $c$, increasing $a$ decreases $d,s$ weakly and decreases $H/L$. As $c_0$ also increases, we obtain the checked estimate
\[
 24 H(c)/L(c)\le N (\omega/g)^2. \tag{2}
\]

## 3. Propagation and the reflection coefficient

Set $k=\omega\sqrt D$ and use the analytic square root of $k$ with positive endpoint values. Differentiating $Y=(\sqrt k R,\Delta R'/\sqrt k)^t$ along the arc gives
\[
 \dot Y=\left[\frac{k\dot r}{\Delta}
 \begin{pmatrix}0&1\\-1&0\end{pmatrix}
 +\frac{\dot D}{4D}\begin{pmatrix}1&0\\0&-1\end{pmatrix}\right]Y.
\]
The Hermitian part of the first term has largest eigenvalue $\Im(k\dot r/\Delta)$ since $\dot r/\Delta=1/(2y)>0$. The second contributes at most $|\dot D/D|/4$ to $\partial_\varphi\log\|Y\|$.

For the total error $J$, integrate the absolute variations of $\log|D|$ and $\arg D$ separately. Since $D$ is a real quartic in $z$, $|D|^2$ is a real polynomial of degree at most four in $\cos\varphi$ by pairing equal and opposite Fourier indices. Thus $\log|D|$ has at most four monotone pieces, or is constant. Also $\partial_\varphi\arg D$ has numerator $\Re(z D'(z)\bar D)$ over $|D|^2$, again a polynomial of degree at most four in $\cos\varphi$ in the numerator. The argument starts and ends at zero and is strictly between $0$ and $\pi$ on the open arc. Its derivative has at most four interior zeros and changes sign an odd number of times, hence at most three times. This gives
\[
 J\le\tfrac14\int_0^\pi |\dot D/D|\,d\varphi
 \le \log(H/L)+\pi,\qquad e^J\le N(\omega/g)^2
\]
by $e^\pi<24$ and (2).

The first term integrates exactly. Subtract $c_+q/(r-r_+)-c_-p/(r-r_-)$ from $k/\Delta$. The difference extends analytically through the endpoints, with real integral by deformation to the diameter. On the arc the arguments of $r_+-r$ and $r-r_-$ increase by $\pi/2$ each. Thus the integrated imaginary part is $\pi(c_+q-c_-p)/2$. For the Frobenius limits use the logarithms real on the interior segment. At the start $\Im r_*\to-\pi c_+/2$, and at the end $\Im r_*\to-\pi c_-/2$. The limiting directions $(1,\pm i)^t$ are orthogonal. Apply the norm inequality on closed subarcs and take the limits to obtain
\[
 \sqrt{2p}\,|B| e^{\pi c_-p/2}\le
 \sqrt{2q}\,e^{-\pi c_+q/2}
 \exp[J+\pi(c_+q-c_-p)/2].
\]
In particular
\[
 \sqrt{p/q}|B|\le N(\omega/g)^2 e^{-\pi c_-p}. \tag{3}
\]

## 4. From one mode to an angular sum

Put $h=e^{-2\pi c_-p}$, $z_+=e^{-2\pi c_+q}=h e^{-4\pi\omega}$ and $D_0=N(\omega/g)^2\ge24$. Completing the square in the subtracted mode using $p(|A|^2-|B|^2)=q$ gives, in the region $p,q>0$,
\[
 I_v=2p\left[\frac{p}{q}\frac{|\bar B+z_+\rho A|^2}{1-z_+^2}
             -\frac{h^2}{1-h^2}\right].
\]
By (3), $\sqrt{p/q}|A|\le 1+D_0\sqrt h$. Now $h\le e^{-Kg}\le 1/2$ and $z_+<1/100$. Therefore
\[
 |I_v|\le 4p D_0^2 h
 \le 20\omega N^2(\omega/W)^4 e^{-Kg}.
\]
The first bound uses $\sqrt{p/q}|\bar B+z_+\rho A|\le (1+1/100+1/24)D_0\sqrt h$ and charges both squares absolutely.

At fixed frequency put $P=(9+a^2)\omega^2$. Every eligible normalized harmonic belongs to the spectral subspace with $E\le P$. On any unit vector $u$ in their span, each of $(-\Delta_{S^2}+a^2\omega^2\sin^2\theta-P/2)u$ and $(a^2\omega^2\sin^2\theta-P/2)u$ has norm at most $P/2$. Hence $\|(P-\Delta_{S^2})u\|\le2P$. The sum of the squared moduli of normalized spherical harmonics of degree $j$ at a point is $(2j+1)/(4\pi)$ by rotational invariance and integration. Expand $u$ in this basis and use Cauchy–Schwarz. Taking the supremum of evaluation over unit $u$ in the finite span gives
\[
 \sum_{\ell,m\ {\rm eligible}} |S_{\ell m}(\theta)|^2
 \le 2\pi(2P)^2\sum_{j\ge0}\frac{2j+1}{4\pi[P+j(j+1)]^2}
 \le 2(P+1)\le22\omega^2.
\]
Indeed $(P+j^2)(P+(j+1)^2)=[P+j(j+1)]^2+P$ gives the telescoping majorant by differences of $1/(P+j^2)$ with a factor $1+1/P$.

Finally $8\pi^2(r_-^2+a^2)=16\pi^2r_->40$. Combining the estimates in the mode measure bounds the integral of the absolute sum by
\[
 \frac{11 N^2}{W^4}\int_W^\infty \omega^7 e^{-Kg(\omega)}\,d\omega
 =11 N^2 W^4 e^{-KW},
\]
since $e^{-Kg}=e^{-KW}(W/\omega)^9$. This proves the claimed contribution uniformly, including both angular endpoints.

## Arithmetic and limits

Run `python3 -B uv/check.py` from the project directory. Exact fractions, integer upper square roots, alternating arctangent sums for $\pi$ and lower Taylor sums raised to the 128th power for $e^{KW}$ suffice. The numerical checker covers the displayed constants and table. The ODE argument and the angular subspace estimate are analytic. The conclusion concerns one part of the specified stationary mode functional. A relation with a local point-split stress requires its own limiting argument.
