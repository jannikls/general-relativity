# A fourth estimate using the event minus wave

For $n=\ell+1/2\ge N=10^{17}$, $0.70\le a\le0.99$, this fills the **asymptotic** gap between [MIDDLE](MIDDLE.md) and [UV](UV.md). The cutoff is deliberately very loose. It gives no useful estimate starting at degree six. ellipse.py checks numerical inequalities in it, without checking the complex analysis.

## 1. Change the wave before continuing

Suppose $.4\le t=\omega/n\le 2$, $q>.001 n$. Keep the notation of ANGULAR.md. Thus $|p|<4n$, $q<2.5n$, $0\le\lambda=E-2am\omega\le9n^2$, $x=2\pi c_+q>.01n$, $y=2\pi c_-p$. The exterior current gives $|\rho|\le1$. On the interior consider only the event **minus** solution $R$ with inner amplitudes $A,B$. Continue through the upper half plane past the inner root. On the final real interval let $J_e=\Im(\bar R\Delta R')$. The inner powers of $r-r_-$ are $\pm i c_-p$, plus for the minus wave. The argument increases by $\pi$. Consequently
\[
 J_e=p(e^y |B|^2-e^{-y}|A|^2),\qquad
 I_0:=2|pB|^2/q-2p/(e^{2y}-1)=\frac{pJ_e}{q\sinh y}.
\]
This uses $p(|A|^2-|B|^2)=q$ and is valid for both signs of $p\ne0$. All estimates below are uniform up to $p=0$. Once $I_0$ is bounded we recover bounds on $|pA|,|pB|$ from these same two equations. The remaining terms of $I_v$ carry $e^{-x}$.

## 2. Initial norm

Use $s=10^{-4}$ and the upper ellipse $r=1+d\cosh\xi$, $\xi=s+i\phi$, $0\le\phi\le\pi$. To reach its initial point from the interior go above $r_+$. The argument of $r_+-r$ decreases by $\pi$ and the exponent of the event minus wave is $-ic_+ q$. Thus the exterior unit event minus wave acquires a multiplier of modulus $e^{-x/2}$. The path then around the ellipse is homotopic to going directly above $r_-$ from the interior, since the finite singularities of the radial equation for $R$ are just the two roots. It is important to include this first multiplier.

Put $K=\omega D_r-am$ and $P=K^2-\Delta\lambda$. On the initial exterior segment, $r-r_+<10^{-8}$, $\Delta<10^{-8}$ by $\Delta=d^2\sinh^2 s$ at the endpoint. Here $K\ge2r_+q$, $|K|<11n$, $|K'|<8n$, $P>3\cdot10^{-6} n^2$, $|P'|<300 n^2$. The energy
\[
 H=|\Delta R'|^2+P|R|^2,\qquad H'=P'|R|^2
\]
starts at $2D_{r_+}q^2<50n^2$ before multiplication. Hence $H<150 n^2$ by integrating $|P'|/P$. Use $B_0=d\sinh\xi$, $f=\sqrt{B_0}R$ with a continued square root, so
$f_\xi=((r-1)R/2+\Delta R')/\sqrt{B_0}$. On the entire ellipse $10^{-5}<|B_0|<1$, $|r|<2$, $|K|<11n$.

## 3. Variable norm and the gain

With dots denoting $\phi$ derivatives, $k=K/B_0$, $\nu^2=\lambda+1/4$, define
\[
 \ddot f=(-\nu^2+k^2+d^2/(4B_0^2))f,\qquad
 \mu^2=\nu^2+|k|^2+d^2/(4|B_0|^2),\qquad
 \mathcal E=\frac{|\dot f|^2+\mu^2|f|^2}{2\mu}.
\]
The equation follows by substituting $r(\xi)$ into the radial equation and removing its first derivative. We have $1/2\le\mu\le 2\cdot10^6n$. The initial bounds give $\mathcal E(0)\le10^{22} n^4 e^{-x}$. At the end $|J_e|\le\mathcal E(\pi)$ by the real value of $B_0$ there. Differentiating and using $|k^2+|k|^2|=2|k||\Re k|$ gives
\[
 (\log\mathcal E)^{\cdot}\le
 |\dot\mu/\mu|+2|\Re k|\,|k|/\mu+d/|B_0|.
\]
In fact the two small geometric terms cost at most $d^2/(2\mu |B_0|^2)\le d/|B_0|$. Their integrated cost is below 40 by symmetry, bounding $1/|\sinh\xi|$ by $1/s$ up to $s$ and by $\pi/(2\phi)$ from $s$ to $\pi/2$. Here $\log(\pi/(2s))<10$ by the exponential series. The square of $\mu$ is a ratio of polynomials in $\cos\phi$ of degrees at most 4 and 2, by writing real and imaginary parts of $K$. Its derivative numerator has degree at most 5. Thus the log variation costs at most $6\log(4\cdot10^6 n)$ including the constant case.

The main term has a strict loss relative to $x+|y|$. The exact identity
\[
 k=\omega d\sinh\xi+c_+q\coth(\xi/2)-c_-p\tanh(\xi/2)
\]
uses $c_+q-c_-p=2\omega$. Write $P_\pm=\sinh s/(\cosh s\mp\cos\phi)$ for the real parts of the two hyperbolic functions. Both have integral $\pi$ by the tangent half-angle substitution. Define
\[
 T=\omega d\sinh s\cos\phi+c_+qP_+ + c_-|p|P_-.
\]
If $p\le0$ then $\Re k=T>0$, since the two weights sum to $2\omega$ and $2/(\cosh s+1)>d$. For $p>0$, the first two terms together are positive by $c_+q\ge2\omega$, so $|\Re k|\le T$. Consequently $2\int T=x+|y|$.

On $|\cos\phi|\le .1$ (length at least $.2$) we have $T>.6ns$ and $|k|<100n$ by $|B_0|>.13$. If $p\le.005n$, then
\[
 (m-a\omega)/n=(r_-^2/a)t-(2r_-/a)p/n>.02,
\]
since $r_->.285$ and $2r_-/a\le2$. The angular square gives $\lambda\ge(m-a\omega)^2$. Hence $1-|k|/\mu>10^{-8}$. If $p>.005n$, the first two terms in $T$ together exceed $.6ns$ and the last exceeds $.001ns$ by $c_->.39$. Thus $T-|\Re k|>.002ns$ in this second case. Both cases imply
\[
 2\int_0^\pi |\Re k|\,|k|/\mu\,d\phi\le x+|y|-10^{-13} n.
\]
The choice of a moving norm and keeping the signed cosine in $T$ are essential for this estimate.

## 4. Summation

Set $r_0=10^{-13}$. We obtain $e^{-|y|}|J_e|\le10^{85}n^{10}e^{-r_0 n}$. Since $|p|e^{|y|}/|\sinh y|\le 2|p|+.4$, this gives $|I_0|\le10^{90}n^{10}e^{-r_0 n}<1$ on this range. Indeed $e^{-r_0 N}\le2^{-10000}$ and the polynomial times exponential decreases. Also $0\le p/(e^{2y}-1)\le |p|+.4$. Therefore $|pA|,|pB|<10n$. Expanding the norm with $|\rho|\le1$, $z=e^{-x}<1/2$ bounds $|I_v-I_0|$ by $10^7 n z$. The angular sum at fixed degree costs at most $2(n^2+\omega^2+1)\le11n^2$ as in UV §4. Use width $2n$ to charge $10^{100} n^{15}e^{-r_0 n}$ per degree, including the measure. The sum starting at $N$ is below $10^{-100}$ by bounding the polynomial growth by $e^{r_0(n-N)/2}$ and using $1/(1-e^{-r_0/2})\le1+2/r_0$.

For $t\ge2$ use UV §4 with $g=\omega/4$. The condition $m\le\eta(\omega-g)$ follows from $.685\cdot.75>.5$. Since $K\ge2.515$ in that estimate, the entire absolute cost for $n\ge N$ in this sector is at most $10^{12}\int_{2N}^\infty \omega^3e^{-\omega/2}d\omega<10^{-100}$ by integration by parts. The small and intermediate ratios are handled by ANGULAR and MIDDLE. The resulting bounds also prove summability with separate suprema over angles for each $m$ if one pays an extra $2\ell+1$ per degree, or an extra $6\omega+1$ in the UV region. This last observation concerns convergence only, not the numerical charges with a shared angle.

The three earlier estimates together with this one bound the entire large-degree end. They leave the contributions at finitely many degrees below $N$ to control.
