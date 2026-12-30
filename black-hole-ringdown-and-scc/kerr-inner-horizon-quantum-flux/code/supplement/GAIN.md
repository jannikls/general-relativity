# Bounding the absolute remainder and the 15° loss

The difficult sign in the first two brackets is the **upper** bound. A negative-part estimate alone leaves the entire omitted positive part free. We derive an absolute bound by keeping the infinity transmission coefficient in a two-horizon continuation formula. All estimates are for the normalization in [DERIVATION](DERIVATION.md). They concern the stationary integral and are independent of the local identification.

## 1. An exact identity, including superradiance

Set $M=1$, $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $D_r=r^2+a^2$, $H=\Omega_+$, $O=\Omega_-$,
$\alpha=2\pi r_+/d$, $\beta=2\pi r_-/d$,
$q=\omega-Hm$, $p=\omega-Om$, $x=\alpha q$, $y=\beta p$.
Write $W_c(k)=k/\sinh(ck)$, continuously $1/c$ at zero. Use $A,B$ for inner minus and plus amplitudes of the event minus wave, and $1,\rho$ for the exterior up wave at the event root in **plus, minus** order. Its conserved current is $j=q(1-|\rho|^2)=\omega |T_{\rm up}|^2>0$. Work at $\omega>0$, $pq\ne0$, for which §§1–2 establish the scattering division. All bounds below apply almost everywhere, with no deleted threshold intervals. Write $T$ for half the trace of continuation of the radial equation once about both roots.

We claim
\[
 I_v=\frac{j}{q^2}\,W_\alpha(q)W_\beta(p)\,[e^{-x}\cosh y-T].       \tag{1}
\]
In particular the sign of the prefactor is fixed even for negative $q$. The lower-path current $J_l$ on the real segment to the left of both roots gives by [SMALLQ §5](SMALLQ.md)
\[
 I_v=\frac{W_\alpha(q)W_\beta(p)}{2q^2}
       (e^{-x-y}j-J_l).                                           \tag{2}
\]
Indeed with $z=e^{-x}$ the lower continuation gives
$zJ_l=p(e^{-y}|\bar A+z\rho B|^2-e^{y}|\bar B+z\rho A|^2)$
and the difference of the two squared moduli in that order is $(q/p)(1-z^2|\rho|^2)$. This uses common phase origins at the event root, with the $-\pi$ changes of argument at both roots. Substitution gives (2).

**Upper continuation of the outgoing wave.** We justify the normalization at negative real infinity, which cannot be inferred merely by continuing a formal asymptotic series. Write the radial equation as
\[
 (\Delta R')'+(K^2/\Delta-\lambda)R=0,\qquad
 K=\omega D_r-am,\quad\lambda=E-2am\omega .
\]
In the upper half plane outside a sufficiently large disk let $F=\sqrt\Delta R$ with $\sqrt\Delta\sim r$. Then $F''+[(K^2+d^2)/\Delta^2-\lambda/\Delta]F=0$. Substitute $F=e^{i\varphi}h$, $\varphi=\omega(r+2\log r)$, $0\le\arg r\le\pi$. The equation is
$h''+2i\varphi'h'=-Vh$ with $V=O(|r|^{-2})$ analytic there for fixed labels, since the $1/r$ terms cancel. Use upward vertical rays and solve
\[
 h'(z)=\int_z^{z+i\infty} e^{2i(\varphi(w)-\varphi(z))}V(w)h(w)dw,
 \qquad h(z)=1-\int_z^{z+i\infty}h'(s)ds .
\]
For $w=z+it$, $t\ge0$, the exponential is bounded by $e^{4\pi\omega-2\omega t}$ and $|w|^2\ge|z|^2+t^2$. The first integral maps bounded functions to $O(|z|^{-2})$ and the composite linear part to $O(|z|^{-1})$. On enlarging the disk this is a contraction in supremum norm on bounded holomorphic functions continuous up to the two rays. Holomorphy follows by locally uniform integration. The primitives differentiate as indicated by closing adjacent vertical rays at large height, where the joining integrals vanish. Hence $h=1+O(1/r)$, $h'=O(1/r^2)$ also on both real ends. At positive infinity this gives the unique outgoing wave by the real Jost construction. At negative infinity its leading modulus has acquired $e^{-2\pi\omega}$. The derivative of the phase tends to $+\omega$ there. Thus if $f$ is the up wave and $g$ its **upper** continuation to the left, its current there is $j_l^+=j e^{-4\pi\omega}=j/D$, with $D=e^{x-y}$ because $x-y=4\pi\omega$. There are no other finite singularities of the original radial equation, so this continuation can be deformed to the upper path just above both roots.

Use columns $(f,\bar f)$ on the right, $(g,\bar g)$ on the left. Complex conjugation here is on the respective real segment. The transfer matrices on coefficients for the upper and lower paths are
\[
 P_+=\begin{pmatrix}1&u_0\\0&D\end{pmatrix},\qquad
 P_-=\begin{pmatrix}D&0\\\bar u_0&1\end{pmatrix}.
\]
In fact the first upper column is fixed by definition, the determinant is the ratio of Wronskians $j/(j/D)$, and reflection gives the second matrix. The trace of $P_-^{-1}P_+$ is $2T=(1+D^2-|u_0|^2)/D$. The lower current of the first column is $(D^2-|u_0|^2)j/D=j(2T-e^{y-x})$. Equation (1) follows from (2). The determinant of the circuit is one. The algebra from these transfer data is checked in [Crossings](../lean/Crossings.lean). A separate probe reconstructs $T$ instead from the interior connection of [CURRENT §1](CURRENT.md).

## 2. A transmission estimate using both turning points

Write $n=\ell+1/2$, $t=\omega/n$, $u=m/n$, $v=(\lambda+1/4)/n^2$. We use $n\ge6.5$, spins .90 and .95, $0<t\le2$. Consider a rectangle $u\in[l,r]$, $t\in[t_0,t_1]$ and $n\ge N$, possibly with $l=r$ or $n=N$. Put $q_0=t_0-Hr$, $q_1=t_1-Hl$ so $q/n$ belongs to this interval. We want $nj/q^2\le B_*$. For $q_0>0$ one may always use $1/q_0$.

For an improvement or when this bound is unavailable, [gain.cpp](../src/gain.cpp) uses the exterior potential of [SMALLQ §3](SMALLQ.md) for $Z=\sqrt{D_r}R$, $Z_{**}=(V-\omega^2)Z$ with star denoting tortoise derivative. Use $v_{\rm low}\le\lambda/n^2$ from §3 below. Require
\[
 a l t_1>-.12,\qquad
 d v_{\rm low}>2r_+ a\max\{l q_0,l q_1,r q_0,r q_1\}.
\]
The first inequality gives $aut>-.12$ also for $l\ge0$. The second implies $D_r^3 V'>0$ at the event root. Its second derivative divided by $n^2$ is bounded above by
$-12(.312)(1-1/(4N^2))+24(.12)+12/N^2<0$
by the polynomial bound $H_0''\le12$ of SMALLQ, since $d>.312$. The derivative numerator tends to $-\infty$. Hence there is exactly one maximum of $V$ and any nonempty strictly forbidden region is one interval with two finite turning points $a_0,b_0$. Here $V(r_+)=\omega^2-q^2$ and $V(\infty)=0$. Monotonicity of the energy $|Z_*|^2+(\omega^2-V)|Z|^2$ up to the left turn and back from infinity to the right turn gives the **separate** bounds
\[
 |Z_*(a_0)|^2\le4q^2-2qj,\qquad |Z_*(b_0)|^2\le2\omega j .
\]
Use the real transfer of $(Z,Z_*/n)$ across the full interval. If its lower-left entry is $C$, take the imaginary part of $\overline{Z_*(a_0)}Z_*(b_0)$ to get $-n C j$. Every lower bound $0<Y\le C$ therefore satisfies
\[
 (nYj)^2\le(4q^2-2qj)2\omega j,\qquad
 \frac{nj}{q^2}\le\frac{8t_1}{Y^2+4t_1\min(q_0,0)}                 \tag{3}
\]
when the last denominator is strictly positive. Taking both derivative bounds at a generic interior point of the barrier would be unjustified.

To produce $Y$, set $r_{\rm BL}=1+d\cosh\xi$, $B=d\sinh\xi$ in this paragraph. The real system in $\xi$ has off-diagonal entries $nD_r/B$ and
\[
 n\frac B{D_r}\left[\frac\lambda{n^2}
       +\frac{G}{n^2D_r^2}-\left(\frac K{nB}\right)^2\right],
 \qquad G=2r_{\rm BL}(r_{\rm BL}^2-a^2)+a^2\Delta\ge0 .
\]
On $[i/40,(i+1)/40]$ for $1\le i<180$ bound
$K/(nB)=t(B+2\tanh(\xi/2))+2r_+(q/n)/B$
by endpoint interval products. Subtract the largest squared modulus from $v_{\rm low}$ to obtain $g_i$. Use the first consecutive run with $g_i>0$. This certifies a subinterval of the forbidden region. Bound the off-diagonal entries divided by $n$ from below by $L_i=D_{r,i}/B_{i+1}$ and $K_i=g_i B_i/D_{r,i+1}$. Positivity of the iterated integral series gives componentwise domination by the true transfer. The uncounted pieces between the turns and this run dominate the identity. Starting with $(1,0)$ and $k_i=\sqrt{L_i K_i}$ multiply in order by
\[
 \begin{pmatrix}
 \cosh z_i& (L_i/k_i)\sinh z_i\\
 (K_i/k_i)\sinh z_i&\cosh z_i
 \end{pmatrix},\qquad z_i=N k_i/40.
\]
The final second entry is $Y$. At $n\ge N$, each factor dominates its matrix at $N$ times $\exp((n-N) k_i\tanh z_i/40)$ by logarithmic differentiation. Thus (3) at $N$ gains a factor $\exp(-(n-N)h)$ with $h=2\sum_i k_i\tanh z_i/40$ because the additive denominator correction is nonpositive. Take $h=0$ on the elementary $1/q_0$ branch. A failed bound forces subdivision or abort.

## 3. The trace and angular bounds on a box

Use [CURRENT §§3–5](CURRENT.md) with the following explicit changes. On $\xi=s+i\phi$ take $M=-a/B$, $P=D_r/B$, $B=d\sinh\xi$, so $K/(nB)=Mu+Pt$. The two derivative constants in §4 there are $0,1$. Use 144 intervals, a floor **4** for $L$ and 508 trial forms. The multiplier magnitudes are bounded by $e^L$ with
\[
 L=\max\left(4,n\int_0^\pi
 \sqrt{|W+U|^2/W+(\dot W/(2nW))^2}\,d\phi\right),
 \quad U=(Mu+Pt)^2-v+d^2/(4n^2 B^2).
\]
This follows from the Hermitian part in the periodic norm of CURRENT. The common sign of $\sqrt B$ cancels in the modulus. The two reciprocal multipliers give $|T|\le\cosh L$. The convex trapezoidal quadratic and second-derivative inflation in [CURRENT §4](CURRENT.md) apply verbatim to $(1,u^2,ut,t^2,v)$. Floating point chooses a trial only. In each rectangle, replace $|x|/n+|y|/n$ by the affine lower bound using the two midpoint signs separately. Either sign is a valid minorant even if an interval comparison at the midpoint is indeterminate. Evaluate the difference of this minorant and the convex upper bound for $L/n$ at every tensor quadratic Bernstein control, including both endpoints of the allowed $v$ range. The minimum $g$ gives
$|x|+|y|-L\ge ng$. This needs no assumption of fixed sign in a rectangle.

Specifically $1-2aut\le v\le1-2aut+a^2 t^2$. When $l>at_1$ use the better lower polynomial $1-2aut+a^2t^2-2(1-u)u(1-c)$, with $c$ a rounded-down $\sqrt{1-(at_1/l)^2}$, by the real-order spherical comparison of CURRENT §5. For (3) the lower bound is
\[
 v_{\rm low}=1-2a\max(t_1 r,t_0 r)+E_0-1/(4N^2),
 \quad E_0=\max(0,a^2 t_0^2-2(1-l)r(1-c))
\]
on that branch and $E_0=0$ otherwise. Thus $E\ge\ell(\ell+1)+n^2 E_0$.

For the angular square let $z=\cos\theta$, $w=\min|u|$ on the box, $T_0=a^2 t_1^2$ and $D=n\sqrt{1-w^2+\max(0,T_0-w^2)}$. §6 gives
$S(z)^2\le F(z)=1/[2(1-z)]+D/\sqrt{1-z^2}$.
Two refinements are used.

* For $w>0$ and $T_0<1$, $k(x)=w^2-(1-x^2)(1+T_0x^2)$ increases for $x\ge0$. In $b=\operatorname{atanh}x$ the angular equation is
$S_{bb}=[m^2-(1-x^2)(E-a^2\omega^2(1-x^2))]S\ge n^2 k(x)S$ where $S$ is positive. Beyond any point with $k>0$ choose the sign positive near $1$. The regular solution decays there as a positive multiple of $e^{-|m|b}$, and convexity propagates positivity and negative derivative backwards throughout this region. For each grid interval $[x,x']$ with $k(x)>0$ the future inequality $S_{bb}\ge n^2 k(x)S$ implies $S_b+n\sqrt{k(x)}S\le0$ by differentiating its product with $e^{-n\sqrt{k(x)}b}$ and using decay at infinity. Integrate and use $db/dx\ge1/(1-x^2)$ on the interval. From $z$ step down by $z/32$ while the test holds, ending at $V$. This gives the bound $F(V)e^{-2n\sum\sqrt{k(x)}(x'-x)/(1-x^2)}$. Use the smaller of this and $F(z)$. Both have at most linear prefactor growth in $n$. On an infinite strip the improved bound at $N$ is already no larger than $F(z)$ since $V\le z$, so retaining its exponent is valid.
* At fixed degree, expand in the normalized spherical basis of [PANELS](PANELS.md) with coefficients $v_i$ in the same parity. Put $C=(ant_1)^2$, $E_h=\ell(\ell+1)+C$, $E_l=\ell(\ell+1)+n^2E_0$. Initially $|v_\ell|\le1$. On the upper block from $i=\ell+2$ onwards the inverse norm is at most $1/(i(i+1)-E_h)$ whenever positive, since the true perturbation is nonnegative. The only coupling from below is at most $C a_i a_{i-1}$ with $a_j^2=(j^2-m^2)/(4j^2-1)$. Multiply the preceding coefficient bound by coupling over gap. Repeat on each successive upper block. Below $\ell$ use the compressed block through $i$ and gap $E_l-i(i+1)-C$ with coupling $C a_{i+2}a_{i+1}$. Failed tests return the previous bound. Add absolute products with the spherical values through at most 88. When $4C<(i+2)(i+3)-E_h$, the rest costs at most $10$ times the last coefficient bound since $\sum_{j\ge1}4^{-j}\sqrt{89+2j}<10$ by the addition identity and $\sqrt{89+2j}\le10+j$. The entry guard guarantees the tail test by the last index. The small coefficient test only advances this stopping point. Square the result and minimize against the previous bound.

## 4. Paying every omitted frequency

For each of .90 at $45^\circ$ and .95 at $30^\circ$, take the entire integral through degree five. From degree six add the signed [panels](BANDS.md) at the same angle. The selected set has $6\le\ell\le10$ with $\ell-m$ even or $\ell-m=1$, plus $m=\ell$ through degree 30 or 20 respectively from degree 11. Its frequency condition is $\omega>.004,\ |y|<20+3\log n$. No odd-parity cancellation is used at these angles.

For $6\le\ell\le39$ cover $0\le t\le2$ at each signed $m$. Skip a cell on a selected label only if both ends are strictly inside the thermal band and its lower endpoint is above the floor. If wholly inside the band but crossing the floor, pay up to the floor. All uncertain band edges pay the full cell. This overcounts only in the nonnegative majorant. Degree 40 in the output stands for **the entire strip** $n\ge40.5$, all $u\in[-1,1]$ in 100 initial intervals, without clipping. Initial frequency steps are $1/50$ for degrees below 13 and the strip, $1/20$ otherwise. Bisect frequency, or the wider $u$ interval when its width exceeds twice the frequency width on the strip. Depth limits are 4 below 13, 3 below 20 thereafter, 2 up to 39 and 9 on the strip. A size target only controls optional refinement. Positivity, finite bounds and geometric convergence must hold at a returned leaf.

Here is the leaf calculation. Let $p_i=t_i-Ou_{1-i}$, $q_i=t_i-Hu_{1-i}$ with $(u_0,u_1)=(l,r)$, and $P=\max|p_i|$, $Q=\max|q_i|$. Use $A_0=2\alpha\max(0,q_0)$ and $R_0=2\beta\max(0,p_0,-p_1)$. Equation (1), $|T|\le\cosh L$ and $0<W_c(k)\le(2|k|+1/c)e^{-c|k|}$ give the two costs at $N$
\[
 C(1+e^{-N R_0})e^{-N A_0},\qquad C(1+e^{-8})e^{-N g},
 \quad C=\frac{B_*N^2(2P+1/(\beta N))(2Q+1/(\alpha N))
             S_{\rm bound}^2(t_1-t_0)}{32\pi^2 r_-}.
\]
In this expression $S_{\rm bound}^2$ denotes the upper bound on the angular square, multiplied by the cell width shown separately. Indeed $e^{-|x|-|y|-x}\cosh y=e^{-2x_+}(1+e^{-2|y|})/2$, and $1+e^{-2L}\le1+e^{-8}$. The factor $N^2$ uses $j/q^2\le B_*/N$, two thermal factors and $d\omega=N\,dt$.

On the strip there are at most $1+n(r-l)$ integer labels per degree in a leaf. With $a_r$ the angular rate of §3 or zero, take $D=\min(A_0,g)+h+a_r$. Relative to the two costs at $N$, each term has at most fourth power prefactor growth including the count, and exponential decay $e^{-D(n-N)}$. Both rates are valid even if $g<0$. The common sum multiplier is
\[
 \frac{1+N(r-l)}{1-e^{-D}(1+1/N)^4}.
\]
The denominator is checked strictly positive. Shared endpoints can only increase this estimate.

For $t\ge2$ use [UV §§1–4](UV.md) with $g_{\rm UV}=.6\omega$, $W=13$, and the row $(\eta,K,N_0)$ for the spin. The proof through the single-mode bound needs $m\le\eta(.4\omega)$, $n\le3\omega$ and $K g_{\rm UV}\ge9$, satisfied since $m\le\omega/2$ and $\eta\ge1.253$. Use the bound with $(\omega/g_{\rm UV})^4$, and the simultaneous angular estimate. The full cost is below
\[
 11 N_0^2(.6)^{-4}W^3 e^{-.6KW}/(.6K-3/W)<10^{-16},
\]
using $\omega^3\le W^3 e^{3(\omega-W)/W}$. The checker uses rational lower Taylor sums for the exponential. This covers the full remaining end even across direct bands.

## 5. The direction at .99

At $15^\circ$, compute the first 36 signed modes afresh using $z=(\sqrt6+\sqrt2)/4$ with **no** polar or equatorial zero rules. The [panel worker](../src/fifteen.cpp) uses the angular, radial and infrared sources. The enclosure estimates of [PANELS](PANELS.md) are uniform at real angular arguments. They use angular inertia and tail estimates, regular root columns, ordinary radial Taylor propagation, a Jost residual, analytic interpolation of undivided columns and a removable quotient, then polynomial integration with an absolute remainder. [IR §§1–2](IR.md) covers $[0,.004]$ by the impedance comparison. The remaining 28 base intervals run from $.004$ to 5. Its §4 applies with $W=5$ even at $m=5$ for .99. The summed UV budget is below $10^{-23}$, charged conservatively once per mode to each endpoint. The 36 rows in fifteen.tsv use integer units of $10^{-23}$.

For $\ell\ge6$ no direct bands are included at this angle. Bound **loss only**. All of $t\le.18$ or $|y|\ge12+3\log(n/6.5)$ costs at most $4.3\cdot10^{-11}$ by [SMALLQ](SMALLQ.md). On the remainder apply [CURRENT §§2–6](CURRENT.md), whose trace estimate is independent of the angle. The worker loss.cpp restores every direct label and replaces its angular factor by §3 above with 96 steps and the true cosine. The finite spherical refinement uses the weaker $E_0=0$ below degree 40. For $n\ge88.5$, $t\le O+.25/\beta<.84$, $D\le1.31n$, $z<.966$ and $\sqrt{1-z^2}>.258$ give $S^2\le6n$. Hence the strip cost in CURRENT §6 uses 6 in place of 4. Its grid in $(u,y/n)$ certifies $g>\min(1,.26+2.35(1-u))$ and the remaining series goes to infinity. The two columns of each finite loss row are **multiplied**, whereas the two gain columns in §4 are **added**.
