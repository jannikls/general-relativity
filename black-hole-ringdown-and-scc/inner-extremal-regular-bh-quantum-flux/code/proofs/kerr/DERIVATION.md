# The signed scalar horizon functional

Background for the matched Kerr input on a common open slab. Statements about the simple Kerr inner end apply only to the reference Kerr spacetime.

## Convention and scope

Take a real, massless, minimally coupled scalar on a fixed eternal Kerr block, $M=1$, and measure flux in $\hbar/M^4$. Use the symmetrized two-point function with the factor $1/2$. This document derives the intrinsic **stationary subtracted spectrum** from characteristic vacuum data. The open-interior point-splitting identification uses the separate hypotheses in ADVANCED, INTERIOR and MATCHING. Nothing here assumes a global thermal equilibrium state on Kerr.

Let $D_r=r^2+a^2$, $\Sigma=r^2+a^2\cos^2\theta$, $\Delta=D_r-2r$, $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $c_\pm=r_\pm/d$, $\Omega_\pm=a/(2r_\pm)$ and $\kappa_\pm=1/(2c_\pm)$ both **positive magnitudes**. Use
\[
 r_*=r+c_+\log|r-r_+|-c_-\log|r-r_-|,\quad u=t-r_*,\quad v=t+r_*,
 \quad \varphi_-=\phi-\Omega_- t .
\]
The derivative is at fixed $u,\theta,\varphi_-$. Write $q=\omega-m\Omega_+$ and $p=\omega-m\Omega_-$. The horizon generator combination of derivatives has the appropriate shifted frequency. There is no $m\leftrightarrow-m$ degeneracy at fixed $\omega>0$.

## 1. Separation and scattering

In Boyer–Lindquist coordinates the metric is
\[
 -dt^2+D_r\sin^2\theta\,d\phi^2+
 2r(dt-a\sin^2\theta\,d\phi)^2/\Sigma+
 \Sigma(dr^2/\Delta+d\theta^2).
\]
The determinant is $-\Sigma^2\sin^2\theta$. Inverting the two by two block and multiplying the wave equation by $\Sigma$ gives
\[
 \partial_r\Delta\partial_r+
 (\sin\theta)^{-1}\partial_\theta\sin\theta\partial_\theta
 -(D_r\partial_t+a\partial_\phi)^2/\Delta
 +(a\sin\theta\partial_t+\csc\theta\partial_\phi)^2 .
\]
Thus a wave $e^{-i\omega t+im\phi}S(\theta)R(r)/\sqrt{2\pi}$ obeys
\[
 [-\Delta_{S^2}+a^2\omega^2\sin^2\theta]_m S=E S,
 \quad(\Delta R')'+(K^2/\Delta-\lambda)R=0,
 \quad K=\omega D_r-am,\quad \lambda=E-2am\omega .
\]
Use real regular $S$ normalized by $\int S^2\sin\theta\,d\theta=1$. At fixed $m$ the spherical operator has orthonormal associated Legendre eigenvectors starting at $|m|$ and compact resolvent by its diverging diagonal. The bounded perturbation preserves compact resolvent by the inverse identity. The endpoint regularity condition makes the weighted Wronskian of two regular eigensolutions zero, proving simplicity. Order by $\ell-|m|$ from zero. The min-max principle gives $L\le E\le L+a^2\omega^2$, $L=\ell(\ell+1)$. The angular energy with the azimuth term completed to $(m/\sin\theta-a\omega\sin\theta)^2$ gives $\lambda\ge0$. The contour projector of each simple eigenvalue is analytic locally by the geometric resolvent series. Evaluation is continuous in the graph norm as shown in PANELS. These facts also fix the parity $(-1)^{\ell-|m|}$ under $\theta\mapsto\pi-\theta$.

Normalize waves by unit amplitude for $Z=\sqrt{D_r}R$. Use minus and plus phases $e^{\mp i q r_*}$ at the event root and $e^{\mp i p r_*}$ at the inner root. One may instead use
\[
 \Phi(r)=\omega[r_*(r)-r_*(1)]-
 \frac{am}{2d}\log\left|\frac{r-r_+}{r-r_-}\right|,\qquad \Phi'=K/\Delta ,
\]
with unit prefactors at the roots and $e^{\mp i\Phi}$. Phases at the event root must be common to exterior and interior. A rephasing of a basis and the inverse rephasing of its input leave the spectra below invariant.

Use the following coefficients for unit waves.

* In the interior the event minus wave is $A$ times inner minus plus $B$ times inner plus. Its radial conjugate exchanges the two directions.
* The exterior up wave has event plus amplitude 1, event minus amplitude $\rho$ and outgoing infinity amplitude $T$. The infinity-incident wave has event minus amplitude $T_{\rm in}$.
* For $\omega>0$ the two infinity solutions are obtained by iterating the sine kernel of PANELS. Near either simple root the stripped recurrence there determines the two Frobenius solutions. At zero shifted frequency use the regular column and limits of determinants.

The radial equation gives the constant current $\Im(\bar R\Delta R')=\Im(\bar Z Z_*)$. The bilinear determinant of the two exterior scattering waves evaluated at opposite ends gives $qT_{\rm in}=\omega T$ in consistent phase origins. Thus
\[
 p(|A|^2-|B|^2)=q,\qquad q(1-|\rho|^2)=\omega|T|^2,\qquad
 |T_{\rm in}|^2/\omega=(1-|\rho|^2)/q .
\]
In particular $|\rho|>1$ in the superradiant range. Treating the last difference as a probability there fails.

## 2. Why the superradiant scattering division exists

Here is a scalar real-axis transform argument following the idea of [Whiting as developed by Shlapentokh-Rothman](https://arxiv.org/abs/1302.6902). The proof is included to avoid requiring mode stability as an unchecked numerical hypothesis. Suppose a nonzero solution is pure event minus and pure outgoing at infinity. Put $s=(r-r_+)/(2d)$, $P=s(s+1)$ and strip the **outgoing** phase, $R=e^{i\Phi}Y$. Direct substitution gives
\[
 (P Y')'+2i kY'+i k'Y-\lambda Y=0,\qquad
 k=K/(2d)=\alpha s^2+\beta s+\gamma,\qquad
 (\alpha,\beta,\gamma)=(2d\omega,2r_+\omega,c_+q).
\]
At zero $Y=s^{-2i\gamma}$ times a smooth factor with nonzero constant $b$. Extend by zero to $s<0$. There is no boundary source. Indeed $P Y'+2ikY=O(s)$ at zero, and this flux differentiated, minus $(ik'+\lambda)Y$, is the equation. The product $PY'$ itself is the locally integrable extension by the product rule applied to $PY$.

At infinity $Y$ has a differentiated inverse-power expansion starting at order $s^{-1}$ to arbitrary fixed order. To see the required symbol bounds, take the outgoing polynomial to arbitrarily large order $J$ as in PANELS. The defect estimate there with the lower radius tending to infinity gives an error $O(r^{-J-1})$ in $Z,Z_*$ for fixed positive frequency. The equation then gives the same order for each fixed number of further derivatives since the coefficients and differentiated defect are bounded with the same or better decay. Strip the exponential and take $J$ above the derivative order. Thus the Fourier transform $F(z)=\int_0^\infty e^{izs}Y(s)ds$ in the distributional sense is smooth for $z>0$. Integrating by parts arbitrarily often after cutting off near zero proves this also for any fixed number of $z$ derivatives, with the far piece rapidly decreasing as $z\to+\infty$.

Transform the equation using $s\mapsto-i\partial_z$ and $\partial_s\mapsto-iz$. This yields
\[
 [z(z-2\alpha)F']'+ i z(z-2\beta)F'+
 [2\gamma z-\lambda+i(z-\beta)]F=0.
\]
Multiplication by $\bar F$ and taking imaginary parts makes
$z(z-2\alpha)\Im(\bar F F')+z(z-2\beta)|F|^2/2$
constant. At $2\alpha>0$ this is nonpositive since $\beta>\alpha$. At infinity
\[
 F=b\,\Gamma(1-2i\gamma)(1-iz)^{-1+2i\gamma}+O(z^{-2}),\qquad F'=O(z^{-2}).
\]
Indeed match the first three Taylor coefficients of the smooth endpoint factor with an exponential times a quadratic and use the Laplace integral for each power. The residual vanishes to third order in modulus and has integrable first two derivatives near zero. The same applies after multiplication by $s$. Away from zero use the previous integration by parts. The gamma factor is nonzero by the reflection formula (or $\Gamma(1)=1$). The constant therefore has strictly positive limit, a contradiction. This proves nonvanishing of the incoming coefficient. At $q=0$ the regular event wave has zero current, also immediately excluding a purely outgoing infinity wave.

## 3. Characteristic covariance and the subtraction

Take as the scalar Unruh input independent positive-affine-frequency vacua on past infinity and the complete two-bank past event horizon. This specifies the state prescription. At a horizon the area density is $D_{r_h}d\Omega$. The current product of unit line waves with positive frequency $k$ is $4\pi k\delta(k-k')$ after the two antisymmetrized derivatives and Fourier integral. Removing the area using $Z$ gives the field norm $1/\sqrt{4\pi k}$ with the angular mode above. In particular one frequency pair contributes $k/(4\pi)$ to the symmetrized derivative variance before the area and angular factors. Integrating over $\omega>0$ and all $m$ counts the two conjugate labels $(\omega,m),(-\omega,-m)$ once. Translation from $\omega$ to a shifted frequency has unit Jacobian. At fixed shifted frequency the angular kernel is diagonal in $m$ and the regular $S$ basis is complete within each $m$.

For clarity, divide out the common line normalization and use multiplier $|k|$ for the affine derivative field. Damping by $e^{-\epsilon |k|}$ and integrating gives the finite part of $-1/(\pi(U-U')^2)$. Pull it back along $U=\pm e^{-\kappa u}$ on the two banks, at fixed corotating angle. On a bank the kernel is the derivative of $\kappa\,\mathrm{pv}\coth(\kappa s/2)/(2\pi)$, $s=u-u'$. This also follows by differentiating the logarithmic covariance twice, fixing the contact term. Expanding the primitive by the product for $\sinh$ gives
$\pi^{-1}(\mathrm{pv}(1/s)+\sum_{j\ge1}2s/(s^2+(2\pi j/\kappa)^2))$.
The transformed derivative is $|k|(1+2\sum_{j\ge1}e^{-2\pi j|k|/\kappa})=k\coth(\pi k/\kappa)$. Across the banks the two signed Jacobians have opposite sign. The result is **positive** $\kappa^2\operatorname{sech}^2(\kappa s/2)/(4\pi)$. Substitution $b=e^{\kappa s}$ gives the transform $\kappa\int_0^\infty b^{ik/\kappa}(1+b)^{-2}db/\pi=k\operatorname{csch}(\pi k/\kappa)$ by the beta integral. For undifferentiated amplitudes divide the matrix by $k^2$ away from zero.

At the inner root the outgoing phase depends on $u$ only, the ingoing on $v$ only. The $v$ derivative selects the minus amplitude and multiplies by $-ip$. The incident infinity coefficient in that row is $T_{\rm in}A$. The reflected up input is $\rho A$. The continuation of the other horizon bank supplies the event plus interior solution, hence coefficient $\bar B$. These follow by matching the regular horizon traces at common corotating angle, or by writing the phases as $e^{-iqu}$ and $e^{-iqv}$ at the event root. Replacing the radial solution by its conjugate here preserves the same time and azimuth dependence. For the intrinsic inner reference use the one-bank affine kernel with $V_-=-e^{-\kappa_- v}$. A smooth stress in a regular chart contributes zero in this component in the limit since $dV_-/dv=-\kappa_- V_-$. This motivates the reference. It does not construct an auxiliary state in the bulk.

Set $U=pA$, $X=p\bar B$, $Y=\rho U$, $x=\pi q/\kappa_+$, $y=\pi p/\kappa_-$, $z=e^{-x}$. The row variance minus the one-bank comparison gives
\[
 I_v=\frac{|U|^2-|Y|^2}q+
 \frac{\coth x (|X|^2+|Y|^2)+2\operatorname{csch} x\Re(X\bar Y)}q
 -p\coth y
 =2\left[\frac{|X+zY|^2}{q(1-z^2)}-\frac p{e^{2y}-1}\right].
\]
For the last equality insert $\coth x=(1+z^2)/(1-z^2)$ and $\operatorname{csch} x=2z/(1-z^2)$ and cancel $|U|^2-|X|^2=pq$. This cancellation precedes all integration. The resulting functional is
\[
 {\mathcal T(a,\theta)=\frac1{16\pi^2 r_-}
 \sum_{\ell=0}^\infty\sum_{m=-\ell}^\ell
 \int_0^\infty |S_{\ell m}(\theta;a\omega)|^2 I_v\,d\omega .}
\]
The prefactor combines $1/(4\pi)$, $1/(2\pi)$ and $1/D_{r_-}$. No globally regular Hartle–Hawking state or cancellation of three distinct global states was used. A Boulware scattering basis does not itself supply the regular subtraction.

## 4. Thresholds, infrared and angular convergence

At a fixed positive frequency the finite-radius event and inner minus columns depend analytically on the frequency by the stripped recurrence and continuation on ordinary intervals. Write $f,g$ for their $(R,\Delta R')$ columns at 1. Then $U=\det(f,\bar g)/(2i)$ and $X=\overline{\det(g,f)/(2i)}$. These definitions require no division by $p$. At $p=0$, $p/(e^{2y}-1)$ means $\kappa_-/(2\pi)$. At $q=0$ the regular event wave has real radial data up to a common phase on both sides, since the continued real regular solution with real leading coefficient is unique. Thus $\bar f=\zeta f$, $|\zeta|=1$, and the exterior event columns have the same relation. It follows that $X=\zeta U$ and $\rho=-\zeta$ there. In particular $X+zY=0$.

To check differentiability here, remove the outgoing phase at infinity and compare on a compact positive frequency interval with a sufficiently high-order outgoing polynomial. The residual and its first frequency derivative are integrable even with two powers of $r$ by the explicit recurrence in PANELS. The difference in $Z$ is given by the ordered sine-kernel series applied to the residual. Each differentiated kernel costs at most a constant times $1+r_{*,\rm last}-r_{*,\rm first}$ on this ordered simplex. The potential and its first derivative have a common integrable envelope there. The factorial cost of the ordered integrals therefore still gives uniform convergence after one derivative, also for the first radial derivative at the match. The nonzero exterior determinant of §2 makes $\rho$ differentiable. Hence
\[
 I_v|_{q=0}=\frac{\kappa_+}{\pi}|\partial_\omega(X+zY)|^2
       -\frac{2p}{e^{2y}-1}.
\]
This proves removability for every nonzero $m$ whose event threshold is in the positive integration range. Negative thresholds follow by simultaneous conjugation of the labels. The regular angular factor is bounded on the closed interval. No excision around a threshold is justified or needed.

For $m=0$ at $\omega=0$, both regular columns are multiples of the static polynomial $P_\ell((r-1)/d)$ by the Legendre equation. Thus $X,U=O(\omega)$ and $|\rho|\le1$ suffices for boundedness. For any fixed nonzero $m$ the low-frequency bounds in IR give the needed control at the three spins. One can also see boundedness for fixed $m\ne0$ at other subextremal spins as follows. At zero frequency the exterior event minus solution has nonzero current. Infinity is regular singular with powers $r^\ell,r^{-\ell-1}$, and the decaying space is one dimensional over the complex numbers with a real generator by the larger Frobenius exponent in $1/r$. The nonzero current forces a growing coefficient, so $\Re(\bar Z Z_*)>0$ at some sufficiently large fixed $R$. This persists for small $\omega$. At that $R$ use the same outgoing comparison as IR §1 on $[R,2R]$, since $V\sim L/r^2$ there uniformly as $\omega\to0$. The impedance inequality bounds $\rho$. These arguments are locally uniform in spin by continuity on fixed finite intervals.

convergence estimates give summable majorants for the remaining infinite degree and frequency ends on $.70\le a\le.99$. On any finite collection of remaining compact panels use continuity, §2 and the threshold extensions. The zero-frequency neighborhoods can be covered locally in spin by the preceding estimates. Taking the extra angular counting factors described in ELLIPSE §4 permits separate angular suprema and yields absolute, uniform convergence of the integrated series. The same estimates with the common degree and frequency bounds yield continuity in spin by dominated convergence. This is a written analysis of the hypotheses used in Lean. Those hypotheses have not been derived from the Kerr equations inside Lean. Existence of a convergent integral does not provide a useful small numerical remainder at a selected cutoff.

At the pole the nonzero-$m$ regular harmonics vanish exactly, giving the polar reduction. For a rotationally invariant scalar problem every $m$ in a degree has the same radial kernel and the angular sum is constant by rotation invariance. Schwarzschild has no regular inner horizon, so the two-horizon version of that check belongs to charged spherical geometry.
