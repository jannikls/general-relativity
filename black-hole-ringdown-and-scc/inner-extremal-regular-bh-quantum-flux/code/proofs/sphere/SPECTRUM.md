# A summable majorant for the cubic inner horizon

The coarser estimates in this note explain the comparison table partial.csv. [Refined bounds](BOUNDS.md) give the constants used for the all-degree sums in the paper. See also the [phase-resolved monopole](../optics/SPECTRUM.md).

Use units \(\hbar=1\), one real massless minimal scalar and \(N=1\) for the lapse. Put
\[
 a=1,\quad b=4,\quad P_*=(r-1)^3(r-4),\quad Q=P_*+r^2(8r+\beta),
 \quad f=P_*/Q,\quad \beta\in\{4,8\}.
\]
Thus \(f\sim c(r-a)^3,\ c=-3/(8+\beta)\), and \(\kappa_+=27/[32(32+\beta)]\).
Take \(ds/dr=1/f,\ u=t-s,\ v=t+s\), using real logarithms of absolute values with identical integration constants across \(b\). Time \(s\) increases into the trapped region from \(-\infty\) to \(+\infty\). For \(\lambda=\ell(\ell+1)\), the radial field \(Z=r\Phi_{\ell m}\) at Killing frequency \(\omega>0\) satisfies
\[
 \ddot Z+(\omega^2-U)Z=0,\qquad U=f(\lambda+rf')/r^2.                 \tag{1}
\]
Dots are \(s\) derivatives. The potentials are integrable in \(s\) on each scattering line, including the cubic end. The ordinary sine-kernel Volterra construction gives unique plane-wave bases at positive frequency. Nothing here assumes a regular zero-frequency basis at the inner end.

## State, continuation and observable

Order the plane waves as \(+,-\), with radial factors \(e^{\pm i\omega s}\). Write exterior incidence from the event end as \((1,\rho)\mapsto(t_e,0)\), and write the interior transfer as
\[
 \begin{pmatrix}A&\bar B\\B&\bar A\end{pmatrix},\qquad
 |A|^2-|B|^2=1,\qquad \tau=|t_e|^2=1-|\rho|^2.
\]
Use the the projection stationary characteristic prescription. Infinity is empty. The outer pair has occupation \(n_T=(e^{2X}-1)^{-1}\), \(X=\pi\omega/\kappa_+\), with real positive anomalous pairing \(\sqrt{n_T(n_T+1)}\) in these matched phases. In real harmonics the incident interior annihilators have data \(t_{\rm in}a_{\rm in}+\rho a_R,\ a_L\) with \(|t_{\rm in}|^2=\tau\). Other conventions must transform the pairing and scattering phases together. Arbitrarily changing the cross phase can spoil convergence.

In any real positive instantaneous frequency basis with unit-current normalization and conjugate columns, replace \(A,B\) by the transfer to that basis. The annihilator for the \(v\) stream is \(\bar A(t_{\rm in}a_{\rm in}+\rho a_R)+B a_L^\dagger\). The two occupations are therefore
\[
 N=|\sqrt{n_T}\rho\bar A+\sqrt{n_T+1}B|^2,\qquad
 N_{\rm opp}=N+n_T\tau .                                             \tag{2}
\]
The covariance between opposite momenta has modulus at most \(\sqrt{N(N_{\rm opp}+1)}\) by positivity. These are instantaneous oscillator occupations. Only in the plane-wave limit is \(N\) directly the differentiated null spectral density divided by its vacuum normalization.

Continue the exterior solution **below** \(b\), divide by \(\sqrt{2\omega\sinh X}\), and call the result \(Z_c\). The regular-singular powers acquire factors \(e^{X/2},e^{-X/2}\). On the lower semicircle of radius one the only singularity enclosed with the diameter is the event root. Indeed on the closed disk \(|r^2(8r+\beta)|\ge252>64\ge |P_*|\). Frobenius continuation yields the coefficients \((e^{X/2},\rho e^{-X/2})/\sqrt{2\omega\sinh X}\) at the interior event end. At the inner end write \(Z_c=(H e^{i\omega s}+G e^{-i\omega s})/\sqrt\omega+o(1)\). Then
\[
 |G|^2=N,\qquad |H|^2-|G|^2=J_0=1+n_T\tau .                         \tag{3}
\]
In the projection (9) the incident column was the minus wave. Its limiting \((B,A)\) equals \((\bar A,\bar B)\) here and its transmission amplitude has squared modulus \(\tau\) here. Thus (2) uses the same occupation as the projection (10).

In particular no hyperbolic monodromy at a multiple zero has been assumed. The continuation converts the cancellation problem at high degree into control of a single small coefficient.

Our horizon spectrum, with multiplicity included, is
\[
 a_\ell=\frac{2\ell+1}{8\pi^2 a^2}\int_0^\infty \omega N\,d\omega,\quad
 C_{\rm sp}=\sum_{\ell=0}^\infty a_\ell,\qquad C_{6,\rm sp}=4C_{\rm sp}/c^2. \tag{4}
\]
The factor follows from \(1/\sqrt{4\pi\omega}\), \(\sum_m |Y_{\ell m}|^2=(2\ell+1)/(4\pi)\) and the two terms in the symmetric occupation excess. [Local comparison](LOCAL.md) addresses the order of limits. The interval sign theorem uses only nonnegativity in (2) above degree zero.

## Monopole

We use [the projection, equations (9)–(10) and the full band argument](../jets/QUANTUM.md). To give the key constants explicitly, factor \(U=\dot w+w^2,\ w=f/r\) at \(\ell=0\). The first-order off-diagonal coupling \(w e^{\pm2i\omega s}\) gives \(|B|\le S=15/8,\ |A|\le M_0=17/8,\ |B/A|\le15/17\) from \(\int |w|ds=\log4\). Two integrations by parts give \(|B|\le K_2/\omega^2\) at the endpoint with
\[
 K_1=(3M_0+S\log4)/64,\qquad K_2=(3M_0+S\log4)/1024+K_1\log4/64 .
\]
The 1024 closed radial cells check \(\sup|w|<1/32,\ \sup|\dot w|<1/256,\ \int|\dot w|ds<1/16,\ \int|\ddot w|ds<1/128\).
On \([\omega_0,2\omega_0]\), \(\omega_0=2^{-14}\), compare the exterior zero mode \(r/b\) to its oscillatory transfer up to \(R_0=512\), taking \(s(R_0)=0\). The relative error is at most \(4\omega_0\int_b^{R_0}\log(r/b)dr/f\) by Duhamel and the transfer norm bound \(r_2/r_1\). With \(z=\log128,\ 1/f\le1+24/(r-b)\), this is at most \(E=4\omega_0(536z-508+12z^2)\). The infinity sine kernel gives a modulus at \(R_0\) at most \(2\exp[9/(\omega_0 R_0(R_0-b))]\) for unit incident amplitude since \(f'\ge0,\ 1-f(R_0)\le9/(R_0-b)\). Reciprocity thus gives
\[
 \sqrt\tau\le T=\frac{\exp[9/(\omega_0 R_0(R_0-b))]}{64(1-E)},\qquad
 d=\sqrt{1-T^2}-e^{2\pi\omega_0/\kappa_+}S/M_0>0.09 .
\]
The reverse triangle inequality on this whole band gives \(N\ge n_T(2\omega_0)d^2\). Globally \(N\le2n_T(M_0^2+S^2)+2|B|^2\). Hence
\[
 \frac{3\omega_0^2 n_T(2\omega_0)d^2}{16\pi^2}\le a_0\le
 \frac{\kappa_+^2(M_0^2+S^2)/12+2S K_2}{8\pi^2}.
\]
[Taylor transfer](BOUNDS.md) yields additional lower contributions in the first two degrees.

## Exterior estimates uniform at the infrared corner

For \(\ell\ge1\) let \(n=\sqrt{\lambda}\), \(\epsilon=1/40\). In the low region \(0<\omega\le\epsilon n\), the exterior has a forbidden interval with turning points on opposite sides of \([5,10]\). In \(u_e=1/r\), check \(q=U/n^2=f u_e^2(1-hu_e f_{u_e})\), \(h=1/\lambda\in[0,1/2]\). On each of 1024 panels in \([0,1/4]\), the derivative divided by \(u_e\) is positive below \(1/10\), negative above \(1/5\), or \(q>\epsilon^2\) on the middle panels including straddlers. This check is affine in \(h\) with identical panel choices for both endpoints. On \([5,10]\), another 1024 panels give
\[
 U-\omega^2\ge k_b^2,\quad k_b=0.036n,\qquad \Delta s>30.
\]
The energy \(|\dot Z|^2+(\omega^2-U)|Z|^2\) has derivative \(-\dot U|Z|^2\). The turning point derivative bounds are \(2\omega,\sqrt{2\tau}\omega\). Throughout the forbidden interval \(|\dot Z|\le2\omega\). For a real projection, a positive interior maximum of its derivative would have to be at a zero of the projection, where the derivative instead has a local minimum. Take the projection in the direction of the derivative at the point in question.

The lower-left entry of the real transfer in \((Z,\dot Z)\) between turning points is at least \(k_b\sinh(30 k_b)\) by the nonnegative ordered series. Taking the imaginary part of the second row times the conjugate initial derivative gives
\[
 \tau\le \frac{8\omega^2}{k_b^2\sinh^2(30 k_b)},\qquad \sqrt{J_0}<1.1 .       \tag{5}
\]
Here \(n_T\le1/(260\omega)\). Also \(|Z(5)|\le 2\omega\coth(15 k_b)/k_b<90\omega/n\). Otherwise the real projection along \(Z(5)\), even starting with derivative \(-2\omega\), stays positive by comparison with the constant barrier and has derivative above \(2\omega\) at 10. The argument retains the essential factor of \(\omega\) at zero frequency.

## Liouville transformation with an explicit second step

Write \(k=\sqrt{\omega^2-U}=m\sqrt P,\ d\phi=k\,ds\). In the low region \(m=n\) and use the arc \(r=4+e^{-i\theta},\ 0\le\theta\le\pi\) followed by the real interval from 3 to 1. In the high region \(m=40\omega\ge n\) and use the real interval from 4 to 1. Then
\[
 P_{\rm low}=(\omega/n)^2-f(1+hrf')/r^2,\qquad
 P_{\rm high}=1/1600-(n/m)^2 f(1+hrf')/r^2 .
\]
On real interior intervals take \(k>0\). On the arc continue from its real interior end. Define
\[
 B_1=P'/P,\quad J=f(5B_1^2/16-P''/(4P))-f' B_1/4,\quad
 R=fJ/P,\quad D=f\partial_r/\sqrt P.
\]
For \(Y=\sqrt{k}Z_c\) the exact equation is \(Y_{\phi\phi}+(1+R/m^2)Y=0\).
Either keep \(F=k\), or apply the same transformation once more with
\(g=1+R/(2m^2),\ F=kg\). In \(d\psi=Fds,\ Y_F=\sqrt F Z_c\) write
\(Y_{F,\psi\psi}+(1+\delta)Y_F=0\). In the corrected basis,
\[
 \delta g^2=-R^2/(4m^4)-(D^2 R)/(4m^4g)+3(DR)^2/(16m^6g^2).               \tag{6}
\]
The two local amplitudes are \(H,G=(Y_F\pm Y_{F,\psi}/i)/2\) in that order. Their diagonal transport without the error has factors \(\exp(\pm i\int Fds)\). The source in each equation has modulus at most \(|\delta\,d\psi|(|H|+|G|)/2\). In real regions it has imaginary diagonal part and preserves (3). Over a real segment of error integral \(E=\int|\delta\,d\psi|\), one has
\[
 |G_{\rm out}|\le |G_{\rm in}|e^{E/2}+\sqrt{J_0}\sinh(E/2)
\]
by integrating the rapidity \(\operatorname{arsinh}(|G|/\sqrt{J_0})\). The limiting bases are plane waves up to phases as \(f\to0\) at fixed positive frequency.

### What the interval worker checks

This comparison calculation integrates upper rectangles, including the endpoints after factoring. Let
\[
 E_1=\int |J|\,|dr|/|\sqrt P|,\quad
 E_3=\int\left(\frac{|J||R|}{4}+
 \frac{|f(R''-B_1 R'/2)+f'R'|}{3}+
 \frac{|f(R')^2|}{3m^2}\right)\frac{|dr|}{|\sqrt P|}.
\]
Here the primes on \(R\) denote radial derivatives. The uncorrected cost is \(E_1/m\). When \(|g|\ge3/4\), (6) costs at most \(E_3/(m^3\inf|g|)\).

| segment | \(E_1<\) | \(\sup|R|<\) | \(E_3<\) |
|---|---:|---:|---:|
| arc | 0.72 | 5 | 1450 |
| low real | 1.35 | 0.13 | 1.2 |
| high real IE4 | 1.1 | 0.32 | 8.2 |
| high real IE8 | 1.1 | 0.32 | 4 |

The following implementation details matter to the inequalities.

* The six coefficients are Taylor coefficients at each point of a closed cell. Only orders through five of \(f\) and four of \(P\) enter. On the high real interval take 512 radial panels and 16 panels in \(t=(n/m)^2\). With \(P=\epsilon^2+t q\), bound \(t/P\) by endpoint evaluation in \(t\), using its positive derivative. At each center rescale the whole \(P\) jet by a constant so its value is the cell lower bound \(d\). Its other coefficients then equal \(d(t/P)q_j\). This leaves \(B_1,J\) unchanged and increases the absolute inverse powers of \(P\).
* On the low real interval put \(x=r-1\), expand at \(r+xz\), and divide \(f,P\) by the **center's** \(x^3\). Use 512 radial cells. If \(\tilde q=-\tilde f(1+hrf')/r^2\), the new \(P\) value is at least \(\tilde q_0>0\). Normalize down to \(\tilde q_0\) as above, multiplying higher \(\tilde q_j\) by a ratio in \([0,1]\) covered by four panels. The physical \(J,R,DR\) have scale factors \(x,x,x^{3/2}\) relative to these rescaled formulas before normalization. The \(E_1\) density has weight \(dx/\sqrt x\) and the first two \(E_3\) terms acquire another \(x\). The last term has another \(x^2/m^2\le x\). Integrate \(dx/\sqrt x\) exactly on each cell. The formulas thus cover arbitrarily small \(\omega\) together with arbitrarily large \(n\).
* On the arc \(\zeta=r-4\), the square \(L=(\zeta/f)^2P\) is evaluated using \(\zeta/f=\zeta+r^2(8r+\beta)/(r-1)^3\). Its imaginary part is positive in the open arc. Each panel verifies positivity directly or the inward sign of its derivative from the nearest endpoint, inductively starting at the two real endpoints. The branch \(\zeta\sqrt P/f=\sqrt L\) has nonnegative real part and \(\int_0^\pi\Re\sqrt L\,d\theta>1.7\). The arc has 512 panels, two in \(h\), four in \((\omega/n)^2\), and \(\sup|DR|<73\). The tighter first-order integral uses the numerator \(16P^2 J\), affine in squared frequency and quadratic in \(h\). Linear interpolation in \(h\) misses at most the modulus of its quadratic coefficient divided by 16. The complex midpoint derivative enclosures for \(f,f/r^2,ff'/r\) add the next derivative bound times the box radius along a segment inside that same box.
* For damping let \(d(\theta)=\int_\theta^\pi\Re\sqrt L\,d\theta'\). Weight the integrals defining \(E_1,E_3\) by \(e^{-nd(\theta)}\). Use only completed panels to the right for the lower bound on \(d\). For \(n\ge1,4,8\) respectively the weighted \(E_1\) is below \(0.185,0.025,0.012\). For \(n\ge16,128\) the weighted \(E_3\) is below \(0.030,0.004\).

## The two boundary estimates on the arc

For \(n<16\) use the first basis, and for \(n\ge16\) use the corrected one throughout the arc and low real segment. Write \(E,E_d\) for upper bounds on the arc cost and its damped version. In the first basis use \(0.72/n\) and the applicable weighted bound divided by \(n\). In the second use \(2000/n^3,0.04/n^3\). Set \(b_0=1\) or \(1.03\), respectively. Indeed the correction to the phase on any subarc costs at most \(0.36/n\) in the exponent. The growing amplitude is estimated **backwards**, the other forwards. Both propagators then cost at most \(b_0\) times the leading attenuation, since \(i k\,ds=n\sqrt L\,d\theta\).

At the start, \(0.037n<|k|<0.051n,\ |\dot k/(2k)|<0.025\). The correction adds at most \(0.051\cdot73/(4n^2\inf |g|)\) to the latter. Insert the barrier bounds and \(\sqrt{2\omega\sinh X}\ge\omega\sqrt{2\pi/\kappa_+}\) into the amplitude formula to get \(|G(0)|\le g_0=2/\sqrt n\). With \(d_0=e^{-1.7n}\), \(M_*=\sup(|H|+|G|)\) on the arc, variation of constants gives
\[
 |G(\pi)|\le b_0(d_0g_0+E_d M_*/2),\qquad
 M_*\le b_0(|H(\pi)|+g_0+E M_*/2).
\]
In the second estimate the two error integrals are over complementary subarcs. Current conservation on the real side gives \(|H(\pi)|\le1.1+|G(\pi)|\). Thus compute
\[
 M_b=\frac{b_0[1.1+(1+b_0d_0)g_0]}{1-b_0(E+b_0 E_d)/2},\quad
 G_b=b_0(d_0g_0+E_d M_b/2),\quad
 L_n=G_b e^{e/2}+1.1\sinh(e/2),                                  \tag{7}
\]
where \(e=1.35/n\) or \(1.7/n^3\). The denominator exceeds \(1/2\) at all retained indices. The low-band amplitude satisfies \(\sqrt N\le L_n\). At \(n\ge128\), \(M_b<2,\ n^3 G_b<0.05,\ n^3 L_n<1\). It suffices to check 128 since \(n^{5/2}e^{-1.7n}\) and all remaining positive factors in the upper estimates decrease, using monotonicity of \(\sinh z/z\) in \(z>0\).

## High frequencies and completion

For \(\omega\ge n/40,\ m=40\omega\) the entire interior is real. Its transfer has off-diagonal modulus at most \(\sinh(E/2)\) for unit initial current. By (2) and \(|\rho|\le1\),
\[
 \sqrt N\le\sinh\left(E/2+\operatorname{atanh}(e^{-X})\right).
\]
Now \(X>3.3m\), \(\operatorname{atanh}(e^{-X})\le2e^{-3.3m}\le0.1/m^3\) for \(m\ge\sqrt2\). Use \(E\le1.1/m\) up to \(m=3\), then the corrected basis with \(|g|\ge1-0.32/18\). Monotonicity of \(\sinh z/z\) gives \(\sqrt N\le0.63/m\) up to 3 and \(\sqrt N\le H_b/m^3\) above 3, with \(H_b=4.4,2.2\) for IE4, IE8.

Consequently, for **every** \(\ell\ge1\), with \(s_0=\max(n,3)\), the upper endpoint used in the ledger is
\[
 U_\ell=\frac{2\ell+1}{1600\cdot8\pi^2}\left[
 \frac{n^2 L_n^2}{2}+0.63^2\log(s_0/n)+\frac{H_b^2}{4s_0^4}\right].
\]
This is an integrated scattering inequality. No fitting of frequency samples or assumption of a ratio between successive modes enters. At \(\ell\ge128\),
\[
 0\le a_\ell\le U_\ell\le K/\ell^3,\quad
 K=\frac{3(1/2+H_b^2/4)}{1600\cdot8\pi^2},\qquad
 \sum_{\ell>N_c} a_\ell\le K/(2N_c^2),\qquad N_c=2304.
\]
The last comparison follows by telescoping and is formalized with the positivity implication in [Lean](../../formal/sphere/Horizon.lean). [The table](../../numerics/sphere/partial.csv) gives outward bounds in both normalizations. The tail is smaller than even the monopole lower bound, although this extra margin is unnecessary when using positivity.
