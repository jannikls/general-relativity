# Finite-radius comparison at a rotating cubic end

This is a written analysis, separate from the numerical bounds and the Lean implications. It is the main new step requiring independent review. Use (2)–(4) of [SPECTRUM](SPECTRUM.md). The input is the full stationary, mode-diagonal open scalar prescription there, Hadamard on a common interior neighborhood. It is enough to have this input on one spacelike interior slice and a small slab around it. The comparison proves
\[
             \lim_{r\downarrow1}\langle T(D,D)\rangle_{\rm ren}= C(\theta) .
\]
It does not assume any extension of the state to the endpoint.

## 1. Getting ultraviolet moments without a cutoff in \(m\)

Take any fixed finite interior slab and extend its coefficients to a constant past by smooth interpolation of \(r\) and \(B=-F/A>0\) in radial time. In the metric squares take \(\Delta=-A^2B\) and replace the radial term by \(-\Sigma B\,ds_*^2\). The radial volume coefficient in the wave equation remains \(A\sin\theta\). Add an auxiliary potential \(\mu^2/\Sigma\), with \(\mu^2=1\) in the constant past and zero on the original slab. This adds \(B\mu^2\) to \(K^2\). Separation in the **same** \(Y\) persists throughout. The data are for \(Z=H R\), with canonical Wronskian in radial time. The past frequency is the positive square root of
\[
                    \nu^2=w_r^2+B(L+1).
\]
It is comparable to \(1+\ell+|\omega|\). The principal spatial form is elliptic on the cylinder. Equivalently, writing \(\lambda=\ell(\ell+1)\), the triangle inequality in the angular quadratic form and min–max give
\(\sqrt L\ge(\sqrt\lambda-|a\omega|)_+\), \(\sqrt L\le\sqrt\lambda+|a\omega|\). Since \(|a\Omega|<1\) and \(|m|\le\sqrt\lambda\), these and \(|\omega|\le |w_r|+|m\Omega|\) give the lower bound. Use the gapped ground state of this static past and propagate. For the standard open Hadamard results see [Sahlmann–Verch](https://arxiv.org/abs/math-ph/0008029) and [Gérard, Oulghazi and Wrochna](https://arxiv.org/abs/1602.00930). A direct frequency check is given in §4.

Evolve the actual data backwards in this same auxiliary problem. In the constant past both covariances are Hadamard. Their difference on the double Cauchy slice is smooth, also after normal derivatives. Crucially this gives **all integrated polynomial moments** of the past number measures. Here is the positivity argument.

* Take the sum of the double normal derivative and the spatial operator with eigenvalue \(\nu^2\) applied to one argument of the field covariance difference, for the canonical variable. The latter is a local differential operator since \(w_r^2,L\) are polynomial in the commuting differential operators. For each pair of opposite spatial momenta the two anomalous terms cancel. The result has nonnegative spectral weights proportional to \(\nu(N_1+N_2)\). Applying the spatial operator another \(j\) times multiplies them by \(\nu^{2j}\). This argument uses symmetrized data and both real-field labels together.
* Test in the line direction by translates of a compact smooth approximate identity in both slots. Take the spherical trace first on a finite round harmonic subspace. This gives the positive weights times the squared Fourier transform of the test and the squared projection norm of \(Y\). The infinite trace converges to the angular diagonal integral by smoothness on the compact sphere. The line tests tending to a delta have bounded diagonal pairing for the same reason. Monotone convergence in the projections and Fatou in the line tests now give
\[
               \int \nu^{2j+1}(N_1+N_2)\,d\mu<\infty\qquad(j\ge0), \tag{7}
\]
where \(d\mu=\sum_{\ell,m}d\omega|_{\omega>0}\). This needs no pointwise estimate on the shifted thresholds.
* To justify the slice spectral representation before cancellation, one may first use the positive Cauchy mass test of [Kerr MATCHING §2](../kerr/MATCHING.md). Compact line tests modulated at each integer frequency see a whole unit bin. Projecting on round degrees up to \(2(1+\ell+|a\omega|)\) captures at least half the angular mass by the form bound. Distributional order then gives a polynomial bin bound for both Cauchy data. On compact time intervals the oscillator energy for frequency comparable to \(1+\ell+|\omega|\) grows by at most a fixed factor, by differentiating the positive energy at high frequency and using ordinary ODE estimates on bounded sets. These bin bounds justify restriction, differentiation and the tested formulas. There is no operation of summing two separately infinite point values.

The mixed covariance has all integrated moments too, by Cauchy–Schwarz with a sufficiently high inverse power of \(\nu\). The number of labels below size \(n\), with frequency measure included, is \(O((1+n)^3)\). In particular all these measures are locally integrable. The assertion fails as a derivation of the *specific* continuous spectrum if independent atoms are allowed.

More explicitly, on the frozen slice write \(Q=Z,\ \Pi=\partial_{s_*}Z\). The canonical measure is the round measure times \(dt\), since \(\sqrt{|g|}(-g^{s_*s_*})=A\sin\theta\) before the field rescaling. In the difference of symmetrized kernels, \(\Pi\Pi'+\nu^2 QQ'\) cancels the opposite spatial momentum pairing by the factors \((-i\nu)^2+\nu^2=0\) and their conjugates. The vacuum terms cancel between states. For a pairing bounded by \(\sqrt{N_1(1+N_2)}\), use \(\sqrt{N_1}+(N_1+N_2)/2\). The first term with weight \(\nu^d\) is integrable by Cauchy–Schwarz with \(\int\nu^{-4}d\mu<\infty\) and (7) at order at least \(2d+4\).

## 2. Passing through a moving zero of the angular velocity shift

Write \(x=r-1,\ n=(\lambda+\omega^2)^{1/2}\). In this section initially take \(\ell\ge1\). On a small collar
\[
 K=n P,\qquad P^2=u^2+x^3 h,\quad
 u=(\omega-m\Omega)/n,\qquad
 x^3 h=(BL-\ddot H/H)/n^2.
\]
All radial derivatives of \(h\) are uniformly bounded there. Indeed \(\ddot H/H=O(x^5)\) with smooth quotient. At \(|u|\) sufficiently small, \(L/n^2\) is bounded below strictly by the angular inequality in §1. Shrink the collar to get \(h\ge c>0\) there. Thus \(P\asymp |u|+x^{3/2}\) everywhere, also where \(|u|\) is separated from zero. Constants may depend on the fixed geometry. Put \(v=|u'|\), \(\Lambda=x^{-1}+v/P\). Either \(v=0\) identically or it is comparable to \(|ma|/n\), with \(|u^{(i)}|\le C_i v\) for \(i\ge1\).

By the product rule and differentiation of \(P^2\), \(|P^{(i)}|\le C_i P\Lambda^i\), \(|\Lambda^{(i)}|\le C_i\Lambda^{1+i}\). The phase derivative \(K^{-1}\partial_{s_*}\) therefore costs at most a factor \(C\epsilon/n\) on symbols differentiated on this scale, where
\[
 \epsilon=x^3\Lambda/P=O(1).
\]
The term \(x^3 v/P^2\) can be of order one. Treating every radial derivative as costing only \(1/x\) would miss this region. The needed uniform bound is
\[
 \int_0^{x_*}\epsilon^2 P\,dx/x^3\lesssim
 \int_0^{x_*}x/P\,dx+ I,\qquad I=\int_0^{x_*} x^3 (u')^2/P^3\,dx\le C.       \tag{8}
\]
For a proof replace \(P\) by \(P_0=\sqrt{u^2+x^3}\) in both integrals by comparability. The first is bounded by \(\int x^{-1/2}dx\). In the second use
\[
 (u/P_0)'=x^3u'/P_0^3-\tfrac32 x^2 u/P_0^3.
\]
Multiply by \(u'\), integrate by parts on any truncated interval and bound the boundary terms and \(\int|u''|\) by constants. The remaining term is at most \(\tfrac32\int x^2 v/P_0^2\le C\sqrt I\) in the replaced integral. This quadratic inequality is uniform in the truncation, including \(p=0\) and all small \(m/n\). This removes the possible logarithmic loss at the moving crossing.

For clarity, the Liouville iteration starts with \(F_1=K\), \(Y=\sqrt{F_j}Z\), \(d\psi=F_j\,ds_*\), \(Y_{\psi\psi}+(1+\delta_j)Y=0\). Then
\[
 \delta_1=\frac{3\dot K^2}{4K^4}-\frac{\ddot K}{2K^3},\quad
 g=1+\delta_j/2,\quad F_{j+1}=F_jg,\quad
 \delta_{j+1}g^2=-\delta_j^2/4-g_{\psi\psi}/(2g)+3g_\psi^2/(4g^2).
\]
For each fixed \(j\) and sufficiently large \(n\), \(F_j/K\asymp1\) and \(\partial_x^i\delta_j=O_{ij}((\epsilon/n)^{2j}\Lambda^i)\). Indeed derivatives of \(x^3/P\) and \(\epsilon\) cost \(\Lambda\) with the original factor retained, so the displayed recursion proves the assertion inductively. Equation (8) gives
\[
                    \int|\delta_j|\,d\psi\le C_j n^{1-2j}.           \tag{9}
\]
On every compact preceding interval the same estimate uses ellipticity and bounded coefficients. In a real phase basis \((Y\pm Y_\psi/i)/2\) the free transport is unitary and the error matrix has norm at most \(|\delta_j|\). Grönwall gives off-diagonal transfer \(O_j(n^{1-2j})\) uniformly over **all partial intervals**. At the constant past the basis is exact. For bounded \(n\), \(\ell\ge1\), just use \(F_1\) on the collar. Its integrated residual is bounded by (8) even without a smallness assumption. Compact earlier evolution in this bounded range has bounded transfer into this basis.

For \(\ell=0\) at large \(\omega\), \(K/\omega\) is positive with all \(x\) derivatives bounded on the collar. The proof with \(P\asymp1\) applies. For bounded \(\omega\) use the factored system of (5). Even as \(\omega\to0\), its norm from the event end is bounded and \(|\rho|\le1\). In the bank formula the differentiated mode has size \(O(\omega)\) and the matrix costs \(O((1+\coth X)/\omega)\). This bounds its differentiated density uniformly. Undifferentiated actual data on compact slabs already have the prescription of §1.

## 3. Scaled comparison data at the observation slice

At a late slice take \(\lambda_0=\sqrt{B(r_0)}\), \(\Omega_0=\Omega(r_0)\), and
\[
 \eta=\lambda_0(s_*-s_{*0}),\qquad y=\lambda_0 t,\qquad \psi=\phi-\Omega_0 t.
\]
At its center \(D=\lambda_0(\partial_\eta+\partial_y)/2\). On any fixed short \(\eta\) interval \(x/x_0=1+O(\sqrt{x_0})\) with uniform derivative bounds, from \(dr/d\eta=F/\lambda_0\). All derivatives of \(B/\lambda_0^2\), \(r\), and \((\Omega-\Omega_0)/\lambda_0\) are uniformly bounded and the first ratio stays bounded below. In particular the rotation difference divided by \(\lambda_0\) is in general order one. The metric in the scaled chart is uniformly nondegenerate. Its positive spatial squares are
\[
 \frac{A^2 B}{\Sigma}\left[(1-a\Omega_0\sin^2\theta)\frac{dy}{\lambda_0}
                -a\sin^2\theta\,d\psi\right]^2
 +\frac{\sin^2\theta}{\Sigma}A^2\left[d\psi-\frac{\Omega-\Omega_0}{\lambda_0}dy\right]^2
 +\Sigma d\theta^2 .
\]
Use regular polar charts at the axes. The time coefficient is \(-\Sigma B/\lambda_0^2\), with no time shift.

The rotation term must be retained. At the center,
\[
 \partial_\eta\big[(\Omega-\Omega_0)/\lambda_0\big]
   =-A(r_0)\Omega'(r_0)\longrightarrow 2a/A_- .
\]
The wrong-time Fourier estimate in §4 therefore uses the varying instantaneous frequency. The affine tangent uses the exact local angular velocity.

Make the §1 continuation with a **fixed smooth switch in scaled time** equal to the physical coefficients near zero, frozen at \(r_0,B(r_0)\) before a fixed negative time, \(\mu^2=1\) there. Interpolate \(r-r_0\) and \(B/\lambda_0^2-1\) with the same cutoff. This preserves all displayed bounds. Write \(\xi=(\omega-m\Omega_0)/\lambda_0\), \(N=1+|\xi|+\ell\). The canonical equation has squared frequency
\[
 \left(\xi-m\frac{\Omega-\Omega_0}{\lambda_0}\right)^2+
 \frac{B}{\lambda_0^2}(L+\mu^2)-H_{\eta\eta}/H .
\]
It is comparable to \(N^2\) at large \(N\), by the uniform spatial squares or the argument of §1 with \(|\omega|\le |\Omega_0|\ell+\lambda_0|\xi|\). For the latter, first take \(|\xi|\) larger than a fixed large multiple of \(\ell\), then take \(\lambda_0\) small in the complementary region. Fixed time derivatives are \(O_j(N^2)\). The gapped past is uniform even at bounded \(N\). The normalized comparison solution and its derivative are \(O(N^{-1/2}),O(N^{1/2})\) by compact energy estimates. The off-diagonal estimate in any fixed iterated basis at the center is \(O_j(N^{1-2j})\). The bases in §§2 and 3 there coincide after time and Wronskian rescaling, because only common jets enter. Note \(N\gtrsim 1+\ell+\omega\).

## 4. Uniform subtraction on the comparison family

Here are details justifying uniformity beyond the individual Hadamard property. Use a short timelike line at fixed spatial coordinates through the center, with the two differentiations of the covariance taken **before** restriction, using \(U=\partial_\eta+\partial_y\) in each slot. This split avoids a spherical heat trace for a frequency-dependent angular basis. The following Fourier argument applies in each of finitely many uniform charts.

1. With \(\eta\) future increasing the positive modes have phase \(-\int F_j\,d\eta\). At every finite order one may use the normalized comparison mode \(F_j^{-1/2}\exp(-i\int F_j)\) up to a constant phase. On the compact interval from the constant past its error in field and first derivative is \(O_j(N^{1-2j})\) **relative to the two energy scales** by (9) in scaled time. Any fixed additional derivatives cost at most fixed powers of \(N\) by the equation. Angular derivatives of normalized harmonics are bounded polynomially by elliptic estimates from the angular equation, uniformly since \(|a\omega|\lesssim N\). For a real smooth time cutoff supported in the common slab, the first-slot Fourier transform with kernel \(e^{i\tau\eta}\) and \(\tau<0\) has rapid decay in \(N+|\tau|\) by integration by parts in the phase, whose derivative has modulus at least \(cN+|\tau|\). All higher phase derivatives are \(O_j(N)\). For the error take sufficient order first and integrate by parts using the external oscillation when \(|\tau|>N\). The second slot has the opposite sign. Thus the localized double transform decays faster than any power on the wrong side of either time-frequency cone where that slot dominates the joint frequency. This follows after integration in \(\xi\) and summation since the mode count is polynomial. The argument works for each fixed number of derivatives, with uniform constants. For the ordinary Hadamard property on a slab, spatial localization gives the same wrong-time bounds when the time frequency is comparable to the joint frequency. Elliptic regularity for the wave equation excludes noncharacteristic nonzero slots. The commutator and the opposite ordering exclude one-zero pairs by comparison with a local Hadamard kernel.
2. On this timelike line the ordered local Hadamard parametrix has the same wrong-side rapid estimates uniformly. In a sufficiently short common convex chart \(\sigma=-(\eta-\eta')^2 c(\eta,\eta')\) with \(c\) smooth and uniformly positive. The differentiated expansion restricts to smooth coefficients times powers of \((\eta-\eta'-i0)^{-1}\) and the boundary-value logarithm \(\log[-(\eta-\eta'-i0)^2]\), including products with powers. The coefficients up to any fixed needed order are bounded in all required norms by the local transport equations and uniform metric jets. The one-dimensional boundary values have polynomial Fourier growth on the allowed half-line and rapid falloff on the other after localization. This follows from the pole transform by differentiation, and for the log by differentiating once. Integration by parts in the mean time controls the sum of the frequencies. One can truncate to any fixed sufficiently high order here.
3. For precision about finite truncation, the antisymmetric part of that parametrix differs from the canonical commutator by a uniformly \(C^s\) kernel for any prescribed finite \(s\) if sufficiently many transport terms are taken. Indeed the retarded and advanced local expansions have the direct cone term and the same tail polynomials times the causal step. Applying the operator leaves a smooth-coefficient multiple of \(\sigma^j\) on the cone interior with the step and zero outside, with \(j\) arbitrarily large. This follows by cancellation of the cone distributions and successive transport recursions. This residual has uniformly bounded derivatives to any specified lower order, also in the source slot. Solve it away by the retarded or advanced equation, cutting off outside the common causal neighborhood. Local energy estimates on the fixed slab, with enough spatial derivatives for Sobolev embedding, give the asserted uniform remainder in both variables. One can choose the slab around the split so that the relevant causal diamonds remain inside the chart by the uniform speed bounds. This argument also applies after the two differentiations. The parametrix convention is the ordered one with the same commutator as the scalar, then its real part for stress.
4. Subtract on the line. The difference is symmetric up to the uniformly controlled remainder in step 3. In the cone where the first slot dominates use step 1 and step 2 for negative first frequency, then interchange slots for positive first frequency. The complementary cone uses the other slot. With real identical cutoffs, taking \(s\) sufficiently large gives an integrable joint bound \(O((1+|\tau|+|\tau'|)^{-4})\) on **all** frequencies. Fourier inversion bounds the coincident derivative uniformly. Restriction is legitimate since nonzero null covectors cannot annihilate the timelike tangent. Smooth finite local prescription terms are uniformly bounded in these charts with a fixed physical length scale. The reference contribution to \(T(D,D)\) is therefore \(O(\lambda_0^2)\).

This argument uses the full four-dimensional parametrix. No independently chosen constant per harmonic has been subtracted.

Use the same real cutoff in both slots, equal to one near the split center. In the reflection of the frequency cones it is the ordered difference that is symmetric modulo the controlled commutator error. Taking its real part before the wrong-side estimates would lose the one-sided decay. Fold the real-field labels only after accounting for both signs of line momentum. At the center \(d\omega=\lambda_0 d\xi\) in each \(m\) sector and \((\omega,m)\mapsto(-\omega,-m)\) sends \(\xi\mapsto-\xi\).

## 5. Dominated coincidence and transverse limit

Compare at finite \(r_0\) first. In the scaled reference basis convert \(d\xi\) to \(d\omega\), equivalently divide a normalized mode by \(\sqrt{\lambda_0}\). The differentiated squared amplitude in \(d\omega\) is \(O(\lambda_0 N)\lesssim 1+\omega+\ell\), including the derivative of \(H^{-1}\). At large \(n\) the transfer from §1's past basis to this basis is a unitary phase plus off-diagonal error \(O_J(n^{-J})\) for every \(J\), up to a diagonal modulus \(1+O_J(n^{-J})\), by §§2–3. The difference from vacuum in the latter basis is thus bounded by a constant times the initial occupations, mixed covariance moduli, and \(C_J n^{-J}\). This follows by multiplying the two-by-two covariance by the transfer and its adjoint, using the determinant-one current. By (7) this controls every fixed polynomial weight, including the angular point factors. For bounded \(n,\ell\ge1\), \(K/\lambda_0\asymp|\xi|+\ell\) and the logarithmic frequency derivative in phase units is bounded by (8)'s pointwise scale. Hence the first basis and the scaled reference are related by a uniformly bounded transfer, including when \(N\) stays bounded. Here use the integrable finite-slice mass and a constant. For the low monopole use the direct differentiated bound of §2 on the actual state and §3 on the reference. These are integrable majorants independent of \(r_0\). They allow angular coincidence at every colatitude in the differentiated state difference. At each finite slice both kernels have the same commutator and the difference is smooth, so this coincidence evaluates the local observable.

For fixed labels off the thresholds, \(|\xi|\to\infty\). The comparison basis at the center tends to the \(|p|\) oscillator in radial time up to phase since \(K\to|p|\) and \(\dot K\to0\). Its vacuum density is \(|p|\), as follows by applying \(D\) to the two conjugate plane waves of variance \(1/(2|p|)\) each. The actual density tends to \(D_0\) by (2). The preceding domination and §4 give (4), absolute convergence and angular continuity. Smooth local curvature ambiguities vanish in this contraction in the limit. The metric-proportional trace term vanishes identically since \(D\) is exactly null. This proof supplies qualitative tail control with constants depending on the initial Hadamard data. It does not supply a numerical upper bound on the rotating tail.

## 6. The zero-frequency caveat

On the open strip let
\[
 h(r)=\int_2^r dt/\Delta(t).
\]
The stationary, axisymmetric, angle-independent field solves the wave equation by \((\Delta h')'=0\). Adding \(\gamma h(x)h(x')\), \(\gamma>0\), to the covariance preserves positivity, the commutator and local Hadamard form there. It leaves all strictly positive-frequency data unchanged. Yet \(Dh=1/(2A)\), so the limiting \(C\) is shifted by \(\gamma/(4A_-^2)\). It changes the outer data and is singular there. The complete prescription excludes it. Hadamard regularity on the open strip by itself cannot fix the coefficient. Likewise a packet limit at fixed nonzero separation cannot rule out a spike at coincidence. The comparison is made on each finite slice before taking the limit.
