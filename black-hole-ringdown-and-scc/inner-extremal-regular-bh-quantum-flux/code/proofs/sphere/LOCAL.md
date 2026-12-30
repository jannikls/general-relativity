# From the radiation spectrum to local point splitting

This is a written analysis of the transverse limit. Its PDE and distributional steps are independent of the Arb and Lean certificates. It uses the usual Hadamard propagation theorem, the ultrastatic ground-state theorem for a strictly positive spatial operator and the local Hadamard expansion. See [Sahlmann and Verch on the microlocal condition of Radzikowski](https://arxiv.org/abs/math-ph/0008029), [Gérard, Oulghazi and Wrochna](https://arxiv.org/abs/1602.00930) and [the Cauchy-surface formulation](https://arxiv.org/abs/2406.01498). The uniform estimates specific to the degenerating Killing scale are given below.

**Claim under the stationary state prescription.** On the open trapped strip take the characteristic Gaussian data of [SPECTRUM.md](SPECTRUM.md), with the canonical commutator and the ordinary four-dimensional local Hadamard prescription for a massless minimally coupled field. Then the late-slice comparison below gives
\[
 \lim_{r\downarrow1} \langle T_{vv}|_u\rangle_{\rm ren}= C_{\rm sp}.
 \tag{L1}
\]
We use the centered Gaussian with exactly the indicated continuous mode covariance, with no additional distribution supported at zero Killing frequency. This qualification matters on the open strip. For example \(h(r)=\int_2^r dt/(t^2 f(t))\) solves the monopole equation. Adding \(\gamma h\otimes h\), \(\gamma>0\), as a covariance of the physical angle-independent field preserves local Hadamard form, positivity and the commutator there. It changes \(T_{vv}|_u\) by \(\gamma/(4r^4)\). Such an addition changes the prescribed state and is singular at the outer horizon.

The proof requires the full matched outer pairing. It makes no assumption of Hadamard extension across the cubic end. There are two separate limits to check. The difference with a reference must be summable **before** the transverse limit. The renormalized reference itself must have vanishing \(vv\) limit. Merely observing that fixed harmonic counterterms vanish proves neither statement.

## 1. A moving family of legitimate local references

At a late slice \(s=s_0\) put \(A=\sqrt{-f(r_0)}\), where \(r_0=r(s_0)\), and introduce
\[
 \eta=A(s-s_0),\quad y=A t,\qquad
 g=b^2(-d\eta^2+dy^2)+r^2d\Omega^2,\qquad b=\sqrt{-f}/A .
\]
On every fixed bounded \(\eta\) interval as \(x_0=r_0-1\downarrow0\), \(b\to1,\ r\to1\) in all fixed \(C^j\) norms. Indeed \((r-1)/x_0\) has derivative \(O(x_0^{1/2})\) times a smooth function of that ratio and \(x_0\), with initial value 1. In particular
\[
 \partial_v|_u=(A/2)(\partial_\eta+\partial_y).
\]
Make an auxiliary globally hyperbolic metric equal to this metric near \(|\eta|\le1\) by interpolating \(b,r\) to \(1,1\) outside \(|\eta|\le2\) with a fixed smooth cutoff. Use one fixed smooth switch \(\mu^2(\eta)\) for the entire family, equal to one for \(\eta\le-2\) and zero for \(\eta\ge-1\). This gives uniform derivative bounds and a fixed preparation interval in scaled time. The past ground state is gapped even at \(\ell=\xi=0\). Propagate it to the common neighborhood. This defines a Hadamard comparison \(\mathcal H_{s_0}\) on the actual local equation. The mass switch is only a way to prepare data. There is no change in the field equation or renormalization scale on the comparison region.

The canonical modes of \(r\Phi\), with \(\xi\) Fourier dual to \(y\), satisfy
\[
 z_{\eta\eta}+\left[\xi^2+b^2\lambda/r^2+b^2\mu^2-r_{\eta\eta}/r\right]z=0.
 \tag{L2}
\]
Use Wronskian normalization \(z=e^{-i\Omega\eta}/\sqrt\Omega\) in the past, \(\Omega=\sqrt{1+\xi^2+\lambda}\), and Fourier factor \(1/\sqrt{4\pi}\). At the slice \(\xi=\omega/A\) in modulus. The \(s\)-normalized mode equals the \(\eta\)-normalized mode divided by \(\sqrt A\), since \(d\omega=A\,d|\xi|\). This conversion matters to the spectral measure.

## 2. Arbitrary-order comparison of the oscillator bases

Here are details justifying the use of arbitrarily many orders in an **analytic estimate**. The numerical size bound uses only the first two bases. Given a phase frequency \(F\) with residual \(\delta\) as in the spectrum proof, replace \(F\) by \(F g\), \(g=1+\delta/2\). The new residual satisfies
\[
 \delta_{\rm new}g^2=-\delta^2/4-g_{\psi\psi}/(2g)+3g_\psi^2/(4g^2),
 \qquad \partial_\psi=F^{-1}\partial_s .                            \tag{L3}
\]
Use the analogous equation in \(\eta\). At each fixed iteration the factors \(g\) are near one for sufficiently large frequency parameter. No convergence of the formal infinite iteration is used.

* On the arc all radial derivatives of \(P\) are bounded and \(P\) stays away from zero by compactness and the cell checks. Each phase derivative costs \(O(n^{-1})\) on smooth bounded symbol coefficients. With the \(j\)-th residual starting at \(j=1\) for \(F=k\), (L3) gives \(O(n^{-2j})\) with all fixed radial derivatives and integrated error \(O(n^{1-2j})\). The additional phase cost is \(O(n^{-1})\) on any subarc. The initial bound on \(G\) is \(O(n^{-1/2})\) by the same barrier calculation. The two-ended argument (7) thus gives \(G=O_j(n^{1-2j})\) at \(r=3\), absorbing the exponentially attenuated initial value. Equation (5) makes \(n_T\tau\) rapidly decreasing as well.
* On \(1<r\le3\) put \(x=r-1,\ P=(\omega/n)^2+x^3 q,\ q>c_*>0\) with all \(x\partial_x\) derivatives bounded. This follows from the real low cell check and smoothness. The ratio \(x^3 q/P\) and its Euler derivatives are bounded, by differentiation of the quotient. In particular \(x\partial_x\log P\) and its Euler derivatives are bounded. The phase derivative is \(O(\sqrt x/n)\,x\partial_x\) with the same bounds on the coefficient's Euler derivatives. The first residual is \(O(x/n^2)\), and (L3) gives \(O_j(x^j/n^{2j})\) including any fixed number of Euler derivatives. To integrate one must keep a frequency factor. For \(j=1\) use the already proved \(E_1/n\) estimate. For \(j\ge2\) use \(|d\psi|\le C_j n\,dx/x^3\) away from zero and retain \(\sqrt P\) near zero. In fact the first residual has the stronger bound \(O(x^4/(n^2P))\) with the same Euler stability, since \(f\partial_r/\sqrt P=O(x^2/\sqrt P)x\partial_x\). The iterates have bounds \(O_j((x^4/(n^2P))^j)\). Multiplying by \(n\sqrt P\,dx/x^3\) gives \(O_j(n^{1-2j} x^{j-3/2})\,dx\), integrable down to zero. This proves uniform smallness on every partial real segment, also when \(\omega/n\) tends to zero.
* In the high region \(m=40\omega\), \(P\ge1/1600\), with uniformly bounded derivatives. Each phase derivative has a factor \(f/m\). The residuals are \(O_j(|f|m^{-2j})\) with the factor \(f\) removable leaving uniformly smooth bounded symbols after rescaling. This follows directly by differentiating (L3) and cancels \(1/f\) in the integral. The initial bad amplitude is exponentially small by (2). For \(\ell=0,\ \omega\) large use \(m=40\omega,\ P=1/1600-ff'/(r m^2)\), bounded below for sufficiently large \(m\). The same proof applies.
* For (L2) on a bounded collar, take the square root of the actual bracket as initial frequency when \(\Omega\) is sufficiently large. It is comparable to \(\Omega\) and has derivatives \(O_j(\Omega)\) uniformly over the family. Formula (L3) gives integrated residual \(O_j(\Omega^{1-2j})\) from the constant past to the slice. At the common slice all iterated bases agree under the constant time rescaling since the coefficients agree on a neighborhood. In particular \(\Omega\gtrsim 1+\ell+\omega\) there. No high-frequency starting basis is needed in the compact set of bounded \(\Omega\). Uniform bounds for data and inverse transfer there follow from the finite-interval ODE and its Wronskian.

Thus for any \(D>0\), at sufficiently large \(1+\ell+\omega\) the occupations and anomalous covariance of the actual state relative to the reference oscillators are bounded by
\[
 C_D(1+\ell+\omega)^{-D}.                                             \tag{L4}
\]
Indeed use the current identity (3), the difference \(n_T\tau\), the covariance inequality after (2), and the change to reference oscillators whose off-diagonal entry is \(O_j(\Omega^{1-2j})\). For clarity, set \(P_0=1+\ell+\omega\). If the two occupations and the modulus of the pairing in the iterated basis are bounded by \(M\), a unit-current change with off-diagonal modulus \(b_0\le1\) bounds each new occupation by \(2M+2b_0^2(1+M)+2\sqrt{2}b_0 M\). The new pairing is bounded by the square root of the product of one new occupation and one plus the other. Start with decay of order \(2D\) or better by taking \(j\) sufficiently large and use \(\Omega\gtrsim P_0\) to get (L4). Bounds in the ultraviolet need only hold above a single \(P_0\) threshold for each chosen \(D\).

At fixed degree \(\ell\ge1\) and arbitrarily small \(\omega\), (5)–(7) instead give a uniform bound in the first or second real basis on all \(1<r\le3\). The physical local \(k\) is comparable to \(\omega+A n\) on late slices. When \(\Omega\) is large and \(n\) bounded, the reference first-basis comparison at that slice follows from the last bullet alone. For bounded \(\Omega\) and \(\ell\ge1\), \(k/A\) is bounded above and separated from zero. These observations cover the full infrared corner without demanding estimates on \(B\) and \(\rho\) separately there.

## 3. Coincidence of the state difference and its transverse limit

For the null component, the difference of two Hadamard prescriptions on the same local operator is the coincident mixed derivative of the covariance difference. The metric-proportional terms vanish. Split at equal \(\eta\) along \(y\), using \(\partial_v|_u\) in both slots and the canonical radial correction \(-f/(2r)\). In a reference mode, each of the differentiated squared amplitudes in \(d\omega\) measure is bounded by \(C(\omega+A(1+\ell))\). In fact (L2) and the finite-interval comparison give \(|z|\le C/\sqrt\Omega,\ |z_\eta|\le C\sqrt\Omega\), with the estimate on bounded \(\Omega\) obtained separately. Multiplying by \(A\) after differentiation and conversion of measure proves the bound. Mixed products obey the same bound. The addition theorem bounds the angular multiplier by \((2\ell+1)/(4\pi)\). Therefore (L4), for example with \(D=7\), gives an integrable majorant independent of \(s_0\), including multiplicity. On fixed compact interior neighborhoods one can use any \(D\) and differentiate more times. Evolution through such a compact interval costs at most polynomial factors since the frequency squared is uniformly elliptic in \((\xi,\sqrt\lambda)\) at high frequency and its relative variation is bounded. This also establishes smoothness of the ultraviolet state difference on the strip.

For the bounded-frequency monopole, the exact monopole factorization gives a uniform bound on the actual differentiated density \(C\omega(1+2N_s)\), with \(N_s\le C(1+n_T)\). The reference density is bounded separately. For completeness, on any fixed interior compact set the unsquared field has no extra infrared distributional obstruction in the prescribed state. The exterior outgoing infinity Jost function for \(\ell=0\) has a continuous zero-frequency limit on compact sets by the finite first moment at infinity. Up to normalization this limit is \(r\int_r^\infty dt/(t^2 f(t))\), independent of the regular event mode \(r/b\). Matching to the horizon Jost pair analytic near zero at fixed radius gives \(t_e=O(\omega)\) and \(1+\rho=O(\omega)\) by the nonzero limiting Wronskian and the coincidence of the two event modes at zero. Thus the squeezed combinations of the two event modes vanish to order \(\omega\) before division by \(\sqrt{\omega\sinh X}\). The vacuum infinity contribution is also locally integrable. For fixed \(\ell\ge1\) the barrier and arc argument already bound both occupations in a nonsingular local basis. Finite evolution preserves these local infrared properties.

At fixed \(\ell,\omega>0\) the reference tends, up to phase, to the plane-wave splitting in \(s\). Indeed \(\Omega\to\infty\), \(k\to\omega\) and \(\dot k\to0\). For the actual covariance use the Jost limits of (1). The derivative kills the opposite plane wave and the common vacuum term cancels. The remaining integrand is exactly (4). Dominated convergence proves
\[
 \lim_{s_0\to\infty}
 \big(\langle T_{vv}\rangle-\langle T_{vv}\rangle_{\mathcal H_{s_0}}\big)
 =\sum_\ell a_\ell .
 \tag{L5}
\]
This is a difference at finite radius followed by a limit. The use of all orders above is essential for the estimate of the mixed covariance, which can be linear in a reflected amplitude.

## 4. Why the comparison tensor contributes zero

Hadamard regularity separately at every \(s_0\) would give no uniform bound. Here is a direct check for this particular family, in the scaled coordinates. Set \(D_+=\partial_\eta+\partial_y\), \(W=r_\eta/r\), and split at \(y-y'=h\ne0\) with the same angle and time. The bare mixed \(D_+\) derivative in the reference has spectral factor \(|z_\eta+(i\xi-W)z|^2\), up to the bounded area and normalization factors. For an iterated real oscillator of frequency \(F\) at the slice its even part is
\[
 \frac{\xi^2+F^2+(W+F_\eta/(2F))^2}{F}.                             \tag{L6}
\]
The odd cross term is fixed by the Wronskian and drops out of the symmetric split. The error in (L6) is \(O_j(\Omega^{2-2j})\) by the reference comparison. Take \(j\ge4\).

Write \(D_0=1+\xi^2+\lambda/r_0^2\). Up to a uniform \(O(\Omega^{-5})\), (L6) is a finite linear combination with uniformly bounded coefficients of
\[
 \xi^{2i}\lambda^k D_0^{-\nu},\qquad i,k\ge0,\quad \nu>0
 \ \text{half-integral}.                                             \tag{L7}
\]
To see this, start with the actual bracket of (L2), equal at the slice to \(D_0\) plus a bounded scalar. Its time derivatives are affine in \(\lambda\) with bounded coefficients. Differentiate the finite formulas (L3) before evaluation, then binomial-expand in the bounded scalar divided by \(D_0\) and in the corrections of orders \(-2,-4,\ldots\). Retain degrees \(1,-1,-3\) with \(\xi\) of order one and \(\lambda\) of order two. Discarded terms have order at most \(-5\) uniformly because every expanded ratio is \(O(\Omega^{-2})\) or smaller with bounded symbol numerators after division. Positive powers of \(D_0\) can be moved into the polynomial numerator. Extending the finite expressions to bounded \(\Omega\) costs a uniformly integrable term since \(D_0\ge1\).

For (L7) use the gamma integral for \(D_0^{-\nu}\). Apart from constants its split transform is
\[
 \int_0^\infty t^{\nu-1}e^{-t}
 (-\partial_h^2)^i\!\left[\sqrt{\pi/t}\,e^{-h^2/(4t)}\right]
 (-r_0^2\partial_t)^k\sum_{\ell\ge0}(2\ell+1)e^{-t\lambda/r_0^2}\,dt .
\]
First smear in the line coordinate and **both angular slots** of the spatial kernel, using the sphere heat kernel before taking its diagonal. For \(|h|\) bounded away from zero the Gaussian controls all small-time powers uniformly, even after angular differentiation. One can then set the angles equal to obtain the displayed expression. Terms supported at the coincident point do not enter a spacelike split at \(h\ne0\). At \(t\ge1\) it and its finite part are uniformly bounded. Below 1 the round-sphere heat trace has its usual expansion in integer powers starting at \(r_0^2/t\), differentiable termwise with remainders to arbitrary fixed order. Uniformity follows immediately by rescaling the unit sphere. Equivalently Euler–Maclaurin on \((2z+1)e^{-t z(z+1)/r_0^2}\) gives these powers, with the integrated order-\(2m\) remainder bounded by \(O(t^{m-1-k})\) after \(k\) time derivatives by scaling \(z+1/2\) by \(\sqrt t\). Take enough terms for the remainder to be integrable even after the displayed derivatives. Expand \(e^{-t}\) likewise. The finitely many remaining transforms are constants times \(h^{2d}\int_0^1 t^\alpha e^{-h^2/(4t)}dt\). Substitution \(z=h^2/(4t)\) gives a power and log expansion whose constant term is bounded uniformly. Thus the bare reference has a bounded **finite part in the scaled split**, including the summed angular ultraviolet terms.

Use the same split in the four-dimensional local parametrix with a fixed physical length scale. The Hadamard form is proportional to \(U_H/\sigma+V_H\log|\sigma/\ell_H^2|\) for the spacelike split. The required jets of the world function and transport coefficients are bounded by smooth dependence on a finite metric jet, the uniform nondegeneracy of the scaled chart and the common normal neighborhood. Here \(\sigma=h^2/2+O(h^3)\). After the two derivatives its finite part is bounded too. The singular powers and logs cancel by the Hadamard property for **each** reference. This argument bounds the finite terms without assigning a separate subtraction constant to each harmonic. Any finite local curvature terms have bounded scaled components. Consequently
\[
 \langle T_{vv}\rangle_{\mathcal H_{s_0}}
    = A^2\,\langle T_{++}\rangle_{\mathcal H_{s_0}}/4=O(A^2)\to0 .
\]
Together with (L5) this gives (L1). In particular no additional plateau can be subtracted from (4). A simple inner zero fails the uniform low-region adiabatic estimate and the particular collar limit used here. The proof gives no zero-temperature rule for a simple RN horizon.

## 5. Ward test at fixed prescription

Assume outer regularity. For a conserved stationary spherical tensor set \(P=T^\theta{}_\theta,\ \Theta=T^\mu{}_\mu,\ L=r^2(T_{uu}-T_{vv})\). Then
\[
 (r^2(T_{uu}+T_{vv}))'=r^2 f [P'-\Theta'/2+(4P-\Theta)/r].
\]
The limiting other occupation in (2) gives \(L=\sum(2\ell+1)\int\omega n_T\tau\,d\omega/(8\pi^2)\), finite by (5), the Boltzmann factor and \(\tau\le1\). On the outer future horizon take \(T_{uu}(4)=0\). Thus the oriented improper integral from 4 to 1 exists by its primitive and satisfies
\[
 I-2L=2a^2 C_{\rm sp}>0 .
\]
This evaluates the **joint difference** via boundary fluxes. No integration by parts of possibly singular \(P,\Theta\) and no trace-anomaly replacement has been made. There is no independent numerical pressure/trace quadrature here. A failure of the local comparison would also remove this determination of the Ward integral.
