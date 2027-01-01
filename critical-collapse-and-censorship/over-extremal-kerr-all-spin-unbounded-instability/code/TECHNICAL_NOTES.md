# Separated Teukolsky modes in over-extremal Kerr and the extremal interior

Units are \(M=1\). Use \(e^{-i\omega t+im\phi}\), nonnegative integer spin weight \(s=0,1,2\), \(x=r-1,\ d=a^2-1=\epsilon^2,\ \Delta=x^2+d,\ q=r^2+a^2,\ K=q\omega-am\). The separation convention is \(E(0)=\ell(\ell+1)\). A growing mode has \(\Im\omega>0\), regular angular endpoints and the recessive radial solution at each end. The domain crosses the disk at \(r=0\) in the separated equations. No extra condition at the curvature singularity is imposed.

## Scope of the results

| Claim | Conclusion |
|---|---|
| Unbounded axisymmetric growth at each allowed fixed harmonic | Follows from the estimates below. This includes the extremal inner region. |
| Reality and algebraic simplicity on the imaginary axis | Established for \(m=0\). The endpoint domain and control of the analytic labels matter. |
| Wall stabilization impossible for negative cuts | Established for Dirichlet and real Robin coefficients continuous on some final half-line of positive \(k\). An unrestricted “any real boundary condition” is false at fixed harmonic. |
| Exact birth spins and count | Established for the static two-ended problem and the count of crossed thresholds. A count of surviving growing poles requires additional global analysis. |
| Numerical benchmarks | Local existence and uniqueness in the certified polydisks. Spin and excess parameters are distinguished below. |
| Six box counts | Reproduced for the exact extremal interior by a mixed-precision argument principle and angular tail exclusion. |
| Throat ceiling \(0.0974\sqrt{a-1}\) | **Fails.** Eight counterexamples below the real band edge. |
| Post-birth law | Independent formal derivation and 26 two-sided inclusions. A uniform remainder theorem is missing. |
| Unbounded growth for \(m\ne0,\ s=1,2\) | **Open here.** No inference from the self-adjoint axisymmetric proof or from finite boxes. |

## A counterexample at the throat

For \(s=\ell=m=2,\ \epsilon=10^{-3}\), hence \(a=\sqrt{1+10^{-6}}\), the simultaneous angular and radial zero is enclosed near

\[
 \omega=0.9991611511757727820862681108
       +0.00009582726781600152133164736918\,i .
\]

Its scaled growth is \(0.13552023873057058\ldots\). Even the lower test \(0.113\) exceeds the proposed ceiling. The 256- and 512-bit runs match the two solutions at different radii. All eight zeros have \(0.8<(1-\Re\omega)/\epsilon<2.2\). The examples lie in the band-edge scaling region. The label “throat” here describes that frequency regime. These tests do not trace a pole all the way from a particular static threshold.

| ε | Re ω | Im ω / √(a−1) |
|---:|---:|---:|
| 0.001 | 0.999161151176 | 0.135520239 |
| 0.001 | 0.998509264151 | 0.120317085 |
| 0.001 | 0.997908041337 | 0.113571816 |
| 0.000216 | 0.999819430514 | 0.135450931 |
| 0.0000467 | 0.999960986666 | 0.135412872 |
| 0.0000101 | 0.999991561540 | 0.135392793 |
| 0.00000218 | 0.999998180128 | 0.135412017 |
| 0.000000471 | 0.999999606905 | 0.135417978 |

The comparison coefficient comes from an approximate maximum obtained by matching scattering data inside the band and then approaching the edge. Taking the edge together with \(\epsilon\to0\) at detuning of order \(\epsilon\) needs a uniform calculation. Exchanging these limits has no justification there. Even substituting the independently bracketed real angular value \(E(1)=2.54369037569209\ldots\) into the stated edge model gives \(r=2.050928966178\ldots\) and a central coefficient 0.09744694024. Its two modulation extrema are about 0.09744661004 and 0.09744727044. Neither is a bound for the simultaneous limit. These eight finite tests disprove a uniform bound encompassing them. They do not prove a limsup or give an asymptotically sharp replacement.

## Regular angular domain

Set \(u=\cos\theta,\ p=1-u^2,\ \gamma=ak\). For \(m=0\) take the regular realization of
\[
 H_s=-\partial_u p\partial_u+s^2/p+\gamma^2u^2+2i\gamma s u .
\]
It is a bounded analytic perturbation of a self-adjoint compact-resolvent operator. For \(s\ge1\) the endpoints are limit point. For \(s=0\) impose regularity, excluding the logarithm. Conjugation by \(p^{s/2}\) gives the polynomial-coefficient expression used in exact.py. With \(t=i\gamma\), the spin flip on the stripped function is
\[
 f\longmapsto(\partial_u+t)^{2s}(p^s f).
\]
Its intertwining with the two operators of opposite spin follows by the product rule and is verified as a differential identity over characteristic zero. It carries regular solutions to regular functions. Regular here gives a smooth factor times \(p^{s/2}\) by Frobenius theory. The same holds for a putative generalized eigenvector by differentiating a regular local solution with respect to the spectral parameter and excluding the singular homogeneous solution.

For \(L_n=\partial_\theta+n\cot\theta-i\gamma\sin\theta\), integration in the sine measure gives \(L_n^*=-L_{1-n}\) formally. Every successive ladder step on a regular function of spin \(n\) produces a regular function of spin \(n-1\). One sees this by differentiating the power of sine, with cancellation of the leading term when \(n\le0\). Thus the integration by parts boundary factors vanish, including at the intermediate spin zero. This argument only needs the smooth vectors just identified. It avoids claiming equality of arbitrary unbounded operator domains.

Write \(T=L_1\cdots L_s\). The signed flip has quadratic pairing \(\langle Tf,Tg\rangle\) on these vectors. A kernel vector would have the form \(e^{-tu}p^{-s/2}P(u)\) with degree below \(s\), whereas regularity forces \(p^s\mid P\). The pairing is positive definite. The intertwining therefore forces reality and rules out a Jordan chain by pairing \((H_s-E)w=S\) with \(S\). Geometric multiplicity is one by the endpoint Wronskian. Reflection and conjugation alone would allow conjugate pairs.

On a compact \(\gamma\)-interval, high unperturbed eigenvalues are isolated by gaps exceeding twice the uniform perturbation norm. Resolvent homotopy on the separating circles fixes their ranks. This prevents a finite-parameter loss of an ordered label at infinity. Local analytic perturbation and simplicity then give global ordered real branches.

### A direct large-γ estimate

For the real part \(H_R\), IMS-localize at width \(\gamma^{-1/4}\) around the equator. Take squared cutoffs summing to one, with the inner support within twice that width. The error is \(O(\sqrt\gamma)\). Outside, the potential is at least \(\gamma^{3/2}\). Inside, \(p\ge1-4/\sqrt\gamma\), so comparison with the full-line harmonic oscillator after extension of the cutoff gives a lower bound \((2j+1)\gamma-O_j(\sqrt\gamma)\). For this min–max bound take the inner cutoff image orthogonal to the first \(j\) oscillator states, imposing at most \(j\) linear constraints. Cut off the first \(j+1\) oscillator states for the upper bound. The Gaussian tails are exponentially small on this scale and the spin potential is bounded there.

The real spectrum of \(H_R\) now controls the complex perturbation. Since \(\|\gamma u(H_R+1)^{-1/2}\|\le1\), the relevant norm on a contour is bounded by \(2s\sup_e\sqrt{e+1}/|e-z|\). On circles of radius \(\gamma\) at the first oscillator centers it tends to zero. On radius \(C_j\sqrt\gamma\) it is below one for sufficiently large fixed \(C_j\). Split the supremum at a large multiple of \(\gamma\) and use the next real level for the high-index part. Homotopy preserves each rank. Reality, positivity of the real part and the large circles locate the ordered branches. This establishes
\(E_{s+j}=(2j+1)\gamma+O_j(\sqrt\gamma)\).
An \(O(1)\) harmonic remainder for \(H_R\) is unnecessary.

## Radial crossing and the wall

With \(R=\Delta^{-s/2}U\) the radial potential in the equation \(-(\Delta U')'+Q U=0\) is
\[
 Q=-(K-isx)^2/\Delta -4is\omega r+E-s^2+a^2\omega^2-2am\omega .
\]
At \(m=0,\ \omega=ik\) subtract \(E\) and set \(P=a^2\Delta-q^2=-r(r^3+a^2r+2a^2)\), \(h=2r-xq/\Delta\). The potential becomes
\[
 V=-k^2P/\Delta+2skh-s^2d/\Delta.
\]
At fixed \(k>0\) the real form has compact resolvent. On compact \(k\)-intervals in the positive axis the common form domain controls the weighted derivative and \(rU\), up to a uniform additive constant. Local compact embedding and tail confinement suffice. At the extremal inner endpoint include \(U/(1-r)\) as well, since the quadratic term diverges there. The recessive endpoints give simple eigenvalues by the Wronskian. The form estimates imply continuity by min–max.

The cubic is strictly increasing with negative root \(r_n\), and \(P>0\) between this root and zero. In fact \((-1,0)\) works for every \(a\ge1\). Any fixed \(n+1\) independent smooth test functions supported inside a compact subinterval give \(\alpha_n(k)\le-ck^2+C_n k+D_n\) by norm equivalence on their span. Add the real angular branch, which grows only linearly. For **any** starting \(K>0\), sufficiently high radial levels have positive sum at \(K\). Each such level crosses zero beyond \(K\). This already proves unboundedness and is the shortest way to avoid the small-frequency issue.

### Repair to the all-level argument

An outer remainder \(O(k^2|r|+k+1/R)\) is not uniformly small on an unbounded end. The desired lower bound does hold. Complete the square exactly,
\[
 V=(k q/\sqrt\Delta+s h\sqrt\Delta/q)^2
    -s^2\{1+4r(a^2-r^2)/q^2\}-a^2 k^2 .
\]
The braces approach one uniformly at either infinity for fixed \(a\). On a fixed compact set and \(a>1\), the original expression tends uniformly to \(-s^2d/\Delta\ge-s^2\). At \(a=1,r<1\), the braces tend to one at the other endpoint \(r=1\) as well. Choose the end neighborhoods first and then take \(k\) small. Thus \(\liminf_{k\downarrow0}\inf V\ge-s^2\), leaving at least \(s\) after adding the angular limit for \(s>0\).

For the scalar case use the ground-state transform with \(\Delta^{-1/4}\), which gives the lower weight \(1/4+d/(4\Delta)\). The remaining potential is at least \(-a^2 k^2\). This also treats the inner extremal half-line. The common positive small-frequency range, plus uniform confinement away from zero, pushes any sequence of chosen crossings indexed by \(n\) to infinity. Distinct indices cannot share a frequency for the same angular branch. No downward-only crossing assertion follows for \(s=1,2\).

The scalar energy identity \(\omega^2G=D>0\) with real \(G\) forces pure imaginary frequency in the growing half-plane. With \(\kappa=k^2\), the derivative of the sum at each zero equals \(G=-D/\kappa<0\) in unit normalization. Simplicity and form differentiability justify Hellmann–Feynman there. Hence exactly one crossing per pair. This does not give a rigorous joint Weyl remainder. The WKB spin integral does cancel since \(qP'/2-Pq'=-a^2h\Delta\), so \(h/\sqrt P=-\partial_r\arctan(\sqrt P/q)\). The endpoint singularities are integrable. This cancellation alone proves no quantization rule.

### What the wall statement covers

At \(c=r_{\rm cut}<0\) on the retained right side the Robin form has **plus** \(\beta(k)|U(c)|^2\) for \(\Delta U'(c)=\beta U(c)\). The local trace inequality is infinitesimally form bounded because \(\Delta(c)>0\). Finite continuous real \(\beta\) is locally bounded. The common-form argument applies, and the negative test span can be placed inside \((\max(c,-1),0)\) with zero trace. No global growth bound on \(\beta\) is needed. The starting-\(K\) argument applies even if \(\beta\) is only continuous past its last pole. At extremality the right end here is \(1^-\), not positive infinity.

For \(m=0,\ \omega=ik\), the model impedance \(\Delta U'=i\eta K U\) with real constant \(\eta\) and model absorber \(\Delta U'=-i(K-isx)U\) give real coefficients \(-\eta kq\) and \(kq-sx\). The surface condition in [Pani et al., Eqs. (9)–(10)](https://arxiv.org/pdf/1006.1863) instead uses a local square root of the wave potential acting on \(Y=\sqrt q\,U\). Coverage requires checking the effective Robin coefficient. For the indicated partner Dirichlet model the reduced derivative coefficient at spin one is \(-2kq\Delta\). At spin two its cubic part is \(-4q\Delta(2q^2-a^2\Delta)k^3\). This follows by reducing the principal powers of the derivative via \(R''\sim k^2(q^2-a^2\Delta)R/\Delta^2\) in \(\Delta^s(\partial_r-kq/\Delta)^{2s}\Delta^s\). The remaining coefficient terms are lower order because \(E=O(k)\). The cubic factor has positive parenthesis \(a^4+3a^2r^2+2a^2r+2r^4\). Eventual nonvanishing suffices. Polynomial dependence on \(k,E(k)\) alone would not prove finiteness of all poles. The independent rational row reduction in identities.py verifies the full two spin flips by intertwining their first-order systems and checks the coefficients. The model names do not verify a material boundary law or a reconstructed metric condition.

For an unrestricted frequency-dependent real projective wall, take the right recessive trace \(v=(U,\Delta U')\ne0\) at the cut for one fixed harmonic. Requiring the unknown trace to be orthogonal to \(v\) excludes that mode at every \(k\). Even a discontinuous finite real Robin law can do this by taking the recessive logarithmic derivative plus one when defined, and zero otherwise. These examples only address the imaginary-axis mechanism for a chosen harmonic. For fixed real \(\beta\) and \(c\ge0\), the nonnegative quadratic coefficient away from zero and \(h(0)=1\) prevent the same high-\(k\) mechanism. The trace term costs a fixed lower bound. Stability in other sectors does not follow.

### Physical scope

A separated solution smooth across the disk away from the ring does not settle the ring boundary problem. The complex-frequency pencil has one recessive direction at each end. Deficiency indices refer to a specified symmetric operator, so we use them only for a self-adjoint reduction. Growth of separated modes rules out bounded fixed-time evolution on a common normed data space containing these modes and evolving them as stated. A global Hadamard theorem needs that data space, constraints, a time foliation and, for fields, reconstruction. Closed timelike curves matter. No nonlinear conclusion is certified here.

## Static thresholds, their count, and what is missing dynamically

At zero frequency choose \(z=-ix/\epsilon,\ \nu=ma/\epsilon\) with \(m>0,\ \ell\ge\max(m,s)\). The equation is
\[
 [(1-z^2)U']'+\left[L-\frac{\nu^2+s^2-2\nu sz}{1-z^2}\right]U=0,\qquad L=\ell(\ell+1).
\]
The recessive germ at infinity is single valued, \(z^{-\ell-1}\) times a convergent series in \(1/z\). The indicial difference being integral presents no obstacle for this larger Frobenius exponent in \(1/z\). Recessiveness at both ends means its line is preserved by continuation along the imaginary axis closed on a large semicircle on either side. These are individual generators around \(1,-1\). At resonance, a monodromy eigenline still has a log-free local solution, since a logarithm would add an independent local vector. Take the actual leading exponents \(\rho_\pm=\pm_{\rm choice}(\nu\mp s)/2\). Removing both powers leaves a single-valued entire function of polynomial growth, hence a polynomial of degree \(n\ge0\). The exponent sum must equal \(-\ell-1-n\). Among \(\pm s,\pm\nu\) only \(-\nu\) qualifies.

Conversely, put \(N=\ell+1+n\), \(W=(1-z)^{s-N}(1+z)^{-s-N}\), \(U=W^{1/2}P_n\) using continuous powers on the integration path. Then
\[
 (1-z^2)P''+2[(N-1)z-s]P'+[L-N(N-1)]P=0.
\]
At monomial degree \(k\) the diagonal coefficient is \(-(n-k)(N+\ell-k)\). Downward substitution from a monic leading term therefore never divides by zero. This supplies a two-ended decaying solution and proves necessity and sufficiency. It also handles integer resonances where a named polynomial with a particular normalization might vanish.

For \(a>1\) solving \(\nu=N\) gives \(a_N=N/\sqrt{N^2-m^2}\). The sequence decreases to one. The admissible harmonic range must be shared to compare spins, so at \(m=1\) the first gravitational threshold is \(3/\sqrt8\) whereas the first scalar and Maxwell thresholds are \(2/\sqrt3\). Use \(|m|\) for the reflected sector. At \(m=0\) this birth construction does not apply.

The strict count is \(C=\max(0,\lceil\nu\rceil-\ell-1)\). A pole at zero is excluded. For \(D=a-1>0\) and \(\nu\ge\ell+1\),
\[
 m-(\ell+1)\sqrt{2D}< C\sqrt{2D}<m(1+D).
\]
Indeed \(\nu\sqrt{2D}=m(1+D)/\sqrt{1+D/2}\). This proves \(C\sim m/\sqrt{2D}\) at fixed labels. The inequality is formalized in scaled_tower. The step from threshold count to surviving upper-half-plane modes needs control of continuation, collisions, other static events and escape to infinity.

For real nonzero frequencies the scalar outgoing flux has opposite signs at the two ends. For spins one and two the real-frequency spin flip also yields a conserved pairing. In the \(U\) variable the conjugate of the opposite spin solves the same equation, so take their weighted Wronskian. In the conversion \(\Delta^s(\partial_r+iK/\Delta)^{2s}\Delta^s R_s\) the outgoing positive-end amplitude acquires the leading factor \((2i\omega)^{2s}\). At the negative end use the reverse conversion and the nonzero positive radial composition constant, giving its positive multiple divided by \((-2i\omega)^{2s}\) in consistent normalization. The two real factors have the same sign, while the traveling directions are opposite. The real-phase logarithmic powers cancel in the pairing. Thus a purely outgoing solution would have both amplitudes zero. [Casals and Teixeira da Costa, Lemma 3.5](https://arxiv.org/pdf/2102.06734) assumes \(|a|\le M\). To extend the input, use their Lemma 2.11 for the strictly positive angular constants \(B_s\) at real \(a\omega\), and their Lemma 3.3, Eq. (3.5), \(C_1=B_1,\ C_2=B_2+144M^2\omega^2\). The radial composition identities after ODE reduction are rational identities in \(r,a,M,\omega,m,\Lambda\). Clearing denominators on the open subextremal exterior gives polynomial identities, hence they also hold at \(a>M,\ \Delta>0\). Insert the angular eigenvalue only after this step. This transfers positivity without any horizon assumption. These flux statements do not prove global survival.

### Re-deriving the formal birth law

For \(p=1-z^2\), the derivative of
\((pU')^2-(\nu^2+s^2-2\nu sz-Lp)U^2\)
is \(2(\nu s-Lz)U^2\). The bilinear integral uses **no conjugation**. Its endpoint terms vanish. Hence \(\langle z\rangle=\nu s/L\). On writing the perturbed equation in terms of \(\nu'=\nu-2\omega/\epsilon,\ s'=s+2i\omega\), the extra term \(-2is\omega x=2s\omega\epsilon z\) cancels the diagonal angular shift \(-2am\omega s^2/L\). The latter follows from the diagonal entry of multiplication by cosine in spin-weighted spherical harmonics. In the static polynomial problem varying \(\nu\) at fixed degree changes the exact eigenvalue to \((\nu-n-1)(\nu-n)\). Its derivative is \(2\ell+1\), and varying the spin parameter leaves it unchanged. The resulting formal first-order center is \(w_0=\epsilon(\nu-N)/2\).

The two factorial factors admit independent checks.

1. With the monic normalization, \(WP_n=\partial_z^n[(1-z^2)^n W]/(2\ell+2)_n\), where the denominator is a rising factorial. This follows by substitution or by differentiating the first-order equation for the weight and comparing leading coefficients. Integrate \(P_n WP_n\) by parts \(n\) times on the imaginary line. The constant multiplier is \((-1)^n n!/(2\ell+2)_n\). The remaining integral in \(dx\), by the pole at \(z=1\) in the right half-plane, is \(\epsilon\pi(2\ell)!/[4^\ell(\ell-s)!(\ell+s)!]\). At either end the squared tail coefficient of \(|x|^{-\ell-1}\) is \((-1)^{N-s+\ell+1}\epsilon^{2\ell+2}\). Their quotient is
\[
 \frac{A^2}{\int U^2 dx}
 =\frac{(-1)^s\epsilon^{2\ell+1}4^\ell(N+\ell)!(\ell-s)!(\ell+s)!}
 {\pi n!(2\ell)!(2\ell+1)!}.
\]
The finite exact check in exact.py computes the residues of the squared polynomial directly.

2. In the leading far equation for \(|x|U\), put \(t=i\omega |x|\). After extracting \(e^t t^{-\ell}\), the two terminating polynomials have coefficients \((-2)^j\binom{b}{j}(2\ell-j)!/(2\ell)!\) with \(b=\ell\pm s\). Thus the coefficient of degree \(2\ell+1\) after multiplication by \(e^t\) equals
\(\int_0^1 u^{2\ell-b}(u-2)^b\,du/(2\ell)!\).
Adding the complementary polynomial extends the integral to 2 by reflection. The beta integral gives
\(\rho_++\rho_-=(-1)^si(2\omega)^{2\ell+1}(\ell-s)!(\ell+s)!/[(2\ell)!(2\ell+1)!]\).

The leading Green boundary term has the same factor \(2\ell+1\) as the level derivative. Substitution of \(\nu'-N\simeq-(\rho_++\rho_-)A^2/\int U^2dx\) gives
\[
 \Im\omega\simeq\frac{16^\ell}{\pi}\epsilon^{2\ell+2}w_0^{2\ell+1}
 \left(\frac{(\ell-s)!(\ell+s)!}{(2\ell)!(2\ell+1)!}\right)^2
 \frac{(N+\ell)!}{(N-\ell-1)!}.
\]
The signs cancel. At \(\ell=2\) the relative factors are \(1,9/4,36\). The exact static identities do not control the matching errors or possible logarithmic terms. All 13 pairs in post512.json have the predicted signs at \(\nu=N\pm0.01\) and ratios in \((0.95,1.05)\). The positive-side ratios exceed one and the negative-side ratios fall below one. This directly rules out reading the approximation as equality. The negative-side tests use continued outgoing solutions, which are damped resonances. Isolated inclusions on two sides do not alone prove a single analytic branch passes through the threshold.

## The extremal limit and the count domain

At \(a=1\) use the interior \(x<0\), with the recessive direction at \(0^-\). There are three different assertions here.

* The computed interior values and the six counts refer to this exact problem. At \(a>1\) the individual full-line inclusions are separate computations. A printed “limit” row carries no implicit finite spin interval.
* For an isolated interior zero one can justify local continuation on compact subsets with positive imaginary part. The following argument applies to a simple zero.
* A global product normalization, a linear root error from Hurwitz alone, and uniform exclusion of every high angular sheet for all small positive \(\epsilon\) do not follow from the quoted exponential. No such uniform over-extremal all-sheet count is included here.

For the local argument write \(Y=(U,\Delta U')\) and \(dt=dx/\Delta\). The matrix in \(t\) has top row \((0,1)\) and bottom row \((\Delta Q,0)\). Near zero it converges to the matrix with bottom left entry \(-(2\omega-m)^2\). Use the two fixed-in-\(x\) eigenvectors with eigenvalues \(+i(2\omega-m)\) and \(-i(2\omega-m)\). In a compact spectral neighborhood with \(\Im\omega\ge b>0\) the diagonalization is uniformly bounded and the perturbation on \(|x|\le\eta\) is \(O(\eta+d)\). Going **backwards** from the right, the first direction dominates. At \(0^-\) it is the recessive forward direction. At \(0^+\) it blows up towards the endpoint. The exterior solution from infinity has a nonzero coefficient of that latter component by [extremal exterior mode stability](https://arxiv.org/abs/1910.02854) at the central angular eigenpair. For small fixed \(\eta\) its trace at \(+\eta\) therefore lies strictly inside the cone where the second-to-first component ratio has modulus at most one. This follows from the leading two asymptotic solutions on the positive real ray. By continuity the same holds on a neighborhood and for small \(d>0\).

In this cone the backwards Riccati equation has linear coefficient of real part at most \(-4b\), plus a quadratic polynomial with coefficients \(O(\eta+d)\). Choose \(\eta,d\) so its Lipschitz bound is below \(2b\). The disk is invariant and ratios contract at least as \(e^{-2b|\Delta t|}\). At \(-\eta\) compare by cutting at \(-\sigma\), \(0<\sigma<\eta\). Incoming ratios there can change the answer by at most \(2\exp[-2b\int_{-\eta}^{-\sigma}dx/\Delta]\). For fixed \(\sigma\), finite-interval transfer converges. Then let \(\sigma\downarrow0\). This proves locally uniform convergence of the normalized right direction to the interior recessive direction. The left Jost trace converges by uniform end construction and regular propagation. These statements hold on a small complex neighborhood of the pair, using the cone for a nonzero normalizing component. Isolated simple simultaneous zeros persist by local holomorphic degree, or by restricting to a simple angular sheet and applying Rouché. Multiple roots would need separate rate estimates.

## Selected precedents

The manuscript gives full references and version numbers.

* [Dotti, Gleiser and Pullin, gr-qc/0607052](https://arxiv.org/pdf/gr-qc/0607052) give the numerical gravitational instability and the \(a=1.4\) benchmark (Fig. 1 uses \(s=-2\)), printing \(7.07\ldots\) and \(17.37\ldots\). The additional digits are subsequent refinements.
* [Dotti, Gleiser, Ranea-Sandoval and Vucetich, 0805.4306](https://arxiv.org/abs/0805.4306) establish gravitational instability and an infinite family via radial and angular comparison, including the inner region. Pullin is a coauthor of the earlier numerical paper.
* [Dotti, Gleiser and Ranea-Sandoval, 1111.5974, §III A.3](https://arxiv.org/pdf/1111.5974) give at least one unstable axisymmetric mode for each harmonic in the naked case, identify the negative radial well and discuss excited radial levels as suggested. See also [1111.6854](https://arxiv.org/abs/1111.6854) and [Dotti's review, 2201.03640, §§III B–C](https://arxiv.org/pdf/2201.03640). The symmetry inference appears in 1111.5974, Eqs. (14)–(15). The end of §III in 0805.4306 and the paragraph after (63) in 2201.03640 already argue heuristically for excited crossings via the oscillator spacing. The fixed-harmonic all-level proof and the domain treatment of the angular metric are the distinctions worth assessing for novelty.
* [Pani, Barausse, Berti and Cardoso, 1006.1863](https://arxiv.org/pdf/1006.1863) analyze superspinars with reflecting and absorbing surfaces. Their Fig. 4 includes the negative-radius mirror at \(s=\ell=2,\ m=0\), and Fig. 7 anticipates instability for negative cuts at all \(a>M\). The result here covers each fixed allowed harmonic and eventual continuous real Robin data with unbounded growth. There is no contradiction from contrasting their numerical results with a projective boundary condition.
* [Berti, Cardoso and Casals, gr-qc/0511111](https://arxiv.org/abs/gr-qc/0511111) discuss angular eigenvalues. [Casals and Teixeira da Costa, 2102.06734](https://arxiv.org/abs/2102.06734) derive spin-reversal constants. A proof for imaginary axisymmetric frequency should be distinguished from high **real** frequency results.
* [Hod, 1708.09399, Eqs. (13)–(15) and §IV B](https://arxiv.org/pdf/1708.09399) already contains the scalar terminating factor at \(\nu=\ell+1+n\) in a reflecting-surface problem. The count there concerns surface radii. The two-ended necessity argument and spin comparison above address a different question.
* For the prolate slope compare [Hod, 1304.4683, Eq. (21)](https://arxiv.org/pdf/1304.4683) and [Vickers and Cook, 2208.06259](https://arxiv.org/pdf/2208.06259). The estimate here uses the ordered axisymmetric branches and makes no claim to a new leading coefficient.
