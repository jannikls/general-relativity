# Analytic proof and dependency ledger

All logarithms are natural. We assume the leading real coherent channel. The manuscript proves the clamped limit and both spherical comparisons. [The finite comparison](PURIFICATION_EXPLICIT_S0.md) uses the clamped-square result directly.

## 1. Normalization and reduction

Write \(F(B)\) for the supremum of output entropy on the unit square with nonnegative random measure of **mean** mass at most \(B\). The one-particle amplitude pairs the measure with real clamped tests of norm \(\|\Delta h\|_2\). The coherent conditioning states are pure. The unit square uses coupling one. In the plane use coupling 4. In a square of side \(T\), a unit-square test \(h\) becomes \(T h(\cdot/T)\), preserving the norm. Unit areal mass then corresponds to \(B=4T^3\). Consequently
\[
 C=16^{1/3}\sup_{B>0}F(B)B^{-2/3}
   =\lim_{T\to\infty}T^{-2}F(4T^3).
\]
Here \(C=C_{1/3}\) uses the earlier clamped limit for the zero-dipole probability model. Its normalization there is \(N_{\rm old}^3=16 S_{\rm Sch} L\), while the finite comparison here uses \(N^3=S_{\rm Sch} L\). The equality of the supremum and the limit also follows by packing disjoint clamped copies of any fixed square into a large one. Their zero extensions are isometric as a direct sum. Independent inputs and projection give the sum of their entropies, and the unused boundary strip costs no mass.

A contraction on the one-particle space acts on coherent amplitudes by a physical channel. Complete it to an isometry using the positive square root of the defect, then discard the extra output. The Holevo information cannot increase. Both the original and the retained conditional states are pure, so this compares the entropies of the mixtures. This is the comparison used throughout, including restrictions to finite mode sets.

### The missing constant direction

Take a square torus of side \(L\) an integer multiple of the record side \(a\), with \(T+1\le L<T+1+a\), area \(V=L^2\). Extend tests by zero. Write \(h_k\) for orthonormal coefficients, with frequencies \(2\pi n/L\). Parseval gives
\[
 \sum_{k\ne0}|k|^4 |h_k|^2=\|\Delta h\|_2^2,\qquad
 |h_0|\le \|h\|_2\le T^2\|\Delta h\|_2 .
\]
The last estimate follows from Dirichlet Poincaré and integration by parts. The nonconstant components by themselves use the entire norm. To include \(h_0\), map a test to
\[
 \big((|k|^2 h_k)_{k\ne0},L^{-3}h_0\big)/d_L,
 \qquad d_L=\sqrt{1+L^{-2}}.
\]
This is a contraction. Use torus input amplitudes \(4d_L\nu(e_k)/|k|^2\) and \(4d_LL^3\nu(e_0)\), respectively. The adjoint reconstructs the square exactly. Run the planar record on \(d_L\nu\), whose expected mass per torus area is at most \(d_L\). For the constant oscillator the expectation of the square root of the number operator is bounded by the mean absolute amplitude, at most \(4d_LL^2 T^2\). The Gibbs bound with weights \(\exp(-\sqrt n/L^4)\) costs \(O(\log L)\), since the normalizer is at most \(1+2L^8\). No second moment of the mass is needed.

## 2. Entropy inequality

For a single oscillator with real coherent amplitude of variance \(v\), the two quadrature variances in vacuum units are \(1/2+2v,1/2\). After centering and squeezing to equal variances, the mean number is \(n=(\sqrt{1+4v}-1)/2\). The Gibbs inequality with the geometric law of mean \(n\) gives
\[
 S_{\rm vN}\le G(v)=(1+n)\log(1+n)-n\log n .
\]
This function is increasing and concave by differentiation. Use \(0\log 0=0\). One may first use finite input laws. To extend a uniform all-budget bound to an arbitrary law of finite mean mass, take empirical mixtures along a realization on which mean masses and average projectors converge (the latter in trace norm by the strong law in separable trace class). Lower semicontinuity of entropy and continuity of the budget bound give the result. This avoids any assumption of an unconditional second moment.

For a public shift \(U\), stochastic auxiliary record \(Y\) generated from the flux, and a finite collection of output modes \(Q\), conditional independence gives
\[
 S(Q)\le I(\nu;Y\mid U)+\mathbb E S(Q\mid Y,U).
\]
Indeed \(I(Q;Y\mid U)\le I(\nu;Y\mid U)\) and \(U\) is independent of \(Q\). Any reference conditional on \(U\) bounds the information by the expected conditional divergence. Apply subadditivity after conditioning, and upper bound each posterior variance by the squared error of any record estimate, averaged conditionally. This argument allows correlated modes and counts.

An orthonormal sine and cosine pair carries the same summed squared error as the two opposite complex frequencies with basis \(e^{ikz}/L\). The full lattice counts one real mode per lattice point. In the limit
\[
 V^{-1}\sum_{k}\ \longrightarrow\ \int\frac{d^2k}{(2\pi)^2},
 \qquad u=|k|^2/(4\pi),\quad du=|k|\,d|k|/(2\pi).
\]
A flux power per mode \(S\) gives \(16S/|k|^4=S/(\pi^2u^2)\). There is no second factor from the two quadratures. For any positive reference spectrum \(S_*(u)\), put \(v_*=S_*/(\pi u)^2,\ y=\pi u/(2\sqrt{S_*}),\ d=\sqrt{1+y^2}\). Then \(n=1/[2y(d+y)]\), \(1+1/n=(d+y)^2\), and
\[
 w(u)=\frac{G'(v_*)}{(\pi u)^2}
 =\frac{\log(y+d)}{2S_* y d},\qquad
 E_0=\int_0^\infty \left[\log(1+n)+\frac{n^2\log(1+1/n)}{1+2n}\right]du .
\]
These are the slope in flux power and the integrated intercept. Thus the remaining cost is the reference divergence plus weighted mean squared error. The mass-weighted bound in [BIASED_RECORD_DUAL.md](BIASED_RECORD_DUAL.md) controls their sum. For a mean constraint, an unpriced supremum over words of arbitrary mass would generally be infinite.

Use finite-mode inequalities first. For fixed torus size, embed the retained state back with vacuum elsewhere. These states converge in trace norm to the full mixture by convergence on coherent vectors and dominated convergence. Lower semicontinuity of entropy passes the upper bound to the limit. The record estimates only enter the finite-mode squared errors. The positive sums have integrable tails, as detailed in the record proof. The result is
\[
 T^{-2}F(4T^3)\le (L/T)^2\big[E_0+a^{-2}\log Z+d_L\lambda+o(1)\big],
 \qquad C<3.479151 .
\]
In particular \(F(B)\le 3.479151(B^2/16)^{1/3}\) at every budget.

## 3. Exact integral, including the endpoints

For \(v>0\), direct integration with \(d=\sqrt{1+4v}\) gives
\[
 H(v)=2vG'(v)=\int_0^1\frac{4v}{1+4v-t^2}\,dt.
\]
The primitive is \((2v/d)\log((d+t)/(d-t))\). Equivalently \(\operatorname{arsinh}(y)/(y\sqrt{1+y^2})=\int_0^1[1+(1-t^2)y^2]^{-1}dt\). For \(A=S/\pi^2>0\), differentiation and \(G(0)=0\) give
\[
 G(A/x^2)=\int_x^\infty H(A/u^2)\,\frac{du}{u}.
\]
All integrands are nonnegative. Integrating over \(x>0\) first cancels the \(1/u\). Interchanging the remaining integrals and integrating the Cauchy kernel gives
\[
 \int_0^\infty G(S/(\pi^2 x^2))\,dx
 =\int_0^1\int_0^\infty
 \frac{du\,dt}{1+[\pi u\sqrt{1-t^2}/(2\sqrt S)]^2}
 =\sqrt S\int_0^1\frac{dt}{\sqrt{1-t^2}}
 =\frac{\pi}{2}\sqrt S .
\]
For constant \(S\), \(H=2Sw\), so \(\int w=\pi/(4\sqrt S)\). The entropy identity also holds at zero by direct evaluation. The singular endpoint \(t=1\) is a null set. The layer argument avoids an unevaluated boundary term at \(u=0\).

**Formal result.** [Entropy.lean](../code/Entropy.lean) defines the actual occupation, entropy, derivative response and integration layers. `Hair.entropy_integral` proves the displayed entropy integral for arbitrary \(S>0\). The proof establishes integrability for the two swaps using positivity, the evaluated nonzero integrals, and Lean's convention that a nonintegrable function has integral zero. [Certificate.lean](../code/Certificate.lean) proves the Lorentzian and arcsine integrals used there. The three direct Arb evaluations are separate checks.

## 4. Non-Gaussian extremizer

Take any finite \(B>0\). Use the optimizer existence and contact theorem proved in the accompanying manuscript. For any supporting slope \(\lambda\ge0\), \(P=F(B)-\lambda B\ge0\), and every nonnegative finite test word,
\[
 D(P_\nu\Vert\rho_B)\le P+\lambda m(\nu).
\]
This follows from the one-sided entropy variation of the optimal ensemble toward the word, or the supporting price and lower semicontinuity of relative entropy. The exact state dual follows as well. Averaging divergence to any state \(\sigma\) gives output entropy plus \(D(\rho\Vert\sigma)\) for pure conditional states. More explicitly, with \(P_\nu\) the pure coherent projector and \(\sigma\) ranging over density operators,
\[
 F(B)=\min_{\lambda\ge0,\sigma}\{\lambda B+\sup_{\nu\ge0}
       [D(P_\nu\Vert\sigma)-\lambda m(\nu)]\}.
\]
Taking the supremum after pricing and then \(\sigma=\rho_B\) proves equality in the **quantum** dual. The tangent-record argument is a one-sided relaxation.

Choose a visible positive point word and a real quadrature in its displacement direction. Scale the word by \(t\ge0\). Its measured mean is \(gt\) with \(g>0\). If the optimizing output were Gaussian, the reference marginal would be a fixed normal law with finite mean \(\mu\) and variance \(V>0\). Data processing and the normal exponential moment, optimized over the linear test, imply
\[
 (gt-\mu)^2/(2V)\le D(P_{t\nu}\Vert\rho_B)\le P+\lambda m(\nu)t .
\]
This contradicts quadratic growth. A degenerate comparison law gives singularity directly. This reasoning also rules out Gaussian visible marginals in any direction that can be displaced. It requires neither an inverse density operator nor a global logarithm of an infinite-dimensional state. A Gaussian displacement law would give a Gaussian output. Finite support also fails, since its output is finite rank while arbitrarily many distinct coherent vectors along the ray are linearly independent (use the first Fock coefficients and Vandermonde). Contact requires every such vector in the support.

`Hair.no_gaussian` proves the scalar contradiction with all coefficients quantified. Measurement, data processing and contact are analytic inputs. The result concerns finite-budget optimizing states. It does not construct an infinite-volume maximizer, rule out any particular shape of its second moments alone, or give a formula for the optimizing measure.
