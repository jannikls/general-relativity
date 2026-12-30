# Local angular integration

Background for the matched Kerr input on a common open slab. Statements about the simple Kerr inner end apply only to the reference Kerr spacetime.

Use the geometry and cutoffs of INTERIOR. The following three lemmas concern only the singular kernel.

### Lemma L7. Angular normal form and the two crossing roots

For the unaveraged subtraction put \(\tau=T+s,\ \tau'=T+s'\), \(\lambda=e^{-\kappa T}\). Take \(t,t'\) in an arbitrary compact set and \(s,s'\) in a sufficiently small fixed neighborhood of zero. The normal coordinates are \((U,V)=\lambda(p,q)\) with
\[
 p=e^{\kappa(t-s)},\qquad q=e^{-\kappa(t+s)}
\]
and the primed analogues. The cross-product cutoffs eventually equal one here. Off a fixed neighborhood of the angular diagonal the regular integrand converges smoothly to one independent of the four times and offsets. Near it there is a smoothly parameterized angular coordinate \(Y\in\mathbb R^2\) for the second point in which
\[
 2\sigma=|Y|^2+\lambda^2 Q_\lambda,\qquad
 Q_0=-c(y)(p-p')(q-q')
   =2c(y)e^{-\kappa(s+s')}
       [\cosh(\kappa(t-t'))-\cosh(\kappa(s-s'))].
                                                               \tag{L7}
\]
The Jacobian for \(d\Omega'\) at \(Y=0,\lambda=0\) equals \(1/A_-\).

**Proof.** Use an \(h\)-orthonormal frame on each small patch and \(h\)-normal coordinates \(z\) at \(y\) for \(y'\). The Hessian of \(\sigma\) in \(z\) at \(\lambda=0,z=0\) is the identity by the coincidence Hessian of the world function. The implicit function theorem gives its critical point \(z_c\) smoothly. There are no normal-angular metric cross terms at the bifurcation sphere, so \(\partial_\lambda z_c|_0=0\). Taylor's integral formula gives
\[
 2(\sigma(z)-\sigma(z_c))=(z-z_c)^t M(z)(z-z_c),\quad
 M=2\int_0^1(1-\xi)\,\sigma_{zz}(z_c+\xi(z-z_c))\,d\xi .
\]
Take \(Y=M^{1/2}(z-z_c)\), a smooth change of variables with derivative the identity at the limiting origin. This gives the stated Jacobian by L1. The critical value \(f=2\sigma(z_c)\) and its first \(\lambda\)-derivative vanish at zero. Taylor division \(Q_\lambda=\int_0^1(1-\xi) f''(\xi\lambda)\,d\xi\) gives a smooth function. Its value at zero is the normal metric on the offset difference by L1, proving (L7).

For clarity set \(x=t-t'\), \(h_0=s-s'\), keeping \(t',s',y,\lambda\) as parameters. At \(x=h_0=0\), \(Q_\lambda\) and its first derivatives in these differences vanish for all small \(\lambda\), since the critical point is then coincidence. At \(\lambda=0\) its difference Hessian is diagonal with entries of opposite sign, the \(xx\) entry positive. This persists as positive \(xx\) entry and negative Schur complement for small \(\lambda\). Solve \(\partial_x Q_\lambda=0\) for \(x=m(h_0)\), \(m(0)=0\), and Taylor divide twice to obtain
\[
 Q_\lambda=A(x,h_0)(x-m(h_0))^2-h_0^2 B_0(h_0),
       \qquad A,B_0>0 .
\]
In this local formula \(A\) is a Taylor coefficient. The second derivative of the critical value in \(h_0\) at zero is the Schur complement \(Q_{h_0 h_0}-Q_{xh_0}^2/Q_{xx}<0\). Both factors
\(\sqrt A(x-m)\pm h_0\sqrt{B_0}\) have strictly positive \(x\)-derivatives on a smaller patch. Each thus equals a positive smooth unit times \(x-x_\pm\) with smooth roots even when \(x_+=x_-\). This follows by the implicit function theorem and first-order Taylor division at each root. Elsewhere any zero of \(Q_0\) is simple in \(x\), by (L7), and admits the same one-factor treatment. A fixed finite subcover suffices for the compact parameters.

Consequently \(\log|Q_\lambda|\), as a distribution in \(x\), is smooth in all parameters down to \(\lambda=0\). Indeed it is locally a smooth function plus one or two translates of the locally integrable \(\log|x|\). After translation every parameter derivative acts on a smooth compact test. On compact sets each finite list of such derivatives is bounded in a fixed distribution seminorm, and replacing \(\lambda\) by zero costs \(O(\lambda)\) in those bounds. The crossing contributes the sum of the two logs.

### Lemma L8. Angular integration as a distribution and restriction of offsets

For each smooth compact test in the other variables, angular integration of \(H\) has the following expansion in distributions in \(t,t'\), smoothly in \(s,s'\) near zero,
\[
 -\frac{\delta_{S^2}(y,y')}{4\pi A_-}
     [\log\lambda^2+\log|Q_0|]
       +H_{\rm ang}(y,y')+O_{\mathcal D'}(\lambda(1+|\log\lambda|)).
                                                               \tag{L8}
\]
The sphere delta is relative to \(d\Omega\). The regular-in-parameters term \(H_{\rm ang}\) is independent of \(t,t',s,s'\). The bound holds after any fixed number of offset derivatives against tests on compact sets. This assertion refers to the action of the kernels, so the limiting terms on the right are integrated against the same tests.

**Finite part at the full diagonal.** First fix \(\lambda>0\). For the real singularity one may use the limit \(\Re(2\sigma+i\varepsilon)^{-1}\) for \(\Re(2\sigma_+)^{-1}\). At a smooth cone point the identity follows by using \(2\sigma\) as a coordinate, giving its principal value for either orientation. To check the cone vertex, take normal coordinates \(X=\rho n\) at one endpoint, \(n\) on the Euclidean unit three-sphere in an orthonormal Lorentz frame. Then \(2\sigma=\rho^2 Q(n)\), \(Q=1-2n_0^2\), and the difference of a smooth temporal function (with timelike gradient) divided by \(\rho\) is a smooth \(l(\rho,n)\) nonzero uniformly near \(Q\le0\) for small \(\rho\). After extracting \(\rho^{-2}\) the Wightman denominator has the form
\(Q+d^2+2id\,l\), \(d=\varepsilon/\rho\), up to a constant choice of regulator. For small \(d\) the angular integral against a smooth amplitude is bounded uniformly by its \(C^1\) norm. In a cone chart use \(z=Q+d^2\), freeze the amplitude and \(l\) at \(z=0\) with a symmetric cutoff, and integrate the constant real part by oddness. The errors are bounded by constants times \( |z|/(|z|+d)\) and \(d|z|/(|z|+d)^2\). Off that chart ordinary bounds apply. For \(d\) bounded below the denominator stays away from zero by timelikeness, and grows at large \(d\). The constant imaginary regulator has the same small-parameter estimate with \(z=Q,\ d=\varepsilon/\rho^2\). The radial contribution from \(\rho<r_0\) is therefore \(O(r_0^2)\) for either prescription, uniformly in the regulator, by the \(\rho^3 d\rho\) volume. The real log terms give the locally integrable \(\log|2\sigma|\) by the same coordinates, using the bounded angular integral of \(|\log |z||\) near zero and a radial bound \(C(1+|\log\rho|)\) for regulators \(\le1\). There is no vertex-supported difference between these real prescriptions.

**Exact radial integration.** Localize to the Morse chart and absorb the Jacobian, cutoffs, transport amplitudes and smooth test in the circular averages. For \(u_0=|Y|^2\) these averages are smooth up to \(u_0=0\), by Taylor expansion and cancellation of all odd powers. They admit smooth extensions a short way below zero (for any fixed finite order, Taylor extension of higher order suffices). Use an upper endpoint \(a_0>0\) independent of parameters with \(|d_0|<a_0/2\), where \(d_0=\lambda^2 Q_\lambda\). Since \(d^2 Y=\tfrac12 du_0\,d\varphi\), the leading term after the angular integral is \(1/(4\pi)\) times
\[
 \begin{split}
 \lim_{\varepsilon\downarrow0}
      \int_0^{a_0} F(u_0)\,\Re\!\left[\frac{1}{u_0+d_0+i\varepsilon}\right]du_0
 &=F(-d_0)\big(\log|a_0+d_0|-\log|d_0|\big)\\
 &\quad+\int_0^{a_0}\frac{F(u_0)-F(-d_0)}{u_0+d_0}\,du_0 .
 \end{split}
\]
Here \(F\) is the normalized circular average. The quotient is smooth by division. Its regularized multiplier is bounded by one in modulus. The constant term follows by the log primitive and dominated convergence since \(|\log|d_0||\) is locally integrable for fixed \(\lambda>0\) by L7. For a log amplitude \(J(u_0)\) take the primitive \(G(u_0)=\int_{-d_0}^{u_0}J(w)\,dw\). Integration by parts gives endpoint logs times \(G\) and the smooth integral of \(-G/(u_0+d_0)\), with \(G(0)=O(d_0)\) smoothly divisible by \(d_0\). Constant changes of log scale are regular. This proves the identity on the full parameter space before any offset derivatives.

At \(\lambda=0\), \(F(-d_0)\) is evaluation of the test at \(y'=y\) divided by \(A_-\), since \(\mathcal U=1\) there. Its replacement costs \(O(\lambda)\) in smooth amplitude norms. All regular terms at zero use only the sphere geometry and the angular test. Writing \(\log|d_0|=\log\lambda^2+\log|Q_\lambda|\) and applying L7 proves (L8), including the differentiated remainder estimate. The formulas hold for tests depending jointly on all variables by keeping that dependence in the amplitudes.

**Pullback.** At every finite \(T\) the conormal directions to \(s=s'=0\) are timelike in each nonzero slot, since the slices inside are spacelike. The Hadamard wavefront condition and L2 therefore permit restriction of \(H\), also after differentiation, by the wavefront pullback criterion. More concretely, smearing in \(t,t',y,y'\) leaves a smooth function of \(s,s'\), because no wavefront covector has all the smeared components zero. Restriction equals evaluation of this smooth function, equivalently the limit of offset mollifiers. The angular calculation gives exactly this smooth family, first by distributional equality and then by uniqueness of a smooth representative. Apply \((\partial_t+\partial_s)/2\) and its primed version **before** evaluating at \(s=s'=0\), transferring \(t\)-derivatives to tests. The estimates in (L8) justify passing to the limit in this order.

### Lemma L9. Thermal distribution from the local subtraction

The unaveraged limit of \((D_v D_{v'} H)|_{\tau=\tau'=T}\) in the corotating coordinates is
\[
 \frac{\delta_{S^2}(y,y')}{4\pi A_-}
     \int_0^\infty \omega\coth(\pi\omega/\kappa)\,
                           \cos(\omega(t-t'))\,d\omega .             \tag{L9}
\]
Indeed \(\log|Q_0|=\log c(y)+\log|p-p'|+\log|q-q'|\). Of these terms only the last survives the derivatives in L8, and \(\log\lambda^2\) drops out as well. With \(x=(t+s)-(t'+s')\), the differentiated negative log is the distributional derivative
\[
 \frac{d}{dx}\left[\frac\kappa2\,{\rm pv}\coth(\kappa x/2)\right].
\]
The product for \(\sinh\) gives the primitive in brackets as
\({\rm pv}(1/x)+\sum_{n\ge1}2x/(x^2+(2\pi n/\kappa)^2)\).
The series converges locally with all derivatives. The derivative of the first term is the Abel limit of \(\int_0^\infty\omega e^{-\varepsilon\omega}\cos(\omega x)\,d\omega\), by differentiating \(x/(x^2+\varepsilon^2)\). The other derivatives have densities \(2\omega e^{-2\pi n\omega/\kappa}\), summable in \(L^1(0,\infty)\) by the sum of \(n^{-2}\). Summing gives (L9). This fixes the distribution at \(x=0\) as well as away from coincidence.
