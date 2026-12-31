# Null stress sampled on a four-dimensional timelike geodesic

We derive an absolute lower bound with geometric inputs, including the timelike restriction and the logarithmic finite part. Take the minimal massless theory of [HADAMARD.md](HADAMARD.md). No ANEC is assumed.

## Geometric inputs

Inside a convex causal neighborhood where the Hadamard expansion holds take a future timelike geodesic $\gamma(Tu)$ of unit proper speed, $|u|\le1$, $T>0$. Parallel transport a null $k$ with $|k\cdot\dot\gamma|=1$. Both signs give the same projection. Set $m=(u+u')/2,\ x=u-u'$. For one field write
\[
 F(m,x)=T^4\nabla_k\nabla_{k'}W(\gamma(Tu),\gamma(Tu'))=P_{\rm loc}+S .
\]
Here $S=T^4\nabla_k\nabla_{k'}w/(8\pi^2)$ uses the **real** remainder of (1) in HADAMARD.md. Thus $S$ is real symmetric and $S(m,0)=T^4 T^{\rm ren}_{kk}$ by (2) there. $P_{\rm loc}$ contains the singular terms and the imaginary remainder fixed by the commutator. With $x_-=x-i0$ we will show
\[
 P_{\rm loc}=\frac{2}{\pi^2 x_-^4}+\frac{\alpha(m)}{x_-^2}
       +\beta(m)\log(i x_-)+L_0(m,x)+iY(m,x).
 \tag{1}
\]
Here $\alpha,\beta$ are real, $L_0$ real even continuous in $x$, $Y$ real odd and $O(|x|)$. The logarithm includes $i\pi\,{\rm sgn}(x)/2$. Use any nonnegative uniform bounds on the parameter square
\[
 |\alpha|\le A,\quad |\beta|\le B,\quad
 L_0(m,0)+T^4 C_{kk}(\gamma(Tm))/(8\pi G N)\le L,\qquad
 |Y|\le D|x| .
 \tag{2}
\]
Take $C=0$ or $C/(8\pi G)=N\zeta I$ with fixed $\zeta$ as in HADAMARD.md. The shift in $L$ accounts for the subtraction in the effective source. Only the commutator in $Y$ needs off-diagonal control. $L_0(m,0)$ is a local geometric jet. These bounds contain no state expectation or energy inequality as input. They are finite on a sufficiently short interval at each smooth point, with no universal value for a Hubble-length interval.

[LOCAL_SCALE.md](LOCAL_SCALE.md) gives a sufficient uniform regularity criterion for these bounds by estimating the causal tail as a forced wave.

### Timelike restriction and positive type

Use normal coordinates of the first point based at the second, with time and spatial separation $(t,z)$ measured in a smooth orthonormal frame agreeing with parallel transport on the geodesic. Use this convention for the local boundary values of the Hadamard expansion. On the curve $t=Tx,z=0$. Thicken the curve to a smooth tube with coordinates $(u,b)$, $b=0$ on the curve, with the volume density absorbed in the tests. Apply the spacetime differentiated kernel first to time tests times real spatial approximate identities at $b=0$ in each variable. It is positive on conjugate test pairs by moving the two differential operators to the tests. We show the limit exists after time testing.

The pole kernel is the damped massless Fourier integral given in HADAMARD.md. For the logarithm use
\[
 \log(\sigma_+/\ell^2)=
 \log(i(t-|z|-i0)/\ell)+\log(i(t+|z|-i0)/\ell)-\log 2 .
\]
Each logarithm follows from $\log a=\int_0^\infty(e^{-p}-e^{-ap})dp/p$ for $\Re a>0$ by differentiation and evaluation at $a=1$. Rescale $p$ by $\ell$ in the oscillating part. The paired cosine can be written
\[
 \cos(p|z|)=(1+p\partial_p)\,\frac{1}{4\pi}\int_{S^2}e^{ip n\cdot z}d\Omega_n
\]
by elementary angular integration. Thus for large $p$ both singularities, after two spacetime derivatives, are sums of oscillatory integrals with smooth amplitudes growing at most polynomially in $p$ and phases $-p(t-n\cdot z)$. The low-frequency terms are integrable by the subtraction in the logarithm. On the central pair the derivative $\partial_u(t-n\cdot z)=T$ everywhere. In a sufficiently small tube it is at least $T/2$ uniformly by compactness. Integration by parts in $u$ with factor $1/(-ip\partial_u(t-n\cdot z))$, repeated more than the degree plus two times, makes the large-frequency integral absolutely and uniformly dominated. This proves continuity in the two spatial labels after time testing and justifies taking the boundary value and restriction in either order. The smooth remainder is immediate. The resulting $F$ has positive type. There is no corresponding uniform lower bound on this phase derivative for a null sampler.

### Reading the coefficients

Before restriction apply the two derivatives to the expression in normal coordinates. For the boundary value use $t-i\epsilon$ inside the flat kernels. Along the curve this gives poles through order four and a logarithm with smooth coefficients. Products $x^j x_-^{-p}$ reduce by cancellation, as follows also by differentiating $x/(x-i0)=1$. This procedure fixes every contact distribution at zero. Thus one may first differentiate at nonzero timelike separation and then extend each Laurent term by that boundary prescription. Derivatives of the normal coordinates and smooth coefficients are evaluated without the regulator. Explicit factors of $\epsilon$ multiplying boundary kernels vanish distributionally by existence of their limits. Symmetry of $U,v_i$ gives even real Laurent coefficients in the midpoint expansion, so odd pole orders cancel. The coefficient of $\log(i x_-)$ at zero is twice the mixed derivative of $V^{(j)}$ times $T^4/(8\pi^2)$. The residual logarithmic coefficient vanishes quadratically, giving a continuous real remainder and an imaginary remainder $O(x^2)$ in magnitude. The differentiated imaginary smooth remainder is odd, hence $O(|x|)$. This proves (1).

For explicit evaluation let $l=\dot\gamma$, orient $k$ to have $k\cdot l=-1$, and put $b=Tx$. Then $\sigma=-b^2/2$, $\sigma_k=-b,\ \sigma_{k'}=b$. With $J_k=\langle R(k,l)l,k\rangle$,
\[
 \sigma_{kk'}=-b^2 J_k/6+O(b^3),\quad
 U=1+b^2 R_{ll}/12+O(b^3),\quad
 U_k=bR_{kl}/6+O(b^2),\quad U_{k'}=-bR_{kl}/6+O(b^2),\quad
 [U_{kk'}]=-R_{kk}/6 .
\]
Here $R_{ab}$ means Ricci. The mixed distance derivative is the negative inverse Jacobi map from differentiating the initial velocity with respect to the endpoint, using $M(1)$ from HADAMARD.md. The other expansions follow from the volume determinant there. Thus the leading term of $\nabla_k\nabla_{k'}(U/\sigma)$ is $16/b^4$ and, with $[v_0]=-R/12$ for minimal coupling,
\[
 \alpha=\frac{T^2}{24\pi^2}
 (R_{kk}-4R_{kl}+2J_k+4R_{ll}-R).
\]
For $L_0(m,0)$ subtract the first three terms of (1) at $x\ne0$ from the real differentiated parametrix and take $x\to0$. For $Y$ use $T^4\nabla_k\nabla_{k'}\Im W-\pi\beta\,{\rm sgn}(x)/2$ off the diagonal. The latter is fixed by the causal propagator. Higher truncations only move real terms vanishing on the differentiated diagonal.

## Positivity estimate with an explicit constant

Let $p(u)=(1-u^2)_+^3/\|(1-u^2)_+^3\|_2$ with zero extension outside $[-1,1]$, and $h(m,x)=p(m+x/2)p(m-x/2)$. The bound is
\[
 \boxed{\quad \int_{-1}^1 p(u)^2 T^Q_{kk}(\gamma(Tu))du\ \ge\
 -\frac{N}{T^4}Q,\quad
 Q=\frac{429}{120\pi^2}+\frac{39A}{20}
 +\left(\frac{39}{40}+\log2\right)B+L+\frac{429D}{350\pi}.\quad} \tag{3}
\]
Work with one species and initially smooth compact real $p$, then take the stated limit. Positivity on $p(u)e^{i\omega u}$ gives
\[
 0\le \frac1\pi\int_0^\infty e^{-\epsilon\omega}
     \langle F,h e^{-i\omega x}\rangle d\omega,\qquad\epsilon>0 .
\]
The Jacobian is one. On continuous terms the kernel is $(\epsilon-i x)/(\pi(\epsilon^2+x^2))$. Its real part is an approximate identity of mass one, so $S,L_0$ give precisely their diagonals integrated against $p^2$. The imaginary remainder contributes at most $D\|p\|_1^2/\pi$ by (2).

For $x_-^{-4}$ use $\int_0^\infty v^3 e^{-ivx}dv/6$, and for $x_-^{-2}$ use $-\int_0^\infty v e^{-ivx}dv$, both with damping taken to zero. Integration at fixed $\nu=\omega+v$ gives respectively the multipliers $\nu^4/24$ and $-\nu^2/2$ after removing damping, justified by rapid decay of the time-test transforms. Even Fourier inversion then gives contributions
\[
 \frac{1}{12\pi^2}\int h_{xxxx}(m,0)dm
 =\frac{\|p''\|_2^2}{12\pi^2},\qquad
 \frac12\int \alpha(m) h_{xx}(m,0)dm .
\]
For the inversion, the inverse integral with $e^{-\epsilon|\omega|}$ has the same mass-one kernel just used. Differentiate the test instead for polynomial multipliers. Integration by parts gives the first identity from $\int h\,dm=\int p(u+x)p(u)du$.

The log term has real kernel
\[
 \frac{\epsilon\log|x|}{\pi(\epsilon^2+x^2)}
    +\frac{|x|}{2(\epsilon^2+x^2)}.
\]
Its integral against $h$ tends to
\[
 \int_0^\infty \frac{h(m,x)-h(m,0){\bf1}_{x\le1}}{x}dx .
 \tag{4}
\]
Indeed for the subtracted test the first term vanishes and the second converges by domination. For the unit cutoff the first integral is $\log\epsilon+o(1)$ by $x=\epsilon y$ and inversion $y\mapsto1/y$ in the log moment, while the second is $\tfrac12\log(1+\epsilon^2)-\log\epsilon$. The cutoff 1 is in **dimensionless time**. Changing the subtraction scale also shifts $L_0$.

All expressions after the limit are continuous for smooth approximations of the displayed $p$ in $C^2$ on the common compact support, using the uniform $O(x^2)$ subtraction near zero in (4). Such approximations result from shrinking the support slightly and mollifying, because the first two derivatives extend continuously by zero. Now $(\log p)''\le0$ inside its support, so $0\le h(m,x)\le h(m,0)$, $h_{xx}(m,0)\le0$, and $-\int h_{xx}(m,0)dm=\|p'\|_2^2$. Thus the second pole costs at most $A\|p'\|_2^2/2$. Integrating the absolute costs of (4) over $m$ gives at most $\|p'\|_2^2/4+\log 2$. Indeed for $0<x<1$ the integrated loss is $\|p(\cdot+x)-p\|_2^2/2\le x^2\|p'\|_2^2/2$ by integrating $p'$ and using Cauchy–Schwarz. For $1<x<2$ the autocorrelation is at most one, and beyond 2 it vanishes.

Finally direct polynomial integration ($\int_{-1}^1u^{2j}du=2/(2j+1)$) gives
\[
 \|p''\|_2^2=429/10,\quad\|p'\|_2^2=39/10,\quad
 \|p\|_1^2=429/350,\quad\int u^2p^2du=1/15,\quad\int u p^2du=0 .
\]
Moving the bounded terms to the right, subtracting the finite local tensor as in (2), and summing proves (3). In Minkowski space with vacuum subtraction $A=B=L=D=0$. Even there the proof gives a lower bound without asserting the existence of a saturating state.
