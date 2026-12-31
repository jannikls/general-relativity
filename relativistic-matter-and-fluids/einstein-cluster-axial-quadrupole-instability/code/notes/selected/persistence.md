# Conjecture on a slow oscillatory zero at selected positive widths

**Analytical proposal, supplementary only.** The arguments in this directory are conditional and await specialist review. They are outside the evidence for the simulated single band. The lettered tags refer to the equations local to these notes.

The conjecture has no effective width threshold. It does not identify any mode in the simulated band. All existence and continuation statements below are parts of the proposed argument, including the two limiting passages.


## Result and caution

Here is a proposed analytical persistence argument for the [selected family](sequence.md) in a neighborhood of the complex frequency enclosed by the cold transfer. It uses **no** spectral convergence of finite particle matrices.

Let $\mathcal U$ be the rectangle
\[
  6\cdot10^{-6}<\Re\lambda<1.4\cdot10^{-5},
  \qquad 0.0034<\Im\lambda<0.00345 .
\]
Suppose the sharp cold matching determinant of [the operator note](../operator.md) has a zero $\lambda_0$ in $\mathcal U$. Then **there exist smooth stationary Einstein–Vlasov gases of fixed positive radial momentum width with discrete nonreal growing odd quadrupole modes arbitrarily close to $\lambda_0$**. More precisely, we may choose a sequence of such gases converging to the sharp cold law with eigenvalues tending to $\lambda_0$. The argument counts existence on the smooth stars and leaves their algebraic multiplicities undetermined.

This argument uses two limits. At fixed target index $j$ keep the small interior seed, collars and smooth target of the sequence note §§1–4, and take $\sigma\downarrow0$ through fixed points whose $C^1$ errors in $\ell$ tend to zero. This is proposed in the sequence note §3. The intermediate limit is the target cold graph with the **smooth seed retained**. In the second comparison send $j\to\infty$ in these intermediate problems. One can then choose a diagonal sequence of actual positive widths. The seed can be arbitrarily small. The [winding result](../matching.md) supplies the required sharp zero. Section 7 proposes simultaneous all-time lower bounds for the curl and shear of a real mode on each selected star. The proof does not give a numerical width or a necessary condition on other stars.

The key difficulty is that a forcing oscillating on the scale of the orbit width tests a different response from a fixed smooth forcing. We first derive that response and exclude a zero of its local matrix uniformly in real spatial frequency at each fixed sufficiently large $j$. Only then do we pass to the global equation. All operator estimates here are analytical.

## 1. The energy equation with the free particle motion eliminated

Use proper distance $x$ from the center as a common coordinate, identifying varying stars by that coordinate, and time normalized at infinity. Work at fixed odd angular degree two in the trace-reversed Cartesian tensor space $\mathcal H^1=H^1(\mathbb R^3)$ with the indicated finite angular projection. Fix a compact interval $I$ in $0<x<\infty$ strictly containing all matter radii for the stars used, including the seed. Use $L^2(I)$ for the corresponding finite set of tensor coefficients, with $dx$ measure. Equivalence with volume norms on $I$ is uniform. Coefficients in a sphere frame or Cartesian angular harmonics are related by smooth bounded matrices there. The tensor test and forcing below always include the trace reversal in [the angular note](angular.md).

For $H\in\mathcal H^1$ the forcing $X_k$ on the unperturbed gas is a bounded evaluation of $H$ and $H_x$. The only term with $H_x$ is a radial momentum force
\[
      \frac{\alpha e}{2}\,\mathrm{rev}(H_x)(K,K),
         \qquad K=p^\sharp/e . \tag{19}
\]
Basis derivatives have no $H_x$. For the unperturbed Hamiltonian flow $\Phi^s$, use the unique free tangent resolvent
\[
 Y(Z)=\int_0^\infty e^{-\lambda s}
       d\Phi^s_{\Phi^{-s}Z}\,X_k(\Phi^{-s} Z)\,ds . \tag{20}
\]
The following bounds justify this formula, uniformly for $\lambda\in\overline{\mathcal U}$.

* On the main cold shell the tangent equations along circular orbits have polynomially bounded fundamental matrices. One may use the parallel sphere frame along the great circle, keeping covariant angular momentum variations undivided by angular momentum. Length is constant, the radial components are a forced oscillator with squared frequency $\nu^2=(\alpha/e)\mathcal H_{xx}\ge0$, and phase is driven by length and radial shift. For the transverse change of plane the two components satisfy the great-circle Jacobi equation of frequency $\Omega=\mathcal H_L$ (the off-diagonal coefficients are $\Omega/L$ and $-L\Omega$). Thus the constant matrices are bounded, including at the one-sided limit $L=0$, with imaginary or zero spectrum. Unitary triangularization and finite iteration give a polynomial bound uniform in $j$, including the limiting sharp profile. These are homogeneous, **free** matrices.
* For fixed $j$, all main occupied trajectories in the positive-width gas stay within $O_j(\sigma)$ of their circular centers at all times by (S4)–(S5). Their angular great circles are traversed at variable speed. In the parallel angular frame the tangent coefficients are smooth functions of $x,p,L$ and the metric through two derivatives. They differ uniformly by $o_j(1)$ as $\sigma\to0$ from the constant cold matrices at their centers. This uses $C^1$ convergence of $\ell$ and (S2), with angular momenta bounded away from zero at fixed $j$. For any fixed $0<\epsilon<6\cdot10^{-6}$ dominate the cold polynomial by $C_\epsilon e^{\epsilon s/2}$ and use variation of constants. The perturbed matrices are bounded by $C_\epsilon e^{\epsilon s}$ for sufficiently small widths at this $j$.
* On the seed, in spatial Cartesian canonical coordinates, the blocks $\mathcal H_{qq},\mathcal H_{qp},\mathcal H_{pp}$ are $O(\tau_j^2),O(\tau_j),O(1)$. Indeed $p_{\rm orth}=O(\tau_j)$, the seed has $u,d=O(\tau_j^2)$, $\Pi,\Pi_z=O(\tau_j^4)$ and stays away from zero radius. The lapse normalization only supplies a bounded factor. In the norm of $(\delta q,\delta p/\tau_j)$ the coefficient matrix costs $C\tau_j$, giving the ordinary norm bound $C\tau_j^{-1}e^{C\tau_j s}$. For large $j$ the exponential rate is below $\epsilon$. The spatial number density is $O(\tau_j^2)$.

Pullback by the flow preserves number. Hence (20) is bounded in particle $L^2$, analytic in $\lambda$, and maps into the Hamiltonian closure by approximation and canonical pushforward. All the moments from (A2) after integration in momenta are bounded into $L^2(I)$ by the spatial density estimate and fixed angular degree. On the seed the norm of each forcing-to-moment map is $O(\tau_j)$ by the two factors $O(\tau_j)$ from evaluation and moment and the loss $O(\tau_j^{-1})$ in (20). The direct metric variation of a seed moment costs $O(\tau_j^2)$.

Define $\mathcal B(\lambda):L^2(I)\to L^2(I)$ by feeding **only** (19), with $H_x$ replaced by an arbitrary tensor $f$, through (20) and taking
\[
             F=\int e K_\mu K_\nu\,Y^x\,dN_{\rm spatial}.
 \tag{21}
\]
Here $dN_{\rm spatial}$ means the momentum measure per unit proper spatial volume at the evaluation sphere. The seed and main components act on separated intervals. The cold main $\mathcal B$ is a multiplication matrix. The smooth main $\mathcal B$ is generally nonlocal. The operator that must be inverted on this interval is $I-16\pi\mathcal B$. The factor and sign are those of (A4)–(A8). The reduction of the full equation to this inversion plus compact terms is given in §5.

## 2. Response at the orbit scale

In §§2–4 fix a target $j$. At a main cold center use
\[
  a=\alpha/e,\quad L_1=\partial_x L_c,\quad B=-\mathcal H_{xL},
 \qquad \nu^2=aB L_1,\qquad \Omega=\alpha\sqrt w/r .
\]
The coefficient $L_c$ is the circular angular momentum, $w=u/(1-2u)$, $d=m_r$ and $u=m/r$ for this target. The factors $a,L_1,B,\nu,\Omega$ are separated from zero on a compact neighborhood of the main support, with constants allowed to depend on $j$. The density may vanish. Write
\[
  t=\nu^2/\Omega^2=1-6u+d/u .
\]
This section uses $s$ for elapsed time and $t$ only for the frequency ratio. Freeze at a given proper distance. With $U=p/\sigma$, $W=(L-L_c(x))/\sigma$ in the actual smooth star, the limiting scaled equations on bounded time intervals are
\[
  \dot U=B W,\qquad \dot W=-aL_1 U,\qquad
  \frac{d}{ds}\frac{x(s)-x(0)}{\sigma}=aU.
\]
They follow from $\mathcal H_{x,0}=0$, $\mathcal H_{xp,0}=0$ and the conserved $L$. In particular the center-relative position scaled by $\sigma$ is $-W/L_1$ in the limit. The initial density in the variables $(-W/L_1,aU/\nu)$ is proportional to the circularly symmetric function
\[
          \chi\!\left(\frac{\nu^2}{2\alpha^2}R^2\right),
       \qquad R^2=(W/L_1)^2+(aU/\nu)^2 .
\]
Indeed the second derivative of $\log\mathcal H$ in proper distance at fixed $L$ is $\mathcal H_{xx}/\mathcal H=\nu^2/\alpha^2$, and the radial kinetic term is $U^2/(2e^2)$. The angular measure is uniform. This limit follows uniformly on bounded boxes from (S4)–(S6) and the uniform convergence of the first derivatives of $\ell$ to continuous limits. At points of zero density we use this same normalized oscillator distribution multiplied by the zero cold density.

Define a frozen convolution on the full proper-distance line as follows. In (19)–(21) use the cold coefficients, free tangent propagation and this normalized scaled density times the cold number density. At elapsed time $s$ the input tensor in (19) is evaluated at
\[
    x+\sigma R[\cos(\varphi-\nu s)-\cos\varphi],
\]
where $\varphi$ is uniform at each radius $R$. Keep the great-circle angular transport. Write $k$ for the physical Fourier frequency multiplied by $\sigma$. The resulting multiplier $\mathcal B_{\rm fr}(k)$ is independent of $\sigma$. We test $I-16\pi\mathcal B_{\rm fr}(k)$.

A radial momentum impulse gives subsequent radial position $a\sin(\nu s)/\nu$ times the impulse. There is no length impulse in (19). For a kernel vector of the multiplier equation the tensor is $16\pi\rho\langle K_\mu K_\nu X\rangle$, with $X$ the averaged radial response, a scalar in the odd span $(D,E)$ of (A10). If $X=0$, the tensor is zero. Inserting that tensor into (19) after multiplication by $a$ gives $\Omega^2 B_0 X$ with
\[
                     B_0=\operatorname{diag}(-2d,dw/2)
\]
by the two circle convolutions in (A10). The angular pullback is $e^{-\Omega sJ}$, $JD=E,JE=-D$. It remains to apply the oscillator Green function and the averaged spatial phase to this input.

**Positive coefficients of the oscillator response.** Write $J_n(v)$ for the real Bessel coefficients in $e^{iv\cos\varphi}=\sum i^n J_n(v)e^{in\varphi}$. Averaging the product of the shifted phase and the conjugate initial phase gives $\sum_{n\in\mathbb Z} w_n(k)e^{-in\nu s}$ where
\[
 w_n=\int J_n(kR)^2 \rho_o(R) R\,dR,\qquad
 \rho_o(R)\propto\chi(\nu^2 R^2/(2\alpha^2)),\qquad
 \int \rho_o(R)R\,dR=1 .
\]
Thus $w_n=w_{-n}$, $\sum w_n=1$. At fixed $k$ the coefficients decay faster than any power by angular differentiation. On either eigenline of $J$ the Laplace integral of $e^{-(\lambda\pm i\Omega)s}\sin(\nu s)/\nu$ with this phase is
\[
 \sum_n\frac{w_n}{(\lambda\pm i\Omega+i n\nu)^2+\nu^2}
   =\sum_{m\ge1}\frac{a_m}{(\lambda\pm i\Omega)^2+m^2\nu^2},
 \qquad a_m=m(w_{m-1}-w_{m+1}) . \tag{22}
\]
Indeed with $z=\lambda\pm i\Omega$, the coefficient of $(z+i m\nu)^{-1}$ after splitting the left side into simple fractions is $(w_{m+1}-w_{m-1})/(2i\nu)$. Pair $m,-m$ to obtain the identity. Telescoping gives $\sum a_m=1$. For $k\ne0$ the identities $J_{m-1}+J_{m+1}=2mJ_m/v$ and $J_{m-1}-J_{m+1}=2J_m'$ follow by differentiating the Fourier series in angle and argument. They give
\[
         a_m=-\frac{2m^2}{k^2}\int \rho_o'(R)J_m(kR)^2\,dR\ge0
\]
by integration by parts. The boundary at zero vanishes for $m\ge1$. At $k=0$ only $a_1=1$ remains. The monotonicity of the **energy cutoff** is used here.

Put $x_0=\lambda/\Omega$, $p=x_0^2$, $E_m=p+m^2t-1$ and $\Delta_m=E_m^2+4p$. These denominators are nonzero in $\mathcal U$. In matrix form a kernel vector must satisfy
\[
        X=\left(\sum_{m\ge1}a_m
                     \frac{E_m I-2x_0 J}{\Delta_m}\right) B_0 X .
 \tag{23}
\]
For $k=0$ this gives the cold determinant (A11). For general $k$ it tests the finite-width response at the scale where pointwise cold inversion would fail to approximate the operator in norm.

## 3. No local obstruction near the oscillatory frequency

We show that (23) is impossible for $X\ne0$ throughout $\overline{\mathcal U}$, for all real $k$ and all sufficiently large targets. The proof uses only $a_m\ge0$, $\sum a_m=1$.

If $t\ge1+dw/2$, set $v_m=\sqrt{a_m}(E_m I+2x_0 J)^{-1}B_0 X$, so $X=\sum\sqrt{a_m}v_m$. Pair the equations for $v_m$ with $v_m$, sum, multiply by $\bar x_0$ and take real parts. The skew term vanishes. Division by $\Re x_0$ gives
\[
  0=|x_0|^2\sum_m |v_m|^2+
       \sum_m (m^2t-1)|v_m|^2-X^*B_0 X .
\]
The last two terms together are nonnegative by Cauchy–Schwarz. All sums converge by the quadratic denominator growth in the inverse. This excludes the kernel.

For the other case it is enough to use the following bounds except near the inner vacuum boundary, where the direct bound $2d\Omega^2/(\Re\lambda)^2$ for the norm of the right side of (23) tends to zero. This direct bound follows from $|\sin(\nu s)|/\nu\le s$ before (22). The bounds are
\[
  |p|\le .004,\quad .328\le t\le 1.02,\quad
      d\le .13,\quad w\le .18,\qquad
  d\le .112(t-.328)\ \text{if }t<.70 . \tag{24}
\]
To justify coverage, take any sequence of proposed failures as $j\to\infty$, passing to a limit of the radii of their main centers. At $r=1$ use the direct bound. At an interior limit $d/u=2/(r-1)$ and $u<.13$. For $r\le3$ one has $t\ge1.22$, excluding the other case. For $3<r<5$, $t>.72$, $d<.13$ and $.109<u<.13$. At the outer endpoint the limiting $u$ lies strictly between $.109$ and $.112$, and $0\le \lim d<.06$ after a subselection. In that case for all large indices $u<.112$, whence $t\ge1-6u>.328$ and $d=u(t-1+6u)\le .112(t-.328)$. Thus the additional collar bound in (24) holds wherever needed. On the limiting interval $[3,5]$, $w<.18$, $\alpha\ge\alpha(5)(3/5)^{1/5}>.78$ and $\Omega>.057$. Thus $|\lambda|<.0035$ gives the indicated strict upper bound for $|p|$, with room for convergence. The upper bound on $t$ follows from the case assumption. Centers outside the main support give zero feedback.

Here is a direct scalar check of (24). Let
\[
 A=a_1,\quad H=\sum_{m\ge2}a_m E_m/\Delta_m,\quad
 K=\sum_{m\ge2}a_m/\Delta_m,\qquad c=d(1-w/4),\quad Q=d^2w .
\]
Multiplying the determinant in (23) by $\Delta_1$ gives the holomorphic function of $p$
\[
 D(p)=\Delta_1 L+2c A E_1-Q A^2-2Q A(E_1 H+4pK),
 \qquad L=1+2cH-Q(H^2+4pK^2).
 \tag{25}
\]
This uses $\det B_0=-Q$ and $\operatorname{tr}B_0=-2c$. The first-harmonic pole is removed even when $A$ is small. We verify $\Re D'(p)>0$ on $|p|\le h=.004$. Since $D$ is real on the real diameter, integration along a vertical segment then gives $\Im D(p)>0$ for $\Im p>0$.

For $t\in[l,r']$ use $b=4l-1$ and $D_b=b^2-(4+2b+h)h$. The bounds for $|H|,|K|,|H'|,|K'|$ respectively are
\[
  M=\frac{b+h}{D_b},\quad N=\frac1{D_b},\quad
  P=\frac{4h+(b+h)^2+4(b+h)}{D_b^2},\quad
  R=\frac{4+2(b+h)}{D_b^2}.
\]
Indeed apply the triangle inequality with $m^2t-1$ in place of $b$. Each ratio decreases there, as is also seen by dividing numerator and denominator by equal powers of $b$ to normalize the leading denominator coefficient. Use $e=\max(|l-1|,|r'-1|)+h$, $d_0$ an upper bound on $d$ and $q=.18d_0^2$. The loss in $\Re D'$ from $4-2e$, discarding the positive term $2cA$, is at most
\[
\begin{split}
 &(4+2e)\{2d_0 M+q(M^2+4hN^2)\}\\
 &+(e^2+4h)\{2d_0 P+q(2MP+4N^2+8hNR)\}\\
 &+2q(M+eP+4N+4hR).
\end{split}
\]
The following loose upper bounds are by [direct rational substitution](persistence.py), with [recorded fractions](persistence.txt). All decimals are rationals.

| $l$ | $r'$ | $d_0$ | loss below |
|---:|---:|---:|---:|
| .328 | .35 | .0025 | .65 |
| .35 | .40 | .0081 | .92 |
| .40 | .50 | .0193 | .74 |
| .50 | .70 | .0417 | .57 |
| .70 | 1.02 | .13 | .74 |

Thus the determinant cannot vanish. This proof includes the smooth low-density collar near $r=5$ where simply using the sharp matter-side restoring frequency throughout would be incorrect.

## 4. Inversion for the smooth main shell

We detail the passage from frozen multipliers to an $L^2$ inverse. In this section constants may depend on the fixed sufficiently large $j$. Consider a compact proper-distance interval $I_m$ containing the main support with a buffer and contained in the interior of the circular-center construction. This is possible by the collars in (S5), with the target support compact in $1<r<5$. The seed is separated from $I_m$. All matter in this section refers to the main component. Extend its operator by zero to the line and work in a fixed angular basis.

**Finite-time kernels.** Truncating (20) to $0\le s\le S$ costs $o_{S\to\infty}(1)$ in operator norm uniformly for small $\sigma$, by §1. The frozen convolutions have the same property by the polynomial bound and translation invariance. At finite $S$ write the exact main response as
\[
  \int_0^S\!\int_{[-C,C]^2} A_\sigma(x,U,W,s,\lambda)\,
          f(x+\sigma\,d_\sigma(x,U,W,s))\,dU\,dW\,ds . \tag{26}
\]
The coefficient matrix includes the density, exponential, impulse, tangent propagation, angular integral and output weights. Here $d_\sigma=(x(-s)-x)/\sigma$ using the actual free orbit. All coefficients converge uniformly to the frozen coefficients at the **output** position $x$. To see this, (S5) gives a uniformly convergent scaled density on a box with a support margin. The dependence of the trajectory and its tangent on bounded time intervals uses uniform convergence of the metric through two derivatives on this buffer. Angular travel converges to $\Omega s$ uniformly, and the differential of the flow converges to the circular tangent propagator. Projection to fixed angular degree then gives the claimed convergence. The limit at an endpoint of the density support includes a zero factor. Keeping the number density in (26) avoids division by it.

The scaled shift converges uniformly, with its first derivatives in $(U,W)$, to the linear form
\[
     d_0=-\frac{a\sin(\nu s)}{\nu}U+
                     \frac{1-\cos(\nu s)}{L_1}\,W . \tag{27}
\]
Indeed the derivatives of $d_\sigma$ in these two arguments are the unscaled position derivatives in $p,L$ of the backward flow at fixed initial position. The $1/\sigma$ cancels. The initial center stays exactly circular. Convergence of the flow differential on the box and integration from the origin give the assertion. This argument also applies off the occupied subset of the box for bounded $S$, since these initial data are within $O_j(\sigma)$ of circular ones and stay inside a larger buffer. Formula (27) agrees with the phase used in §2.

For $0<\delta<1$ omit the times where $|\sin(\nu(x)s/2)|<\delta$. Their measure is at most $C_S\delta$ uniformly in $x$ since the cold $\nu(x)$ has a positive minimum on $I_m$. For the exact kernel the omitted operator costs $O_S(\sqrt\delta)$ in $L^2$. Apply Cauchy–Schwarz in elapsed time and the number measure at each output point, using bounded weights on $[0,S]$. The factor from the omitted times is at most $C_S\sqrt\delta$. For the second factor integrate the square of $f(x(-s))$ in number and $s$ over all times up to $S$, using invariance and bounded spatial density. This avoids any assumption of a uniform density for the projected trajectories at fixed momenta.

On the retained set at least one coefficient in (27) has modulus bounded below by $c\delta$. Split according to the larger coefficient. In that variable change to the scaled shift $v=d_\sigma$ in (26). By uniform convergence of the two derivatives the change is strictly monotone with inverse derivative bounded by $C/\delta$. The box can be enlarged once to keep a zero collar on the coefficient supports. Thus the pushforward densities in $v$, extended by zero, converge uniformly to the corresponding frozen ones on the retained set. More explicitly the inverse on the overlap differs by at most $C\|d_\sigma-d_0\|_\infty/\delta$, the Jacobian converges uniformly and the limiting integrand is uniformly continuous. The intervals gained or lost at the ends lie in the zero collar for sufficiently small widths. Integration of the other momentum variable and time gives a kernel of the form
\[
            \int K(x,v,\lambda) f(x+\sigma v)\,dv
\]
with $v$ in a fixed bounded set. The $L^2$ operator norm of the error is at most the length of that set times the sup norm error in $K$, by translation invariance and Minkowski. The limiting retained kernel is continuous in $x,\lambda$ in sup norm in $v$. One can use continuous weights on the two changes of variables supported where the chosen coefficient exceeds half the larger one. At fixed $x$, the threshold times of the sine cutoff form a null set. Dominated convergence applied to the sup norm in $v$ then gives continuity.

These observations prove the following local comparison, for any $\eta>0$. First take $S$ large, then $\delta$ small, then take a sufficiently small fixed neighborhood of any center $x_i$, then $\sigma$ small. The operator restricted to outputs there differs in norm by at most $\eta$ from the frozen convolution at $x_i$. For this comparison the omitted times of the **constant** convolution cost $O_S(\delta)$ by translation invariance. The same estimate holds on inputs supported on a slightly smaller neighborhood. Indeed all the displacements in (26) are $O_S(\sigma)$, and even over the full orbit the occupied main displacements are $O_j(\sigma)$ by (S4). Frozen displacements also have this bound. A cutoff in a vacuum collar causes no additional boundary term.

**Uniform lower bounds.** For the frozen convolutions the matrix multipliers tend to zero uniformly as $|k|\to\infty$ in (21). To verify this, truncate in $s$ and remove the bad times as above, now at each frozen center. The retained scaled kernels form a compact family in $L^1(dv)$ by continuity, uniform bounded support and compactness in $x,\lambda$. The Riemann–Lebesgue lemma on a finite net proves the assertion, since the discarded norm is arbitrarily small. For bounded $k$ the multipliers are continuous by their integral representation. Section 3 and compactness therefore give a uniform positive lower bound $\gamma$ on the least singular value of $I-16\pi\mathcal B_{\rm fr}(k)$, including vacuum. By Plancherel this bounds each corresponding line operator and its adjoint from below.

Take a finite smooth partition with $\sum_i\chi_i^2=1$ subordinate to the smaller neighborhoods above and the exterior vacuum, using $\eta<\gamma/(32\pi)$. For the main operator the commutator with each $\chi_i$ has norm $o(1)$ as $\sigma\downarrow0$, by the $O_j(\sigma)$ displacements and the same number-measure estimate as for (20), now with the Lipschitz difference of the cutoff. The local comparison on inputs gives
\[
       \|(I-16\pi\mathcal B_\sigma)\chi_i f\|_2
                     \ge(\gamma/2)\|\chi_i f\|_2 .
\]
The comparison on outputs gives the same estimate for the adjoint acting on $\chi_i f$. Sum squares and use the commutators to bound both operators below by $\gamma/3$ for sufficiently small $\sigma$. Thus the main operator is invertible, with bounded inverse uniformly over $\overline{\mathcal U}$ and all sufficiently small widths for this target. The line estimate restricts to $I$, since the actual response has both its inputs and outputs on the matter. Adding the seed on its separate interval preserves the conclusion by the small norm in §1.

**Strong convergence.** For each fixed input in $L^2(I)$, (26) converges to the cold response of the target, uniformly in $\lambda$. Use continuous inputs first, since shifts then disappear on finite time intervals, and extend by uniform boundedness. The seed shape and mass are unchanged at fixed $j$, with only the lapse normalization converging. Its response converges strongly by the same finite-time argument for continuous inputs and the uniform tail estimate. These arguments apply also to all the undifferentiated moments in (A2), whether driven by $H$ or by $H_x$. Strong convergence of the principal inverses follows by the resolvent identity. When the input depends continuously on $\lambda$, uniformity follows by a finite net on the compact input image.

For the comparison from intermediate targets to the sharp cold graph, the cold main multiplication matrices have uniformly bounded inverses by (23) at $k=0$. One can also see uniformity directly. The matrices are continuous in the bounded circular coefficients up to $L=0$ by the polynomial bound of §1. For $u>0$ the determinant reduces to (A11) with positive stiffnesses $t+2d,t-dw/2$ and has no root for $\Re\lambda,\Im\lambda>0$. At the inner limiting vacuum the response vanishes. The one-sided outer layers likewise have $0<u<1/6$ and $0\le d\le .13$. Compactness gives the uniform bound. All main moments converge strongly by a.e. convergence off the edges and domination, with the seed contributing $o(1)$ in norm. The same assertions hold for the inverses.

## 5. Compact reduction and persistence

Here is the operator argument to pass the complex zero through each of the two comparisons. It uses strong convergence plus **collective compactness** of the lower order terms. Strong convergence alone would be insufficient.

Use $S H=H_x|_I$ and a fixed bounded right inverse $J_0:L^2(I)\to\mathcal H^1$ given by a primitive of the zero extension in $x$ cut off beyond $I$. Thus $S J_0=I$ in operator notation. Let
\[
        P_\lambda=\lambda^2\alpha^{-2}
                     -\partial_i(\gamma^{ij}\partial_j)
\]
in spatial Cartesian components as in the operator note §2. It is an isomorphism $\mathcal H^1\to\mathcal H^{-1}$ by taking the real part after multiplication by $\bar\lambda$. Its inverse is uniformly bounded in both limits on $\overline{\mathcal U}$. It converges in operator norm in each comparison by uniform convergence of the lapse and spatial metric. On finite intervals this follows from the static equations and proper-distance identification. At infinity it follows from the common Schwarzschild decay $\alpha-1=O(1/x)$, $\gamma^{ij}-\delta^{ij}=O(\log(x)/x)$ with bounded masses and matching radii in a compact interval.

After (20), the reduced wave equation is exactly of the form
\[
      P_\lambda (I-16\pi J_0\mathcal B S)H+\mathcal C(\lambda)H=0 .
 \tag{28}
\]
Indeed the differentiated force term on the right is $-16\pi\partial_x F$ in the convention of the operator note §2. The part from (19) is $-16\pi\partial_x\mathcal B S H$. The difference between $P_\lambda J_0 f$ and $-\partial_x f$ is a bounded compactly supported $L^2$ expression in $f$ for these finite harmonics, including the derivative of the primitive cutoff. Here $f$ is extended by zero and the second derivative is taken distributionally, so the endpoint jumps are included. The radial second derivative has coefficient $-1$. The remaining angular and first order coefficients are bounded on the support of $J_0$.

We justify that the collection $\mathcal C:\mathcal H^1\to\mathcal H^{-1}$ is collectively compact (the union of images of the unit ball has compact closure) and converges strongly in each limit, uniformly on the compact parameter set.

* Terms in bounded compactly supported $L^2$ sets are precompact in $\mathcal H^{-1}$ by the dual of local Rellich compactness. This treats the primitive error just described, every regular particle term of (A2), and metric terms of order at most one on compact sets. Their strong convergence on fixed inputs follows from §4 and the metric convergence through bounded second derivatives almost everywhere. These metric bounds follow from (S2), $r_{xx}=(u-d)/r$, convergence of $d$ away from the original edges and the pressure bounds of the sequence note. Exterior metric terms of order at most one have uniformly decaying coefficients in Cartesian coordinates after subtracting $P_\lambda$, so their tails are small in norm.
* The remaining differentiated moment in (A2) is driven only by **undifferentiated** $H$. Restriction to $I$ is compact $\mathcal H^1\to L^2(I)$ by Rellich. Its composition with the forcing-to-moment maps is collectively compact into $L^2(I)$ by their uniform boundedness and strong convergence, using a finite net on the input closure. Then use the bounded derivative into $\mathcal H^{-1}$. These compactness statements can equivalently be applied to any converging sequence of widths or targets together with its limit, which is all that is needed.

The remaining principal factor has explicit inverse
\[
  (I-16\pi J_0\mathcal B S)^{-1}
        = I+16\pi J_0(I-16\pi\mathcal B)^{-1}\mathcal B S .
\]
By §4 it is uniformly bounded and strongly convergent in each comparison, with constants allowed to depend on $j$ in the first. All operators used in (28) are analytic in $\lambda$, by the absolutely convergent integrals or bounded inversion. Multiplying (28) on the left by the two principal inverses gives $I+\mathcal K(\lambda)$ on $\mathcal H^1$. The compact term $\mathcal K$ still converges strongly and is collectively compact, by the same finite-net argument.

**Persistence without norm convergence of the particle response.** Take a closed disk inside $\mathcal U$ with the limiting equation invertible on its circle. For a converging sequence and limit choose a common finite-rank orthogonal projection $P$ with $\|(I-P)\mathcal K\|<1/2$ on the entire disk by collective compactness. Write $Q=I-P$. The block $I_Q+Q\mathcal K Q$ is invertible on $Q\mathcal H^1$ by a uniformly convergent series. Elimination gives the finite matrix
\[
 I_P+P\mathcal K P-
   P\mathcal K Q(I_Q+Q\mathcal K Q)^{-1} Q\mathcal K P .
\]
Its entries converge uniformly on the disk, by strong convergence on fixed inputs, uniform bounds, the series and finite nets on compact parameter images. Its determinant detects precisely the kernels of (28). If the limiting disk contains an isolated zero then for all sufficiently late indices the circle is invertible and the disk contains a zero, by the argument principle. This finite matrix is an exact elimination with an invertible complementary block.

For the limiting sharp profile, (28) is singular exactly at the matching zeros by §6 below and the operator note §§2–3. In particular its zeros are isolated there. First apply the disk argument to the intermediate targets as $j\to\infty$. Then fix one such target with an invertible circle and an interior zero and apply the argument again as $\sigma\downarrow0$ at this target. Shrinking the disks gives the asserted sequence. The second application never requires uniform rates in the target index for the bounded-time kernel convergence or for localization.

## 6. Why the kernels and resolvents are physical

**Bianchi at the cold jump.** A kernel of (28) gives a reduced harmonic solution with $H\in H^1$, $H_t=\lambda H$ and $Y$ from (20). To distinguish gauge from the invariant curl, let $\mathfrak c_\nu=\nabla^\mu H_{\mu\nu}$. It belongs initially to $L^2$. Both in the smooth and cold cases it satisfies
\[
           (\Box+\mathrm{Ric})\mathfrak c=0                 \tag{29}
\]
distributionally on the entire spacetime, with time factor $e^{\lambda t}$. We spell out the sharp case.

Write the linearized unreduced equation as $\mathcal E=\delta G-8\pi\delta T$. On a spacetime test against a covector derivative, the background geodesic identity is the total time derivative of $p^\nu\Phi_\nu$ in the particle integral. Varying under the integral with (A1)–(A2) gives the variation of that same total derivative. Indeed all derivatives of the particle test are ambient derivatives, and the linearized tangent equation differentiates the pairing along the unperturbed trajectories. Time integration with compactly supported tests kills the total derivative. For the cold graph these trajectories stay on their original radii. The integrated coefficients of $H,\partial H$ and $Y$ are controlled by the bounded number density and the energy norm. The use of (A1) along the angular trajectories is justified in weak form by angular transport, or directly from (20). No spatial integration by parts on a truncated matter interval with a discarded endpoint is involved. In particular (A2) includes the entire distribution $-\partial_x F$ with the zero extension into vacuum. This gives $\delta(\nabla^\mu T_{\mu\nu})=0$ in the weak identity including the variation of the connection and index raising.

The corresponding geometric identity $\delta(\nabla^\mu G_{\mu\nu})=0$ holds for the $C^{1,1}$ background and $H^1$ perturbation as in [the angular note](angular.md). In local smooth approximation the background and first derivatives converge locally uniformly, the second derivatives converge strongly in every finite local $L^p$ with a uniform bound, and the perturbations approximate in $H^1_{\rm loc}$. Test the divergence in weak form and integrate the second perturbation derivatives once. Products remaining against the test involve at most one perturbation derivative and bounded background second derivatives, so pass by the indicated convergence. The same approximation proves the divergence formula for the gauge terms with $\mathfrak c\in L^2$ by placing derivatives on tests. Since the background satisfies $G=8\pi T$ almost everywhere, the connection and index variations cancel on subtraction. Thus $\nabla^\mu\mathcal E_{\mu\nu}=0$ gives (29) including the material jump. The intermediate targets obey the same argument with the additional smooth seed.

**Uniqueness for (29) at this regularity.** By parity $\mathfrak c$ is an axial tangential covector. For a tangential degree-two mode the Ricci eigenvalue is $4\pi(\rho-p_{\rm rad})\le d/r^2$ with $d<1$ throughout the stars considered. The spatial covariant gradient controls $5/r^2$ times the squared norm by the rough angular eigenvalue, with additional nonnegative normal components. The time covariant derivative is ordinary time differentiation on this sector. For the negative of (29) at frequency $\lambda$, the weak form on spatial $H^1$ uses volume $\alpha\,d{\rm vol}_\gamma$ and terms
\[
      \lambda^2\alpha^{-2}|u|^2+|D u|^2
                      -4\pi(\rho-p_{\rm rad})|u|^2
\]
on the diagonal. After multiplication by $\bar\lambda$ its real part is coercive. The adjoint at $\bar\lambda$ has the same property after the conjugate rotation. For arbitrary $L^2$ data in this sector solve the adjoint equation in $H^1$. The solution belongs to $H^2$ by the spatial elliptic estimate for uniformly elliptic Lipschitz principal coefficients and bounded lower coefficients. One can use the whole Cartesian spatial connection Laplacian with lapse weight, which preserves the sector, and spatial difference quotients. The lower terms are $L^2$ on $H^1$, the principal coefficient commutators are bounded by the Lipschitz constants times the first derivatives, and ellipticity bounds the gradients of the difference quotients uniformly. The projection commutes with the operator, so this full spatial regularity argument applies to the projected weak solution. Approximate the adjoint solution in $H^2$ by smooth compact tests projected to the sector. Their images converge in $L^2$, hence the distributional equation paired with $\mathfrak c\in L^2$ forces it to vanish. This proof includes the jump without assuming initial $H^1$ regularity of $\mathfrak c$. The same coercivity rules out a nonzero pure gauge harmonic eigenmode, whose angular gauge vector is recovered from the $tA$ component divided by $\lambda$.

Consequently any kernel at the sharp limit is constrained, in the canonical closure by (20), and meets the matching test of the operator note §3. Conversely a matching zero there gives a harmonic energy eigenstate, whose particle response must equal (20) by uniqueness of the free tangent resolvent. In particular invertibility of the sharp **reduced** pencil on the enclosing circle follows by the compact reduction. The same gauge argument proves physicality of the smooth eigenstates.

**Resolvents on the constrained subspace.** For inhomogeneous smooth-star energy data one eliminates the wave velocity and the free tangent by the same resolvent. The extra terms are bounded in $\mathcal H^{-1}$ by the moment estimate. The distributional evolution equations give the generator domain as in the sequence note (S10)–(S11), since the combined right sides equal the spectral parameter times the state minus the prescribed energy data. In particular the wave velocity is $H^1$. The finite matrix in §5 gives isolated singularities and finite-rank principal parts in the disk.

To see restriction to the physical space directly, let $\mathcal Q$ send a reduced Cauchy state to $(\mathfrak c,\partial_t\mathfrak c)$ using its reduced evolution for the time derivative. This is bounded into $L^2\times H^{-1}$, since the wave acceleration has at most the derivative of an $L^2$ moment in the matter source. In the odd sector $\mathcal Q=0$ is precisely gauge plus the normal Einstein constraint by (A3). In particular $2\mathcal E_{tA}=\partial_t\mathfrak c_A$ on reduced evolution, since the temporal component of the divergence is zero and $\Gamma^\mu_{tA}=0$. For every reduced homogeneous evolution the pair solves the Cauchy system of (29), by Bianchi as above. This holds for energy data by testing the equations and passing by continuity. If $\mathcal A$ is the reduced generator and $\mathcal G$ the gauge-wave generator in distributional notation, then $\mathcal Q\mathcal A Z=\mathcal G\mathcal Q Z$ for $Z$ in the generator domain, by differentiating this identity of evolutions. For constrained forcing $F$ and $(\lambda-\mathcal A)Z=F$ it follows that $(\lambda-\mathcal G)\mathcal Q Z=0$. The uniqueness just proved gives $\mathcal Q Z=0$. Canonical particle forcing also stays in the Hamiltonian closure under (20), including the external tangent input. The reduced inverse therefore restricts on the disk off the isolated zeros. This requires no path of invertible principal symbols from the disk to large real part. The growing states have the energy regularity of the sequence note. We have not proved arbitrarily many derivatives of the kinetic eigenfunctions.

## 7. Both real observables at the discrete mode

One can ensure that on a sequence of positive-width stars, the **same real solution** has both observables bounded below by $c e^{(\Re\lambda_\sigma)t}$ at all $t\ge0$, with $c>0$ independent of the selected sequence index after discarding finitely many terms. Here $\lambda_\sigma$ denotes the complex eigenvalue of this note, distinct from the real comparison rate in [the sequence note](sequence.md). These are unit initial data in (S9) obtained from the eigenstates. They need not be compactly supported or smooth. We give the details to address the possibility that taking a real part periodically kills one signal.

At a sharp cold kernel fix one nonzero angular coefficient of its matching column in the operator note (5)–(7). Use $h,j,Y,Z_1$ there and re-use $p=(\lambda r/\alpha)^2$. In the vacuum core the regular column satisfies
\[
            (r^2 j_r)_r-6j=(\lambda^2/\alpha(1)^2) r^2 j .
\]
Multiply by $\bar j$ and integrate from zero to one. The regular behavior is $j=O(r^2)$, and
\[
    \Im(j_r(1)\overline{j(1)})
       =\Im(\lambda^2)\alpha(1)^{-2}
                         \int_0^1 r^2|j|^2dr>0 .
\]
Thus $j(1)\ne0$ and its logarithmic derivative has strictly positive imaginary part. This persists at the matter-side trace since the feedback coefficients vanish there. The curl coefficient is $\alpha C/r^4$, $C=r^2j-8\pi NL X_D$ in the notation of the operator note. Near $1$ the correction is $O(d\,w)=O((r-1)^3)$ (here $N=r^2\rho/e$), since $X_D=r\sqrt w\,Y$ and the particle inverse is regular at fixed $\lambda$. The imaginary part of the curl logarithmic derivative at $1+$ is therefore positive as well.

The shear coefficient of the operator note (3) is a positive real radial factor times $\lambda(Y-Z_1)$, since $\lambda X_D-\Omega X_E=\lambda r\sqrt w\,(Y-Z_1)$. By (5), $Z_1=O(w)$ and $Y=j/(p+B_{\rm off})+O(w)$ with $B_{\rm off}=d(1+4w)-6wu$. Here $w=O((r-1)^2)$, $B_{\rm off}(1)=0$ and $(B_{\rm off})_r(1)=2(1331/1536)>0$. Thus the imaginary logarithmic derivative of $Y-Z_1$ at $1+$ equals
\[
       \Im(j_r/j)(1)- (B_{\rm off})_r(1)\Im(1/p(1))>0 ,
\]
using reality of $p_r/p$ and $\Im p>0$. Each of the two observable profiles is real-analytic in $1<r<5$ by the cold matching equations. A constant phase rotation making the real part identically zero on $3<r<4$ would do so on the entire connected shell, contradicting the nonconstant phase at the inner trace. Hence each real part is nonzero as an annular distribution at **every** phase. The same test applies to a nonzero angular component of any eigenstate, since the angular basis may be chosen real.

Normalize kernel vectors by $\|H\|_{\mathcal H^1}=1$. In each comparison in §5, every sequence of such vectors has a strongly convergent subsequence in $\mathcal H^1$ by $H=-\mathcal K H$ and collective compactness. Its limit is a normalized kernel vector at the limiting parameter. The curl passes strongly in $L^2$ locally and the shear at least in $H^{-1}$ by (A2), strong convergence of the moments in §4 and the bounded radial derivative map from $L^2$ to $H^{-1}$. These statements may be made on a fixed smaller open interval of proper distances strictly within the limiting measurement annulus, common to all nearby stars. The nonconstant phase argument holds on that interval too. By compactness of the phase circle and the normalized limiting kernel, the lower bounds in these two norms persist first for the intermediate targets, then for sufficiently small widths at each chosen target. Indeed any loss of a fixed fraction of the limiting minima would pass along a subsequence of kernels and phases to the preceding limit. On each actual smooth star the shear belongs to annular $L^2$ by the Hamiltonian estimate (S14), so the $H^{-1}$ lower bound gives the required $L^2$ lower bound.

The full (S9) norms at this normalization are uniformly bounded. In §1 the polynomial bound is uniform for all cold targets, and by taking the width small enough at each index the same fixed exponential majorant applies to smooth free tangents on the main component. The seed loss $\tau_j^{-1}$ in (20) is offset by the evaluation factor $O(\tau_j)$ there. Thus the real part of the complex Cauchy state at any initial phase can be normalized to unit energy while retaining fixed positive lower bounds. Its exact time dependence is $e^{(\Re\lambda_\sigma)t}$ times the real part at the phase advanced by $(\Im\lambda_\sigma)t$, proving the statement. In particular any fixed rate below $\Re\lambda_0$ is attained as a lower exponent on all sufficiently late stars in the selected sequence. This rate is much smaller than the transient rate of [the sequence note](sequence.md).

## 8. Failure tests

Three points particularly matter for this argument.

* A fixed smooth input sees the $k=0$ response in the cold limit. The bounded inverse used in (28) has to control inputs with $k$ of order one and arbitrarily large. Formula (22) and the uniform truncation in §4 supply this step. No convergence in operator norm of the raw response to cold multiplication is claimed.
* If the cutoff increased in energy over part of its support, the integration by parts giving $a_m\ge0$ could fail. A different stationary family would require its own local test. Even here, only the rectangle $\mathcal U$ is covered.
* The low density collar has $t$ much smaller than the interior sharp matter values. The last condition in (24) ties that low frequency ratio to a small coupling. The estimate is made before the collar disappears. The sharp matching calculation and all interval checks on the cold star do not by themselves establish this persistence conjecture.
