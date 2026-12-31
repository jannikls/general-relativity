# Radiation subtraction in a common chart

For the small data of [GLOBAL](GLOBAL.md), let \(p_s=G(s)\) and \(Q=-p,\ q=-s\). The formula in the question **fails** for the allowed initial normalization \(q(0,\rho)=\rho\). The precise positive result here uses
\[
 J_*=\xi(\rho/(1+t))\,\rho^{-2}
     [A_Q^2-(A^2)_{QQ}/6]\,dQ\,dQ ,
 \qquad
 \|(S_1-J_{*1})-(S_2-J_{*2})\|_{L^1([0,\infty);H^6(\mathbb R^3))}
 \le C(D_1+D_2)D_{12}.                                      \tag{12}
\]
The same letter \(A\) denotes the limit expressed in either label. Component norms use \(t,x=\rho n\) and Euclidean spatial measure. The constant may depend on the fixed cutoff and the annulus. This theorem uses the invariant sector and zero displacement specified in GLOBAL. [The counterexample](BREAKER.md) to the proposed general estimate only requires that this sector be allowed.

## 1. Mass, chart and comparison rules

Set
\[
 R_M(z)=z+2M\log(z-2M),\qquad p(-3)=-R_M(3).
\]
On \(s\le-3\) we have \(p=-R_M(-s)\) by the vacuum solution. On \(s\ge-3\), \(|p-s|\lesssim D^2\) by (11), also with differences of degree two. \(G\ge1\) and its differentiated bounds give a smooth inverse on the whole line by differentiating \(p(s(p))=p\). For \(s\le-3\) the profile vanishes and differences of \(p\) grow at most logarithmically in \(-s\). Around the moving endpoint \(s=-3\) all profile jets vanish. These facts give the affine profile estimates claimed in GLOBAL.

We give chart details to remove freedom in the lapse and the identification of the slices. At \(r\ge1\) use the preliminary time \(T=p(s)+R_M(r)\). At \(r\le1/4\) use the polar time \(\tau\) of GLOBAL, interpolating with a fixed smooth function of \(r\) on the intervening annulus. The polar ODE can be used there as well, since the initial curve \(s=-r\) is one of its integral curves. Its derivative and inverse estimates follow by the displayed exponential in GLOBAL. On this bounded annulus both times differ from \(s+r\) by \(O(D^2)\) with derivatives. Write \(T_i(r)=T(-r,r)\), \(U_i(r)=T_s(-r,r)\). With \(\eta=1\) near zero and \(0\) from \(1/8\) onwards take a smooth positive \(\ell(r)\) equal to one up to radius 3 and \(r\) from 4 on. Use
\[
 t=T-\eta((s+r)/\ell(r))T_i(r)+
      \eta((s+r)/\ell(r))(s+r)\,[\sqrt{g_e(-r)}-U_i(r)],\qquad
 \rho=r C .                                                   \tag{13}
\]
At the edge \(t=0,\ t_s=t_r=\sqrt{g_e},\ \rho_r=1,\ \rho_s=0\), so the lapse is one and shift zero in \(j\). The correction vanishes near the center by the vacuum triangle. In the far vacuum \(T_i=0,\ U_i=1/f_i(r)\), so the adjustment of the time derivative is \(O(M/r)\). The switch on scale \(r\) gives one more inverse power per derivative of this adjustment at infinity. The end has common asymptotic time. For a variation supported strictly inside a tested wedge (13) is used only there. Where \(B\ne0\) a Jordan areal radius for later slices and shift zero need not be compatible at \(t=0\) because \(N_j\rho\) may be nonzero. One can keep the initial lapse and shift in a nonareal continuation of that interior. Only initial areal gauge is needed there.

Here and below all small \(O\)-bounds on metric perturbations also have the degree-two difference bound at fixed \((s,r)\). The derivative matrix of (13) differs from that of \((s+r,r)\) by \(O(D^2)\) uniformly. Indeed \(\rho-r=O(D^2 r/(a^2 w^2))\) by (8), and differentiating retains \(O(D^2/(a^2w))\) for \(r\ge1\). On the vacuum use \(C=1\). The first derivatives of \(R_M-r\) are bounded for \(r\ge1/4\) and small mass. Hence \(t_s>0\), its levels are spacelike by (2), and \(\rho\) increases strictly from zero to infinity on them. For each fixed \(r\), \(t\) runs from zero to infinity. These facts prove global invertibility and complete spatial charts with uniformly comparable spatial metrics.

For \(r\ge4,\ s\ge-3\) the exact relation is
\[
 Q=R_M(r)-t=R_M(\rho)-t+O(D^2/(a^2w)).
 \tag{14}
\]
In the radiating part \(s\ge-3\) the inverse coordinate differences at fixed \(t,\rho\), through eight differentiations, satisfy
\[
 |\delta(s,r)|\ \lesssim\ dD_{12}\,[1+\log(2+t)],\qquad d=D_1+D_2,       \tag{15}
\]
locally in data at each \(t\), including points near \(s=-3\). For the undifferentiated map use (13), \(|\partial_M R_M(z)|\le 2\log z+.56\) for \(z\ge1,\ 2M\le1/8\) by direct differentiation, and \(|M_1-M_2|\lesssim dD_{12}\). Here \(\rho\lesssim1+t\) on the support by \(s\ge-3\). A uniformly bounded inverse derivative gives (15), also directly by subtracting the flat linear map with Lipschitz error less than \(1/2\) on the convex \((s,r)\) domain. For derivatives differentiate the two inverse identities. Each new top derivative is solved for with the same inverse matrix, and the difference of an evaluated coefficient costs its fixed-label difference plus its next derivative times the displacement. All these coefficients are bounded by (8)–(11) and (13), including derivatives of \(\tau\) obtained by integrating the differentiated ODE over length at most one. This proves (15) inductively with only one log since only one factor is differenced. Also \(d\rho/ds|_t=-1+O(D^2)\), and \(\partial_t Q=-1+O(D^2/(a^2 w))\) in (14) at fixed \(\rho\). In particular the shell Jacobian cannot remove a nonzero leading profile.

## 2. The coefficient from the field equation

For \(t\) large in \(\rho\ge(1+t)/2\) it suffices to work on \(s\ge-3\) where \(w\asymp r\asymp\rho\asymp1+t\). In the common chart,
\[
 j-\eta_{\rm flat}=O(D^2/r),\quad
 \partial j=O(D^2/r),\quad
 u=A(Q)/\rho+O(D/r^2).
 \tag{16}
\]
These estimates include eight derivatives of the first and last entries, seven of the middle, and one spare derivative for comparison. To see the metric bound, first use \(p,r\), where the radial block entries are \(-gb/G^2,-g/G,0\) before multiplication by \(C^2\). Apply (11), \(R_M'=1+O(D^2/r)\), and \(\rho-r=O(D^2/r)\) with derivatives. In \(t,\rho\) the angular block is exactly \(\rho^2 d\omega^2\). Passing to Cartesian components uses bounded angular factors and derivatives costing \(O(1/\rho)\). For the last bound use \(\rho u=\sqrt6 r\sinh(\psi/\sqrt6)\), (11) and \(r|\psi|^3\lesssim D^3/r^2\). Differentiated versions follow by products with bounded inverse Jacobians. Also \(|dQ|\lesssim1,\ \partial^2 Q=O(1/r)\) with derivatives by (14). All statements comparing the errors in (16) hold locally in data with the degree convention of GLOBAL times \(1+\log(2+t)\) by (15). For \(\partial^2 Q\) the flat Hessian of \(\rho-t\) cancels from the difference. One can equivalently differentiate the composed expressions at fixed labels first, keeping the small factors, then use (15). The extra derivative never differentiates a log more than once in a difference.

Write \(k=dQ\). The null property \(j^{ab}k_a k_b=0\) is exact. Consequently
\[
 du=\rho^{-1} A_Q k+O(D/r^2),\qquad
 \nabla^2_j u^2=\rho^{-2}(A^2)_{QQ} k k+
           O\big(D^2/(a r^3)+D^2/r^4\big).
\]
Indeed every term with a derivative on the error in \(u\) has another field factor costing \(D/(ar)\) or \(D/r^2\), and \(\nabla^2 Q=O(1/r)\). The traces have no leading term. The curvature term in \(S\) has size \(O(D^4/(a^2 r^3)+D^4/r^5)\) or smaller by (16). Equivalently here \(G^j=S\) and its multiplier can be taken to the left. Thus through six spatial derivatives
\[
 S-\rho^{-2}\big[A_Q^2-(A^2)_{QQ}/6\big]\, k k
   =O\big(D^2/(a r^3)+D^2/r^4\big).                        \tag{17}
\]
Differences cost \(dD_{12}(1+\log(2+t))\) in place of \(D^2\). On the transition where \(\xi\ne1\) in this exterior one has \(a\gtrsim 1+t\) for large \(t\) by (14). The extra terms are \(O(D^2/r^4)\) there with the same comparison rule.

In the initial label write \(q=f_0(Q)\), so \(f_0'=1/G,\ f_0''=G_s/G^3\). The chain rule, with no approximations, gives
\[
 [A_Q^2-(A^2)_{QQ}/6]\,dQ^2
  =[A_q^2-(A^2)_{qq}/6]\,dq^2
    -\tfrac16 (A^2)_q f_0''\,dQ^2 .                         \tag{18}
\]
Here squared differentials denote tensor products. In \(dq^2\) units the extra coefficient is \(- (A^2)_q G_s/(6G)\). It comes from the leading Hessian of the optical label. Retaining the mass delay in \(dq\) alone misses this term. Formula (6) provides the same coefficient from Einstein transport.

## 3. Interior and summation

At late times with \(\rho\le(1+t)/2\), \(a\gtrsim1+t\) by (13) and the bounded displacement of \(\rho-r\). In particular all derivatives of \(u\) needed in the stress are \(O(D/(1+t)^2)\). For radii bounded away from zero this follows by (8), and the derivatives of both metrics and inverses there are uniformly bounded. Near zero (13) is \((\tau,r C)\). In Cartesian variables the spatial map is \(y\mapsto C y\), \(y=rn\). Its inverse derivatives are bounded by differentiating the inverse identity, since its derivative is within \(O(D^2)\) of the identity. Apply the center Taylor estimates of GLOBAL to \(C,\psi,\alpha,f\), also for differences. Thus \(S=O(D^2/(1+t)^4)\) through six spatial derivatives, with the same difference rule. There is no subtraction here. On any fixed initial time interval the same product estimates with bounded weights suffice, since the matter and its profiles vanish for \(s<-3\), the support has bounded radius and the cutoff stays away from zero. The logarithm is bounded there too.

To make local comparison uniform, join data by the segment \(P_\theta\) at fixed \(t\). On sufficiently short subsegments the two \(s\)'s differ by at most one throughout the union of the supports, by (15) or the same inverse comparison on the surrounding bounded radial range. Hence the two weights \(a\) are comparable, even in applying the mean value estimate to the coefficients along the segment between coordinate points. Fields vanishing beyond \(s=-3\) extend there with all jets zero. The fixed-label difference bounds and one spare derivative in (8)–(11) justify the local product rules used above. Constants are uniform in the subdivision.

In the exterior \(\int a^{-2}d\rho\lesssim1\) over that support by the shell Jacobian, and its radial length is \(O(1+t)\). Thus after multiplying by \(\rho^2\) in the squared norm, the two weights in (17) yield \(O((1+t)^{-2})\) and \(O((1+t)^{-5/2})\) respectively in \(L^2_x\). The interior ball costs \(O((1+t)^{-5/2})\). Sum the triangle inequality over the subsegments at this time. The data increments sum to \(D_{12}\). The result is bounded by
\[
 C dD_{12}\,[1+\log(2+t)](1+t)^{-2}
\]
in \(H^6\). Its time integral is finite by integration by parts. This proves (12) and in particular checks the spatial Jacobian, the incoming part and the mass-dependent delay **after** the correct separation. None of the estimates here prescribes independently varying trial metrics.

## 4. Future causal completeness in the invariant sector

For clarity, the following also checks affine length. In the common Cartesian chart,
\( |\partial_t j|\le C D^2/(1+t) \).
In the radiating exterior this follows from (16), and in the vacuum exterior from (13) with the Schwarzschild coefficients and the cutoff on scale \(r\). For late interior times \(a\gtrsim 1+t\). At \(r\ge1\) the time-independent radial shift \(R_M\) contributes to a time derivative only through the inverse radius, whose time derivative is \(O(D^2/(a^2 w))\) by (8) and \(\rho=r C\). On the bounded interpolation annulus use (8), (11) and the differentiated polar ODE. Both preliminary times have \(s\)-derivative \(1+O(D^2/a^3)\) with differentiated errors there. Radial terms tending to functions of radius alone disappear on time differentiation at fixed radius. At the center use the same polar estimates and parity as in §3. These bounds hold for the canonical metric as well by the conformal formula.

For an affinely parametrized future causal geodesic with velocity \(v\), put \(E=-j(\partial_t,v)\). Uniform closeness to the flat metric gives \(E\asymp v^t>0\) and bounded coordinate speed. Differentiating the covariant momentum along the geodesic gives \(dE/d\lambda=-(\partial_t j)(v,v)/2\). Hence \(|d\log E/dt|\le C D^2/(1+t)\). A finite time endpoint admits continuation by bounded position and velocity and smoothness. As \(t\to\infty\), the affine length dominates a positive multiple of \(\int^\infty(1+t)^{-CD^2}dt\), which diverges for a sufficiently small data ball. The same proof applies to the canonical metric.
