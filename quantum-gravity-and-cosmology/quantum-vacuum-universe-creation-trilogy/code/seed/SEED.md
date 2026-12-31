# The spherical seed problem with a fixed orthonormal cutoff

Different admissibility conditions give different optimization problems.

| Requirement | Infimum of geometric ADM mass |
|---|---|
| Expanding radius-three original launch, no initial anti-trapped sphere | \(+\infty\), empty admissible set, any cutoff |
| original flat launch with any ball large enough to protect the center through 60 Jordan e-folds by its domain of dependence, same prohibition | \(+\infty\), also for a delayed launch under the regular-ray hypothesis below |
| Any flat homogeneous scalaron ball protecting \(p\ge1,\ Y>0\) through 60 Jordan e-folds, globally untrapped launch slice | \(+\infty\), arbitrary expanding homogeneous initial data |
| Initial plateau \(F\ge80\) on \(0\le r\le R\), no initial anti-trapped sphere, future-trapped allowed, scalar derivative cutoff \(B>0\) | \(\max(R,L_B)/2\), unattained, where \(L_B=\sqrt{3/(3/4+2B^2)}\) |
| Same plateau on strictly untrapped data, \(B>\sqrt{3/4},\ 0\le R<2/\sqrt3\) | Same sharp finite infimum |
| Changed launch section in §5, \(p_0\ge100e^{60},\ R=2-e^{-60}\), no initial anti-trapped sphere, future-trapped allowed | \(A_B/2\in(R/2,1)\), unattained, with \(A_B\) the unique root in (12) |
| Even one sphere with \(F\ge80\) at \(R\ge3/2\), globally untrapped | \(+\infty\), any cutoff |

The plateau is an initial field test. It gives no duration guarantee. In particular at \(R=3\) a contracting, future-trapped configuration can approach \(3/2\) at fixed scalar derivative cutoff. It cannot witness the launch infimum. Below we derive these statements, including both constraints and the smooth recovery sequences for the finite infima.

## Conventions and the meaning of the cutoff

Use \((-+++)\), \(M=m=1\), \(M^2=(8\pi G)^{-1}\), \(\mathcal M=Gm E_{\rm ADM}\) with units restored. For the seed problem use the local scalaron theory below. Variation of the auxiliary action with density
\(F R_J/2-3(F-1)^2/4\) gives \(R_J=3(F-1)\). For \(g=F g_J\), inserting the connection difference
\(\delta^a_b\sigma_c+\delta^a_c\sigma_b-g_{bc}\sigma^a\), \(\sigma=-\frac12\log F\), into the Ricci contraction gives
\(R_J=F[R+3\Box\log F-\frac32|d\log F|^2]\).
After the volume factor \(F^{-2}\) and discarding the divergence, the action is Einstein gravity with density
\[
 R/2-|d\phi|^2/2-V,\qquad
 \phi=\sqrt{3/2}\log F,\qquad V=\tfrac34(1-F^{-1})^2.
\]
The metric variation gives \(G_{ab}=\phi_a\phi_b-g_{ab}(|d\phi|^2/2+V)\), the field variation \(\Box\phi=V'\). Radii, mass and expansion signs here are **Einstein-frame**. The clock and acceleration test are Jordan-frame. A positive conformal rescaling preserves null curves but changes expansions.

Assume smooth spherical data, one regular center, one asymptotically flat end, \(\phi\to0\), and as in the original optimization an increasing areal coordinate \(r\) from center to end. Write \(d\ell^2+r^2d\Omega^2\) for the slice, \(N\) its future unit normal, \(s=r_\ell>0\), \(h=Nr\). Define
\[
 d=\phi_\ell,\qquad P=N\phi,\qquad
 |d|\le B,\quad |P|\le B.                                      \tag{1}
\]
This fixes the orthonormal frame of the initial slice. No numerical value or joint norm was specified. We give results also for \(d^2+P^2\le B^2\) below. A bound in every boosted frame forces \(d=P=0\) by boosting in both radial directions. A separate cap on extrinsic curvature, on higher derivatives, or on \(F\) would change the finite variational problem. The empty-set launch results hold with any such extra caps.

The future orbit expansions are \(2(h\pm s)/r\), obtained by differentiating area. No anti-trapped sphere means \(h\le s\) everywhere. A strictly untrapped slice has \(-s<h<s\). In particular \(h<-s\) is future trapped and obeys the first prohibition. A future-trapped shell must not silently be counted as untrapped.

## 1. Why the actual launch set is empty

In a flat homogeneous region let \(H_J\) be the Jordan Hubble rate, \(n=\log(a_J/a_{J0})\), \(p=H_J^2\). The launch has \(20\le p_0\le25\), \(H_{J0}>0\), \(\dot H_{J0}=0\), so \(F_0=1+4p_0\). Indeed the time-space and spatial sectional curvatures of the flat expanding metric are \(Y=\dot H_J+H_J^2\) and \(p\), by its connection \(\Gamma^0_{ij}=H_J g^J_{ij},\ \Gamma^i_{0j}=H_J\delta^i_j\), giving \(R_J=6(p+Y)\). Here the dot is Jordan proper time. The Jordan metric equation from varying \(F R_J/2\) adds \((g^J_{ab}\Box_J-\nabla^J_a\nabla^J_b)F\) to \(FG^J_{ab}\) by integration by parts. Its time row gives
\[
 Fp=(F-1)^2/4-p F_n,
\]
hence \(F_n(0)=-1\). With Einstein time \(dt_E=\sqrt F\,dt_J\) and \(a_E=\sqrt F a_J\),
\[
 H_0=\sqrt{p_0/F_0}\,(1-1/(2F_0)),\qquad
 P_0=-\sqrt{3/2}\sqrt{p_0}/F_0^{3/2}.
\]
In particular \(.48<H_0<1/2\), since \(20/81\le p_0/F_0<1/4\) and \(F_0\ge81\). At \(r=3\), \(s=1\), \(h=3H_0>1.44\). Both expansions are strictly positive. Cutting gradients in the exterior cannot alter this contradiction.

### Shrinking the ball cannot protect the full test

For a successful history \(p\ge1,\ Y>0\) through \(n=60\), so \(F=1+2(p+Y)>3\). In Einstein time the same connection calculation gives \(3H^2=P^2/2+V\), \(\dot H=-P^2/2\) from the time and spatial rows, and \(\dot P+3HP=-V'\) from the scalar equation. Now dots are Einstein time. Thus \(H>0\) throughout since \(V>0\), and \(V'>0\). With \(x=\log(a_E/a_{E0})\) the identity \((a_E^3P)^{\displaystyle\cdot}=-a_E^3 V'\) gives \(-P\ge |P_0|e^{-3x}\). Therefore
\[
 H_0^2-H(x)^2=\int_0^x P^2\,dy\ge P_0^2(1-e^{-6x})/6,\quad
 \frac{H_0}{H(x)}-1
 =\frac{H_0^2-H^2}{H(H_0+H)}
 \ge\frac{1-e^{-6x}}{8\cdot101^2}.
\]
Here \(P_0^2/H_0^2=(3/2)/(F_0-1/2)^2\). Write \(X\) for the final Einstein e-fold count and \(b=\sqrt{101/3}\,e^{-60}\). Then \(e^{-X}\le b\). An inward radial light ray through the final central event runs back to initial Einstein radius \(D=\int_0^X e^{-x}dx/H(x)\), by setting the flat FLRW line element to zero. Consequently
\[
 H_0 D\ \ge\ 1-e^{-X}
 +\frac{6/7-e^{-X}+e^{-7X}/7}{8\cdot101^2}
 \ \ge\ 1-b+\frac{6/7-b}{8\cdot101^2}>1+10^{-5}.            \tag{2}
\]
For the last inequality even \(b<10^{-8}\) suffices, using \(e>2\). This strict gain matters because a constant-\(H\) calculation would give a distance just *below* one Hubble radius.

A homogeneous domain of dependence covering that event needs initial radius at least \(D\), since its inward null boundary has precisely this speed. Hence even an open ball of the limiting radius contains a strictly anti-trapped sphere. The proof also excludes a homogeneous region containing this entire past light cone back to its launch slice. It does not assert that every possible history of an accelerated observer must contain this cone.

### Delay and the necessary sign of extra stress

For a spherical metric \(g_{AB}^{(2)}dx^A dx^B+r^2\gamma_{ij}dy^i dy^j\) the mixed connection terms are \(\Gamma^i_{Aj}=r_A\delta^i_j/r\) and \(\Gamma^A_{ij}=-r\nabla^A r\,\gamma_{ij}\). In \(R_{AB}\) their contribution is
\(-2\partial_B(r_A/r)+2\Gamma^C_{AB}r_C/r-2r_A r_B/r^2=-2\nabla_A\nabla_Br/r\).
The two-dimensional Ricci tensor of the base is proportional to its metric, since there is just one component on alternating index pairs. Contract with an affinely parametrized future ingoing radial null vector \(k\). Then
\[
 r''=-\tfrac12 r\,R_{kk}=-\tfrac12 r\,(k\phi)^2\le0.          \tag{3}
\]
Positive rescaling of the future generator preserves the sign of \(r'\). Assume a time-oriented regular one-center development where a past extension of the ingoing family from the proposed launch meets the earlier slice at positive radius. This holds in a regular foliated Cauchy region with no intervening boundary, since near a smooth center this family runs spatially outward to the past in local normal coordinates. It cannot emerge to the future from that center as the ingoing family. Then \(r'_{\rm initial}\le0\) rules out any later anti-trapped sphere. A neck that reverses the initial areal orientation would require checking the ingoing sign separately.

If \(G=T_\phi+T_{\rm extra}\) and a launch nevertheless has \(r'_1>0\), integrating gives the necessary **weighted negative null energy**
\[
 \int_0^1 r\,T^{\rm extra}_{kk}\,d\lambda
 =-2(r'_1-r'_0)-\int_0^1 r(k\phi)^2d\lambda<0,                 \tag{4}
\]
using an affine parameter normalized to the segment. This is a quantitative condition for a proposed quantum source. It neither supplies such a source nor singles out quantum matter as the only logical escape. If the classical rank-one channel is included and the Einstein metric is instead \((F-u^2/6)g_J\), set \(W=F-u^2/6>1/2\). The same conformal substitution on \(W R_J/2-|du|_J^2/2\) gives \(R_{kk}=\tfrac32(k\log W)^2+W^{-1}(ku)^2\ge0\), so (3)'s sign still holds **in that frame**. An expansion condition on Jordan radii alone cannot be transported unchanged by this argument.

## 2. Solving the constraints and deriving the mass barriers

Use the expansion tensor \(K=\frac12\mathcal L_N g_{\rm slice}\) with eigenvalues \(k,h/r,h/r\). In Gaussian time \(\Gamma^0_{ij}=K_{ij}\), \(\Gamma^i_{0j}=K^i{}_j\), so the spatial spacetime sectionals add the pairwise products of these eigenvalues to the intrinsic sectionals. The latter are \(-s_\ell/r,-s_\ell/r,(1-s^2)/r^2\), from \(\Gamma^\ell_{ij}=-rs\gamma_{ij},\ \Gamma^i_{\ell j}=s\delta^i_j/r\) and unit sphere curvature one. The time row sums the spatial sectionals. Contracting the mixed row \(D_j K^j{}_\ell-D_\ell\operatorname{tr}K\) with the same connection gives
\[
 -2s_\ell/r+(1-s^2+h^2)/r^2+2kh/r=\rho=(P^2+d^2)/2+V,\qquad
 2(sk-h_\ell)/r=P d.
\]
Introduce
\[
 \mu=\tfrac r2(1-s^2+h^2),\quad f=1-2\mu/r=s^2-h^2,\quad
 E=\rho-(h/s)P d.
\]
Differentiate \(\mu\) with respect to \(\ell\), substitute the two rows and divide by \(s\). The equivalent system is
\[
 \mu_r=r^2 E/2,\quad k=h_r+rP\phi_r/2,\quad s=\sqrt{f+h^2},\quad
 E=V+\tfrac12(P-h\phi_r)^2+\tfrac12 f\phi_r^2.                \tag{5}
\]
Conversely differentiating \(s^2=f+h^2\) gives the Hamiltonian row upon substituting (5). Also \(r f_r=1-f-r^2 E\). At the center \(\mu=0\). In the AF end assume \(s^2=1+O(r^{-1}),\ h=O(r^{-1})\) with the ADM limit. In radial Cartesian coordinates the spatial metric correction is \((s^{-2}-1)n_i n_j\), \(n_i=x_i/r\). Differentiating gives ADM integrand \((\partial_j g_{ij}-\partial_i g_{jj})n_i=2(s^{-2}-1)/r\). Its sphere integral divided by \(16\pi\) has limit \(\mathcal M=\lim\mu\).

In the untrapped region \(f>0\), (5) gives \(\mu_r\ge0\). There \(\mu\ge0\) by going inward to the nearest zero of \(f\), where \(\mu=r/2\), or to the center. For a globally untrapped ball the potential alone gives \(\mu(R)\ge R^3 V_{80}/6\) on the plateau, \(V_{80}=\tfrac34(79/80)^2\). In particular \(R=3\) fails already in the interior.

### Exterior variation, including the equality case

Suppose \(\mathcal M\le a/2\), \(a>0\). For all \(r>a\) one has \(f>0\), since otherwise an outermost zero followed by monotonicity would give \(\mathcal M\ge r_{\rm zero}/2>a/2\). Write \(y=r/a,\ Q=2\mu/a,\ \psi=\phi(ay)\). Then \(0\le Q\le1\) and
\[
 Q'\ge\tfrac12 y(y-Q)(\psi')^2
 \ge y\sqrt{y-1}\sqrt{1-Q}\,(\psi')^2.
\]
The second step is the square of \(\sqrt{y-1}-\sqrt{1-Q}\). Integrating on intervals with \(Q<1\) bounds \(\int_1^\infty y\sqrt{y-1}(\psi')^2dy\) by \(2\), from \(-2(\sqrt{1-Q})'\). If \(Q\) reaches one it stays there and \(\psi'=0\) thereafter by the first inequality. Take endpoint limits. By Cauchy–Schwarz and \(\int_1^\infty dy/(y\sqrt{y-1})=\pi\) (substitute \(v=\sqrt{y-1}\)),
\[
 |\phi(a)|^2\le 2\pi.                                          \tag{6}
\]
Thus any \(|\phi(a)|>\sqrt{2\pi}\) requires **strictly** \(\mathcal M>a/2\), even with trapped data inside or outside that sphere.

### Fixed proper derivatives force a positive mass cost even at the center

While \(f>0\) and \(\phi\ge0\), (1) gives
\[
 E\le 3/4+(|P|+|d|)^2/2\le 3/4+2B^2=3/L_B^2.
\]
Starting on the central plateau, integrate to obtain \(f\ge1-r^2/L_B^2\). Since \(s\ge\sqrt f\),
\[
 |\phi(r)-\phi(0)|\le B L_B\arcsin(r/L_B)\le\sqrt{3/2}\,\pi/2
 \qquad(0\le r\le L_B).
\]
These estimates continue to \(L_B\) by the first-exit test. Neither a zero of \(f\) nor one of \(\phi\) can occur earlier, since
\(\sqrt{3/2}(\log80-\pi/2)>\sqrt{2\pi}\).
The same field lower bound holds at \(L_B\) by continuity. Apply (6) at \(L_B\) and also at \(R>0\). This proves
\[
 \boxed{\mathcal M>\tfrac12\max(R,L_B).}                       \tag{7}
\]
For the joint norm \(P^2+d^2\le B^2\), use \(L=\sqrt{3/(3/4+B^2)}\) instead. The field variation estimate then costs at most \(\sqrt3\,\pi/2\) using \(|d|\le B\), still leaving \(\sqrt{3/2}\log80-\sqrt3\pi/2>\sqrt{2\pi}\). For elementary checks, \(\pi<22/7\) follows by integrating \(x^4(1-x)^4/(1+x^2)\) from zero to one, which gives \(22/7-\pi>0\). Also \(\log80=6\log2+\log(5/4)>4.38\) by integrating \(2/(1-x^2)\ge2(1+x^2+x^4)\) up to \(1/3\) and \(1/9\) respectively. Use \(\sqrt{3/2}>1.22,\ \sqrt3<1.74,\ \sqrt{2\pi}<2.51\). The constructions below use component bounds \(B/\sqrt2\) for this convention.

### Even one high sphere can obstruct an untrapped exterior

Assume \(f>0\) from a sphere of radius \(R\ge3/2\) with \(F\ge80\) out to the first place with \(F=8\), which exists by AF decay. Set \(z=\sqrt f\in(0,1]\), \(w=|\phi_r|\). By (5),
\[
 2rz(-z_r)\ge z^2+r^2V-1+\tfrac12 r^2 z^2 w^2.
\]
On this interval \(V\ge147/256\), \(r^2V-1\ge299/1024>9/32\). Completing \((rzw-3/4)^2/2\) gives \(-z_r\ge3w/8\). The total decrease must then be at least
\(\tfrac38\sqrt{3/2}\log10>1\), impossible. A globally weak bound \(f\ge0\) also suffices here, because at a zero in this interval (5) forces \(rf_r\le1-r^2 V<0\). The same proof with any intermediate \(F_*>1\) gives a tunable bound by replacing \(3/8\) with \(\sqrt{(R^2V_*-1)/2}\) when real.

### Globally untrapped launch excludes every protected flat homogeneous start

Drop both \(20\le p_0\le25\) and \(\dot H_{J0}=0\). Suppose a flat expanding scalaron cone still protects \(p\ge1,\ Y>0\) through \(n=60\). On that cone \(F>3\), and the Jordan time row in §1 gives
\[
 \frac{dx}{dn}=1+\frac{F_n}{2F}=\tfrac12+\frac{(F-1)^2}{8Fp}>\tfrac12 .
\]
Thus \(H>0,\ X\ge30\), independently of the size of \(F_0\). For any protected radius \(R\) without initial anti-trapping, \(D\le R\le1/H_0\). It follows that
\[
 \int_0^X e^{-x}\left(H_0/H(x)-1\right)dx\le e^{-X}.
\]
The integrand in parentheses is nonnegative and nondecreasing. Integrate over \([1,X]\) to get \(H(1)\ge(1-e^{1-X})H_0\). With \(\eta=e^{-29}<10^{-8}\), this yields
\[
 \int_0^1 P^2 dx=H_0^2-H(1)^2\le2\eta H_0^2 .
\]
There are points \(x_1\in[0,1/4],\ x_2\in[3/4,1]\) with \(|P(x_i)|\le\sqrt{8\eta}H_0\), by averaging. At either point \(3(1-\eta)^2H_0^2\le 4\eta H_0^2+3/4\) by the time row. Hence \(H_0<0.6\), \(|P(x_i)|<10^{-3}\) and \(D\ge(1-e^{-X})/H_0>3/2\).

Moreover \(\sup_{[0,1]}|\phi-\phi_0|\le\sqrt{2\eta}/(1-\eta)<1/100\) by integrating \(P/H\). If \(F_0\le80\), then \(3<F<100\) there. Thus \(V'=\sqrt{3/2}(1-1/F)/F\) gives \(V'/H>1/100\). Integrate \(P_x+3P=-V'/H\) between the two sample points. This gives
\[
 P(x_2)\le 10^{-3}-(1-e^{-3/2})/300<-10^{-3},
\]
a contradiction. Hence \(F_0>80\). The protected ball would contain a high sphere of radius \(3/2\), impossible by the preceding exterior argument on globally untrapped data. This result uses untrappedness of the exterior **on the launch slice**. Excluding only initial anti-trapping gives no corresponding sign for a future-trapped exterior, as §5 illustrates.

## 3. Sharpness with an orthonormal cutoff

Here \(B>0\). The data depend on several parameters. Each stage with small tolerances fixes finite smooth data before the next tolerance is decreased. All ramps can use a nondecreasing smooth unit step \(\theta\) flat at both ends, \(0\le\theta'\le2\). For example take its derivative to be a smooth function between zero and one supported inside \((0,1)\) equal to one on \([1/4,3/4]\), divided by its integral. Such a cutoff is obtained from the smooth step \(b(t)/(b(t)+b(1-t))\), \(b(t)=e^{-1/t}\) for \(t>0\) and zero otherwise.

All ODEs below have smooth right sides on the indicated open domains. To justify the solution and dependence assertions, on a compact tube with speed bound \(C\) and derivative bound \(K\), take a step \(a\) with \(aC\) below the tube radius and \(aK<1/2\). Iterated integration starting with the constant initial value stays in the tube and has successive differences bounded by a geometric series. The limit solves the equation, and the same contraction gives uniqueness. Restart in the tube. For two inputs separated initially by \(e_0\) and in vector field by \(\delta\), iterating \(e(t)\le e_0+t\delta+K\int_0^t e\) gives \(e(t)\le(e_0+t\delta)e^{Kt}\), proving the continuity used below. Smoothness follows by differentiation. All variable switches are flat at the joins, and (5) determines the radial expansion \(k\) in every stage.

### A common contracting interior

Fix a finite interval \(0\le r\le T\), \(0<b_0\le B\), and take \(\phi(0)=C_0\ge\sqrt{3/2}\log80\). Start with \(P=d=h=0\) near the center, where \(f=1-r^2V(C_0)/3\) and the metric is regular. While \(P=d=0\), smoothly lower \(h\) to \(-A\) between radii \(\delta/2,\delta\), with \(A\) large. Then keep \(h=-A\) and turn on \(P=d=b_0 g(r)\) with \(g\) rising smoothly from zero to one between \(\delta,2\delta\). Beyond \(\delta\) solve
\[
 \phi_r=\frac{b_0 g}{\sqrt{A^2+f}},\qquad
 \mu_r=\tfrac12r^2\left[V(\phi)+b_0^2 g^2
       \left(1+\frac{A}{\sqrt{A^2+f}}\right)\right].           \tag{8}
\]
As long as \(f\ge-A^2/2\), the bracket lies in \([0,3/4+B^2(1+\sqrt2)]\), since the field stays positive. Thus
\(1-T^2[3/4+B^2(1+\sqrt2)]/3\le f\le1\), closing this bound strictly for large \(A\). Uniformly on the interval,
\[
 f(r)\ \longrightarrow\ 1-\tfrac13(3/4+2b_0^2)r^2
 \quad\text{as }\delta\downarrow0,\ A,C_0\to\infty .           \tag{9}
\]
Indeed \(V(\phi)\) is between \(V(C_0)\) and \(3/4\), the ratio in (8) tends uniformly to one, and replacing \(g\) by one contributes \(O(\min(r^2,\delta^3/r))=O(\delta^2)\) to \(f\). The transition at the center costs the same order. No upper bound on \(k\) or on \(C_0\) was imposed. Near \(T\) one can also taper \(P,d\) back to zero in an additional interval of length \(\eta\) away from the center, at cost \(O(\eta)\) in \(f\), by the same uniform bounds.

### A. No anti-trapped sphere, future-trapped allowed

Take \(T>\max(R,L_B)\), \(b_0=B\). By (9), \(f(T)<0\) for suitable finite parameters. End \(P,d\) smoothly just beyond \(T\). With the field then constant, \(\mu_r=r^2V/2\) is independent of \(h\). Over another arbitrarily short interval interpolate \(s\) from \(\sqrt{A^2+f}\) to a small constant \(\epsilon>0\) by a positive convex blend. Set \(h=-\sqrt{s^2-f}\). Choose the two intervals short enough that \(f<0\) throughout. At the end \(a\) of this transition let \(c=\phi(a)>0\) and \(D_0=\sqrt{-f(a)}>0\). The numbers \(a,c,D_0\) are independent of \(\epsilon\).

In the next collar use proper distance \(x\) from its start with \(s=\epsilon\), \(r=a+\epsilon x\). From (5), differentiating \(h^2=\epsilon^2-f\) gives
\[
 h_x=-\tfrac r2 P d+
 \frac{\epsilon}{2h}\left[r\rho-\frac{1-\epsilon^2+h^2}{r}\right],
 \qquad h(0)=-\sqrt{D_0^2+\epsilon^2}.                         \tag{10}
\]
We make the final \(|h|\) small while keeping \(h<0\). Fix \(0<\alpha<D_0\). Choose an odd integer \(j\) so large that
\(p_*=2(D_0-\alpha)/(ajc)\le B\). Traverse \(j\) smooth alternating ramps in \(\phi\) between \(c\) and zero, starting downwards, ending at zero. Each has proper length at least \(2c/B\) with the step above, so \(|d|\le B\). On each ramp set \(P\) constant of magnitude \(p_*\) and sign opposite to \(d\). Use fixed positive-length constant-field intervals for smooth switching of \(P\), including from and to zero. At \(\epsilon=0\), used only for the limiting ODE, the value
\[
 h_*(x)=-D_0-\tfrac a2\int_0^x P d\,dy
\]
is nondecreasing and ends at \(-\alpha\). For fixed \(\alpha\) and this finite collar of length \(J\), (10) stays uniformly close to \(h_*\) as \(\epsilon\to0\). Explicitly, while \(|h-h_*|\le\alpha/2\), the right-side difference from \(h_*'\) is bounded by \(C(\alpha,J)\epsilon\) using \(|h|\ge\alpha/2\). Integrate to rule out a first exit. Thus at the vacuum end \(r_e=a+\epsilon J\),
\[
 \mathcal M=\mu(r_e)=\tfrac{r_e}{2}(1-\epsilon^2+h_e^2)
  \ \longrightarrow\ \tfrac a2(1+\alpha^2).
\]
In particular \(2\mathcal M/r_e-1>0\) for sufficiently small \(\epsilon\).

For a smooth vacuum extension put \(v=2\mathcal M/r-1\). Choose \(J_0(v)=\int_0^v \beta(y)dy\) with \(0\le\beta\le1\), \(\beta=1\) for \(y\ge0\), \(\beta=0\) for \(y\le-\epsilon^2/2\), using flat steps. Set
\(h=-\sqrt{\epsilon^2+J_0(v)}\). This agrees with (10) on a vacuum neighborhood of the join. The radicand is at least \(\epsilon^2/2\) and \(s^2=\epsilon^2+J_0(v)-v\ge\epsilon^2\). Once \(r>2\mathcal M+1\), smoothly taper \(h\) to zero. Then \(s^2=1-2\mathcal M/r>0\) in the final Schwarzschild end. All of these data have \(h\le0\) and \(s>0\). No anti-trapped sphere occurs.

Take successively \(\epsilon\) small, \(\alpha\) small, \(a-T\) small and \(T\) near \(\max(R,L_B)\) in the corresponding iterated limits. Equivalently, for a given mass tolerance choose \(T\) first, then the short transitions, then \(\alpha\), then \(\epsilon\). This proves sharpness of (7) for any \(B>0\) and \(R\ge0\). The repeated ramps in (10) matter when the cutoff is small. A single bounded-velocity descent need not remove enough mass. These future-trapped data make no assertion about an expanding interior.

### B. Strictly untrapped data

Suppose \(B>\sqrt{3/4}\) and \(R<2/\sqrt3\). Take
\[
 \max(R,L_B)<T<2/\sqrt3,\qquad
 b_0=\sqrt{(3/T^2-3/4)/2}<B.
\]
Then \(3/4<1/T^2<B^2\), the upper inequality following from \(1/L_B^2=1/4+2B^2/3<B^2\). By (9) on a slightly longer fixed interval, choose finite interior parameters so the first zero \(r_*\) of \(f\) lies arbitrarily near \(T\), beyond \(R\), and \(3/4<1/r_*^2<B^2\). Indeed the limiting function is positive uniformly up to \(T-\delta_1\) and negative at \(T+\delta_1\) for any small fixed \(\delta_1>0\).

Stop the interior before that zero at its first \(f=\epsilon^2\). These stopping radii tend to \(r_*\), by positivity on every preceding compact interval. Over areal length \(\epsilon^4\) smoothly turn \(P,d\) to zero and then \(h\) to zero. Throughout, \(E\le3/4+2B^2\) as long as \(f>0\), and \(r\) is bounded away from zero. Therefore \(f=\epsilon^2+O(\epsilon^4)>0\) by \(rf_r=1-f-r^2E\) and a first-exit argument. Also \(|\phi_r|\le B/\sqrt f\), so the field changes by \(O(\epsilon^3)\). The field at this join stays in a fixed bounded range for the chosen interior.

Keep \(h=0\) for the rest. In proper distance \(x\) set
\[
 Q_*=\frac{1-s^2}{r^2}-V(\phi),\qquad
 d=-g\sqrt{Q_*},\quad P=g\sqrt{Q_*},\quad
 r_x=s,\quad s_x=\tfrac r2(1-g^2)Q_*,\quad \phi_x=d.            \tag{11}
\]
These are exactly (5) since \(f=s^2\). For \(r\) near \(r_*\), \(s\) small and the field from its join down to a fixed small negative value, \(0<c_1\le Q_*\le c_2<B^2\) by the strict margins and \(0\le V\le3/4\) in this range. Ramp \(g\) smoothly from zero to one over proper length \(\epsilon^2\), run it at one, then ramp to zero over \(\epsilon^2\). Throughout, \(s>0\) and its total increase is \(O(\epsilon^2)\), since it changes only on the ramps. The run at one reaches zero field in bounded proper length by \(-\phi_x\ge\sqrt{c_1}\), hence \(r-r_*=o(1)\). These estimates close the assumed margins by stopping first at their boundary.

To end exactly in vacuum, vary the duration at one from the point where \(\phi=2B\epsilon^2\) to the point where \(\phi=0\). In the first case the terminal ramp leaves positive field, in the second strictly negative field. Continuity supplies a duration ending at zero. Since \(g\) is flat there, all scalar jets match vacuum. From there \(\mu=\mathcal M\) is constant and \(s^2=1-2\mathcal M/r>0\) increases to one. The final mass tends to \(r_*/2\) as \(\epsilon\downarrow0\), because \(s=O(\epsilon)\) and the areal thickness tends to zero. Choosing \(r_*\) close to \(T\) and \(T\) close to \(\max(R,L_B)\) proves the stated infimum on strictly untrapped data. Its strict nonattainment follows from (7). For the joint cutoff use \(B/\sqrt2\) throughout the construction, hence \(B>\sqrt{3/2}\) in this version.

In both constructions every individual slice is smooth, \(s>0\) throughout and the matter has compact support. There is no uniform lower bound on \(s\), and the sequence need not satisfy uniform bounds on the second fundamental form. The expansion test also rules out a nonround closed anti-trapped surface in these slices. At a maximum of \(r\) its tangent plane is angular. With normal pointing toward increasing \(r\), its mean curvature is at least \(2s/r\), by \(0\ge\Delta_{\rm surface}r=2s^2/r-sH_{\rm surface}\). Thus the inward future expansion there is at most \(2(h-s)/r\le0\). In case B the outward expansion there is strictly positive as well.

## 4. A control case with positive acceleration and no trapped spheres

Interpreting the obstruction as a ban on any accelerated expansion fails. Take the original flat initial section above with radius \(1/4\). It has \(s=1,\ h=H_0r\), constant field \(\phi_c\) and momentum \(P_0\). The identity \(3H_0^2=P_0^2/2+V(\phi_c)\) follows by substitution. Keep \(\phi=\phi_c\) while tapering \(h/r,P\) smoothly to zero between radii \(1/4\) and \(1/2\), without increasing their absolute values. Here \(E=P^2/2+V\le3H_0^2\), hence \(f\ge1-H_0^2r^2>0\). On \([1/2,1]\) use \(h=P=0\) and \(\phi=\phi_c(1-\theta(2r-1))\). Now
\[
 f_r+(1/r+r\phi_r^2/2)f=1/r-rV>0
\]
since \(V\le3/4\) and \(r\le1\). Positivity persists by the integrating factor. Also \(f\le1\) by nonnegative mass. Hence \(|d|\le|\phi_r|\le4\phi_c<24\), \(|P|<1\). The vacuum continuation has \(\mathcal M<1/2\) and is strictly untrapped. Use (5) for \(k\) on every segment.

The homogeneous cone protects at least \(0.1\) Jordan e-folds. Indeed set \(w=p-Y\), so \(p_n=-2w,\ F=1+4p-2w\). Substitute in the Jordan time row above to obtain \(w_n=1/2-3w-w^2/(2p)\). Endpoint signs keep \(0\le w\le1/6\) starting from zero as long as \(p>0\). Thus through \(n=0.1\), \(p\ge20-1/30\), \(Y>0\), and the inward light distance in initial Einstein units is
\[
 \sqrt{F_0}\int_0^{0.1} e^{-n}\frac{dn}{\sqrt p}
 \le0.1\sqrt{101/(20-1/30)}<1/4.
\]
The homogeneous event and a central neighborhood fit in that cone. [The direct local construction](CONE.md) proves existence and gluing across a collar of either expansion sign, with a regular central domain of dependence and no long-time exterior hypothesis.

## 5. A 60-e-fold countertest if one drops the original launch window

There is a stronger reason to specify the admissible set. Keep the same **local classical equations**, flat initial core, \(\dot H_{J0}=0\), test \(p\ge1,\ Y>0\) for 60 Jordan e-folds and cutoff (1) with any \(B>0\). Change the initial section to
\[
 \sigma=e^{-60},\qquad R=2-\sigma,\qquad p_0\ge100/\sigma.
\]
Only those data with \(|P_0|\le B\) are included. Arbitrarily large \(p_0\) qualify by the exact formula in §1. The very high Jordan curvature, unconstrained extrinsic curvature and future-trapped exterior are substantial costs. This is a countertest to extending the no-go statement to every classical launch with no initial anti-trapped sphere. It is outside The original \(20\le p_0\le25\) and gives no controlled semiclassical prediction.

The same \(w\) equation as in §4 gives \(0\le w\le1/6,\ p\ge p_0-20\) throughout the test. The inward light distance satisfies
\[
 D\le\sqrt{\frac{1+4p_0}{p_0-20}}(1-\sigma)
 \le 2\sqrt{\frac{1+\sigma/400}{1-\sigma/5}}(1-\sigma)<2-\sigma.
\]
Squaring the last comparison leaves
\((1-\sigma/2)^2(1-\sigma/5)-(1+\sigma/400)(1-\sigma)^2
=\sigma(319-218\sigma-21\sigma^2)/400>0\).
Thus the protected cone fits strictly inside the initial ball, with the same development argument as in §4. Since \(H_0<1/2\), the ball is strictly untrapped. The small gain from falling \(H\) in (2) depended on the upper bound on \(F_0\) there.

**Sharp mass with no initial anti-trapped sphere.** Define \(C_B=3/4+2B^2\) and let \(A_B\) solve
\[
 Z(A_B)=0,\qquad Z(r)=r-R^3/4-C_B(r^3-R^3)/3,\qquad R<A_B<2.     \tag{12}
\]
Indeed \(Z(R)>0,\ Z(2)<0,\ Z'\le1-C_B R^2<0\) for \(r\ge R\). The infimum is \(A_B/2\). To see the lower bound, \(\mu(R)=H_0^2R^3/2<R^3/8\) and as long as \(f>0,\ \phi>0\), (5) gives \(rf\ge Z(r)\). Thus up to \(A_B\)
\[
 |\phi(r)-\phi(R)|
 \le B\int_R^{A_B}\sqrt{\frac{y}{Z(y)}}\,dy
 \le 2B\sqrt{\frac{A_B(A_B-R)}{C_B R^2-1}}
 \le \frac{2\sqrt{\sigma}}{R}<1 .
\]
Here \(Z(y)\ge(C_BR^2-1)(A_B-y)\) and \(C_BR^2-1>2B^2R^2\). This closes the positive-field assumption and leaves \(\phi(A_B)>\sqrt{2\pi}\), since \(\phi(R)\ge\sqrt{3/2}\log80\). Equation (6) gives \(\mathcal M>A_B/2\).

For sharpness take \(T>A_B\) arbitrarily close to it. Let \(p_0\to\infty\), so \(H_0\to1/2\), \(P_0\to0\) and \(\phi(R)\to\infty\). On a vanishingly short areal interval just beyond \(R\), keep the field fixed, taper \(P\) to zero and interpolate \(h\) from \(H_0r\) to a large negative constant \(-A\) using flat steps. There is a uniform positive margin \(f(R)>1-R^2/4\). Since \(E=V+P^2/2\) on this interval, \(f>0\) throughout it for small enough width, regardless of \(A\). Thus the sign change of \(h\) is regular. Now turn on \(P=d=B g\) as in (8) on another vanishingly short interval and run (8) to \(T\). The bounds proving (9) apply from \(R\) with the added bounded mass \(\mu(R)\), so as \(A,p_0\to\infty\) and the two widths vanish, \(Tf(T)\to Z(T)<0\). All newly trapped spheres have negative \(h\). For finite parameters with \(f(T)<0\), exactly the construction in §3A after \(T\) gives smooth AF extensions with (1), \(h<s\) everywhere, and masses approaching \(T/2\). The nonround maximum test in §3 still applies. Let \(T\downarrow A_B\). For the joint cutoff use \(C_B=3/4+B^2\) and component cap \(B/\sqrt2\) in the construction. In the lower bound the rightmost field-loss estimate becomes \(2\sqrt{2\sigma}/R<1\).

Consequently no initial anti-trapped sphere **alone** does not force NEC violation for every finite 60-e-fold experiment. Requiring a globally untrapped slice excludes this countertest by §2 since \(R>3/2\). Requiring formation of a later anti-trapped sphere on regular rays still enforces (4).

## Scope of the optimization

* The sharp answers for the original launch and for the plateau concern different admissible sets. For example at \(R=0\) the proper derivative cutoff gives a positive plateau cost even though there is no duration test. At \(B=0\) the AF scalar is identically zero by (1).
* The no-anti-trapping result for the specified 60-e-fold launch uses neither a derivative bound nor small data. Its delayed version requires the regular connecting rays in (3). A classical evolution forming a super-Hubble Einstein-frame sphere on such rays would violate (3). A different clock, inhomogeneous inflow or a worldline-only criterion has no general reduction to that sphere here.
* The finite plateau result for strictly untrapped slices is proved in the range in the table. The other radii and cutoff values outside the stated exclusion and recovery ranges are not optimized here. No optimizing sequence with a separate bound on the extrinsic curvature, on higher derivatives or on field amplitude is claimed. One cannot infer that the large-field or narrow-collar sequences lie within a particular quantum effective theory.
