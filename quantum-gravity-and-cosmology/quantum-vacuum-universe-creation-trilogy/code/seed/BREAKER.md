# Three falsification tests

Let \(J_0\) be the proposed subtraction with \(q=-s\) fixed by initial areal radius and canonical center time, and \(J_*\) the affine subtraction (12). There is no change of input state under the relabeling. Both optical functions solve the exact eikonal equation.

## 1. Dilation

With flat inertial retarded label \(Q=r-t\), the spherical wave with displacement zero and normal velocity \(f(a r)\) has
\[
 ru=\tfrac12\int_{r-t}^{r+t} z f(a|z|)\,dz .
\]
Differentiate the endpoints to check the wave equation for \(ru\), the two initial values and the zero boundary at the origin by oddness. For \(f\) supported in \(1<r<2\), the upper endpoint can be replaced by infinity on the late shell, giving \(F_a(Q)\). In flat coordinates \(S_{00}=(u_t^2+u_r^2)/2-\Delta u^2/6\). Applying \(\partial_r^2+2\partial_r/r\) to \(F_a^2/r^2\) gives
\[
 S_{00}=P_a/r^2-F_a F_a'/(3r^3)+F_a^2/(6r^4),\qquad
 P_a=F_a'^2-(F_a^2)''/6 .
\]
Integration gives \(\int P_a=a^{-3}\int P_1>0\) for nonzero \(f\) by scaling in the squared derivative. The remaining components have the same tensor coefficient by the calculation in (17) with zero field error. Differentiating six times preserves \(O(r^{-3})\) for the residual, and shell volume \(O(t^2)\) gives \(O(t^{-2})\) in spatial norm.

For the residual harmonic dilation \(y=x+(a-1)Y(t,x)\) of the reference test the transported optical label is \(Q=|x(t,y)|-t\). The solution for each component of \(Y\) with compact displacement \(v\) and zero velocity is \(\partial_t(t\,\mathrm{avg}_{|n|=1} v(x+tn))\). Indeed differentiating the ball integral by the divergence formula gives \((t^2\partial_t\mathrm{avg}\ v)'=t^2\mathrm{avg}\ \Delta v\), proving the equation and data. The contributing cap has area \(O(t^{-2})\) in solid angle, also after differentiating the integrand, so all fixed derivatives are \(O(t^{-1})\). The inverse map has the same displacement and derivative errors by iteration with derivative norm below \(1/2\) for small \(|a-1|\). Consequently the affine subtraction reproduces \(P_a\) also in that chart to the required order. This test is kinematic. It cannot establish the coupled estimate.

## 2. On-shell counterexample and fixed-state mass variation

Choose a smooth \(P_0>0\) on \((2,3)\), zero elsewhere, for example \(\exp[-1/((r-2)(3-r))]\) there. Set \(P=\epsilon P_0\). First put \(B=0\). In the second experiment keep the entire \(u\) data \(u=0,\ N_j u=P\) fixed and take \(B=\epsilon B_0\) with any nonzero smooth \(B_0\) supported in \((1,3/2)\). These are genuine solutions of both constraints (1) with
\[
 M=\epsilon^2 m_0,\qquad
 m_0=\tfrac14\int z^2(P_0^2+B_0^2)\,dz
\]
using \(B_0=0\) for the first solution. All matter norms tend to zero linearly. The mass changes by the positive interior integral. In the exterior \(s\le-2\), (3)–(5) construct both solutions exactly for their entire future wedge. The second has the scalaron equal to zero throughout that wedge, with its interior energy present in the edge mass. No test-field approximation is being used.

Here is a sign check. For \(q\in[2,3],\ s=-q\), write
\[
 h(s,r)=(2r+s)P_0(2r+s),\quad
 \bar h=r^{-1}\int_{-s}^r h(s,z)\,dz,\quad
 a_0(q)=\tfrac12\int_q^3 z P_0(z)\,dz .
\]
The transport operator at zero amplitude is \(\partial_s-\partial_r/2\). Its incoming rays meet the initial line at radius \(2r+s\) or meet the vacuum part first, proving this formula for the first variation. Quantitatively,
\[
 H=\epsilon h+O(\epsilon^3/w^2),\qquad
 A(q)=\epsilon a_0(q)+O(\epsilon^3)
\]
through one derivative. Indeed the constant-speed equation for the difference has right side
\(((b-1)H_r+b_r X)/2=O(\epsilon^3/w^2)\) with one derivative by (8)–(10), edge error of order three by (1), and integration length at most one. Differentiate using the transverse edge relation, then integrate \(H\) in radius.

With \(m_i=\mu_i/\epsilon^2\), (3) gives in \(C^1\)
\[
 \log G(s)=\epsilon^2\,l(s)+O(\epsilon^4),\qquad
 l(s)=\frac{2 m_i(-s)}{-s}
          +\tfrac12\int_{-s}^\infty (h-\bar h)^2\,dz/z .
\]
The error and its derivative are integrable before taking the limit since the averaged error is \(O(\epsilon^3/w)\) and the edge stays away from zero. At \(s=-3\), \(l_s=2m_0/9>0\). The integral and its derivative vanish there since the entire cone is vacuum. By continuity, choose a closed interval \(I\) of positive length just inside \(2<q<3\) on which \(l_s(-q)>0\) for both masses. There \(a_0>0,\ a_0'=-q P_0(q)/2<0\), uniformly separated from zero on \(I\). By (18)
\[
 E(Q):=-\tfrac16 (A^2)_q\,G_s/G^3
   =-\tfrac13\epsilon^4 a_0(q)a_0'(q) l_s(-q)+O(\epsilon^6)>0
 \tag{19}
\]
on \(I\) for sufficiently small nonzero \(\epsilon\). In particular the fourth-order tail is present no matter how small the initial pulse.

**Explicit interval for the leading variation.** For the bump displayed above one can take \(I=[2.95,2.96]\). Differentiating the integral in \(l\) gives an edge term \(h(s,q)^2/(2q)\) which cancels the derivative contribution \(-2m_i'(q)/q\). Thus
\[
 l_s=2m_i(q)/q^2+\int_q^\infty (h-\bar h)(h_s-\bar h_s)\,dz/z,
 \qquad \bar h_s=(h(s,z)+h(s,q))/(2z).
\]
The last identity uses \(h_s=h_z/2\) and the moving lower limit. For \(z\ge3\) the product is nonnegative. For \(q\le z\le3\), wherever \(h\) is nonzero its argument \(v=2z-q\) has \(\nu=1/[(v-2)(3-v)]\ge20\). Hence \(0\le h\le3e^{-20}\), \(|h_s|\le1201e^{-20}\) by \(|\nu'|\le\nu^2\) and monotonicity of \(\nu^2e^{-\nu}\). The loss in the integral is at most \(6\cdot1203\cdot.05\,e^{-40}/2<181e^{-40}\). Meanwhile the interval \([2.4,2.6]\) gives \(m_i(q)\ge .288e^{-25/3}\). Consequently \(l_s>10^{-5}\). On \([2.95,2.97]\) we have \(\nu<35\), so \(-a_0'\ge e^{-35}\) on \(I\) and \(a_0\ge e^{-35}/100\) using \([2.96,2.97]\). The coefficient of \(\epsilon^4\) in (19) exceeds \(e^{-70}/(3\cdot10^7)>10^{-38}\). [Arb](CERT.md) checks these numerical inequalities. The higher-order error is analytic big-O, so this is a sign theorem for sufficiently small amplitude, with no numerical amplitude threshold asserted.

**One full solution against vacuum.** On this interval of the first solution, \(\rho/t\to1\), \(\xi=1\), \(\partial_t Q\to-1\) and \(d\rho/dQ|_t\to1\) uniformly by (13)–(14). Equation (17) implies
\[
 \lim_{t\to\infty}t\|(S-J_0)_{tt}\|_{L^2_x(q\in I)}
    =\left(4\pi\int_{Q(I)} E(Q)^2\,dQ\right)^{1/2}>0 .
\]
This follows by changing variables in the radial integral, since the rescaled integrand converges uniformly on a compact interval. Comparing with the zero datum disproves the time-uniform estimate even in \(L^1_tL^2_x\). Both solutions exist on complete slices. If a nonzero addition is required in both entries, take twice the first amplitude as the second datum and use the following disjointness argument.

**Fixed state, different mass.** The first solution has the smaller mass. On its same shell,
\[
 R_{M_2}(\rho)-t=Q_1+2(M_2-M_1)\log \rho+O(1/\rho)
                  \longrightarrow+\infty .
\]
This is eventually in the exact vacuum part \(s_2<-3\) of the second solution, since there \(t=R_{M_2}(\rho)+p_2\) away from initialization. Its stress and both radiation terms vanish there. Thus the same lower bound holds for the difference **on the intersection of the two exact exterior developments**, with identical initial state data. The separation time can be exponentially large in inverse mass difference. Linearizing the shift for all time would be invalid. This lower bound constrains any global continuation agreeing with the wedge. It uses no global continuation theorem for nonzero \(B\). For the two nonzero amplitudes with \(B=0\) both interiors are also covered by GLOBAL. With \(J_*\), the missing coefficient is absorbed and (12) proves time integrability on that full branch. On the fixed-state wedge the estimates proving (17) apply directly.

**Companion with two complete interiors and identical exterior state.** Put \(B=0\) in both solutions and take \(P_1=\epsilon P_0,\ P_2=\epsilon(P_0+B_0)\), using the disjoint interior bump above. By (1) their exterior edge data and masses on \(s\le-2\) coincide pairwise with those of the fixed-state test. The exterior solutions are identical to the ones just compared, by the transport uniqueness proof. Both interiors obey GLOBAL. This version varies the inner state only. The preceding test fixes the state everywhere.

## 3. Interior, incoming pulse and Einstein response

* An outgoing approximation imposed down to the center would be singular. Equation (3) evolves the incoming derivative with transverse spacelike data. The weighted bounds (7)–(10) and the even center jets close continuation and (12) on complete slices for \(B=0\). At late times the interior volume costs \(O((1+t)^{3/2})\) in the norm against \(O((1+t)^{-4})\) stress. There is no interior cancellation of the exterior lower bound in a squared norm.
* The Einstein source is retained throughout. Equation (5) controls mass along the incoming rays. Equation (6) integrates the actual outgoing flux, including the derivative term in Jordan mass. Merely checking divergence of an ansatz would pass even with the wrong coefficient, as the last calculation in [GEOMETRY](GEOMETRY.md) shows.
* Extending the same proof to independent scalaron data is a genuine problem. In (3) the \(H\) equation for a scalar with \(\Box_h\psi=J\) acquires \(-grJ/2\) and \((rb)_r=g(1-r^2 U)\) by the angular Ricci row. The massive equation has a linear restoring term. Absolute integration of \(r\phi\) with the massless bounds along incoming lines does not give (7). No global massive-channel scattering, general two-point control, or quantum backreaction estimate is inferred. This limitation affects any proposed repaired theorem on the full class. It does not rescue the initial-label statement falsified in test 2.
