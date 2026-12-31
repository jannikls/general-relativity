# Constrained data and null transport

Use \(8\pi G=m=1\), signature \((-+++)\), the retained local action and smooth difference alone. Write \(j\) for the Jordan metric, \(r\) for a canonical Einstein radius and \(\rho\) for the Jordan radius called \(r\) in the stated problem.

## An exact sector

In Jordan volume the Lagrangian is
\( W R_j/2-3(F-1)^2/4-|du|_j^2/2,\ W=F-u^2/6\).
Hence \(R_j=3(F-1)\) and \(\Box_j u=R_j u/6\). The rank-one addition is positive since its test pairing is an absolute square. Mixing opposite shifts by the real solution \(u\) realizes it while preserving commutator and local singularity. For inverse metric variation \(v^{ab}\) the volume varies by \(-j_{ab}v^{ab}/2\) in relative units and
\(\delta R=R_{ab}v^{ab}+\Box(j_{ab}v^{ab})-\nabla_a\nabla_b v^{ab}\).
Indeed \(\delta Ric_{ab}=\nabla_c\delta\Gamma^c_{ab}-\nabla_b\delta\Gamma^c_{ac}\) with \(\delta\Gamma^c_{ab}=j^{cd}(\nabla_a\delta j_{bd}+\nabla_b\delta j_{ad}-\nabla_d\delta j_{ab})/2\) and \(\delta j=-jvj\). Integrating twice gives
\[
 F G^j_{ab}+(j_{ab}\Box_j-\nabla_a\nabla_b)F
       +3j_{ab}(F-1)^2/4=S_{ab},
\quad S_{ab}=u_a u_b-j_{ab}|du|_j^2/2+
 (G^j_{ab}u^2+j_{ab}\Box_j u^2-\nabla_a\nabla_b u^2)/6 .
\]
The trace of \(S\) vanishes by \(\Box u^2=2|du|^2+2u\Box u\). Its divergence is \((\Box u-Ru/6)u_b\) by commuting derivatives on \(d(u^2)\) and using \(\nabla^aG_{ab}=0\), the twice contracted cyclic curvature derivative identity obtained by expanding the Jacobi identity for covariant derivatives in normal coordinates.

For \(W>0\) put \(h=Wj,\ \phi=\sqrt{3/2}\log F,\ \psi=\sqrt6\,\mathrm{artanh}(u/\sqrt{6F}),\ C=\cosh(\psi/\sqrt6)\).
Thus \(W=F/C^2\). The connection change for \(j=e^{2z}h\) adds
\(\delta^a_b z_c+\delta^a_c z_b-h_{bc}z^a\). Taking the derivative difference and the two quadratic products in Ricci gives \(-2\nabla^2 z-h\Box z+2dz^2-2h|dz|^2\) as its change. Thus \(R_j=e^{-2z}(R_h-6\Box_h z-6|dz|_h^2)\). With \(z=-\log W/2\) the divergence drops out. Substitution gives
\[
 \tfrac32(d\log W)^2+W^{-1}du^2=d\psi^2+C^2d\phi^2,\qquad
 U=C^4 V(\phi),\quad V=3(1-e^{-\sqrt{2/3}\phi})^2/4 .
\]
Varying \(R_h/2-(|d\psi|^2+C^2|d\phi|^2)/2-U\) gives
\[
 R^h_{ab}=\psi_a\psi_b+C^2\phi_a\phi_b+h_{ab}U,\qquad
 \Box_h\psi=CC'|d\phi|_h^2+4 C^3 C' V,\qquad
 \nabla_a(C^2\nabla^a\phi)=C^4 V' .
\]
These substitutions have smooth inverses. **\(\phi=0\) is invariant**. Every Einstein massless solution \(R^h_{ab}=\psi_a\psi_b,\ \Box_h\psi=0\) gives a solution of all the original equations with
\[
 F=1,\quad j=C^2 h,\quad u=\sqrt6\tanh(\psi/\sqrt6),\quad
 \rho=r C,\qquad \rho u=\sqrt6\,r\sinh(\psi/\sqrt6).
\]
Here \(R_j=0\) also follows by the curvature formula and \(6C''=C\). The scalaron's equation and the improvement in the constraints have both been enforced.

## Cauchy branch

Use a regular center, zero expansion tensor for \(h\) initially, \(u=\phi=0\) there, and momenta \(N_h\psi=P,\ N_h\phi=B\). The Jordan normal initially agrees with \(N_h\) and \(N_j u=P\). The Jordan expansion follows by differentiating \(j=W^{-1}h\). Take
\[
 h_{\rm slice}=f_i^{-1}dr^2+r^2d\omega^2,\quad
 \mu_i(r)=\frac14\int_0^r z^2(P^2+B^2)\,dz,\quad
 f_i=1-2\mu_i/r,\qquad M=\mu_i(\infty).
 \tag{1}
\]
Indeed the sectional curvatures are \(-f_i'/(2r)\) twice and \((1-f_i)/r^2\), from \(\Gamma^r_{AB}=-r f_i\omega_{AB}\), \(\Gamma^A_{rB}=\delta^A_B/r,\ \Gamma^r_{rr}=-f_i'/(2 f_i)\). Their sum gives \(2\mu_i'/r^2\) as the normal Einstein row by zero expansion. The normal-tangent row vanishes on both sides. Differentiating \((f_i^{-1}-1)x_k x_l/r^2\) gives the ADM surface integral \(r(f_i^{-1}-1)/2\) in geometric units. This fixes the gravitational data from the two matter momenta. We first take \(B=0\), then vary \(B\) behind an exterior pulse at fixed \(P\).

## Outgoing rays

In the massless sector take coordinates \((s,r)\) with \(s=-r\) initially and \(s\) proper time on the canonical center from the corner onwards. Construct the metric directly in the form
\[
 h=-g b\,ds^2-2g\,ds\,dr+r^2d\omega^2,\qquad
 f=b/g,\quad \mu=r(1-f)/2,\quad q=-s .
 \tag{2}
\]
Thus \(ds\) is null, increasing toward the future, and its rays have increasing \(r\). Write \(e=\max(-s,0)\), \(H=\partial_r(r\psi),\ X=H-\psi,\ L=\partial_s-(b/2)\partial_r\). The system is
\[
\begin{split}
 \psi&=r^{-1}\int_e^r H(s,z)\,dz,\qquad
 g=g_e\exp\left(\tfrac12\int_e^r X^2\,dz/z\right),\\
 b&=(e+\int_e^r g(s,z)\,dz)/r,\qquad
 LH=\tfrac12 b_r X .                                      \tag{3}
\end{split}
\]
At \(s<0\), \(g_e=1/f_i(e),\ b_e=1,\ H_e=eP(e)/\sqrt{f_i(e)}\). At \(s\ge0\), \(g_e=b_e=1\) and averages at zero are continuous limits. For the initial formulas, \(N_h=\sqrt{f_i}\partial_s\) has \(N_h r=0\) and is orthogonal to \(\partial_r-\partial_s\). The slice has the required intrinsic metric. The angular expansion is zero and the momentum constraint gives zero radial expansion too, since the scalar has zero tangential derivative and the radial constraint is \(2r_\ell(k-u_{\rm ang})/r-2\partial_\ell u_{\rm ang}=0\) with proper distance \(\ell\). This last formula follows by taking the radial divergence of the diagonal expansion minus its trace.

For base metric \(\gamma\) with angular block \(r^2\omega\), mixed symbols are \(\Gamma^A_{iB}=r_i\delta^A_B/r,\ \Gamma^i_{AB}=-r\nabla^i r\,\omega_{AB}\). Contracting gives
\[
 R_{ij}=R^{(2)}_{ij}-2\nabla_i\nabla_j r/r,\quad
 R_{AB}=(1-|\nabla r|^2-r\Box_\gamma r)\omega_{AB}.
\]
The base Ricci tensor is proportional to \(\gamma\), since a curvature tensor there has only one independent component. The inverse base entries in order \(ss,sr,rr\) are \(0,-1/g,b/g\) and the volume factor is \(g\). Hence \(R_{rr}=2g_r/(rg)\) and \(R_{AB}=[1-(rb)_r/g]\omega_{AB}\). The scalar equation is
\(-2r\partial_s(r\psi)_r+(r^2 b\psi_r)_r=0\).
These three equations give (3).

Set \(E=G^h-T_\psi\). The \(rr\) and angular **Ricci** rows imply \(E_{rr}=E_{sr}=0\) by trace reversal. For a base index, expanding the connection gives
\[
 \nabla_a E^a{}_j=(gr^2)^{-1}\partial_i(gr^2E^i{}_j)
                   -E^{ab}\partial_j h_{ab}/2.
\]
At \(j=r\) this gives \(E^\theta{}_\theta=0\), then \(j=s\) gives \(\partial_r(r^2 E_{ss})=0\). Explicitly, using \(\Gamma^r_{rr}=g_r/g\),
\(\Gamma^r_{sr}=(gb)_r/(2g)\) and
\(\Gamma^r_{ss}=(gb)_s/(2g)-b g_s/g+b(gb)_r/(2g)\) yields
\[
 \mu_r=\tfrac14 f X^2,\qquad
 E_{ss}=-2g\mu_s/r^2-\psi_s(\psi_s-b\psi_r).
 \tag{4}
\]
At the edge \(\mu=\mu_i,\ \mu_r=\mu_i'\) by (1) with \(B=0\), so \(\mu_s=0\) and \(\psi_s=\psi_r\). At a smooth one-sided center the integration constant also vanishes by (3)–(4), since \(g,b=1+O(r^2)\). Consequently \(E=0\) and
\[
 \boxed{\quad \mu_s=-\frac{r^2}{2g}\psi_s(\psi_s-b\psi_r),\qquad
 L\mu=-\frac{r^2}{2g}(L\psi)^2 .\quad}                       \tag{5}
\]
In the fixed-state test with \(B\) supported deeper inside, all edge checks apply unchanged on \(e>\sup\mathrm{supp}\,B\), with its enclosed mass in \(\mu_i\).

## Flux at infinity

[The estimates](GLOBAL.md) give \(g,b\to G(s)>0,\ r\psi\to A\) with derivatives. Let \(dp/ds=G\), \(Q=-p\), so the asymptotic cross coefficient for \(dp\,dr\) is \(-2\). The same \(Q\) is affine at infinity in the Jordan frame. From (5), \(d\mu_\infty/dp=-A_p^2/2\). In fact
\[
 \mu^j=\frac{\rho}{2}\left[1-C^{-2}
       \big(f\rho_r^2-2\rho_s\rho_r/g\big)\right],\qquad
 \mu^j_\infty=\mu_\infty+ A A_p/6 .
\]
Indeed \(\rho=r+A^2/(12r)+O(r^{-2})\) and \(\rho_r=1+O(r^{-2})\) at fixed \(s\). Thus the integrated Jordan equation, with \(A=0\) before the pulse, is
\[
 \mu^j_\infty(p)=M-\tfrac12\int_{-\infty}^p A_z^2\,dz+A A_p/6,
 \qquad
 -2\,d\mu^j_\infty/dp=A_p^2-(A^2)_{pp}/6 .                  \tag{6}
\]
The endpoint term tends to zero at both ends. The improved flux may have either sign locally. The canonical mass is nonnegative by (3)–(4) and tends to zero at late \(s\) by integrating \(X^2\) with the bounds below. Thus the integrated luminosity equals \(2M\) in this normalization.

For either optical label \(l\), a tensor \(J=\rho^{-2}P(l)\,dl\,dl\) is divergence free away from the center. Indeed \(k=\nabla^j l\) obeys \(\nabla_k k=d(|dl|_j^2)/2=0\) with indices lowered. Its base divergence is zero, since the product of base volume and \(j^{rl}\) is constant up to sign in the null chart. The angular volume is exactly canceled by \(\rho^{-2}\). For a cutoff \(\xi\), \(\nabla^a(\xi J_{ab})=J_{ab}\nabla^a\xi\) and the subtracted part has the opposite divergence. Conservation by itself cannot choose the right \(P\). Equations (3)–(6) keep the entire source, including the separated radiation, in Einstein transport.
