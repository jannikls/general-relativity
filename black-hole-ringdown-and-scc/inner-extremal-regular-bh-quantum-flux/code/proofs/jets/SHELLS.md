# A moving shell changes the critical law

Here \(v\) is advanced time outside the outgoing shell. A positive index \(q\) describes a **remaining mass parameter deficit** \(D v^{-q}\) with \(D>0\). Its differentiated influx has index \(q+1\). In the moving-root example below \(q\) labels root displacement, which can also be taken proportional to an exterior mass deficit. This convention differs from the field index \(q_\psi\) and local flux index \(q_F\) in [the scalar analysis](CLASSICAL.md). If an exterior solution supplies \(T_{vv}\sim A v^{-q_F}\) with finite limiting mass, nonzero constant conversion factor and \(q_F>1\), then \(q=q_F-1\). A field law \(v^{-q_\psi}\) gives \(q=2q_\psi+1\) only under corresponding derivative and transmission hypotheses.

## Distinct transport tests

Put \(h=1/(p-1),\ s=1+h\). For two transparent crossing shells in spherical Einstein gravity write \(f=1-2m/R\). At the vertex \(f\) factors as a common metric factor times the two null derivatives of \(R\). Continuity of tangent derivatives pairs the factors on opposite quadrants, so \(f_A f_B=f_C f_D\). Relative to the common past \(B\), take ingoing and outgoing jumps \(i,o\). The future increment is exactly
\[
 m_A-m_B=i+o-\frac{2io}{R f_B}.
\]
Along a *static* attracting ray, \(i\sim I v^{-q},\ o\to o_0\ne0\) gives a cross term of order \(v^{s-q}\) if \(I\ne0\). Equality gives a constant. For a prescribed continuous source on a frozen ray the weighted integral \(\int^v t^{s-q-1}dt\) instead grows logarithmically at equality. Neither expression is the solution of the moving problem below.

For one outgoing shell between ingoing generalized Vaidya regions, assume a transparent Einstein junction with no additional work on the shell. Write \(R=a+x,\ f_\pm=1-2m_\pm/r,\ v=v_-\). The two null conditions and continuity of \(T_{kk}\) give
\[
 R'=f_-/2,\quad v_+'=f_-/f_+,\qquad
 (\partial_{v_+}m_+)v_+'=(f_+/f_-)\partial_v m_- . \tag{5}
\]
Indeed \(4\pi R^2 T_{kk}=(k^v)^2\partial_v m\) in these units. All functions are evaluated at the shell. Only partial time derivatives at fixed radius enter the matching. Treating them as total derivatives would discard the radial pressure contributions.

## Model A. The perturbation unfolds the limiting root

Take \(f_\pm/2=-B x^p+d_\pm(v_\pm)\) in a radial collar, \(B>0\), \(d_-=D v^{-q}\). The collar can be joined by radial cutoffs to a common regular core and an asymptotically flat exterior with ADM mass \(M_\infty-\lambda d_\pm\), \(\lambda>0\), for each finite parameter. This defines an effective stress via Einstein's equation, with no energy condition on the joining layers. It does not derive the family from microphysics. Work from a sufficiently late ray with \(x>(d_-/B)^{1/p}\) in the collar. Set
\[
 y=B x^p-Dv^{-q}=-x',\quad j=d_--d_+,\quad \Delta m=Rj,\quad I=qD v^{-q-1}.
\]
Then \(f_-=-2y,\ f_+=-2(y+j)\) and (5) gives the **exact** system
\[
 y'=-pBx^{p-1} y+I,\qquad j'=I j/y,\qquad
 j(v)=j_0\frac{y(v)}{y_0}\exp\left(\int_{v_0}^v p Bx^{p-1}dt\right). \tag{6}
\]
Here \(j_0>0\) is the counterstream. The shell stays on the contracting side because \(y'=I>0\) at zero. Its nonnegative decreasing \(x\) must tend to zero by the ODE. Both lapse values stay negative for finite \(v\). The ratio in (5) is defined throughout. This model allows arbitrary \(d_+<d_-\), so has no finite parameter cap by construction.

| Mass index | Exterior characteristic | Jump for \(j_0>0\) |
|---|---|---|
| \(q>s\) | \(x\sim C_0 v^{-h}\), \(C_0=(h/B)^h\) | \(j\to j_\infty\in(0,\infty)\) |
| \(q=s\) | \(x\sim C v^{-h}\), \(BC^p=hC+D\) | \(j\sim K v^\alpha,\quad \alpha=pD/C>0\) |
| \(0<q<s\) | \(x\sim C_*v^{-q/p},\ C_*=(D/B)^{1/p}\) | \(\log j\sim pB C_*^{p-1}v^{1-q/s}/(1-q/s)\) |

This gives a stretched exponential for slow forcing. Freezing the degeneracy before taking the limit misses the effect of shifting the root. The threshold is inclusive on the divergent side.

**Proof.** With \(t=\log v,\ X=v^h x\), the fast and marginal equations are \(X_t=hX-BX^p+D e^{(s-q)t}\). At large \(X\) the drift is strictly negative. Positive \(X\) cannot approach zero since the drift is at least \(hX/2\) near zero. In a compact positive interval outside any neighborhood of the unique positive limiting equilibrium the drift points towards that neighborhood with a uniform gap for sufficiently late times. This proves convergence, hence \(y\sim h C_i v^{-s}\) with the appropriate \(C_i\). For \(q>s\), \(I/y\sim qD v^{s-q-1}/(h C_0)\) is integrable. At equality the limiting equation is autonomous and its linearization at \(C\) is \(h-pBC^{p-1}<0\). The error therefore decays exponentially in \(t\), by the mean value theorem in a small neighborhood. It follows that \(vI/y=pD/C+O(v^{-\delta})\) for some \(\delta>0\). This proves the claimed equivalent with \(K>0\). Choosing \(x=Cv^{-h}\) initially gives the exact power solution.

For \(q<s\), the lower barrier \(C_*v^{-q/p}\) follows from \(y>0\). For every \(\epsilon>0\), at or above \((1+\epsilon)C_*v^{-q/p}\) the scaled variable \(X=v^{q/p}x\) obeys \(X_t=(q/p)X+v^{1-q/s}(D-BX^p)\). The second term dominates uniformly relative to \(X\) on this half-line. The upper barrier is eventually entered and remains invariant. With \(a_0=pBC_*^{p-1}\), \(pBx^{p-1}\sim a_0 v^{-q/s}\). In the first equation of (6), the barriers
\[
 y_\pm=(1\pm\epsilon)(qD/a_0)v^{-1-q/p}
\]
have derivatives \(o(I)\), and residuals \(y_\pm'+pBx^{p-1}y_\pm-I\sim\pm\epsilon I\). Any initial mismatch is bounded by a multiple of \(\exp(-\int pBx^{p-1})\) via the integrating factor. It is smaller than every power. Thus \(y\sim (q/p)C_* v^{-1-q/p}\), and integration of \(I/y\) proves the last row. These estimates supply the speed hypotheses of the Lean theorem.

The same asymptotics hold for a separable unfolding \(f_\pm/2=-b(x)+g(x)d_\pm\) with smooth \(b=Bx^p+O(x^{p+1}),\ g=1+O(x)\) and \(g>0\), using \(y=b-gd_-\). Indeed \(j'/j=g I/y,\ y'=-(b'-g'd_-)y+gI\). The zero-speed barrier is the positive root of \(b/g=d_-\) in a small collar where \(b/g\) is increasing. In the first two regimes the additional drift at bounded \(X\) is \(O(e^{-ht})\), preserving exponential relaxation at marginality by variation of constants. In the slow regime use the same upper barrier and \(b'-g'd_-\sim a_0v^{-q/s}\). Now \(\Delta m=R g j\). In particular one may unfold either IE metric by adding \(2g d_\pm\) to its lapse near the horizon. Varying the original rational-family parameters while **preserving** the triple root is a different perturbation.

## Model B. The root moves but retains multiplicity

Let \(f_\pm/2=-B(x-H_\pm)^p,\ H_-=E v^{-q},\ E>0\). Denote \(y=x-H_->0,\ z=x-H_+>y\). With the same junction (5),
\[
 y'=-B y^p+qE v^{-q-1},\qquad H_+'=(z/y)H_-',\qquad
 w=z/y-1,\quad w'=B y^{p-1}w,\quad \Delta m=RB(z^p-y^p).
\]
Here \(H_+'\) means the total derivative of the pulled-back parameter. The cancellation follows by dividing the two factors \(z^{p-1}\) and \(y^{p-1}\) in the mass derivatives. Unlike the additive model, the law for the mass jump itself is nonlinear.

Apply the preceding characteristic analysis to \(y\) with forcing index \(q+1\) and amplitude \(qE\). If its derivative is initially positive, the rescaled drift comparison still proves convergence to the stated asymptote. For \(q>h\), \(v^h y\to C_0\) with error \(O(v^{-\delta})\) for some \(\delta>0\). Indeed the asymptotic drift derivative is \(-1\), and the exponentially decreasing forcing in log time permits any sufficiently small \(\delta<\min(1,q-h)\). Thus \(w\sim K v^h\) and \(z\) tends to a finite positive value. For \(q=h\), \(BC^p=hC+hE\), \(w\sim K v^{BC^{p-1}}\), and
\[
 \Delta m\sim K'v^{p(BC^{p-1}-h)}=K'v^{phE/C}.
\]
For \(0<q<h\), \(\log\Delta m\sim pB(qE/B)^{(p-1)/p}v^{1-(q+1)/s}/[1-(q+1)/s]\). At a fixed root with varying prefactor only, \(f_\pm/2=-B_\pm(v_\pm)x^p\), (5) gives \(B_+/B_-=\mathrm{constant}\). The jump then decays if \(B_-\) tends to a positive constant. The same \(p\) and the same asymptotic mass index can therefore yield different instability tests. For example \(p=3,q=1\) gives inflation in A and bounded mass in B. To compare the same asymptotic mass law, take \(d_-=D/v,\ H_-=E/v\) and in B interpolate by a radial cutoff to an exterior of mass \(M_\infty-(\lambda D/E)H_-\). In a shared late collar the partial mass influx in B has an extra factor \(y^{p-1}\). The two laws therefore match the exterior mass index without matching the local influx on the shell. Both are effective junction examples.

**A bounded regime in the original rational family.** Let \(f(r,M)=-2B(r,M)(r-a(M))^p\) near the limiting inner horizon with \(B>0\) smooth, \(a'(M_0)<0\), and \(M_-=M_0-Dv^{-q}\). This includes \(a(M)=1+\gamma(1/M-1/4)\) for small \(\gamma>0\), outer radius fixed at 4 or varying smoothly from 4, and either IE value of \(\beta\). The identity at fixed \(r\)
\[
 \partial_M\log|f|=\partial_M\log B-p a'(M)/(r-a(M))
\]
is comparable to \(1/(r-a(M))\) in a sufficiently small positive collar. When \(q>h\), the same rescaled barrier argument gives \(y=R-a(M_-)\sim C_0v^{-h}\), since \(-a'(M_-)M_-'=O(v^{-q-1})\). Thus the exterior partial logarithmic rate \(G=(\partial_M\log|f_-|)M_-'\) is positive and integrable. Matching gives \(M_+'=G/(\partial_M\log|f_+|)\). Start sufficiently late with \(M_0<M_+(v_0)<M_0+\eta/2\) for a small admissible \(\eta\). The denominator stays bounded below by a positive constant as long as \(M_+\le M_0+\eta\), since \(a\) decreases. Choose \(v_0\) so the tail integral divided by that lower bound is \(<\eta/2\). Continuation keeps the parameter inside this interval, with \(f_+<0\) and finite mass. This is a late-strip bounded-mass result within the actual parameter family. No estimate through earlier collapse is implied. Parameter caps and modifications of the interior far from this strip can invalidate extrapolation of either normal form.

## Simple horizon and scalar controls

For \(p=1\) in A, \(y'=-\kappa y+qD v^{-q-1}\) with \(B=\kappa>0\). The integrating factor gives \(y\sim qD v^{-q-1}/\kappa\) and **exactly** \(j=j_0(y/y_0)e^{\kappa(v-v_0)}\). At a simple charged RN inner horizon \(b=-f_{\rm final}/2,\ g=a/r\) with \(b'(0)=\kappa=(r_+-a)/(2a^2)\). The linear damping \(b'-g'd_-\to\kappa\) first gives the same \(y\) equivalent by barriers. Hence \(x=O(v^{-q})\) and the damping error is integrable for \(q>1\). Integrating the separable equation yields \(\Delta m\sim K e^{\kappa v}v^{-q-1}\), the Poisson–Israel exponential rate in the [Ori model](https://doi.org/10.1103/PhysRevLett.67.789). The logged \(v=128\) factor is the leading comparison function with \(K=1,\ \kappa=3/2,\ q=3\). A vanishing counterstream gives exactly zero jump in either model.

A scalar cannot in general be replaced by two transparent dust streams. In spherical Einstein gravity the radial affine constraint gives \(r_{\lambda\lambda}=-4\pi G r T_{\lambda\lambda}^{\rm total}\). With positive bounded limiting radius, a nonzero fixed-sign total affine stress of order \(|\lambda|^{-\gamma}\) is incompatible with a finite radial slope for \(\gamma\ge1\) and with a finite radius for \(\gamma\ge2\), by one and two integrations. If a static boost and a flux tail persist, \(\gamma=2p-(p-1)q_F\). These are necessary tests under those assumptions. Metric response changes the affine relation, and supporting matter enters the total. No coupled scalar data theorem is assumed. When the mass diverges at finite \(R\), the angular sectional curvature \(2m/R^3\) diverges on that side. Neither finite mass nor this divergence determines a unique spacetime extension or a bounce.
