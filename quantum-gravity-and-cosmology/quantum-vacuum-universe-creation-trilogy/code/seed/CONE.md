# Local development for the two seed controls

The positive-duration examples in [SEED](SEED.md) have a flat homogeneous center, a smooth finite collar and an exactly time-symmetric Schwarzschild end. The collar can cross zeros of \(1-2\mu/r\). Here is a direct local existence and matching proof in this setting. It does not divide by an outgoing expansion.

## Equations off the axis

Write \(u=\tau-\ell,\ v=\tau+\ell\), where \(\ell\) initially denotes proper radius. Write the metric as
\[
 -e^{2\lambda}du\,dv+r^2 d\omega^2 .
\]
On \(\tau=0\) prescribe \(\lambda=0,\ \lambda_\tau=k,\ r_\tau=h,\ \phi_\tau=P\) and the given functions \(r,\phi\). These give exactly the intrinsic metric and expansion tensor. The two base connection entries are \(\Gamma^u_{uu}=2\lambda_u,\ \Gamma^v_{vv}=2\lambda_v\), so the base Ricci cross entry is \(-2\lambda_{uv}\). Inserting in the radial and angular curvature contractions of [GEOMETRY](GEOMETRY.md) gives
\[
 \begin{split}
 r_{uv}&=-r_u r_v/r-e^{2\lambda}(1-r^2V)/(4r),\\
 \lambda_{uv}&=-\phi_u\phi_v/2+r_ur_v/r^2+e^{2\lambda}/(4r^2),\\
 \phi_{uv}&=-(r_u\phi_v+r_v\phi_u)/r-e^{2\lambda}V'/4 .
 \end{split}
\]
Indeed the angular coefficient is \(1+4e^{-2\lambda}(r_u r_v+r r_{uv})\) and must equal \(r^2 V\). The cross equation is \(-2\lambda_{uv}-2r_{uv}/r=\phi_u\phi_v-e^{2\lambda}V/2\). The last row follows from the volume \(e^{2\lambda}r^2\sin\theta/2\). The residual \(E=G-T\) has only \(uu,vv\) rows left since the two solved Ricci rows give the trace. The constraints give \(E_{\tau\tau}=E_{\tau\ell}=0\) initially, hence both residuals vanish there. Using the divergence formula in GEOMETRY with this base volume gives \(\partial_v(r^2 E_{uu})=\partial_u(r^2 E_{vv})=0\). Thus the remaining equations hold wherever both backward characteristics meet the data away from zero.

On any compact initial interval with \(r>0\) these form \(Y_{\tau\tau}-Y_{\ell\ell}=4J(Y,Y_\tau,Y_\ell)\) for \(Y=(r,\lambda,\phi)\) and the displayed smooth right sides. For \(Y(0)=Y_0,\ Y_\tau(0)=Y_1\) set
\[
 Y^f=\tfrac12[Y_0(\ell-\tau)+Y_0(\ell+\tau)]+\tfrac12\int_{\ell-\tau}^{\ell+\tau}Y_1(z)dz .
\]
Iterate \(Y\mapsto Y^f+2\int_0^\tau\int_{\ell-(\tau-t)}^{\ell+(\tau-t)}J(t,z)\,dz\,dt\) on the shrinking interval. Differentiating the endpoints verifies the initial values and equation for a smooth fixed point. On a closed \(C^1\) ball around \(Y^f\) small enough to preserve positive radius, \(J\) and its first derivatives in all arguments have finite bounds \(C,L\). For \(\tau\le T\le1\) the added term and each first derivative are bounded by \(4TC\) in the maximum norm, and differences cost \(4TL\) times the \(C^1\) distance when \(L\) bounds the row sums. Choose \(T\) so the iteration stays inside the ball and shrinks differences by at least a factor two. Summing the increments gives the unique \(C^1\) limit. For smoothness, the two first derivatives along the characteristics have integral formulas obtained by differentiating once, with a single integral of \(J\) along each side. Differentiate those formulas in space. At each subsequent order the top derivatives enter linearly inside a time integral with bounded coefficient \(DJ\), and all other terms involve lower derivatives. For smooth iterates this gives uniform bounds by induction, using the same short interval and absorbing \(4TL\) times the maximum up to any finite iterate. Bounds one order higher and uniform convergence imply convergence of the derivatives by one-sided difference quotients. The differential equation supplies the remaining time derivatives. This proof also gives uniqueness on each intersecting smaller cone by shortening time as needed.

## Patching

At the center use the homogeneous solution in conformal time \(d\tau=dt_E/(a_E/a_{E0})\), with \(r=(a_E/a_{E0})\ell\), \(\lambda=\log(a_E/a_{E0})\). The launch equations in SEED follow from the homogeneous metric and scalar equations. Conversely the Jordan time row and \(R_J=3(F-1)\) used there suffice on the expanding branch. Indeed the metric Euler tensor is divergence free when the \(F\) equation holds, by differentiating \(F G_{ab}+(g_{ab}\Box-\nabla_a\nabla_b)F+3g_{ab}(F-1)^2/4\). Isotropy and the zero time row then force the spatial pressure to vanish by \(3H_J\,p_{\rm residual}=0\). The ODE bounds in SEED keep this solution smooth through the finite experiment.

On the time-symmetric end use the Schwarzschild metric verified in [CERT](CERT.md) at \(r>2\mathcal M\) (the vacuum curvature calculation needs no small mass). For \(J(r)=r+2\mathcal M\log(r-2\mathcal M)\), choose null coordinates by
\(t_S-J(r)=-J(r_i(-u)),\ t_S+J(r)=J(r_i(v))\)
where \(r_i(\ell)\) is the initial radius. Since \(r_i'=\sqrt{1-2\mathcal M/r_i}\), the base conformal factor is one initially, with even time dependence by symmetry, and all prescribed velocities are zero.

Use a compact collar interval overlapping both explicit regions and choose the short time less than half the overlap widths. The shrinking regions then cover a full slab and match by the integral uniqueness argument. Retain the whole homogeneous open cone \(\ell+\tau<R\) beyond that slab. Radial inward signals travel at unit coordinate speed, and nonradial causal signals have at most that radial speed. A past-directed causal curve from this cone stays inside it until reaching the slab. The resulting development contains the protected central experiment without a long-time smoothness hypothesis on the collar.

## Fixed-state test with a massive interior

The same construction supplies a local full Cauchy development for the two-field experiment of [test 2](BREAKER.md). Here the center is initially vacuum on an open ball, so use a Minkowski cone. Use the canonical metric \(h\) and its two fields from GEOMETRY. In the first two equations replace \(V\) by \(U\) and \(\phi_u\phi_v\) by \(\psi_u\psi_v+C^2\phi_u\phi_v\). For each \(z=\psi,\phi\) the last equation becomes
\[
 z_{uv}=-(r_u z_v+r_v z_u)/r-e^{2\lambda}J_z/4,\qquad
 J_\psi=CC'|d\phi|_h^2+4C^3 C' V,\quad
 J_\phi=C^2 V'-2(C'/C)\langle d\psi,d\phi\rangle_h .
\]
This follows by the same volume calculation with the two scalar equations of GEOMETRY. All products still involve only first derivatives and smooth functions of the unknowns. The divergence proof still applies, since differentiating the combined stress leaves the two scalar equation residuals times their field gradients. The contraction and all smoothness estimates on the compact collar are unchanged in form.

To match the optical wedge on the overlap, label its two null families by the negatives and positives, respectively, of the initial proper distance at which they start. In (2) one family is \(s\) constant and the other solves \(dr/ds=-b/2\). The derivative of the latter flow in initial radius at fixed initial time is an exponential of the integral of \(-b_r/2\), and transversality at the moving initial edge adds a nonzero factor. Thus these are smooth coordinates locally, with no vanishing Jacobian. Null coordinate lines force the two diagonal base entries to be zero. Their initial metric and velocities are precisely the prescribed ones because on the initial slice \(\ell\) is proper distance, \(\tau\) is unit normal time there, and the radial expansion is \(k\). The integral uniqueness proof gives equality on the overlap. Inward past characteristics from the wedge go to larger starting radii and outgoing ones stay on their original label, so no additional data from the massive interior enter it. This yields a single development containing the short full slab and the entire open wedge used for the fixed-state comparison. It does not extend the massive interior to arbitrarily late times.
