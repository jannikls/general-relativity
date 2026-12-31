# An outermost MOTS with area above the Schwarzschild value

## Claim and conventions

I checked [Da Xu, v4](https://arxiv.org/abs/2512.06918v4), Theorem 1.1 and the definitions in Section 4, against the independently downloaded 227-page PDF and TeX source (7,394 logical lines, 7,393 newline characters). Line numbers below refer to `arxiv_submission.tex` in the [v4 archive](https://arxiv.org/src/2512.06918v4). [Theorem 1.1, equation (2), p. 5](https://arxiv.org/pdf/2512.06918v4#page=5) (TeX 158–179) asserts \(M_{\rm ADM}\ge\sqrt{A/(16\pi)+4\pi J^2/A}\) for the area of the MOTS itself. Remark 1.4 specifies exterior vacuum. Remark 1.12 (p. 11, lines 302–304) includes zero angular momentum. Definitions 4.2–4.4 on p. 15 fix the conventions. There is no outer area minimization, no prohibition on a past horizon outside, and no maximal-slice assumption. Lines 422–440 specify falloff, the expansion, and a particular stability operator. I use signature `-+++`, future unit normal T, and extrinsic curvature \(K_{ij}=\langle\nabla_iT,e_j\rangle\).

**Result.** Each of the three cuts below gives exact vacuum data on an asymptotically flat manifold with a compact inner boundary strictly behind the MOTS. One may also close off the inside by a smooth dominant-energy fill, obtaining complete boundaryless data with vacuum throughout the required exterior. These are two different interior choices. The fill can contain matter. Section 6 explains exactly what Cauchy property is proved. The complete filled example contradicts (2) as stated. The all-vacuum example does so under a reading admitting an inner boundary. The argument needs neither a complete all-vacuum extension nor a Cauchy development for specified matter fields. No spin perturbation is needed.

## 1. The spacetime and the cuts

Let \(\gamma\) be the unit round metric, \(g_2=e^{2\lambda}\gamma\), \(K_2=e^{-2\lambda}(1-\Delta_0\lambda)\), with Laplacian nonpositive on harmonics. Use the outgoing Robinson–Trautman metric
\[
 ds^2=-\Phi du^2-2\,du\,dr+r^2g_2,\qquad
 \Phi=K_2+2r\lambda_u-2m/r,\qquad
 12m\lambda_u=\Delta_{g_2}K_2 .
\]
Here \(m>0\) is constant. The area of \(g_2\) stays \(4\pi\) by integration. [The independent tensor check](src/symbolic.py) computes every Ricci component in \(z=\cos\theta\). Only \(R_{uu}=(\Delta_{g_2}K_2-12m\lambda_u-4m')/(2r^2)\) can survive even if m varies. The identities extend through the coordinate poles by smoothness.

Use [Chruściel's forward existence and convergence theorem](https://homepage.univie.ac.at/piotr.chrusciel/papers/RTCMP.pdf) and the differentiated late-time expansion and Schwarzschild matching summarized in [Bičák–Podolský, equations (9)–(13)](https://arxiv.org/pdf/gr-qc/9901018#page=5). Work in a fixed angular gauge making the limiting metric round. A fixed conformal reparametrization along the symmetry axis suffices, including for the odd mode. It leaves the original areas unchanged. In this gauge \(\lambda=O(e^{-2u/m})\), with the needed derivatives. This is a forward argument starting at \(u=0\).

For any leaf \(u=\mathrm{const},\ r=f(\omega)>0\), use the future null pair
\[
 k=\partial_r,\qquad
 l=\partial_u+\tfrac12(-\Phi+|\nabla\log f|^2)\partial_r+
 f^{-2}\nabla^A f\,\partial_A,\qquad k\cdot l=-1 .
\]
Here angular operations use \(g_2\). Contracting the vector second fundamental form against the negatives of these normals gives
\[
 \theta_k=2/f,\qquad
 \theta_l=-\frac{K_2-2m/f-\Delta\log f}{f}.
\]
This is the past-horizon equation when viewed from the usual radiation end. Which null normal is outward on our slice matters.

Let \(\rho(u,\omega)\) solve \(\Delta\log\rho=K_2-2m/\rho\). For completeness set \(w=\lambda+\log(\rho/(2m))\). The equation is \(\Delta_0 w-1+e^{3\lambda-w}=0\). The minimum and maximum of \(3\lambda\) are ordered constant barriers. Standard elliptic sub- and supersolution iteration gives existence, and the negative zeroth order derivative gives uniqueness. Elliptic regularity and the invertible linearization give smooth dependence, including \(\rho=2m+O(e^{-2u/m})\) with derivatives and the induced expansion in powers of the Kruskal variable. Uniqueness preserves the angular symmetries.

At \(u=0\) choose \(m=1\) and \(\lambda=\epsilon P_\ell-\tfrac12\log\langle e^{2\epsilon P_\ell}\rangle_0\) in the original coordinates. Here and below brackets denote probability averages. Gauss–Bonnet gives \(\langle2m/\rho\rangle_{g_2}=1\). For \(v=\rho/(2m)\),
\[
 \frac{A}{16\pi m^2}-1
 =\left\langle v^2-3+2/v\right\rangle_{g_2}
 =\left\langle (v-1)^2(v+2)/v\right\rangle_{g_2}>0 .
\]
Equality would require constant curvature. A round conformal factor on the sphere has inverse exponential affine in the unit normal coordinates, which excludes each nonzero polynomial mode here. Alternatively the three strict interval bounds suffice.

| Mode | Amplitude | Enclosure of A divided by \(16\pi m^2\) | Excess in percent, rounded |
|---|---:|---:|---:|
| 2 | 0.1 | [1.00196465088952, 1.00196465088953] | 0.196465 |
| 2 | 0.3 | [1.01762629505298, 1.01762629505299] | 1.762630 |
| 3 | 0.3 | [1.02263537182085, 1.02263537182086] | 2.263537 |

The interval proof is in [PROOF.md](PROOF.md). The following construction works at these initial cuts. Late-time smallness of the initial distortion is unnecessary.

## 2. A spacelike slice starting at the specified cut

Use \(f=\kappa(u)\rho(u,\omega)\), \(\kappa(0)=1\), \(0<\kappa<1\) for \(u>0\). Removing the tangential shift from the coordinate velocity gives
\[
 W=l-\tfrac12 S k,\qquad
 S=-\Phi-2f_u-|\nabla\log f|^2
 =\frac{2m}{\kappa\rho}-2\rho\kappa'
 -K_2-2\kappa(\rho_u+\rho\lambda_u)-|\nabla\log\rho|^2 .
\]
S is the Schur complement of the positive angular block. Positivity is necessary and sufficient. The last three terms together are uniformly bounded for \(0\le\kappa\le1\). Also \(0<c\le\rho\le C\). Choose \(0<k_0<1/4\) so the first term dominates that bound whenever \(\kappa\le2k_0\). Start with fixed sufficiently negative \(\kappa'(0)\) and any prescribed finite \(\kappa''(0)\). Keep the derivative sufficiently negative down to \(2k_0\), then flatten smoothly to \(k_0\) with nonpositive derivative. This is possible by shortening the initial jet interval, continuing with a constant slope and scaling the duration of a smooth slope cutoff to give the remaining drop. Wait at \(k_0\) until a large finite time B.

For \(u\ge B\) take
\[
 \kappa=1-(1-k_0)\exp[-\tau(u-B)/(4m)],
\]
where \(\tau=0\) on the negative half-line, \(0\le\tau'\le1\), and \(\tau'=1\) after one unit. In Schwarzschild the margin is
\[
 S_0=1/\kappa-1-4m\kappa'\ \ge\ (1-\kappa)^2/\kappa .
\]
The actual error is at most \(C(k_0)e^{-2u/m}\). The margin is at least \((1-k_0)^2e^{-(u-B)/(2m)}\), so choosing B large proves strict spacelikeness everywhere up to the join. The initial slope can be chosen independently of B.

## 3. Crossing the null join and reaching spatial infinity

Set \(U=-e^{-u/(4m)}\), \(UV=(1-r/(2m))e^{r/(2m)}\). Near the join the spacetime differs from Kruskal by \(O(U^6)dU^2\) and angular terms of order \(U^8\). The expansion cited in Section 1 gives matching derivatives through order five when the other side is exactly Schwarzschild. No distributional shell occurs. Smoothness of all orders across this join is not asserted.

Eventually \(\kappa=1+dU\) with fixed \(d>0\), and the graph is
\[
 V=-d\exp(1+dU)+O(U^7).
\]
The differentiated remainder follows from the smooth elliptic solution map applied to the late-time expansion. Continue by the displayed leading graph. At zero its derivative is \(-ed^2<0\), the angular shift vanishes, and the Kruskal cross coefficient is strictly negative. Thus the induced metric stays positive at zero itself. For \(U>0,V<0\), keep \(V'<0\) and join smoothly to \(V=-cU\), \(c>0\), i.e. a constant Schwarzschild-time end. For instance interpolate the positive derivative of \(-V\) to a constant on a compact interval with a positive bump chosen to match the endpoint value. Choose c and the endpoint large enough first. The metric there is the standard spatial Schwarzschild metric and \(K=0\). Its ADM energy is m and its momentum vanishes. The data are at least \(C^4\) for the metric and \(C^3\) for K, enough for line 205 with \(k=3\) and any \(0<\beta<1\). Decay rate one works in Definition 4.2.

## 4. Outermostness and the two stability operators

The outward unit normal is \(\nu=W/\sqrt S\) and \(T=(l+Sk/2)/\sqrt S\). Thus \(T+\nu=2l/\sqrt S\). Increasing u is outward toward the end just constructed. In particular
\[
 \theta_l=\frac{2m}{\kappa\rho^2}(1/\kappa-1),\qquad
 H=\frac{\theta_l-S/f}{\sqrt S}.
\]
The selected cut has \(\theta_+=0\), \(H=-\sqrt S/\rho<0\) and Xu's \(H-\mathrm{tr}_\Sigma K=2H<0\). The other future null expansion is positive. Calling this surface future trapped in both null directions would be wrong.

All subsequent leaves have strictly positive outgoing expansion. At \(U=0,V<0\) the future outward null direction is a positive multiple of \(\partial_U\), and \(r_U=-2m V/e>0\). Farther into the left exterior the same derivative remains positive. Any compact separating competitor reaching outside has a maximum of the outward leaf parameter there. Its normal points toward the end at that contact. The inside tangent graph has mean curvature at least the leaf's, and the tangential K traces agree. This precludes even a weakly outer trapped competitor, without assuming symmetry or a graph globally.

For the actual linearization of \(H+\mathrm{tr}_\Sigma K\), differentiating the expansion at zero gives
\[
 L_{\rm var}(\sqrt S)=-4m\kappa'(0)/(\sqrt S\rho^2)>0 .
\]
A tangential derivative of the zero expansion contributes nothing.

**Additional check required by line 437.** Xu's displayed operator is
\[
 L_X p=J_H p-\mathrm{div}(Xp)-X\cdot\nabla p,
 \quad J_H=-\Delta_\Sigma-|A_\Sigma|^2-\mathrm{Ric}_g(\nu,\nu),
 \quad X=K(\nu,\cdot)^\top .
\]
It cannot simply be identified with the variation above. Write the coordinate velocity as \(\sqrt S\nu+Y\). Mean curvature variation gives \(J_H\sqrt S=\partial_u H-Y(H)\). The cut, Y, S, their tangential derivatives, and X depend only on the first radial graph jet in u. For X use \(K(e_A,\nu)=\langle\nabla_{e_A}T,\nu\rangle\). In \(\partial_u H\), the coefficient of \(\kappa''(0)\) is precisely \(1/\sqrt S\), since \(S_u\) contains \(-2\rho\kappa''\) and \(\theta_l=0\). Here the acceleration contribution is \(-S_u/(2\rho\sqrt S)\), coming from differentiating \(-\sqrt S/f\). Consequently
\[
 L_X\sqrt S=B_0(\omega)+\kappa''(0)/\sqrt S
\]
with fixed bounded \(B_0\). Choose the free second derivative large and positive uniformly. Section 2 preserves the chosen first jet. Both operators now have strictly positive principal eigenvalue, by pairing the positive test function with the positive adjoint principal eigenfunction on the closed surface. This extra step repairs a genuine omission in an earlier argument.

## 5. Constraints and symmetry

Gauss–Codazzi with the chosen sign gives \(2\mu=R_g+(\mathrm{tr}K)^2-|K|^2=2G(T,T)=0\) and \(j_i=\nabla^k K_{ki}-\partial_i\mathrm{tr}K=0\) in vacuum, including the join by continuity. The axis has regular poles. The rotational action and azimuthal reflection preserve both data tensors. In particular \(K(\eta,\nu)=0\) by reflection about each meridian, so the stipulated Komar integral vanishes.

## 6. Interior and Cauchy qualifications

There is no need to run the parabolic equation backwards. To put the cut in the interior, apply [Chruściel–Cong, Proposition 6.1 and the construction of Theorem 6.4](https://arxiv.org/pdf/2302.06928#page=19) to a **smooth collar** only. More directly, take a compact segment of the initial null cone with r endpoints strictly bracketing the range of \(\rho(0,\cdot)\). Its vacuum characteristic data of all orders are given by the forward solution. The past-side construction of Proposition 6.1 matches all transverse jets on the interior segment, so retain the original future side. The free transverse metric and scalar jets can be extended equivariantly by averaging the smooth Borel extensions over the compact rotation and reflection group in invariant product coordinates. Positivity holds on a sufficiently short interval. The characteristic transport equations and uniqueness in the symmetry-preserving gauge propagate the symmetry. Extend the spacelike graph smoothly a short distance across zero. This also supplies a collar on both sides for taking normal variations.

* **Exact vacuum choice.** Stop a little inside the cut, with a smooth compact inner boundary. These data are metrically complete with the boundary included. A Gaussian normal slab over them inside the extended metric gives a precise Cauchy interpretation with timelike boundary. A common time width exists by compactness on the core and the uniform Schwarzschild geometry on the far end. Shrink the width so the spatial metrics are uniformly equivalent to the initial one. Time-parametrized causal curves have bounded spatial speed. At any finite interior endpoint time, completeness gives a limit, including on the wall, where a vertical timelike continuation exists. Every inextendible causal curve therefore meets time zero exactly once. Alternatively discard the wall and take the ordinary globally hyperbolic development of the open initial manifold. The open slice then has a missing finite-distance end. No claim is made that the graph is Cauchy for the entire maximally extended RT diagram.
* **Boundaryless choice for H1–H4.** The next paragraph gives a compact DEC fill strictly behind the cut. This version has one complete AF end and no wall. It addresses a reading of Definition 4.2 requiring a manifold without boundary. The fill is not asserted vacuum. H3 imposes vacuum only on the exterior. DEC here is the initial-data constraint inequality of Definition 4.3. The slab argument above pertains to the vacuum data with boundary.

### A compact DEC fill

Use inward Gaussian distance t starting a little inside the cut, in the smooth vacuum collar. Write
\[
 g=dt^2+h_t,\quad A=h_t'/2,\quad H=\mathrm{tr}_h A,\quad
 K=\alpha\,dt^2+2\beta\,dt+T_s,\quad P=\mathrm{tr}_h T_s .
\]
Here H uses the **inward** normal. At the cut \(H=P>0\), so both are uniformly positive on the short collar. The exact constraints in these coordinates are
\[
 \mu=\tfrac12(R_h-|A|^2-H^2)-H'+\alpha P+
 (P^2-|T_s|^2)/2-|\beta|^2,
\quad j_t=\mathrm{div}_h\beta+H\alpha-A:T_s-P',
\]
\[
 j_A=\beta'_A+H\beta_A+(\mathrm{div}_h T_s)_A-\partial_A(\alpha+P).
\]
In particular a spatially constant-on-leaves addition L(t) to \(\alpha\) increases \(\mu-|j|\) by at least \(L(P-|H|)\) for \(L\ge0\), regardless of L'.

On \([0,\delta]\) multiply both h and \(T_s\) by \(e^{-2f}\) with \(f'=H(0,\omega)b(t/\delta)/2, f(0)=0\), using the original inward H at zero. Choose a smooth increasing step b from 0 to 1 flat at both ends, strictly increasing inside, with \(b'/b\) bounded below on \(0<b\le 4/5\), e.g. the normalized pair of exponential flat cutoffs. The new trace is \(H_{old}-H(0)b\), while P is unchanged. Before adding L the constraints give uniformly
\[
 \mu-|j|\ \ge\ H(0)b'/\delta-Cb .
\]
Indeed only \(-H'\) involves the second t derivative, the angular derivatives of f through order two are \(O(\delta b)\), and all remaining changes are \(O(b)\) by the displayed formulas. Choose the starting leaf close enough and then \(\delta\) small enough that \(P-|H|\) is bounded positively for \(b\ge 1/2\). Raise L smoothly from zero to a large constant on \(1/2<b<4/5\). This proves DEC through the step, using the derivative bound on its first part and L on its last part.

Continue the metric smoothly to a round product collar, keeping \(|H|<P\). Here are details of the available freedom. First continue the rescaled collar with b equal to one, then freeze h by composing its parameter with a smooth cutoff of derivative between zero and one ending at zero. Keep P positive, flatten its parameter the same way, and interpolate it to a large positive constant while h is fixed. With P larger than the maximum absolute mean curvature of a fixed smooth metric interpolation to a round product, carry out that interpolation. The trace-free part of \(T_s\), \(\beta\), and the original part of \(\alpha\) may be cut off smoothly on the frozen collar. Take the added constant L larger than the bounded background constraint errors divided by the positive minimum of \(P-|H|\) on this compact transition. On the round product with \(T_s=P h/2\), reduce the total \(\alpha\) to \(P/2\) through positive values. Here \(j=0\) and \(\mu>0\). Close by a round warped ball with product collar and nonnegative scalar curvature, using a smooth concave warping function from a linear center to a constant, with slope between zero and one. Keep \(K=(P/2)g\) with constant P on that ball. All transitions preserve the symmetries. This proves the claimed fill directly from the constraint inequalities.

## 7. Hypothesis ledger

| v4 requirement | Verification |
|---|---|
| AF, regularity | Section 3, exact Schwarzschild tail, no linear momentum |
| H1 | Section 5, and Section 6 for the filled option |
| H2 | axial rotations, regular axis, reflection |
| H3 | vacuum even in a collar inside the selected MOTS |
| H4 | Section 4, all enclosing competitors and both eigenvalue conventions |
| A and J | actual cut area in Section 1 and zero flux in Section 5 |

Thus \(M_{ADM}=m<\sqrt{A/(16\pi)}\). Since H in the outward direction is negative, nearby outward deformations lower the area. In fact the round join cut already encloses with area \(16\pi m^2\). The argument leaves the minimal-enclosure inequality untouched. The other future expansion is positive on the selected cut and zero at the round join. A rule excluding past marginal surfaces outside the selected MOTS would therefore change the problem.
