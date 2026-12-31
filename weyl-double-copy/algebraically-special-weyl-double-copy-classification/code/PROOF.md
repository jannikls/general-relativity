# Classification, conventions and formal interface

## Claim and quantifiers

Let \(g\) be a smooth real Lorentzian four-metric with \(R_{ab}=0\) on a nonempty open region of fixed algebraically special nonzero Petrov type. Consider existence on a nonempty local patch, with shrinking allowed. Then
\[
 \Psi_{ABCD}=S^{-1}\Phi_{(AB}\widetilde\Phi_{CD)},\qquad
 \nabla^{AA'}\Phi_{AB}=\nabla^{AA'}\widetilde\Phi_{AB}=0,\qquad S\ne0
 \quad\Longleftrightarrow\quad {\rm D}\ \text{or}\ {\rm N}.
\]
The left side requires three smooth fields on a common nonempty subpatch for the **same connection** as the Weyl spinor. Complex self-dual Maxwell spinors describe real fields by adjoining the conjugate anti-self-dual part. The scalar may be complex. Its value is fixed by nonzero factors and curvature once the product is chosen. We impose no additional scalar equation. No global branch or extension question enters this assertion.

## Slot calculus and conventions

Use a normalized dyad and write
\[
 \nabla o=\alpha o+\beta\iota,\quad \nabla\iota=\gamma o-\alpha\iota,\quad
 (p,e,E,P)=(o\bar o,o\bar\iota,\iota\bar o,\iota\bar\iota)
\]
for the corresponding weighted directional derivatives. In this order
\(\beta=(-\kappa,-\sigma,-\rho,-\tau),\ \gamma=(-\tau',-\rho',-\sigma',-\kappa')\).
Subtract \(i\alpha+j\bar\alpha\) from ordinary differentiation on dyad weight \((i,j)\). For weighted fields use \(T\log f=(Tf)/f\) unless an ordinary derivative is specified. The weights of the directions are \((1,1),(1,-1),(-1,1),(-1,-1)\).

For a symmetric spinor of valence \(n\), \(f_j\) is the contraction with \(j\) copies of \(\iota\), with weight \((n-2j,0)\). Differentiating all slots gives
\[
 C_T(j)=T f_j-(n-j)\beta_T f_{j+1}-j\gamma_T f_{j-1}.
\]
Divergence zero means \(C_X(j+1)=C_Y(j)\) for \((X,Y)=(p,E),(e,P)\). Take \(n=4\) for Bianchi, \(n=2\) for Maxwell. For example the four Maxwell equations in full are
\[
\begin{aligned}
 p\phi_1+\kappa\phi_2+\tau'\phi_0&=E\phi_0+2\rho\phi_1,\\
 e\phi_1+\sigma\phi_2+\rho'\phi_0&=P\phi_0+2\tau\phi_1,\\
 p\phi_2+2\tau'\phi_1&=E\phi_1+\rho\phi_2+\sigma'\phi_0,\\
 e\phi_2+2\rho'\phi_1&=P\phi_1+\tau\phi_2+\kappa'\phi_0 .
\end{aligned}
\]
The curvature matrix is \(d\Gamma+\Gamma\wedge\Gamma\) for \(\Gamma=\left(\begin{smallmatrix}\alpha&\gamma\\\beta&-\alpha\end{smallmatrix}\right)\). In the unprimed sector, on pairs \((p,e),(p,P),(E,P)\) its upper diagonal entries are \(\Psi_1,\Psi_2,\Psi_3\) and its lower left entries are \(-\Psi_0,-\Psi_1,-\Psi_2\). The upper right entries are \(\Psi_2,\Psi_3,\Psi_4\). Interchanging the primed legs reverses the sign. This fixes all bracket signs. The weighted bracket is the frame bracket computed with the diagonal connection removed, followed by subtraction of \(i\,d\alpha+j\,d\bar\alpha\). For example \([p,P]\) on a Kundt scalar of weight \((i,j)\) has directional part \((\bar\tau-\tau')e+(\tau-\bar\tau')E\) and \(d\alpha(p,P)=\Psi_2-\tau\tau'\).

## Exhaustion

The polynomial of \(f\) is \(\sum_j {n\choose j} f_j x^{n-j}y^j\). Symmetric multiplication is ordinary multiplication, including roots at infinity. Work on small patches with distinct roots labeled smoothly. No prior alignment, isometry or Killing spinor is assumed. The product forces the multiset of principal spinors of the two quadratics to be the multiset of the quartic. A nonzero factor pair cannot jump between distinct decompositions without a root collision. Type II has multiplicities \(2,1,1\), III has \(3,1\), D has \(2,2\), N has \(4\). Type O is excluded by hypothesis.

**II.** The two possible partitions are excluded in both optical regimes by [the complete argument](COMPLETE_TYPE_II_PROOF.md). This uses the vacuum Goldberg–Sachs implication, also obtained directly from the first adapted Bianchi equations for II. It uses reality in the conjugate branches.

**III.** Put the triple and simple legs in the dyad, so only \(U=\Psi_3\ne0\) remains. The polynomial \(4Uxy^3\) has just the factorization \(y^2\cdot xy\) up to constants and exchange. The non-null field must therefore have only its middle component \(f\ne0\). For each paired direction \(X,Y\), slot differentiation gives \(\beta_X=0\) and, using ordinary logarithmic derivatives,
\[
 X\log U=-2\alpha_X-2\beta_Y,\quad
 Y\log U=-2\alpha_Y-4\gamma_X,\qquad
 \omega_X=-2\beta_Y,\quad \omega_Y=-2\gamma_X,\quad \omega=d\log f .
\]
Thus \(\eta=d\log U-2\omega+2\alpha\) annihilates both \(Y\)'s but \(\eta_X=2\beta_Y\). In general the full form is nonzero. Modulo the two \(Y\)'s, \([E,P]=\gamma_E e-\gamma_P p\) on ordinary scalars. Hence
\[
 (-2d\omega+2d\alpha)(E,P)=-2(\gamma\wedge\beta)(E,P),\qquad
 d\omega(E,P)=(d\alpha+\gamma\wedge\beta)(E,P)=U\ne0 .
\]
This contradicts local closedness. It does not impose a Killing-vector origin on \(f\).

**D.** In a principal dyad both repeated legs are geodesic and shear free. The middle Bianchi equations give \(d_{\rm frame}\log\Psi_2=3(\rho,\tau,\tau',\rho')\). A field with only \(\phi_1=m=\Psi_2^{2/3}\) satisfies all four Maxwell equations. Take the two fields equal and \(S=2m^2/(3\Psi_2)\). The branch is local. The other algebraic D partition pairs opposite null fields with only \(\phi_0=F\) and only \(\widetilde\phi_2=G\), giving \(S=FG/(6\Psi_2)\) when those fields exist. Existence requires just one construction. See [Luna et al., (3.14)–(3.16)](https://arxiv.org/pdf/1810.08183#page=7) and [Zhao, Mao and Wu, §2](https://arxiv.org/pdf/2411.04774#page=4).

**N.** Choose the repeated direction as \(o\). A null field with only \(\phi_2=f\) must satisfy \(pf=\rho f,\ ef=\tau f\). The needed aligned field is established in the type N double-copy literature, including [Godazgar et al.](https://arxiv.org/pdf/2010.02925). For smoothness it is important to use the vacuum assumption. On a twisting patch, the quotient by the rays carries a strictly pseudoconvex CR structure. [Hill, Lewandowski and Nurowski, Theorem 3.30 and the following remark](https://users.fuw.edu.pl/~nurowski/prace/indiana.pdf#page=42) give local embeddability and the aligned Maxwell field in this Ricci-flat type N setting. In CR coordinates the pullback of the wedge of the two independent CR differentials is a closed null two-form. On an open twist-free patch, the null hypersurfaces are labeled by a function \(u\). The shear-free flow preserves the transverse conformal structure. Choose a complex isothermal coordinate \(\zeta\) on the quotient screens, smoothly with \(u\), and transport along the rays. For instance, solve the harmonic Dirichlet problem for one coordinate on a small fixed screen disk with boundary data from a central isothermal chart. Smooth dependence of the uniformly elliptic problem on \(u\) preserves the nonzero differential after shrinking. Integrating its closed two-dimensional Hodge dual gives the harmonic conjugate, with a fixed base value. Then \(du\wedge d\zeta\) is closed and null with the desired duality after choosing orientation. In both cases restrict to a nonvanishing patch and set \(S=f^2/\Psi_4\). This avoids an unrestricted smooth converse to the shear-free congruence theorem. Existence across a boundary between optical regimes is outside the patchwise claim.

Together these cases give the stated equivalence.

**Scalar equations of the exhibited squares.** For signature \(+---\), use \(\Box S=2(\nabla^2 S(P,p)-\nabla^2 S(E,e))\) with the slot conventions above. In both constructions \(pS=\rho S,\ eS=\tau S\). In D this follows from \(S\propto\Psi_2^{1/3}\), and in N from \(p\Psi_4=\rho\Psi_4,\ e\Psi_4=\tau\Psi_4\) and Maxwell. Removing the frame derivatives in the two Hessian entries gives
\[
 \frac{\Box S}{2S}=P\rho-E\tau+\tau\bar\tau-\rho\bar{\rho'}=-\Psi_2 .
\]
The last equality is the lower left curvature entry on \((E,P)\) for \(\kappa=\sigma=0\). Thus the N construction has \(\Box S=0\). The D construction satisfies \((\Box+2\Psi_2)S=0\), in agreement with [Zhao, Mao and Wu, (10)](https://arxiv.org/pdf/2411.04774#page=5) up to scalar normalization. These consequences are separate from the definition.

## What Lean checked

[Closure.lean](lean/Closure.lean) contains the scalar proofs. The final theorem is **conditional on the geometry**. In mathematical notation it proves
\[
 \forall C:\{\mathrm{II,III,D,N}\}\to\mathrm{Prop},\quad
 \mathrm{Bridge}(F,C)\ \Longrightarrow\
 \forall k,\ C(k)\leftrightarrow(k=\mathrm D\lor k=\mathrm N)
\]
over a characteristic-zero field. The bridge takes the geometric II reduction to one of four explicit scalar structures, the III reduction to a closed nonzero curvature defect, and the two existence constructions. There is no postulated II or III impossibility. The file proves those contradictions from the reduced data. The scalar implication for the corrected type III curvature defect is re-proved here. The component calculation supplying its hypotheses is external.

| Lean result | Inputs established outside Lean |
|---|---|
| `noExpA` | Held integration, differentiated matching identities, conjugation, and restrictions to regular subpatches |
| `noExpB` | Choice of highest nonzero coefficient, vanishing of the three leading residuals in their regimes |
| `noKA` | Kundt reduction, resultant and conjugate. Lean proves the two-polynomial collapse and final contradiction |
| `noKB` | Elimination plus finite-image constancy in the two nonreal or generic cases, reduced real equations and their commutator |
| `noIII` | The dyad bracket and Ricci identities just derived |
| `specialIff` | The four bridge implications, including D and N existence |
| Wave and eigenvalue lemmas | Selected scalar steps only. Singular bases, analytic jet argument and manifold calculus are not formalized |

[The compiler transcript](evidence/lean.txt) includes the version, source digest, axioms for every theorem and diagnostics from sixteen individual mutated files. The positive run has no supplied axioms, proof holes or warnings. The combined evidence is a mathematical proof with computer-checked algebra, not an end-to-end Lean development of general relativity.
