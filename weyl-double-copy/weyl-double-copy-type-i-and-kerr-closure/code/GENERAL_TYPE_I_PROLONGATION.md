# A symmetry-free reduction for Petrov I

Work locally over the complexified spin bundles of a real vacuum. All equations below are necessary. The algebraic stages allow independent primed curvature. In particular these equations make sense for complex vacuum spin data. No Killing vector or integrability of an orbit distribution is used. Exterior dependence here means dependence over the complex numbers.

**Result.** On a type I copy patch the two algebraic Weyl invariants must have independent differentials on a dense open subset. The shape has a non-null differential there. In a canonical dyad it satisfies the two-variable autonomous reduction below. There is a further proper algebraic obstruction even within the quadric obtained from the next Ricci system. The complete exceptional set is unresolved.

## 1. Normalization and first derivatives

Use components indexed by the number of ones. Polynomials representing symmetric spinors carry binomial coefficients. Each candidate partition consists of two nondegenerate quadratics spanning a pencil. Its two square lines are distinct. A tangent pencil at a square would give a shared root. Use those squares as coordinate squares and rescale the dyad and the amplitudes. The two values at the point, normalized by **constant** multipliers for differentiation, are
\[
 f=(1,0,1),\qquad g=(1,0,m),\qquad
 \Psi=c\,p,\quad p=(1,0,(1+m)/6,0,m),\quad cm(m-1)\ne0.
\]
Use the same canonical dyad pointwise, with the physical field amplitudes restored. In particular \(c\) in this dyad may vary independently of the scalar \(1/S\). This handles every partition by a separate choice of dyad.

For each primed label the Maxwell derivatives, divided by the point amplitudes, are cubics \(X,Y\). Write \(U=d\log(1/S)\). Vacuum Bianchi says that \(\nabla\Psi/c\) is symmetric in its five unprimed slots. Denote the six resulting primed rows by \(A,B,C,D,E,F\). For direction \(i=0,1\) the five entries starting at index \(i\) are
\[
 X_{i+\bullet}\odot g+f\odot Y_{i+\bullet}+U_i p .
\]
This square linear solve is in [general.py](src/general.py). In rows ordered by direction then slot, with unknowns \(X_0,\ldots,X_3,Y_0,\ldots,Y_3,U_0,U_1\) and binomially normalized slots, the determinant is a nonzero constant times \(m(m-1)^4\). For example \(U_0=-E/m,\ U_1=-B\). The following change of six rows removes two gradient variables from the algebraic constraint.
\[
 A=r+5i,\quad B=j,\quad C=x+(m+1)(r+6i)/12,\quad
 D=y+(m+1)(t+6j)/12,\quad E=mi,\quad F=m(t+5j).
\]
Here \(i,j\) are rows, unrelated to an imaginary unit. Pairing successive rows into one-forms gives
\[
 \alpha=(i,j)=-U,\quad R=(r,t)=2d\log(c\sqrt m)-6\alpha,\quad
 X_*=(x,y)=\frac{m-1}{12m}\,dm .
\]
Indeed the diagonal connection cancels in the logarithmic derivative of \(\Psi_0\Psi_4\), and the middle component has no connection term since both odd components vanish. All three forms are closed.

## 2. Antisymmetric primed second derivatives

Here is a reproducible way to obtain the nonlinear first-jet test. With \(\epsilon_{0'1'}=1\), let \(H_{a,b+j}\) be the difference of derivatives in directions \(a0',b1'\) and \(a1',b0'\) in that order, with the last \(n\) slots having \(j\) ones. For a massless symmetric spinor \(L\) of valence \(n\), the inner derivative is symmetric. Commuting the outer derivative gives
\[
 H_{a,b+j}+H_{b,a+j}=2c\{(n-j)(p_{a+b}L_{j+1}-p_{a+b+1}L_j)
 +j(p_{a+b+1}L_j-p_{a+b+2}L_{j-1})\}.
\]
Omit endpoint terms with zero coefficient. This fixes the entire array for \(f,g,p\). This choice of curvature sign is used throughout. Apply the product rule to the \((a,b)=(0,1)\) array of the copy, subtract the Weyl array, and remove the free scalar trace by subtracting \(p_j\) times entry zero. The unknown scalar trace includes the quadratic contribution from the logarithmic derivative of the scalar. Its entire coefficient is proportional to the product spinor and drops out in this subtraction.

Writing \([u,v]=u_0v_1-u_1v_0\), the first three reduced entries give
\[
 [r,x]=[t,y]=0,\qquad (m+1)([r,y]+[t,x])=0 .
\]
The complete fourth entry is printed as 'new 3' in [general.log](logs/general.log). If \(m=-1\) throughout an open set then \(X_*=0\) and this entry requires \(18c(m-1)^4=0\). Otherwise restrict to \(m+1\ne0\).

These three equations say \(R\,\mathrm{adj}(X_*)\) is scalar. If one is invertible they are proportional. If both are singular, all four rows lie on one line unless the two rank-one matrices have independent row lines. In the latter case write their rows as multiples of two independent generators. The three equations set both diagonal products and the sum of the cross products of the multiplier pairs to zero. This would make the product of two nonzero binary linear forms zero. Thus in the singular case all brackets vanish, contradicting the nonzero curvature term.

Consequently take \(R=s\eta,\ X_*=t\eta\), reusing \(t\) for the scalar ratio. Use \(s=1,\eta=R\) wherever possible, or \(s=0,t=1,\eta=X_*\) on an open zero branch. Then \(d\eta=0,\ dt=v\eta\). Let \(D_\eta=\det\eta\) in normalized spin frames. The last entry is exactly
\[
 \mathcal C=\frac{c}{D_\eta}=
 \frac{(m+1)(m^2+14m+1)s^2-48(m^2-10m+1)st-720(m+1)t^2}{18(m-1)^4}.
\]
The normalized determinant identity is checked again by substitution. The fourth power matters.

## 3. Full unprimed curvature and the shape equations

Use the primed frame making \(\eta_{AA'}\) the identity. Its alternating form has component \(1/D_\eta\). This is a general linear change of primed frame. It need not preserve complex conjugation of the chosen bases. Index directions by \(00',01',10',11'\) in that order. Write \(H=\nabla\eta,\ K=\nabla\alpha\), both symmetric, and use connection matrices acting **additively on covariant components**. The frame derivative is denoted by \(e_i\).

Set \(L=s/2-6t/(m-1)\). Then
\[
 dm=12mt\eta/(m-1),\qquad d\log c=L\eta+3\alpha.
\]
For a direction with five-entry derivative list \(z\) as in section 1 and \(p_2=(m+1)/6\), solve
\[
 G_i=\begin{pmatrix}d&e\\h&-d\end{pmatrix},\quad
 d=(z_0-L\eta_i-3\alpha_i)/4,\quad
 e=(z_3-3p_2z_1)/(m-9p_2^2),\quad h=z_1-3p_2 e .
\]
The primed matrix is \((H_i-G_i)^T\) with \(H_i\) reshaped as two by two. Write \(W_i\) for their Kronecker sum and \(B_{ij}^l=W_i[j,l]-W_j[i,l]\). Thus \([e_i,e_j]=-B_{ij}^l e_l\). The 22 equations in [frame.py](src/frame.py) are
\[
 H_{i0}+H_{i3}=L\eta_i+3\alpha_i-e_i\log\mathcal C,
\quad e_iG_j-e_jG_i+[G_i,G_j]+B_{ij}^lG_l
 =\epsilon^{\rm num}_{i'j'}\mathcal C
 \begin{pmatrix}-p_{u+1}&p_u\\-p_{u+2}&p_{u+1}\end{pmatrix},
\]
where \(u\) is the sum of the unprimed direction labels and the numeric alternating symbol has 01 component one. The first equation follows by differentiating the determinant. Use \(e_i\alpha_j=K_{ij}-W_i[j,l]\alpha_l\).

There is one nonconstant pivot up to units, \((m+1)s+12t\). If it vanishes on an open set then \(G_{00'}[0,1]=G_{01'}[0,1]=0\). These directions are involutive directly from \(W\). The 01 curvature entry on this pair would vanish, whereas the required entry is \(\mathcal C\ne0\). Hence work where the pivot is nonzero. Elimination of all ten \(K\)'s and five \(H\)'s leaves opposite multiples of
\[
 (m+1)^3s^3-54(m-1)^2ts^2-(1080m+432)t^2s+4320t^3+54(m-1)^2vs.
\]
This excludes \(s=0\). It also excludes constant \(m\) since \(t=v=0\) would require \(m=-1\).

Set \(k=(m+1)/(m-1),\ q=(m+1+12t)/(m-1)\) for \(s=1\). With a dot denoting the coefficient of \(\eta\) one obtains
\[
 \dot k=(k^2-1)(k-q)/2,\quad
 18\dot q=27k^3-63k^2q+42kq^2-27k-10q^3+27q,\quad
 -36\mathcal C=(k-1)(9k^3-18k^2q+5kq^2-9k+12q).
\]
These formulas and the solved first block are substituted back into every row in [next.py](src/next.py). In particular \(dk\) is non-null after restriction.

## 4. Exclusion when the algebraic invariants have dependent gradients

The usual binary-quartic invariants are \(I=c^2(m+3p_2^2),\ J=c^3(mp_2-p_2^3)\). Direct differentiation gives \(\partial(I,J)/\partial(c,m)=-c^4(m-1)^3/24\), nonzero everywhere in this dyad chart, including \(I=0\) or \(J=0\). If \(dI\wedge dJ=0\) on a copy patch, then \(\alpha=A\eta\). Since \(\alpha\) is closed, \(dA\) is proportional to \(\eta\).

Here are the exact elimination instructions for [aligned.py](src/aligned.py). The names \(U,V,W,Y,Z\) in the script refer to the free Hessian entries \(H_{11},H_{13},H_{22},H_{23},H_{33}\) in zero-based direction numbers. In the four derivative rows for \(\alpha=(a,b,g,j)\), impose \(b=g=0,\ a=j=A\), differentiate these identities and add \(e_1a=e_2a=e_0a-e_3a=0\). The resulting linear system has pivots, up to already excluded factors and constants, \(kq+6A,4A+1,kq+6A,1,4A+1\).

* On the regular branch one remaining numerator is an irreducible 71-term relation in \(k,q,A\). Substitute the solved \(e_0a\) into its derivative and take their resultant in \(A\). It is nonzero. For each irreducible factor depending on \(q\), the gcd with its derivative along the displayed planar vector field is one.
* On \(4A+1=0\) or \(kq+6A=0\), substitute the specified value and its derivative **before** linear elimination. The nonconstant pivot factors that need checking additionally include \(2kq-3\) and \(12kq-4q^2-9\). The same coprimality test succeeds on these and on the remaining numerator factors. See [aligned.log](logs/aligned.log).

A factor depending on \(k\) alone is impossible on an open set. A coprime pair in two variables has finite common zeros over the complex numbers, likewise impossible. In a finite union of closed zero sets covering an open set one member has interior. This justifies branch restriction without analyticity. Thus \(dI\wedge dJ\) cannot vanish on an open copy patch.

## 5. Next prolongation and the surviving problem

The point variables are \(k,q,a,b,g,j,U,V,W,Y,Z\). Introduce the twenty derivatives of the five free Hessian components and five components of the primed Weyl spinor. Impose all brackets on the first six variables and the primed analog of section 3, with five independent curvature entries absorbing the spin-frame scale. There are 48 nonzero rows. After pivots using only nonzero background factors a derivative-free equation \(Q=0\) remains, defined by the first residual in [next.py](src/next.py). It has a 224-term numerator. In the rational residual itself the coefficients of \(UW,VY\) are \(q(k-1)/6,2q(k-1)/3\), respectively. Adjoin its four derivatives. This is a 52 by 25 inhomogeneous linear system.

[regular.py](src/regular.py) checks the entire system at rational points and differentiates a nonsingular 25-row subsystem by implicit differentiation. At
\[
 (2,4,0,0,0,0,-175039/2808,0,0,0,0)
\]
the coefficient and augmented ranks both increase from 21 to 25. All differentiated equations hold with the resulting derivatives, but 14 of 30 Hessian brackets fail. The first defect is
\[
 -6360224287585452959372098733598433954948360308247/
 978496693233966334931683334550795396278056971 .
\]
This is a nonidentity test on the reduced algebraic locus. Over the function field in \(k,q\) the equation is quadratic in the remaining variables. Its \(UW\) and \(VY\) cross terms have nonzero coefficients with ratio 1 to 4, with no other quadratic terms in those four variables alone. Hence the quadratic part has rank at least four and the polynomial cannot split into two linear factors. The sample has nonzero \(UW\) coefficient. The failed bracket therefore gives a proper additional condition on the main quadric, even allowing complex primed curvature. Vanishing of \(\alpha\) at one point does not impose the identically proportional branch of section 4.

On the regular minor chart all first derivatives are now rationally determined. A solution must lie in the simultaneous zero set of the remaining equations, their frame derivatives and the bracket defects. A generic failed bracket does not exclude lower-dimensional invariant sets. The rank-drop strata also require separate prolongation. No emptiness certificate or integral manifold is supplied for this final system. Real conjugacy could further restrict it. The calculation does not establish involutivity.

The second sample uses
\[
 (2,4,1,-1,3,2,-251179/5616,1,2,3,4).
\]
Here \(\alpha\wedge\eta\ne0\). The same minor works, the same rank increases occur, the augmented linear systems and all their differentiated rows are consistent, and **all 30** brackets fail. See [regular.log](logs/regular.log). Neither point asserts the existence of a real vacuum jet inducing every chosen auxiliary variable. The tests certify nonidentity in the necessary algebraic system.
