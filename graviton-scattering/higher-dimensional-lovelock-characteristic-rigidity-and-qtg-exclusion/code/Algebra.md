# Polynomial factorization and Ricci coefficients

These hand arguments use the determinant and jet hypotheses derived in [the formal proof](PROOF.md).

## 1. Vanishing of the fourth symbol

Fix Lorentz signature with one minus. The fourth symbol is a polynomial $H(X,\xi)$ on symmetric perturbations, homogeneous of degree four in momentum and of degree $j$ in free background parameters $X$. It annihilates $\xi\odot u$. Assume for generic real parameters and timelike momenta that

$$\det(G+tH)=\det G \qquad\text{for all }t$$

on the quotient by gauge. $G$ is the nonzero Einstein symbol, up to scale. The full form on the ungauged space is important. A factorization on one temporal slice need not respect the degree bound below.

The two parameter spaces needed here are (i) one free Weyl tensor $W$ and (ii) $W$ plus independent linearized vacuum first derivatives $K$ with differential Bianchi and zero traces. Everything is polynomial and equivariant under the connected Lorentz group. A normal frame is fixed at the point. In (ii) only $j\le5$ is needed. The sign of $G$ makes no difference.

### 1.1 Pointwise structure and descent

On a timelike quotient $G$ is proportional to the spatial DeWitt form $h:h-(\operatorname{tr}h)^2$. Its Witt index is one. Put $A=G^{-1}H$. It is self-adjoint and its characteristic polynomial is a pure power by the determinant identity. In a Jordan chain of length $s$ the last $\lfloor s/2\rfloor$ elements are mutually orthogonal and null, by moving powers of $A$ across the pairing. Thus $s\le3$. If $A^2=0$ its entire image is totally isotropic. Otherwise the span of the terminals of all chains of length at least two is totally isotropic (each terminal belongs to both image and kernel). Hence precisely one nontrivial chain is possible. Rank is at most two.

Pointwise factorization alone does not give polynomial factors. Use the fraction field of the real polynomial ring in **both** $X$ and $\xi$, on the chart $\xi_0\ne0$. All the identities just obtained hold there by real density. For rank one take the covector line $\operatorname{im}H$. For rank two take $\operatorname{im}(HG^{-1}H)$, a rational null line. The image of $A$ is a plane with radical $\operatorname{im}A^2$, and $A$ takes the orthogonal complement of this radical into it, by self-adjointness. Thus the quadratic polynomial $H(h,h)$ vanishes on the hyperplane defined by the distinguished covector. It splits over the fraction field, with that factor repeated for rank one. Pull covectors back by the rational quotient map. For rank two the other factor is orthogonal to the first in the Einstein cometric, since the trace of $A$ is zero. It has nonzero norm by Witt index one. This also characterizes the two lines intrinsically.

Clear denominators and divide each factor by the gcd of all its components in the full polynomial ring. Gauss's lemma gives

$$H(h,h)=f L_1(h)L_2(h)$$

with polynomial $f$ and primitive linear forms. Each factor is separately homogeneous in the two gradings, by taking lowest and highest degrees in each. Gauge translations leave $H$ invariant. Independent factors must each annihilate the translation direction, as must a repeated factor. A constant-in-momentum coefficient cannot do this unless zero. For degree one, the coefficient $T_{abc}$ is symmetric in the two field slots and antisymmetric between a field slot and momentum. Cycling the symmetries gives $T=-T$. Thus each nonzero factor costs at least two powers of momentum. Both cost exactly two, and $f$ has momentum degree zero.

Quadratic gauge annihilators are precisely contractions with the linearized curvature. For a direct dimension check the coefficient belongs to $S^2 V\otimes S^2 V$, with components $(4),(3,1),(2,2)$. Symmetrizing the two momentum slots with one field slot maps to $S^3 V\otimes V$. This map is nonzero on the first two components (test $x^2y^2$ in a single direction and the antisymmetric exchange of two independent pure squares, respectively). The remaining component is the algebraic curvature representation. Its map from curvature contractions is injective since sectional evaluations determine curvature by polarization. In particular there is no degree-zero freedom to change a tensor by adding a gauge term.

### 1.2 From null covector to Einstein square

Write $L=P^{ab}(\xi)h_{ab}$ with $P\xi=0$. Up to a common nonzero factor the cometric numerator is
$P:P-(\operatorname{tr}P)^2/(D-2)$. It vanishes identically for $L_1$. At real null $k$ it is the squared trace-free norm on the Euclidean screen. A Ricci functional has zero TT restriction there. The Weyl summand $C_*$ of the coefficient must therefore satisfy $C_*(k,x,k,y)=0$ on the screen, since its screen trace already vanishes.

Here is a short check that $C_*=0$. For fixed spacelike unit $x$ the quadratic form $u\mapsto C_*(u,x,u,x)$ on $x^\perp$ vanishes for all null $u$ there. In a Lorentz orthonormal frame substitute $(1,\pm v)$ for every Euclidean unit $v$. The cross term vanishes and the spatial block is scalar. Thus this form is proportional to the metric on $x^\perp$. Its trace is zero by the Weyl condition, so it vanishes. Extend over all $x$ by polynomiality, then polarize sectional curvatures.

Write the surviving functional $U^{ab}\delta R_{ab}$. In the timelike rest frame the spatial coefficient, up to scale, is $U_{ij}-U_{00}\delta_{ij}$. If $s=\operatorname{tr}(U^2)$ and $u=\operatorname{tr}U$ for the mixed endomorphism, its null equation for each unit timelike $t$ is

$$s-u^2/(D-2)+2g(t,U^2t)=0.$$

Hence $U^2=\frac12(s-u^2/(D-2))I$ and tracing gives $U^2=(u/(D-2))^2 I$. For $u\ne0$, the normalized operator has eigenvalues $\pm1$ with multiplicities $D-1,1$. For $u=0$ its image is totally null and has rank at most one. **In both cases** $U-u I/(D-2)$ has rank one for a nonzero factor. This is precisely the trace-reversed coefficient of $\delta G$. Its projective line is rational even where extracting a normalized eigenvector would require a square root.

### 1.3 Equivariance of a primitive generator

The transformation $-I$ fixes every line, including a line of vectors on which it acts by minus one. For example $xx^t$ is even under $x\mapsto-x$. Equivariance of an unoriented line alone is insufficient.

Take a primitive polynomial generator $n(X)$ of the rank-one image just obtained, over the affine parameter space. A nonzero column followed by gcd division suffices. The rank-one symmetric matrix is a scalar times $nn^t$ over the fraction field. The entries of $nn^t$ have gcd one, so the scalar is polynomial. The same homogeneity argument applies to $n$. The rotated primitive generator and the generator of the rotated line differ by a **unit of the polynomial ring**, hence by a constant depending only on the group element. These constants form a character. This character is algebraic, as one sees by extracting any fixed nonzero coefficient of the generator, and is trivial on the connected semisimple group. Equivalently complexify and use the connected complex special orthogonal group. The necessary covariance identities extend from the real identity component by polynomial density. This last point matters because $-I$ reverses time orientation.

Thus a true polynomial vector exists if the symbol is nonzero. The same primitive argument makes the second factor covariant. In D = 6 with $X=W$, $-I$ belongs to the complex group, fixes $W$ and negates $n$. This disposes of **every** degree on that space. It does not dispose of a vector built with $\nabla W$.

### 1.4 Sharp lower bound needed here

In D = 5 for $W$ alone, and in either dimension for $(W,K)$, no invariant constant vector or linear vector covariant exists. To check the linear statement use metric and volume contractions. $W$ and $K$ are trace-free, including the divergence by differential Bianchi. Complete antisymmetrization on three curvature slots or on a derivative with a curvature pair vanishes. Equivalently the two modules are traceless Young shapes $(2,2)$ and $(3,2)$. The latter follows by adding one derivative box and removing the three-row component by differential Bianchi. In D = 5,6 the first two column heights sum to four, strictly below $D$, so there is no middle-degree splitting of these shapes. Neither maps to the vector module. Only $W$ maps linearly to algebraic curvature, with multiplicity one. The argument holds on a submodule of allowed $K$ by complete reducibility.

The first factor therefore costs at least four background degrees. A constant second tensor is a scalar-curvature functional. Orthogonality to $n n:\delta G$ would require $(n\cdot\xi)^2-n^2\xi^2$ to vanish identically, impossible. A linear second tensor must be proportional to $W$. Orthogonality would force $W(n,\xi,n,\xi)=0$ for every $\xi$, because the cometric cancels the Einstein map in the first factor.

This last condition has **no** nonzero complex solution $n$ for generic $W$. In a complex orthonormal frame choose diagonal sectional entries $K_{ij}$ with zero row sums and no off-diagonal entry zero for $i\ne j$. In D = 5 take values $1,-1$ at cyclic distances one and two. In D = 6 use $1,1,-4$ at distances one, two and three. These are Weyl tensors. Mixed entries of the Jacobi matrix give $-K_{ij}n_i n_j=0$, leaving at most one nonzero coordinate, then a diagonal entry forces it zero. Projection of the incidence variety with projective $[n]$ is closed. This proves generic impossibility, including when $n$ depends on extra jets.

Consequently $j\ge4+2=6$ for an exceptional symbol. In the first frozen test $j=m-2$, so D = 5 is safe through $m=7$. The square example has order ten. The lower bound does not construct an order-eight example.

## 2. Eliminating the mixed and quadratic Ricci coefficients

Work in curvature deviations from the chosen space form. Match the quadratic jet first, as in PROOF.md. Subtract the matched Lovelock part including an Euler multiple if needed. Let $S(W)$ be the algebraic EGB Ricci graph and $Y=\mathrm{Ric}_{\rm dev}-S(W)$. Its derivative in the Ricci directions is the identity. $S=O(W^2)$ and the EGB field equation $E$ generates the same ideal as $Y$ by formal invertibility.

Split the remainder uniquely into its Taylor polynomial in $Y$ through degree two plus $O(Y^3)$. Induct on the ordinary total degree of the former in $(W,Y)$. The leading degree-$m$ polynomial $P_m$ has at most two Ricci legs. Replacing $Y$ by the linear Ricci deviation in **this leading homogeneous polynomial** is valid since $S$ starts in degree two. Never simply throw away raw Ricci cubes at all subsequent orders. For instance $(Y+S)^3$ contains $3Y^2S$, visible in the next Hessian. 

On regular formal solutions the actual displacement is $Y=O(\epsilon^{m-1})$ when curvature and fixed-coordinate derivatives are $O(\epsilon)$. Indeed the first variation of the retained remainder is of order at least $m-1$. That of the cubic ideal is at least twice the current positive order of $Y$, with fixed-coordinate derivatives preserving order. The equation $E+\mathrm{corrections}=0$ gives the assertion by iteration. The Hessian of the ideal may enter **later** tests. PROOF.md handles this separately.

Suppose $H_{m-2}=0$ on all Weyls and the pure Weyl restriction of $P_m$ is zero. Polarize the background slots. Fix a complex isotropic two-plane with basis $k,e$ and put $N=(k\wedge e)^2$. A TT leg at null $k$ gives exactly such a Weyl variation up to a nonzero scalar. The other variation at the same $k$ has Ricci image
$$\{k\odot w:w\in V\}.$$
Indeed up to scale it is $k\odot(hk)-(\operatorname{tr}h)kk$ with the symmetrization convention absorbed. One may prescribe $hk$ freely and change the trace independently on the screen. Thus for the polarized coefficient $\psi(W_1,\ldots,W_{m-1})$ of one Ricci leg, choosing $W_1=N$ implies $\psi k=0$. The variation of the other leg's Weyl part contributes zero by the pure-Weyl result. The two-Ricci term contributes zero because the TT leg has zero Ricci.

**Both** generators of the plane can serve as $k$, and **every** Weyl argument can take this role, by symmetry. For $m\ge4$ three generic such planes span the vector representation, checked in evidence/alpha/jacobi.log. Thus $\psi$ vanishes on a dense set of plane tuples and hence on all. Their squares span the Weyl module by irreducibility, so multilinearity finishes the argument. Complexification here follows the real symbol identity, never an assumption of positivity on a complex screen.

For the last two Ricci slots use trace reversal and let $B$ be the resulting symmetric bilinear form at fixed spectator Weyls. For non-null $\xi$, $\delta G$ maps the gauge quotient isomorphically to symmetric tensors annihilating $\xi$. A simpler argument than a determinantal hypersurface is enough. For generic vectors $u,v$ choose a non-null $\xi$ orthogonal to both. The tensors $u^2,v^2$ are both in that image. Hence $B(u^2,v^2)=0$ by polarization at this **same** momentum. Polynomial continuation covers all pairs. Squares span symmetric matrices. This proves $B=0$ without claiming surjectivity at null momentum or irreducibility of a real determinant locus.

## 3. Scope

The result is a statement modulo the cube of an ideal in the chosen metric variables. The reverse implication concerns the regular formal branch and linearization on $E=0$. The assertion that no other weak solution branches exist without a definition of weakness and derivative control is withheld.
