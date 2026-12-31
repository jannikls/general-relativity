# Direct verification of the Leroy solution and rotating Kerr closure

## 1. Leroy

The source is [Stephani et al., Exact Solutions, second edition, pp. 462–463, eq. 30.37](https://strangebeautiful.com/other-texts/stephani-et-exact-solns-efe.pdf#page=493), attributed there to [J. Leroy, GRG 11 (1979), 245](https://doi.org/10.1007/BF00762134). The printed page resolves the exponent and the barred differentiation index. The book already gives the type II classification, double alignment and flatness of the vacuum limit for this particular metric. The calculation below is a direct check.

Use \(w=\bar z,\ M=\bar L,\ L=iaw+\alpha e^w,\ A=r+L_w,\ B=r+M_z\), and set
\[
 \ell=du+L\,dz+M\,dw,\quad Q=\kappa_0|q|^2 e^{z+w}/4,\quad
 g=2AB\,dz\,dw-2\ell(dr+Q\ell/(AB)).
\]
Here \(q=1\) gives the displayed normalization. Introducing \(q\) scales the Maxwell amplitude. Work on \(AB\ne0\) with real \(a,r,u\) and nonzero coupling \(\kappa_0\). Strict II requires \(Q\ne0\).

In the dual frame to \(dr+Q\ell/(AB),\ell,B\,dz,A\,dw\) put \(s=L_{ww},\,t=M_{zz},\,x=s/A\). A complex chiral Maxwell two-form after removing \(q e^w\) has components
\[
 F_{01}=A^{-2},\qquad F_{23}=-A^{-2},\qquad F_{13}=(1-x)A^{-2}.
\]
The remaining independent entries vanish. [leroy.py](src/leroy.py) takes the frame brackets and Koszul connection, checks all four components of \(d(q e^w F)=0\), and finds
\(R_{ij}=2Q F_{ik}\overline F_j{}^k\) with the conjugation interchanging 2 and 3. Thus there is no Ricci-flat patch at nonzero charge for nonzero coupling. With Weyl entries taken in the order \(0202,0102,0231,0131,1313\), the answer is
\[
 \frac{Q}{A^3B}(0,0,2,-2+3x,1-4x+3x^2).
\]
The discriminant test \(3\Psi_2\Psi_4-2\Psi_3^2=-2Q^2/(A^6B^2)\) gives strict II. The transverse null rotation polynomial is \(\Psi_4+4\xi\Psi_3+6\xi^2\Psi_2\). Its roots are \((1-x)/2,(1-3x)/6\), separated by \(1/3\). The first kills \(F_{13}+\xi(F_{10}+F_{23})\), showing the second alignment. The other alignment is the repeated direction. See the [tensor log](logs/leroy.log).

At zero charge all 36 curvature entries in the bivector basis vanish. Independently define
\[
 V=r,\quad X=rz+M,\quad Y=rw+L,\quad
 U=u+rzw+wM+zL.
\]
Then \(2\,dX\,dY-2\,dU\,dV=2AB\,dz\,dw-2\ell\,dr\). The Jacobian of \((V,U,X,Y)\) with respect to \((r,u,z,w)\) is \(AB\), nonsingular off \(AB=0\). This ordinary uncharged limit is flat and lies outside the nonflat classification problem.

## 2. Kerr theorem and perturbation assumptions

**Claim.** On Kerr of nonzero mass and nonzero spin, no regular lift through first metric order from the background pair \((o\iota)(o\iota)\) can have a nonzero first variation of either extreme Weyl component on an open set. The algebraic proof below uses no angular spectrum or analyticity of the perturbation. The metric is vacuum through order \(\lambda^2\), starts varying at \(\lambda^2\), and the same-metric Maxwell factors have smooth expansions through that order in \(\lambda=\sqrt{\epsilon}\), with a nonsingular background lift.

### GHP inputs

Use \(p,e,E,P=\text{þ},\eth,\eth',\text{þ}'\) in that order. Write \(r,r',t,t',X,R=\rho,\rho',\tau,\tau',\Psi_2,\rho/\bar\rho\). The letters r and R here are spin data. Use a Kerr coordinate radius \(s\), spin \(a_K\), \(z=s+ia_K\cos\theta\), \(Z=\bar z\), \(\Sigma=zZ\), and \(\Delta=s^2-2Ms+a_K^2\). A principal normalization is
\[
 r=-1/Z,\quad r'=\Delta/(2\Sigma Z),\qquad
 t=-ia_K\sin\theta/(\sqrt2\Sigma),\quad t'=-ia_K\sin\theta/(\sqrt2 Z^2),
 \quad X=-M/Z^3,\quad R=z/Z .
\]
Thus \(\bar r=r/R,\ \bar r'=r'/R,\ \bar t=-t'/R,\ \bar t'=-t/R,\ \bar X=X/R^3\). Work off axes and coordinate singularities by restriction. The background derivative and commutator table is [lin.py](src/lin.py). Compare [Edgar, García-Parrado and Martín-García, equations 8–15](https://arxiv.org/pdf/0812.1232#page=4). In particular
\[
 d_{\rm frame}\log X=3(r,t,t',r'),\quad
 [p,e]f=\bar r\,ef-\bar t'\,pf
\]
for weight zero. All six brackets on each of the six background quantities were checked.

### Reduction from the copy

Use a transverse dyad through order \(\lambda^2\). The odd Weyl components can be set to zero by the two rotations since \(X\ne0\). This leaves the extreme first variations unchanged. Normalize the Maxwell components by constant factors and by the **perturbed** middle Weyl component to power \(2/3\). The background triples become \((0,1,0)\), and the order-\(\lambda\) triples can be written \(\pm(a,f,b)\). Indeed their extreme sums vanish by the two odd equations, and Maxwell makes the middle sum constant, removable by constant rescalings. At order \(\lambda^2\) transversality fixes the mean extremes to \(af,bf\). The Weyl extremes are \(-3Xa^2/2,-3Xb^2/2\).

Let \((u,v,w,z_0)=(pf,ef,Ef,Pf)\), denoting \(z_0\) by \(z\) below. The normalized first-order Maxwell equations read
\[
 Ea=u-t'a,\quad Pa=v-r'a,\qquad pb=w-rb,\quad eb=z-tb .
\]
For clarity, the unnormalized first two equations use \(p\phi_1-2\rho\phi_1=(E-\tau')\phi_0-\kappa\phi_2\) and \(e\phi_1-2\tau\phi_1=(P-\rho')\phi_0-\sigma\phi_2\), and their primes. To see the slot signs, write the off-diagonal entries of the additive covariant connection in the four directions as
\((\kappa,\tau'),(\sigma,\rho'),(\rho,\sigma'),(\tau,\kappa')\).
For valence \(N\) and slot \(j\), a pair \((b,c)\) contributes
\((N-j)b\,L_{j+1}+jc\,L_{j-1}\), with endpoints omitted. Equating the adjacent derivative slots gives the Maxwell and Bianchi equations in this convention.

The middle Bianchi equations give the logarithmic derivatives of the normalizing power as twice the perturbed \(r,t,t',r'\) to this order. The extra shear times extreme terms start at order four in \(\lambda\). The normalizing term \(2t'\) changes the coefficient \(-t'\) to \(+t'\) in the first Maxwell equation, with analogous shifts in the other equations. The mean middle correction minus \(f^2/2\) therefore has gradient
\[
 (aw,az,bu,bv).
\]
For example \((E+t')(af)=uf+aw\). Closure of this mean form is used in full in the rank test.

The extreme Bianchi identities give \(3X\kappa^{(1)}=(E-t')\Psi_0^{(1)}\) and \(3X\sigma^{(1)}=(P-r')\Psi_0^{(1)}\), hence \(\kappa^{(1)}=-au,\ \sigma^{(1)}=-av\). Insert these into
\[
 p\sigma^{(1)}-e\kappa^{(1)}
 =(r+\bar r)\sigma^{(1)}-(t+\bar t')\kappa^{(1)}+\Psi_0^{(1)}.
\]
For \(A=pa-ra,\ B=ea-ta\) this gives \(vA-uB=3Xa^2/2\). The \(p,e\) mean curl gives \(zA-wB=0\), using \(pz-ew=(\bar r-r)z+(t-\bar t')w\) from the bracket on \(b\). Priming gives the other two equations.

### One nonzero extreme

Assume \(a\ne0,\ b=0\) identically on a patch. Then \(w=z=0\). If \(u=0\) identically, \(Pu=(t'-\bar t)v\) forces \(v=0\) on a smaller patch. Likewise \(Ev=(r'-\bar r')u\) eliminates identically zero \(v\). The two coefficients are generically nonzero for rotating Kerr. Both derivatives zero contradict the Ricci equation.

Put \(L=vA-uB-3Xa^2/2,\ F=EL,\ G=PL\). [one.py](src/one.py) forms
\[
 Q_1=EF-2t'F,\quad Q_2=PG-2r'G,\quad Q_3=PF-r'F-(t'-\bar t)G.
\]
The first two divided by \(u,v\) respectively are linear in \(u,v,a\). At \(R=1\) the determinant on \(u,v\) is
\[
 d_0=-(2rr'+2tt'-X)^2+16rr'tt'.
\]
At the equator \(rr'-tt'=M/s^3-1/(2s^2)\) and \(d_0=-s^{-4}+6Ms^{-5}-9M^2s^{-6}+4Ma_K^2s^{-7}\). Thus the leading term is \(-s^{-4}\) at large radius. For variable R let \(d\) denote the determinant and \(U,V\) the Cramer numerators. Substitute \(U,V,ad\) for \(u,v,a\) in \(Q_3\). The result vanishes at \(R=1\) with partial R derivative
\[
 -72 X^2 a^2 r't'(rr'-tt')d_0.
\]
After dividing by \(a^2\), this is nonzero generically at the equator. The other partials vanish there because the specialization is identically zero in the other variables. Also \(\partial_{\cos\theta}R\ne0\) there. Thus the rational background obstruction cannot vanish on an open Kerr patch for **any** fixed \(Ma_K\ne0\). Squared or common sine factors may be cleared locally. This argument tests an identity in the background coordinates, without continuing wave data. The opposite one-sided branch is the primed calculation. It sends \((r,t,r',t')\) to \((r',t',r,t)\), preserves \(R,X,d_0\), and replaces the factor \(r't'\) in the derivative by \(rt\), again generically nonzero. See [one.log](logs/one.log).

### Two nonzero extremes and uniform rank

Now \(ab\ne0\). Both gradient rows are nonzero by the Ricci equations and the two linear equations force \(D=uz-vw\ne0\). Set \(h=3Xab/(2D)\). The derivative rows of \(a,b\) are
\[
 (ra-haw/b,\ ta-haz/b,\ u-t'a,\ v-r'a),\qquad
 (w-rb,\ z-tb,\ t'b-hbu/a,\ r'b-hbv/a).
\]

Here is the change of frame which makes the rank and the Gröbner calculation small. Form the matrix \(F_0=((u,v),(w,z))\) by rows and put \(s_0=\sqrt{ab}\). Apply \(F_0^{-T}\) to each of the two column pairs of operators \((p,e)^T,(E,P)^T\). Multiply the four resulting operators respectively by \(s_0,b,a,s_0\). Call them \(D_i\), indexed from zero. These are weight-zero frame operators on invariants. Write
\[
 \begin{pmatrix}k&l\\m&n\end{pmatrix}
 =\begin{pmatrix}
 s_0(rz-tw)&b(tu-rv)\\a(t'z-r'w)&s_0(r'u-t'v)
 \end{pmatrix}/D,\quad T=1/R,
\]
\[
 (x,y,j)=\frac{T^2}{D}
 \left(\sqrt{b/a}\,uv,\ (uz+vw)/2,\ \sqrt{a/b}\,wz\right)
\]
with consistent square roots. The coordinates here are independent of the similarly named type I quantities.

For evaluating homogeneous identities at a point take \(a=b=1,\ D=1\) and initially, where possible, \(u=1\). Common complex amplitude scaling and the first GHP weight set \(a,b\), length scaling sets \(D\), and the second GHP weight sets \(u\). The equations are complex algebraic after conjugate background substitution. The weights act independently in that algebra. No physical ratio at fixed background has been discarded. The section \(F_0=((1,V),(W,1+VW))\) retains arbitrary \(V,W\). Derivatives of the scale factors are taken **before** normalization. To justify extension past \(u=0\), the matrix normalization of the highest derivatives needs only \(D\ne0\).

On the determinant-one section \(uz-vw=1\) the coordinate ring is a domain. After clearing the remaining units a polynomial identity there extends from \(u\ne0\). For identities modulo \(P_0\) one may also reduce by \(km\), using lexicographic order with \(k,l,m,n\) first. The coefficient of \(km\) is 12 and the leading monomial of the relation is relatively prime to \(uz\). Equivalently, over the determinant-one ring the quotient by this monic relation is free on the standard monomials in \(k,l,m,n\), so multiplication by \(u\) is injective. The second weight scales \(u,w\) together and \(v,z\) inversely. The same injectivity holds for \(x=T^2uv\) on this section. This justifies the temporary inverse chart for \(x\). Explicit polynomial pullbacks check all 36 derivatives and 24 brackets.

Commute \(df\), the mean form, and \(da,db\) with their weights, and differentiate the determinant defining \(h\). This gives 28 equations for 16 ordered derivatives and four derivatives of \(h\). [rank.py](src/rank.py) computes the homogeneous matrix in the primed basis in which \(F_0\) is the identity. In each two-index derivative array apply the inverse transpose to both dotted slots. This is row and column arithmetic at a point with connection terms retained on the right. A 20-row minor is \(h^3(1+h)^3\). For \(h=-1\) identically, add \(dh=0\). Two left-kernel residuals have a common term plus or minus \(6/3\), hence differ by 4, impossible. Everywhere else the full rank solve requires
\[
 P_0=4h(j-x)+12(km-ln)-3(k-n)(h+1)=0,\quad
 (D_i h)=(0,h(3-h),h(3-h),0).
\]
[check.py](src/check.py) constructs the inhomogeneous vector directly and checks **all** rows modulo \(P_0\). The candidate Hessian from the prior solve is only a way to propose entries. Prime exchange replaces four entries with extraneous pivot factors. The rank and residual tests establish the result independently of those pivots, including \(h=1\). See [check.log](logs/check.log).

### Exact elimination with the background varying

Define \(d=(12ln+4hx)/(3(h+1)),\ e_*=(6lm+6kn-4hy)/(3(h+1))\). Solve these two definitions and \(P_0=0\) for \(x,y,j\). The resulting variables are \(k,l,m,n,h,d,e_*,T\). Here is a compact specification of the entire ideal.

1. [adapt.py](src/adapt.py) differentiates each invariant by the solved table using the product rule. It computes the frame brackets by differentiating the operator coefficients and applying the original GHP brackets on weight-zero scalars. Reduce modulo \(P_0\) and \(4(y^2-xj)=T^4\).
2. [tower.py](src/tower.py) retains the last relation and all four derivatives of \(P_0\) after substitution. Append the nonzero defects of the six frame brackets on all eight invariants. There are 47 polynomials at this stage. [tower.log](logs/tower.log) gives the derivative and bracket coefficients, with each fraction printed as numerator followed by a parenthesized denominator.
3. [jac.py](src/jac.py) adds the 12 nonzero frame Jacobi equations and \(1-iT\) for a new inverse variable. The only possible denominator factors are \(T,h,h+1\). Use degree reverse lexicographic order and Singular slimgb.
4. If \(h\) varies, [variable.sing](ideals/variable.sing) gives 1 over \(\mathbb Q(h)\). Clearing coefficients of a unit representation excludes every value except a finite set. A continuous function confined to a finite set is locally constant. The derivative formula leaves only \(h=3\). [constant.sing](ideals/constant.sing) gives 1 over \(\mathbb Q\) there as well. This is a separate specialization before the basis computation. [Exact output](logs/jac.log).

The combination of the two branches excludes the regular square-background lift under the stated assumptions. It gives no obstruction to the stationary background itself, to which neither nonzero-extreme argument applies.
