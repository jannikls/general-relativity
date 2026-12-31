# Linearized Schwarzschild waves

**Result.** In an exterior Schwarzschild patch with M>0, a regular one-product lift of a linearized vacuum perturbation forces each extreme linearized Weyl component with finite angular support to vanish. Here the tested component is a sum in a fixed finite set of spin-weighted harmonics on the time-radius patch, in the indicated principal frame or its time reverse. In particular a vacuum perturbation with a nonzero radiative extreme and a finite superposition of spin-weighted spherical harmonics is excluded. Its time dependence can be arbitrary and smooth. This includes a single complex mode, its real combination, mixed parity, and different frequencies. A highest angular degree is used in branch A. The argument does not establish that branch for unrestricted smooth angular spectra.

The two Maxwell spinors and S may vary independently and solve the equations through order ε. Assume nonzero regular background factors and scalar, with local expansions in √ε through ε, differentiable termwise as needed. The metric perturbation starts at ε. Equivalently one can work with coefficient jets. This is a necessary-condition theorem for regular perturbative lifts. It does not characterize singular families without such jets. “Radiative” below requires a nonzero first-order Ψ₀ or Ψ₄. Pure gauge and infinitesimal parameter changes are outside that statement.

## 1. Differential operators from the dyad

Use F=1−2M/r, R=r* with dR/dr=1/F, X=∂_R, T=∂_t, L=2(r−3M)/r², μ=cos θ. In the principal Kinnersley tetrad
```
D=(T+X)/F,   Δ=(T−X)/2,   δ=(∂θ+i csc θ ∂φ)/(√2 r),
ρ=−1/r,   μ_NP=−F/(2r),   γ=M/(2r²),   β=−α=cot θ/(2√2 r),
Ψ₂=−M/r³.
```
Other background spin coefficients vanish. Use the slot rule in [the type III derivation](TYPE_III_NOGO.md). On Schwarzschild it gives the first two Maxwell equations
```
(D−2ρ)φ₁=(δ̄−2α)φ₀,      δφ₁=(Δ+μ_NP−2γ)φ₀.
```
Use [D,δ]=ρδ on scalars and δρ=0 to eliminate φ₁. For linearized gravity a first-order dyad rotation can set Ψ₁ to zero because Ψ₂≠0, without changing ψ=Ψ₀⁽¹⁾. The j=0 Bianchi equations are
```
(δ̄−4α)ψ=3κ⁽¹⁾Ψ₂,      (Δ+μ_NP−4γ)ψ=3σ⁽¹⁾Ψ₂.
```
The off-diagonal curvature equation is (D−2ρ)σ⁽¹⁾−(δ−2β)κ⁽¹⁾=ψ. Indeed the o→ι entry of db−2a∧b on D,δ gives the negative of that left side and equals −ψ, including the first-order bracket contribution from the background b_{δ̄}=−ρ. Use D log Ψ₂=3ρ and δΨ₂=0. Thus for s=1,2 and f_s=φ₀,ψ respectively the equation is
```
[(D−(2s+1)ρ)(Δ+μ_NP−2sγ)
 −(δ−2(s−1)β)(δ̄−2sα)−3(s−1)Ψ₂] f_s=0.
```
This is the positive-spin Schwarzschild specialization of [Teukolsky's equations](https://doi.org/10.1086/152444). Set Y_s=r F^s f_s and
```
A_s=−∂μ((1−μ²)∂μ)−(∂φ²+2isμ∂φ−s²)/(1−μ²).
```
The angular eigenvalue is ℓ(ℓ+1). The rescaled equations are
```
[X²−T²+sL(X−T)−F/r² (A_s−s(s−1)+6(s−1)M/r)]Y_s=0.          (1)
```
In particular the inner radial operator acting on f_s gives (T−X)Y_s/(2r F^s). The complete operator identity, including angular derivatives of an arbitrary function, is checked in [waves.py](src/waves.py). Write U_s(ℓ) for the radial potential in (1) on an angular eigenfunction.

The time reversal isometry with the two principal legs interchanged maps the negative extreme to the positive one up to a nonzero radial boost and an angular reflection or complex conjugation. One may combine t ↦ −t and φ ↦ −φ to preserve orientation. D maps to −2Δ/F and δ to δ̄. This preserves finite angular support and the copy equation. The proof for a nonzero ψ therefore also tests an isolated nonzero Ψ₄⁽¹⁾.

## 2. Branch A, both background quadratics proportional to ξ

The two background middle amplitudes are independent constants times r⁻². Hence S₀ is a nonzero constant times 1/r. At order √ε the perturbations of the two fields obey homogeneous Maxwell on exact Schwarzschild. Vanishing of Ψ₁ at that order makes their extreme φ₀ coefficients opposite after dividing by the two background constants. At order ε the constant coefficient of the product then requires
```
ψ=C r φ₀²,              Y₂=C Y₁²,       C≠0 constant.                  (2)
```
No first-order adjustment of S or of either middle component enters this equation. There is no assumption of a separated Maxwell mode.

### Highest angular degree with arbitrary time dependence

On a patch where Y₂≠0 eliminate the square root in (1) for s=1 by substituting Y₁ proportional to √Y₂, dividing by that root and clearing denominators. More explicitly, put H=Y₂, Z=1−μ² and define
```
ℒ H = (X²−T²+L(X−T))H
      + F/r² [∂μ(Z∂μH)+(∂φ²H+2iμ∂φH)/Z].
```
The cleared identity is
```
2H ℒ H − (XH)² + (TH)²
 − F/r² [Z(∂μH)² + ((∂φH)²+4H²)/Z] = 0.
```
Only Y₂ and its derivatives occur. For a finite angular sum this identity continues in the complex variable μ from any real angular interval, avoiding ±1. The continuation is of an algebraic identity in spherical harmonics at fixed t,R,φ. No analyticity in t or R is required.

For precision about the leading term, the μ part of a spin-weighted harmonic is proportional, up to convention for signs of m, to
```
(1−μ)^{|m+s|/2}(1+μ)^{|m−s|/2}
  × JacobiPolynomial(ℓ−max(|m|,s), |m+s|, |m−s|, μ).
```
Its leading power on either fixed continuation sheet at infinity is μ^ℓ with nonzero coefficient. Distinct m carry independent e^{imφ}. If 2j is the largest degree occurring in Y₂, j≥1 may be half integral. Choose φ and a time-radius rectangle where its leading coefficient h is nonzero. Then Y₂ starts at μ^{2j} h and its local square root starts at μ^j y, y²=h after absorbing C. Since φ derivatives in A_s contribute lower powers and −∂μ((1−μ²)∂μ) acts to leading order by d(d+1) on μ^d, the two leading equations are exactly (1) for y with potential U₁(j) and y² with U₂(2j). This use of infinity is just coefficient extraction. Maxwell need not have finite harmonic support.

Let D₊=X+T, D₋=X−T, p=D₋ log y, q=D₊ log y. Subtracting twice the first log equation from the second yields
```
p(q+L)=V=(U₂(2j)−2U₁(j))/2=F/r² (j²−1+3M/r),
D₊p=D₋q=B=U₁(j)−V=F/r² (j+1−3M/r).
```
V never vanishes in the exterior. Differentiate q=V/p−L by D₋ to find D₋p=Cp−Ep² with C=XV/V and E=(B+XL)/V. Commuting D₊ and D₋ now gives
```
−(XE)p² + (XC−2EB)p + CB−XB = 0,
CB−XB = −3Mj(j+1)F² / [r³(3M+(j²−1)r)] ≠ 0.
```
At any fixed r the continuous p thus takes values in a finite set and must be independent of time. So is q=V/p−L. Integration of Xp=Xq=B gives
```
p=a−(j+1)/r+3M/(2r²),       q=p+b
```
for constants a,b at the chosen angle. The constant coefficient of the polynomial r⁴[p(q+L)−V] is **−3M²/4**, impossible on any interval. No radial continuation through the horizon is involved.

### Independent separated-mode check

In the radial Teukolsky convention Δ_r=r(r−2M), K=ωr², f_s=e^{−iωt}R_s times its angular part, let
```
P_s=(s+1)Δ_r′/Δ_r,
Q_s=[(K²−2is(r−M)K)/Δ_r+4isωr−ℓ(ℓ+1)+s(s+1)]/Δ_r.
```
Use ω/2 for spin one. With v=R₁′/R₁, equation (2) requires
```
E=2v²+(4/r−2P₁+2P₂)v+P₂/r+Q₂−2Q₁=0,
E_r−E_v(v²+P₁v+Q₁)=0.
```
The exact resultant of the two cleared equations at M=1 has lowest term 2359296 r⁶ with the real-growth substitution used by the script. Scaling the cubic numerator by two multiplies the resultant by four, giving 9437184 with the explicit clearing factors 2r²(r−2)² and 2r³(r−2)³. The nonzero coefficient is independent of frequency and both separation constants. Neither normalization is intrinsic. M=0 with ℓ=1→2 gives zero resultant, which by itself is only a consistency check. The static s=2 quadrupole operator on r gives 6(r−M)/Δ_r whereas it kills a constant.

## 3. Branch B, opposite null factors

Call the field with nonzero background f₂ the first field. The other has nonzero g₀. Near the background choose the dyad so f₁=g₁=0. The two infinitesimal opposite rotations change the two middle components with independent nonzero diagonal or anti-diagonal entries f₂,g₀, so this is a regular local gauge. It implies Ψ₁=Ψ₃=0 to the working order. Since the metric has no √ε term, the distinct principal legs of the resulting transverse frame need no order-√ε tilt. Ψ₀=O(ε) forces f₀=O(ε). Matching the middle and constant coefficients gives
```
ψ=6Ψ₂ f₀⁽¹⁾/f₂⁽⁰⁾.
```
Use the slot equations with Xᵢ,Yᵢ as in the type III proof. Dropping superscripts on leading terms, they read
```
(Yᵢ−4a_Y+c_X)ψ=−3b_X⁽¹⁾Ψ₂,
(Yᵢ−2a_Y+c_X)f₀=−b_X⁽¹⁾ f₂,
Yᵢ log Ψ₂=−3c_X,       Xᵢ log f₂=−2a_X−b_Y.
```
Eliminating b_X⁽¹⁾ gives Yᵢ log(ψ/f₂)=6a_Y+2c_X. For the radial pair of transports, D log f₂=−1/r and Δ log(ψ/f₂)=6γ+2μ_NP. With u=t−R and v=t+R this requires
```
f₂=r⁻¹ H(u,angles),     ψ/f₂=r² F⁻³ G(v,angles),
Y₂=(r²/F)H(u,angles)G(v,angles).                              (3)
```
Only radial transport is needed. It imposes a local product, with no restriction here on angular dependence.

### Direct finite-angular check for branch B

The finite-angular theorem has a short proof here that is independent of the separation lemma below. From (3), D₊D₋ log Y₂=XL. Clear Y₂ denominators and extract its top angular power as in branch A. For the leading coefficient h of degree ℓ put p=D₋ log h and q=D₊ log h. Equation (1) gives
```
D₊p=D₋q=B=XL,      p(q+2L)=V=F/r² [ℓ(ℓ+1)−6M/r].
```
The same commutation as in branch A applies with 2L in place of L. The constant term is
```
−V X(B/V)=12M F² [ℓ(ℓ+1)−1] / {r⁴[ℓ(ℓ+1)−6M/r]} ≠ 0.
```
Consequently p and q are independent of time, so p=L+a and q=L+b with constant a,b. The coefficient of r⁰ in r⁴[(L+a)(3L+b)−V] is 96M², a contradiction.

### A local separation argument for arbitrary smooth angular data in branch B

Fix angles in a small patch where HG≠0. Put a=D₋ log H, b=D₊ log G. Since X log(r²/F)=L, insert (3) into (1) and divide by Y₂. Multiplication by r⁴ gives
```
r⁴[ XL + (L+a)(3L+b) − F/r² ((A₂(HG))/(HG) −2+6M/r) ]=0.       (4)
```
This is polynomial in r with coefficients finite sums of products of a function of u and a function of v. The angular operator only differentiates H and G finitely many times. Its constant coefficient is **96M²**. The next lemma makes coefficient comparison legitimate despite r depending on v−u. An estimate at r=0 for arbitrary smooth H,G alone would not justify this step.

**Separation lemma.** On an open exterior rectangle in u,v there is no nonzero polynomial relation in r(v−u) with finite sums of separated functions as coefficients. Here nonzero means at least one coefficient function is nonzero on that rectangle.

*Proof.* Write the coefficient at degree j in minimal finite rank form Σ A_{jk}(u)B_{jk}(v), so that the A functions for that degree are linearly independent and so are the B functions. Use continuous coefficients, as here. Let N be the total number of terms over all j. Choose N distinct uᵢ in groups indexed by j such that each corresponding square evaluation matrix of the A functions of that degree is invertible. This follows by independence and continuity. The determinant of the N×N matrix with entries A_{jk}(uᵢ) xᵢ^j is a nonzero polynomial in N variables. The monomial assigning each row its group's degree has coefficient the signed product of those minors.

For fixed uᵢ the functions xᵢ=r(v−uᵢ) are algebraically independent over the constants. To see this, choose R=r+2M log(r/(2M)−1). Then
```
xᵢ=2M[1+W₀(cᵢ z)],   z=exp(v/(4M)),   cᵢ=exp(−1−uᵢ/(4M))>0.
```
The cᵢ are distinct. At a small positive base point each principal branch is regular at zero. A path going once around −1/(e cᵢ) and back interchanges the i-th principal germ with a nonprincipal one while fixing the other principal germs. Take an access path in the upper half-plane and a sufficiently small circle, avoiding the other branch values. This uses the simple critical point of w ↦ we^w at −1. On the returned germ, winding around zero yields infinitely many distinct values for entry i, while all other entries stay fixed, by the logarithmic branching of the nonprincipal inverse. See [DLMF §4.13](https://dlmf.nist.gov/4.13). A polynomial identity continued along these paths must have every coefficient in variable i zero at the other principal values. Varying the base point and inducting on N proves independence. Only the known inverse radius is analytically continued.

The evaluated determinant is consequently a non-identically-zero real analytic function of v. Where it is invertible the relation forces all B_{jk}(v)=0. Continuity extends this to the whole interval, a contradiction. This proves the lemma.

Equation (4) is therefore impossible. Multiplication of (4) before clearing by Δ_r/F²=r²/F takes its leading 96M²/r⁴ term to −48M/r.

**Strict background null pair.** Repeating just the background Maxwell radial transports gives f₂=H/r and g₀=G/(rF), hence S proportional to (r/F)HG. The angular factors may be absorbed into H,G. In F□S/S use l=X log(r/F)=1/r−4M/r². Multiplication by r⁴ gives
```
r⁴[Xl+(l+a)(l+b)+F(2l+a+b)/r + F Δ_sphere(HG)/(r² HG)].
```
Its constant coefficient is 16M². The same separation lemma applies. This is an additional exterior result for smooth data. The separation lemma and highest-degree argument are mathematical proofs in the paper, outside the Lean formalization.

## 4. Both parity equations and exceptional frequencies

For growth rate w (ω=iw), n=(ℓ−1)(ℓ+2)/2, define
```
V_o=F[ℓ(ℓ+1)−6M/r]/r²,    d=3MF/[r(nr+3M)],
V_e=2F[n²(n+1)r³+3n²Mr²+9nM²r+9M³]/[r³(nr+3M)²]=V_o+2Xd.
```
These are the Regge–Wheeler and Zerilli potentials. For either master equation X²f=(w²+V)f put g=L for odd parity and g=L−2d for even. Define
```
Z=(X+w)f,       Y=Vf+(2w+g)Z,     C=XV+gV=±6MF²/r⁴.
```
Direct identities are V+Xg=U₂, XC+2LC=0 and C+XU₂+(2L−g)U₂=0. Consequently (X−w)Y=Cf+U₂Z and Y solves (1) with T=w. The determinant is
```
V U₂−(2w+g)C=4F²[n(n+1)∓3Mw]/r⁴.
```
Thus this check never divides by a Starobinsky factor at a special frequency. The obstruction is imposed directly on the extremes. An extreme in the kernel of one parity map cannot by itself prove a wave absent. The opposite extreme has the time-reversed test. No global classification of perturbations with both extremes zero is needed or claimed. See [the Darboux analysis](https://arxiv.org/abs/1702.06459) and [Wald on the reconstruction kernel](https://pubs.aip.org/aip/jmp/article-abstract/14/10/1453/223998/On-perturbations-of-a-Kerr-black-hole).

[Symbolic results](logs/waves.txt) include the complete spin operators, both parity maps and the independent radial elimination. [Arb code](src/balls.cpp) evaluates nonzero residuals for local ODE jets of odd ℓ=2, even ℓ=3 and their sum. The modes have m=0 with angular factors proportional to 1−μ² and μ(1−μ²), tested at μ=1/3. The samples test the two necessary conditions on local jets and do not implement a global metric reconstruction. These are pointwise numerical stress tests. The proof of the multimode statement is the compatibility argument above.
