# Vacuum type III and the non-null factor

**Result.** On an open region of Petrov type III in a four-dimensional Ricci-flat Lorentzian metric, no nonzero Maxwell test spinor has the two distinct Weyl principal spinors as its two principal spinors. In particular no one-product copy exists, even allowing two independent complex fields and completely arbitrary nowhere-zero scalar. This is a local differential statement. An isolated algebraic type at one event does not suffice.

## Multiplicity and gauge

Evaluate symmetric spinors on repeated copies of one auxiliary spinor. Symmetrized multiplication becomes ordinary multiplication of homogeneous binary forms. The linear factors include the root at infinity. Work over the complex numbers locally, with the type fixed. If the quartic is a nonzero multiple of `x³y`, degree two in each factor admits only
```
(x²)(xy),  (xy)(x²).
```
The second ordering exchanges the fields. The multiplicities of the two Weyl directions are 3 and 1. Both spinors have valence two. The null one has matrix rank one and the other has rank two. There is no second inequivalent “2+2” factorization of type III. Two non-null factors, two null factors, and a square all fail before imposing Maxwell. Lean checks the coefficients of two completely general quadratics in `tripleCoeffs`, without assuming either factor null in advance.

Choose the repeated direction as o and normalize the other dyad leg to determinant one. A remaining null rotation ι ↦ ι + a o gives Ψ₄ ↦ Ψ₄ + 4aΨ₃ and leaves Ψ₃ invariant. Thus the simple direction fixes a uniquely. A rotation moving o requires re-aligning the uniquely distinguished triple root, so yields no new case. The residual spin boost o ↦ h o, ι ↦ h⁻¹ι takes Ψ₃ ↦ h⁻²Ψ₃. All these statements permit position-dependent parameters. The middle component of an aligned non-null Maxwell field has weight zero. Any other nonvanishing representative of its projective line changes the required logarithmic derivative by an exact one-form. This accounts for independent field rescalings, including any factors shifted into S.

## Direct derivation

Use a normalized spin dyad. Write the connection as
```
∇o = a o + b ι,        ∇ι = c o − a ι.
X₀=D, X₁=δ, Y₀=δ̄, Y₁=Δ.
```
Each X pairs the unprimed o with one primed basis spinor and Y uses ι with that same primed spinor. For a symmetric valence-n covariant spinor f let fⱼ denote contraction with j copies of ι and n−j of o. Differentiating the slots gives
```
C_T(j) = T fⱼ − (n−2j)a_T fⱼ − (n−j)b_T fⱼ₊₁ − j c_T fⱼ₋₁.
```
Vanishing divergence is exactly C_X(j+1)=C_Y(j), for each of the two primed choices. Use n=4 for the contracted vacuum Bianchi identity and n=2 for a Maxwell field. No Killing equation is used. In the adapted dyad set P=Ψ₃ and f=φ₁, the only nonzero components in the respective equations. Direct substitution yields
```
b_X=0,    X log P=−2a_X−2b_Y,     Y log P=−2a_Y−4c_X,
          X log f=−2b_Y,          Y log f=−2c_X.
```
Here d log denotes the logarithmic derivative and needs no global branch. The first equation gives κ=σ=0 directly. In the NP convention b_Y=(−ρ,−τ), c_X=(π,μ), the required d log f is the one-form ω with components (2ρ,2τ,−2π,−2μ) in X₀,X₁,Y₀,Y₁ order.

**Directional identity.** Put η=d log P−2ω+2a. Then η(Yᵢ)=0 but η(Xᵢ)=2b_{Yᵢ}. In general η does not vanish. Setting all four components to zero loses a connection term.

Torsion freedom gives, modulo the Y directions,
```
[Y₀,Y₁] = c_{Y₀} X₁ − c_{Y₁} X₀   mod span(Y₀,Y₁).
```
This follows by differentiating ι in the two vector fields. Derivatives of the primed legs have unprimed leg ι and drop out. Consequently
```
−2 dω(Y₀,Y₁)+2 da(Y₀,Y₁) = dη(Y₀,Y₁)
                          = −2(c∧b)(Y₀,Y₁).
```
The upper diagonal curvature of the unprimed spin connection is da+c∧b. On Y₀,Y₁ its o component acting on o is precisely Ψ₃ with the following NP convention. To fix the sign explicitly take g=−ε⊗ε′ with ε₀₁=ε′₀′₁′=1. Use R_abcd=g(e_a,R(e_c,e_d)e_b) with the unprimed term Ψ_ABCD ε′_A′B′ ε′_C′D′ and its primed conjugate. Raising the first slot and tracing over the primed index with factor 1/2 gives the unprimed curvature on Y₀,Y₁ as the matrix [[Ψ₃,Ψ₄],[−Ψ₂,−Ψ₃]]. In components a=(ε,β,α,γ), c_Y=(λ,ν), and
```
[δ̄,Δ] = −ν D + λ δ + (μ̄−γ̄+γ)δ̄ + (τ̄−α−β̄)Δ,
Δα−δ̄γ = (ρ+ε)ν−(τ+β)λ+(γ̄−μ̄)α+(β̄−τ̄)γ−Ψ₃.
```
Substitution gives da(Y₀,Y₁)=Ψ₃−ρν+τλ. Therefore
```
dω(δ̄,Δ) = Ψ₃ ≠ 0.
```
Simultaneously reversing the curvature convention changes the displayed curvature sign. The obstruction is invariant. Both sides have boost weight −2 in the spin-frame parameter h, as expected from the two Y legs. A local Maxwell amplitude would imply dω=0. One failed factor suffices regardless of how the null factor is chosen. Neither hypersurface orthogonality nor a choice of optical scalars entered.

### GHP weight check

For local spin boost h, the unprimed connection transforms as a′=a+d log h, b′=h²b, c′=h⁻²c. Thus d log P+2a is the weight-corrected logarithmic derivative of a GHP scalar of type (−2,0). The middle Maxwell amplitude is of type (0,0), and η is invariant. The vectors Y₀ and Y₁ acquire factors h⁻¹h̄ and h⁻¹h̄⁻¹ respectively. Evaluating the invariant dω on them therefore gives type (−2,0), exactly the type of P. This explicates why even a rapidly varying boost cannot change the contradiction.

## Metric and prior checks

In coordinates u,v,z,b with b the complex conjugate coordinate, take ℓ=du, n=dv+Hdu+b²dz+z²db, m=dz, m̄=db and H=v(z+b)+zb³+bz³. With the convention in [PROOF.md](PROOF.md) the Ricci tensor vanishes, the Weyl polynomial has coefficients (0,0,0,−4,2b(3z−b)), and the exterior calculation gives dω=−du∧dz. For the expanding example P=(z+b)³ᐟ² and mass zero, the ru component is −3(z+b)/(2r²). See [spin.py](src/spin.py), [spin.txt](logs/spin.txt) and [geometry.txt](logs/geometry.txt).

[Fayos and Sopuerta §5.2](https://arxiv.org/pdf/gr-qc/0012073#page=19) exclude even triple-direction alignment for a regular Killing-generated field. Here double alignment is required and the Killing hypothesis is dropped. [Han's conclusion](https://arxiv.org/pdf/2204.01907#page=27) discusses a Minkowski map and the unresolved classical prescription. The proof here resolves the specified same-metric test-field question. It cannot exclude a copy on an independently chosen flat background.
