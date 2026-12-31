# Proof guide and conventions

Use four dimensions, zero cosmological constant, local classical solutions with sufficient differentiability, and a fixed nonzero algebraic type on an open set. Complexify the two-form bundle. In Lorentz signature a complex self-dual Maxwell spinor encodes a real field by adjoining its conjugate. Allowing independent complex amplitudes cannot suppress a possible real solution.

The target is one symmetrized product Ψ=S⁻¹Φ⊙Φ̃ with ∇^{AA′}Φ_{AB}=∇^{AA′}Φ̃_{AB}=0 on the given metric. S can be any nowhere-zero scalar. Here ⊙ symmetrizes all four slots with unit weight. The factors may coincide. The *strict* variant additionally requires □g S=gᵃᵇ∇ₐ∇ᵦS=0 with the same Levi-Civita connection. This condition is optional and is specific to this formulation.

## Algebra and differential test

Let the auxiliary homogeneous spinor be (s,t). The coefficients of Ψ(1,t) are Ψ₀,4Ψ₁,6Ψ₂,4Ψ₃,Ψ₄. Those of Φ are φ₀,2φ₁,φ₂. A nonzero scalar does not move roots. Uniqueness of factorization of binary forms, including homogeneous powers of s, gives the following unordered choices. Letters denote linear factors.

| Type | Multiset | Quadratic pairs |
|---|---|---|
| I | abcd | ab·cd, ac·bd, ad·bc |
| II | aabc | aa·bc, ab·ac |
| III | aaab | aa·ab |
| D | aabb | aa·bb, ab·ab |
| N | aaaa | aa·aa |

A square has only even multiplicities. On a sufficiently small regular patch a continuous choice cannot jump between distinct projective pairs. For non-null factors the wedge map ω ↦ ω∧B on complex one-forms is invertible since B∧B≠0. The only possible multiplier h satisfies
```
ω∧B = −dB,                 d log h=ω.
```
Thus dω=0 is necessary and locally sufficient by the Poincaré lemma. The multiplier is then unique up to a nonzero constant **for that chosen factor**. No symmetry of h has been assumed. The proof is equivalent to the usual Maxwellian two-plane test. A null factor has no such inverse. Each negative result below already rules out a required non-null factor or matching two aligned solutions.

For the coordinate checks use g=−2ℓn+2mm̄ with symmetric line-element products. A triple (a,b,c) of polynomial coefficients represents
```
B=−a n∧m̄ + b(m∧m̄−ℓ∧n)/2 + c ℓ∧m.
```
One chiral half of source-free Maxwell is dB=0. Indeed Hodge duality multiplies B by a constant ±i, so co-closure follows. Contract curvature on both pairs with the metric-raised null bivector
```
ℓ∧m + t(ℓ∧n−m∧m̄) − t² n∧m̄.
```
After raising indices this bivector is the wedge of (ℓ+t m̄)♯ and (m+t n)♯. Evaluating B on that ordered pair gives a+bt+ct². Writing the ordered pair as U,V, the vacuum contraction R(U,V,U,V) gives the quartic with the same auxiliary spinor. [geometry.py](src/geometry.py) computes commutators of the dual frame, applies the Koszul formula and contracts the resulting curvature. It works in the frame and uses the exterior equations in coordinates. [spin.py](src/spin.py) independently generates the slot differentiation identities.

In type I the equivalent vector language is useful. On the three-dimensional chiral bivector space the symmetric trace-free part of f⊗g is the valence-four spinor product up to an overall convention. This follows by contracting against every null vector V, where the trace term disappears and the polynomial is (f·V)(g·V). The kernel of the symmetric product before trace removal contains the line perpendicular to both vectors. With three distinct Weyl eigenvalues the scalar trace shift must select one of them. In its orthonormal eigenbasis the shifted matrix is proportional to diag(0,A,B). The kernel is exactly the first axis since AB≠0, forcing both vectors into the other two directions. Vanishing off-diagonal entry then gives
```
f ∝ (0,1,k),       g ∝ (0,1,−k),       k²=−B/A.
```
Here A≠B makes 1+k² nonzero. The three eigenvalue choices exhaust the table.

## Theorems and what the verification covers

1. [Type III](TYPE_III_NOGO.md) derives the exact obstruction, including the frame bracket.
2. [Type II and I](TYPE_II_AND_I_OBSTRUCTIONS.md) gives both splittings in each type II family, the Kasner proof, the differential elimination for diagonal class A, and the colliding-wave test.
3. [Schwarzschild](SCHWARZSCHILD.md) derives two necessary wave equations, treats both background factorizations and gives the angular and regularity hypotheses.
4. [Breaker tests](BREAKER.md) list controls and failure modes. [Scope](SCOPE.md) distinguishes algebra, geometry, perturbation theory and literature evidence.

## Positive controls and scalar condition

For type D choose the two repeated directions. Slot differentiation as in the type III proof gives X log Ψ₂=−3b_Y, Y log Ψ₂=−3c_X. Thus φ₁ proportional to Ψ₂^{2/3} solves Maxwell locally, and S is proportional to Ψ₂^{1/3} for the middle-component square. In Schwarzschild Ψ₂=−M/r³. The closed field has polynomial t/r² and S=−1/(6Mr). The radial operator r⁻²∂ᵣ(r²F∂ᵣ) gives □(1/r)=−2M/r⁴. This strict-condition failure is distinct from the loose existence.

For type N the transport equations from the same calculation are b_X=0 and X log Ψ₄=−4a_X−b_Y. Maxwell needs X log φ₂=−2a_X−b_Y. For a concrete exact test take ℓ=du, n=dv+[a(u)z²+ā(u)b²]du, m=dz. The quartic is 2a(u)t⁴, du∧dz is closed, and S=1/(2a(u)) has zero wave operator wherever defined. The general existence statement for vacuum N is credited to [Godazgar and collaborators](https://arxiv.org/abs/2010.02925). The calculation uses the example and verifies transport, without re-proving the general existence theorem.

For the Kerr scalar S=(r±ia cos θ)⁻¹, applying the stationary axisymmetric operator
```
[∂ᵣ((r²−2Mr+a²)∂ᵣ)+ (sin θ)⁻¹∂θ(sin θ ∂θ)]/(r²+a²cos² θ)
```
gives −2MS⁴. The second, null-pair splitting on Schwarzschild is treated separately in the wave calculation. None of the loose obstructions relies on imposing a wave equation for S.

### Type D square and its curvature source

The scalar source is prior work. See [Godazgar et al., Eq. (2.3)](https://arxiv.org/pdf/2109.07866#page=6) and [Zhao, Mao and Wu, Eqs. (1)–(10)](https://arxiv.org/pdf/2411.04774#page=4). The signs below use the metric and Schwarzschild normalization above.

For S proportional to Ψ₂^{1/3}, the four log derivatives in D,δ,δ̄,Δ order are ρ,τ,−π,−μ. Contract the scalar Hessian as □/2=−Hess(D,Δ)+Hess(δ,δ̄). The frame derivatives are ∇_D Δ=πδ+π̄δ̄−(ε+ε̄)Δ and ∇_δ δ̄=(−β+ᾱ)δ̄+μD−ρ̄Δ. Thus
```
□S/(2S) = Dμ−δπ−ππ̄+(ε+ε̄)μ+(ᾱ−β)π−ρ̄μ.
```
The vacuum Ricci identity in this principal dyad is Dμ−δπ=ρ̄μ+π(π̄−ᾱ+β)−μ(ε+ε̄)+Ψ₂, since both repeated directions are geodesic and shear-free. This gives □g S=2Ψ₂S≠0 and excludes this square under the strict condition. [extra.py](src/extra.py) checks this substitution, the two resultant normalizations and invariance under an arbitrary multiplier in the Kundt example. [cartan.py](src/cartan.py) checks both Kerr signs and independently generates the class A connection and Maxwell equations by exterior products.
