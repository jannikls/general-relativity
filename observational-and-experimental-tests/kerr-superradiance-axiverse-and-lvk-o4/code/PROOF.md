# What is certified

The input geometry is a fixed, subextremal, four-dimensional vacuum Kerr black hole. The field is a minimally coupled test scalar. Each successful interval test proves existence of a decaying, ingoing separated mode at the stated parameters. The lemmas below connect the continued fraction to this boundary problem. The computer checks use Arb through python-flint 0.9.0. Only the elementary inequalities in the last section were formalized in Lean.

## Separated equations

Use G = c = M = 1, time factor exp(−iωt), azimuthal factor exp(imφ), u = α, x = cos θ, b = √(1−a²), r± = 1 ± b, d = 2b, Δ = r²−2r+a². Use k = √(u²−ω²) on Re k > 0. The angular eigenvalue λ belongs to

    −∂x[(1−x²)∂x] + m²/(1−x²) + e x²,   e = a² k².

The radial equation is

    (ΔR′)′ + [((r²+a²)ω−am)²/Δ − u²r² − λ − a²ω² + 2amω] R = 0.

Write z = (r−r+)/(r−r−), P = (2r+ ω−am)/d, p = −iP, Q = P−2ω, H = 1+k−ω²/k, t = kd. Ingoing horizon data and exponential decay are implemented by

    R = z^p (r−r−)^(−H) exp(−kr) ∑ c_n z^n.

Here r+ and r− denote the two radii, including inside the factors. Substitution gives α_n c_(n+1) + β_n c_n + γ_n c_(n−1) = 0, c_0 = 1, c_(−1) = 0, as in [Dolan](https://arxiv.org/abs/0705.2880) after regrouping.

    B = 1+2p, A = 1+B, U = 2(2p+H+t)
    V = −B(H+t)+4P r+ ω−u² r+²−λ−a²ω²+2amω
    E = 2(p+H−1), J = (p+H−1)²+Q²
    α_n = n²+An+B, β_n = −2n²−Un+V, γ_n = n²+En+J.

[kg_kerr_arb.py](code/kg_kerr_arb.py) adapts the coefficients for the separated equation. It asserts Re b > 0, Re k > 0 and a nonresonance test ensuring α_n = (n+1)(n+B) ≠ 0. The algebraically equivalent form H = 1+(u²−2ω²)/k is used in most calls.

## Angular branch for ℓ = m = 1, 2, 3, 4

Within the same equatorial parity the next unperturbed eigenvalue is 4m+6 ≥ 10 above m(m+1). The perturbation norm is at most |e|. On the radius-3 circle about the first eigenvalue the unperturbed resolvent norm is at most 1/3. Thus |e| < 3 keeps exactly one simple eigenvalue inside by Neumann inversion and continuity of the spectral projection. The enlarged radius uses parity and applies even to complex e. No separation across opposite parity is needed.

Put g(l) = ((l+1)²−m²)/((2l+1)(2l+3)). The diagonal perturbation is e(g(l)+g(l−1)) and the off-diagonal squared is e²g(l)g(l+1). For L = m+44, the compressed inverse has norm ≤ 1/(L(L+1)−m(m+1)−6) < 1/1000. Starting with this enclosure for its first diagonal element, use the Schur complement down to m+2 and the first row to refine λ. The 32 substitutions all enclose the same eigenvalue by induction. No convergence speed of this iteration is assumed.

## Infinite radial tail

[cert.py](code/cert.py) bounds the tail using the unit disk, which lowers the required starting depth at small u. Let aₙ, dₙ, gₙ be α_n, −β_n, γ_n divided by n². The ratio map is T_n = gₙ/(dₙ−aₙT_(n+1)). For x = 1/n the three coefficients are quadratic polynomials. Set

    D = |dₙ|² − |aₙ|² − |gₙ|²
    L = D² − 4 |aₙ|² |gₙ|².

The constant term of L vanishes identically. For all x in [0,1/N] the code checks D > 0 and (L/x) > 0 using real polynomial interval evaluation after removing that zero coefficient. For every finite n ≥ N this proves |dₙ| > |aₙ|+|gₙ|. The closed unit disk maps strictly inside itself.

To see why this encloses the physical minimal ratio, set s = √(2kd) with Re s > 0. The asymptotic disk argument applies for all sufficiently large n, independently of our finite N. With v = 1/√n and c_n now denoting the *ratio center* 1−sv, the shifted center differs from c_n by at most |s|v³/2. In gₙ−c_n(dₙ−aₙc_(n+1)) the terms through order v² cancel since U−A−E = s². The residual is O(v³), uniformly on each checked compact box. On radius K v² disks the absolute derivative of the map is 1−2 Re(s)v+O(v²). For a sufficiently large fixed K the order-v³ gain dominates the residual, giving inclusion for all sufficiently large n. The derivative product tends to zero as ∑ v diverges. The limiting ratios are holomorphic by locally uniform convergence, have expansion 1−s/√n+O(1/n), and eventually lie in the unit disk. Backward propagation to N therefore encloses the infinite tail. The original explicit asymptotic tests are also retained for the regression checks.

For finite backward steps with input center T, radius r, set D₀ = −β_n−α_nT, q = |α_n|r. When the disk is large we use the exact circular image with center γ_n conjugate(D₀)/h and radius |γ_n|q/h, h = |D₀|²−q² > 0. For a small disk use center Y = γ_n/D₀ and error ≤ |Y|q/(|D₀|−q) with a positive gap. Both add the enclosure radius of the computed center before recentering. All divisions must succeed. The analytic determinant is F = V+B T₁.

At F = 0 the coefficient products decay as exp(−2 Re s √n+O(log n)) or terminate. The series is bounded up to z = 1. Along positive real r an independent growing exponential would make the factored series unbounded. Thus a validated zero gives the required infinity condition. In the reverse direction, for any solution of the n ≥ 1 recurrence the deviation c_n−T_n c_(n−1) propagates with nonzero multiplier (−β_n−α_n T_(n+1))/α_n = 1+s/√n+O(1/n). No second independent bounded coefficient sequence exists. The positive conclusions require only the first direction.

## Local root certificates

Arb inputs are decimal strings, integers or interval values. Binary64 continuation, midpoint iteration, initial guesses for depth and fitted polynomials have no proof authority. On a complex bidisk in frequency and u, a successful determinant enclosure gives |F| ≤ B₀. A center z may be shifted within this original bidisk only with a fresh containment test for the working radius ρ. The forward difference with step h < ρ/2 encloses Fω up to 2B₀ h/ρ² by Cauchy's estimates. Denote the secant midpoint by L and its total derivative error by E₀.

For proposed frequency disk center c, radius r, write D = |c−z|+r < ρ/2. For |δu| ≤ ε < ρ/2 we require

    |F(z,u)+L(c−z)| + E₀ D + 2B₀(D/ρ)² + 4B₀ ε/ρ < |L|r.

The last term follows from the Cauchy series in u at fixed frequency. Rouché comparison with L(ω−c) gives one zero counted with multiplicity inside, for every such u. The reported frequency rectangle safely rounds outward and ε rounds inward. The records test Re ω < u, and for fast samples Re ω < mΩ_H and Im ω above the specified threshold. Negative Im ω and slow positive Im ω both fail the timescale test. A slow witness only describes its local eigenvalue.

## Continuous intervals

[strip.py](code/strip.py) uses a separate uniform proof. Put y = u₀+δt and ω = y−P(t)+x for a fitted degree-four binding defect P. The coefficients are frozen midpoints. Set G(t,x) = F(ω,y). On |t| ≤ R = 7 and |x| ≤ X the code uses k² = (P−x)(2y−P+x) to preserve cancellation and verifies the branch, angular bound, tail, denominators and |G| ≤ B. The sign of the error disk is immaterial.

For t in [−1,1] interpolate G(t,0) at n = 20 first-kind Chebyshev roots. For an analytic function bounded by B on the circle, the contour interpolation remainder is at most

    E = B R/(R−1) × 2 / [2(R−1)]^n.

Indeed the monic node polynomial is bounded by 2^(1−n) on the real interval and has modulus at least (R−1)^n on the circle. The sum of absolute Chebyshev coefficients bounds the interpolant. This gives a uniform residual S. For G_x(t,0) the corresponding remainder is E/X. The node differences have error ≤ 2Bh/X² each. The discrete cosine transform adds a total error bounded by 4nBh/X² to the coefficient norm. Calling the derivative's constant midpoint L, the remaining norm plus these errors bounds |G_x−L| by η. For 0 < r < X/2 the verified condition

    S + ηr + 2B(r/X)² < |L|r

gives one root for every real t by Rouché. Interval evaluation of the resulting frequency tube checks both horizon and growth conditions. [reduce.py](code/reduce.py) checks for gaps before joining the real intervals. Coverage asserts existence of a fast mode at each mass. It does not require the eigenvalue labels on adjacent tubes to match.

The eV intervals are rounded inward. The rate floors are rounded downward. The two decay-constant thresholds use the worst upper α and lower rate for the entire interval, rounded upward. For the repeat-collapse prescription let q = Ncrit/NΔ. On qNΔ ≥ e, log(qNΔ)/q decreases. The bisection verifies the sign on both sides of the crossing and uses the passing endpoint. The formulas and their model assumptions are in [RESULTS](RESULTS.md).

## Lean and audit boundary

[Regge.lean](lean/Regge.lean) proves monotonicity of R(x) = 4x/(1+4x²) on [0,1/2], the horizon inverse and the strict equivalence between x < Ω_H and R(x) < a there. Here x = Re ω/m. It also proves the timescale rearrangement, monotonicity under a cycle multiplier at fixed logarithm, and a sufficient inequality for bounded inputs. The logarithm is represented by a real L. Neither special-function analysis nor the observational data have been imported as Lean theorems.

[Lean transcript](logs/lean.txt) records version 4.37.1, the standard axioms used and six live rejections. [Tests](logs/tests.txt) check the two reference growth maxima at the archived centers, compare the two tail enclosures at all four M33 test frequencies at both precisions, and exercise domain failures. These are implementation checks. The host runs share a solver and a library.
