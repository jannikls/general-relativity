# Reproducing the one-sided estimates

Use the notation of the accompanying paper. A, B and R in the paper are powers. Some low-level calculations use square roots as amplitudes. Before taking absolute values, both horizon weights have the sign of the corresponding generator frequency. The absolute transfer row satisfies A − B = sgn(pq).

## Quadrupole bands at all latitudes

With x and y the two nonnegative thermal occupations, form the unsubtracted occupation

~~~text
N = (B if pq > 0 else A) + x(RA+B) + z + 1[q<0](R−1)A
|z| ≤ 2 sqrt(x(1+x)RAB)
E_v = |p|(N−y).
~~~

This is an input about the canonical channel covariance. For the exact product, z is the specific scattering cross term of Sec. III. Completing the equal-sign and opposite-sign squares in Sec. V bounds the negative part by |p|y. In the mixed sector a second lower envelope removes the exterior solver from the finite quadrupole estimate.

For the spin-weighted quadrupole write S(u) = (1−u)²F(u) with u the cosine of colatitude. The weighted divergence equation shows that F decreases for 0 < aω < 2. Twice differentiating and applying the minimum principle, including the endpoint drift, gives convexity. The reflected sum of squared values reaches its minimum at the equator. Only panels with a positive lower bound for the weighted envelope can be extended by this argument. The verifier checks the endpoints after omitting 7, 1, 1, 1 and 0 leading panels, in ascending order of the five rotations.

For degree ℓ above the cutoff and N = ℓ+1 the all-angle outer region starts at |p|/κ = 2+2 log N. The inequality 1/(exp(2πt)−1) ≤ 2 exp(−6t) is used only there, where t > 2. The elementary polynomial estimate t(1+t)² ≤ 6 exp(t) holds for every nonnegative t. The integrated negative part outside the strip is less than 1/28,800,000 and hence less than one millionth. The integrated positive part is a separate issue.

## Complete polar calculation

The surviving polar azimuths are +2 and −2, with a single helicity each. Above the outer threshold the direct lower envelope uses the smallest thermal eigenvalue bound tanh(X/2). The determinant formula eliminates the inner threshold singularity in |p|B. In each LOW record the first interval is the weighted Gaussian sum. The second bounds its quadrature error. Sum the first lower endpoints minus the second upper endpoints. The third reported column is checked separately. Retain all negative terms. The 37 bands have 1,277 panels and 44,233 nodes.

For nonzero q below the outer threshold, the signed current and positive incident vacuum contribution make every term strictly positive. For q > 0, the exact product is |p|Γ(n−y). The two entries in the loss minimum of Sec. VIII come from the thermal floor and from the triangle inequality for the continued power. The real crossed Wronskian ratio is bounded below by −1. A modulus lower bound larger than one forces the positive sign. When the bound is at most one the thermal entry already wins. No continuation of the angular eigenvalue off the physical spectrum is necessary for this sign argument.

For the finite loss cells use the single-eigenfunction resolvent estimate. For unbounded frequency use the through-degree projector instead. At fixed degree the resolvent upper expression grows faster than a quartic. The projector bounds the actual squared endpoint value by twice the sum of ℓ(ℓ+1), 8ω and ω². This proves the looser quartic majorant integrated by both implementations. The numerical far-tail expressions therefore require no change.

Each DEBIT record gives O, T and O+T. O includes the nonsuperradiant complement of each direct band and the full negative azimuth through the cutoff. T starts at the next degree, including the analytic infinite part starting at degree 101. RAW records start at the degree shown and remove no bands. They are separate diagnostics. In particular starting at degree 8 would miss degrees 6 and 7 for rotation 0.990. The separate frequency grid verifies the caps with different interval subdivisions.

## Angular momentum

The charge calculation uses the physical transported axial field. Integrate the gradient term by parts against its divergence before taking the quadratic average. The cross term between the first variations of the inaffinity plus half the expansion and of the divergence must have zero mean. A coordinate change cannot impose this condition. If the axial field varies, add the Lie derivative of the background screen metric along that variation.

For the paired quadrature, the reference integral and the correction in each PV record carry more printed precision than the final enclosing ball. Compare the lower endpoint of the reference minus the correction upper endpoint with the proposed lower bound, and likewise at the upper end. The analytic core is necessary because an absolute constant divided by |p| is not integrable through zero. The two finite results do not enclose the complement. The factor m/p in the charge can change sign, so a one-sided focusing estimate cannot determine the total twist.
