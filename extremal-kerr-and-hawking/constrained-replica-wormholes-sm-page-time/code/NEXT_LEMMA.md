# The next lemma concerns the connected matter functional

Fix a radiation algebra, a collapsing state with no incoming particles, and an affine cut at future null infinity. A useful next calculation would implement the swap in a regulated real-time two-copy path integral. Start with one free minimally coupled 4D scalar. Specify a family of smooth collars, matching to both exteriors, orientation of the sheets and the contour through the interior. Fix the counterterm scheme on the bulk, the gluing locus and the asymptotic boundary. The first test is whether the marked volume and the first oscillating throat displacement are admissible real variations after the constraints are solved.

## A quantitative target already sufficient for exclusion

For the uncharged double let \(B=\pi R^2/G\), \(x=b/R\), and write the **corrected** connected-minus-disconnected exponent divided by B as
\[
 D(x)=16x/3-2-s+e(x).
\]
Here s is an x-independent available radiation budget, at most 1 at the one-copy crossing. Include the difference between the true connected effective cost and this budget, metric response, collar contributions, measure and local terms in e. Use the same normalization for the first shape Rayleigh quotient as in [the spectrum calculation](SPECTRUM.md). Denote its correction by a. A sufficient conditional lemma is

\[
   e(x)\ge-1,\qquad a(x)\le1/2.
\]

The bounds need only hold at candidate extrema. Indeed absence of a negative direction gives \(3x^2/4-1+a\ge0\), hence \(x\ge\sqrt{2/3}\). Consequently
\[
 D\ge (16/3)\sqrt{2/3}-4>0.3546484316145 .
\]
Even the weaker rational margin \(D>1/3\) is [kernel checked](lean/Replica.lean) in **robust_exclusion**. This tolerates simultaneous changes in stability and action. The bounds are **targets**, not assumptions established by scattering. Violation of the first bound could come from a large matter advantage, a gravitational or collar term, or another contribution to e. Violation of the second would indicate a large stabilizing shift of that quotient. Neither violation establishes exchange. A different sufficient target is \(e'(x)>-16/3\). Then **released_obstruction** rules out stationarity even before testing the sign of D.

## How to try to break the bounds

For a regulated Gaussian operator \(K\), the real scalar determinant piece has first variation \(\tfrac12\mathrm{Tr}(K^{-1}K')\) and second variation \(\tfrac12\mathrm{Tr}(K^{-1}K''-K^{-1}K'K^{-1}K')\) where K is invertible, with a continuous log branch. Subtract the same disconnected and one-copy terms before removing cutoffs. The prime must include how the swap domain moves. A fixed-space derivative misses the gluing terms. Resolve both directions, the uniform release and the \(j=1,\ell=0\) normal displacement. Bound the partial-wave sum uniformly in collar width, time-box size and angular cutoff, or exhibit a counterterm ambiguity or divergent partial wave. Retain the stress variation when the background is relaxed. A negative real direction on the corrected contour or a broken stationarity equation would suffice to reject this candidate.

If these bounds fail, a positive result would still require an actual critical point, its integration-cycle coefficient, control of the remaining angular and gauge blocks, competitors with common boundary data, and an independent continuation toward replica number one. A disconnected marginal entropy, even with arbitrarily many digits, supplies none of those steps.
