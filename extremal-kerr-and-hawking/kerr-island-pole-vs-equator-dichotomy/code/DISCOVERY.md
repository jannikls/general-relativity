# What fixes the first protruding angle?

The central distinction is between a sign theorem and a source model. In the regular linearized equation a nonnegative, nontrivial generalized source keeps the outgoing candidate inside the adiabatic event horizon. The apparent-horizon comparison instead involves an entropy difference. That difference can change sign and its angular distribution matters. The integrated note already found the integrated switch. The angular note already found the angular window and its dependence on field content.

## A test of identifiability

At \(a=0.8727\), for photons plus gravitons, keep the full modeled \(\sigma_T(x)\) and the total \(G_0=\int_{-1}^1\sigma_G(x)\,dx\) fixed. Replace only the local generalized current by
\[
 \widetilde\sigma_G(x)=\frac{G_0}{2}\left[\frac1{100}+\frac{99}{100}13 x^{12}\right],
 \qquad \widetilde\sigma_A=\widetilde\sigma_G-\sigma_T.
\]
This is smooth, even, strictly positive in G and normalized, since \(\int x^{12}dx=2/13\) over the interval. It obeys the same assumed pointwise current inequality and preserves **both integrated gaps**. The whole modeled marginal surface stays fixed on this cut. The calculation changes only the unresolved entropy profile. For its polynomial moments use the ratio \((14-2j)/(13+2j)\) between the even orders \(2j\) and \(2j-2\) for the monomial, by Rodrigues' formula.

| Input to the identical angular operator | Pole \(D\) | Equator \(D\) |
|---|---:|---:|
| Local mode model | +0.0000850342 | −0.0000799168 |
| Redistributed G | −0.000378155 | +0.0000137191 |

The [exact rational check](evidence/polynomial.txt) gives a lower bound of 0.0003199 for the original G density using Bernstein coefficients in \(x^2\). It also checks the equality of every T moment and both integrated gaps. The [three-host sensitivity calculation](evidence/linuxB.transfer.512) bounds the redistributed QES below the EH everywhere, with \(y_Q\le-0.00087693\). Both profiles have the same ordering of total areas. Their polar and equatorial signs are opposite.

This constructive counterexample rules out inferring a polar cap from the current inequality, the two integrated gaps and the modeled horizon stress profile alone. It does not assert that the replacement can be realized by a Kerr quantum state. To exclude it physically one needs more information about the entropy derivative. The original mode model supplies such information by assumption.

## How accurate would the missing calculation have to be?

For an additive source correction \(\delta\sigma_A\), the inverse bound gives
\[
 \|\delta D\|_\infty\le\frac{2\|\delta\sigma_A\|_\infty}{\pi q_{\min}}.
\]
At the central mixed-field node a total density error below \(5.48\times10^{-5}\) suffices to keep the opposite endpoint signs of the direct finite calculation. The high-frequency wing for retained modes consumes less than \(5.4\times10^{-12}\). The omitted multipoles, the error within the frequency panels and the edge correction must share the remaining budget. A sign at these two angles still leaves uniqueness of contact and first angle to check. The [order proof](NUMERICS.md) supplies that further step for the fitted input.

The clearest prospect for further work is an angular functional derivative for frequency-dependent bosonic scattering, with the second null extremality equation solved on the same cut. A larger peak amplification or higher arithmetic precision cannot determine this derivative.
