# The next lemma that would change the physical conclusion

**Target a finite, evolving interval.** Start on one outgoing spherical null pencil with affine remaining-distance coordinate x, normalized on an initial cross section. Supply a self-consistent solution, including the state, down to \([h,2h]\) or stop at its first caustic. Prove a one-sided bound on the **total**
\[
 Q=4\pi G(T^Q_{kk}+T^{cl}_{kk})+(\sigma^2-H_{kk})/2.
\]
In particular it suffices to show
\[
 Q\ge q_0 x^{-2p},\qquad
 q_0\ge\pi^2 2^{2p}h^{2p-2}.
\]
This replaces the 16 in the constant-frequency comparison by the sharp Dirichlet constant \(\pi^2\). For a positive R integrate \((R''+\pi^2 R/h^2)\sin(\pi(x-h)/h)\) over the interval. Its sign must be nonpositive, yet two integrations by parts give \(\pi(R(h)+R(2h))/h>0\). The constant for this comparison cannot be reduced since a slightly lower constant frequency admits a positive cosine centered on the annulus. This is a sufficient criterion for a power floor, not the best power-weighted eigenvalue.

**A sharper variable-coefficient test.** The cubic case already appears in the [cubic calculation](../sphere/FOCUSING.md). Put \(m=p-1,\ z=\sqrt{q_0}/(m x^m)\), \(R=\sqrt{x/z}\,Y(z)\). Then
\[
 Y''+\left[\frac{x^{2p}Q}{q_0}+\frac{1/4-1/(4m^2)}{z^2}\right]Y=0 .
\]
For \(m\ge1\) a z interval of length at least π already suffices under the same pointwise floor. On \([h,2h]\) this requires only
\[
 q_0\ge \left(\frac{m\pi}{1-2^{-m}}\right)^2 h^{2m}.
\]
At p=3 the constant is \(64\pi^2/9\) instead of 1024. This conclusion needs no static-start data. Even a pointwise floor can be replaced by a weighted test. For a positive solution and a real trial function with zero endpoint values,
\[
 \int(\phi'^2-Q\phi^2)dx=\int R^2[(\phi/R)']^2dx>0
\]
for nonzero \(\phi\). Thus a certified nonpositive quadratic form rules out positivity even when the flux changes sign.

The needed estimates are a comparison of the evolving point-split stress with the stationary one, control of other sources and geometric counterterms in the same normalization, and a quantitative relation of affine distance to the external clock throughout the test interval. The fixed-background result supplies none of these. To get a two-sided **first time**, also bound the initial logarithmic slope and both sides of Q. A sign-changing correction with too large an integrated effect or a moving end that deletes the interval defeats the argument.

**Independent spectral target.** For the family in [SCALING.md](SCALING.md), decide whether \(\sum_{\ell\ge1}a_\ell=o(b/\sqrt{\log b})\), or find its leading contribution. A proof must be uniform in b and angular momentum. A convergent series for every fixed b permits growth faster than the monopole. This is the missing test for identifying the limiting monopole profile with an all-mode flux law.
