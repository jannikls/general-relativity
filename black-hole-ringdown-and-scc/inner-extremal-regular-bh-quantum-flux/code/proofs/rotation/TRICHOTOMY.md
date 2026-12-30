# What a stationary interior can and cannot evade

## Theorem 1. Three possible rates on a contracting ray

Suppose a fixed four-dimensional stationary block has a regular affine ray of remaining distance \(x\downarrow0\), with null derivative \(D=F(x)\partial_x/2\), where \(F\) is smooth up to zero, \(F(0)=0\), and \(F\) has no further zeros on a one-sided neighborhood. Assume \(T(D,D)\to C\ne0\) in the stated state. These hypotheses hold geometrically for [the outgoing principal ray](GEOMETRY.md) with \(F=\Delta/A\). They also apply to a spherical metric with radial lapse \(N>0\), \(ds^2=-N^2 f\,du^2-2N\,du\,dr+r^2d\Omega^2\), taking \(x=\int_{r_-}^r N(s)ds\) and \(F=N^2 f\). For the time columns use a parameter \(v\) along the ray with \(dx/dv=F/2\), increasing toward a trapped end where \(F<0\). The displayed component always uses the affine basis, even when evaluated as a function of \(v\). Exactly one row applies.

| First nonzero jet of \(F\) in \(x\) | Affine component \(T_{xx}\) | Consequence |
|---|---|---|
| First, \(F'(0)=-2\kappa_-\ne0\) | \(\sim C/(\kappa_-^2 x^2)\) | In advanced time the same component grows exponentially in magnitude. |
| Finite \(p\ge2,\ c_p=F^{(p)}(0)/p!\ne0\) | \(\sim 4C/(c_p^2 x^{2p})\) | At a trapped end \(x\sim[-(p-1)c_p v/2]^{-1/(p-1)}\). |
| None, all jets zero | \(4(C+o(1))/F^2\) | \(x^n|T_{xx}|\to\infty\) for every fixed \(n\). |

**Proof.** Taylor expansion at the least nonzero order gives the first two alternatives, and Taylor remainders at every order give the last. If \(F/x^p\to c_p\ne0\), then \(F/x^j\to0\) for \(j<p\) and \(|F/x^j|\to\infty\) for \(j>p\). The exact contraction is \(T_{xx}=4T(D,D)/F^2\). For the second row differentiate \(x^{1-p}\) using \(x_v=F/2\), then integrate. At a simple root integrate \(2/F\) after removing its simple pole. For the third row use \(F=o(x^j)\) with \(2j\ge n\). The component is unbounded in a smooth parallel null frame in all three cases. This excludes a smooth stationary solution of a semiclassical equation in which the geometric side and all compensating stress terms stay bounded in that frame. No scalar curvature divergence is inferred from this contraction alone.

The classification is exhaustive for the stated smooth **isolated horizon** hypotheses. An even-order zero cannot on its own separate a trapped strip and a static point core. An infinite-order zero can change sign. The result requires no analytic continuation through the inner surface. For \(C=0\) the exact criterion is boundedness of \(T(D,D)/F^2\), so neither boundedness nor blowup follows from that zero. For example \(T(D,D)=F^2\) and \(T(D,D)=|F|\) have the same zero limit and different affine behavior. These kinematic controls make no claim of realization by a quantum state.

## Theorem 2. A two-branch obstruction independent of the order

Assume a symmetric conserved stationary axisymmetric tensor in an off-shell Kerr block with the two regular principal charts and finite nonzero integrated Killing-energy current through a constant-radius sphere. Suppose the tensor is uniformly bounded in regular charts approaching **both** inner branches, including the angular directions. These conditions are incompatible.

Indeed \(\nabla_\mu(T^\mu{}_\nu t^\nu)=0\) for the stationary Killing field \(t=\partial_t\). Thus \(\int\Sigma T^r{}_t\,d\Omega\) is constant by angular integration and regularity on the axis. In the two charts the radial vectors at fixed retarded or advanced coordinates are
\[
 R_{\rm out/in}=\partial_r|_{\rm BL}\ \pm\ \frac{A}{\Delta}
              (\partial_t+\Omega\partial_\phi).
\]
Their sum is twice the Boyer–Lindquist radial vector. By stationarity and axisymmetry the two bounded contractions can be evaluated at the same \(r,\theta\), even though the chart coordinates along the two approaches differ by large translations. Therefore
\[
 \Sigma T^r{}_t=\frac{\Delta}{2}
        [T(R_{\rm out},t)+T(R_{\rm in},t)]=O(\Delta)
\]
uniformly. Angular integration contradicts nonzero current. The same proof works with the axial Killing field, or for spherical \(a=0\). A stationary source equation with other bounded terms has the same obstruction.

For the specified asymptotically flat Unruh data the outgoing luminosity integrand at infinity is proportional to \(\omega B_T\) with \(B_T\) of [SPECTRUM](SPECTRUM.md). This follows by the transmitted occupation or by subtracting the two radial currents. The signed transmission and Bose denominator change sign together. The non-superradiant monopole transmits strictly on a nonempty interval by nonzero Wronskian, giving positive luminosity if finite. Using the theorem across the outer horizon also requires a conserved regular matching there. The obstruction is to **simultaneous** branch regularity. It gives no choice of branch, pointwise sign, or rate. It does not impose a nonzero current in a different state.

The spherical luminosity obstruction already appears in [McMaken, Eq. (67) and following discussion](https://arxiv.org/pdf/2303.03562#page=13). The argument here uses the angular integral and both regular principal charts in the rotating case.
