# Two separable families with a regular central neighborhood

Take \(G=c_{\rm light}=\hbar=1\), ADM mass \(M=4\), \(0<a<4\). The four tabulated values of the **length** \(a\) are \(1,2,14/5,18/5\). Reflection of \(\phi\) supplies negative spins. Write
\[
 A=r^2+a^2,\quad H=\sqrt A,\quad \Sigma=r^2+a^2\cos^2\theta,\quad
 \Delta=A F=A-2rm(r),\qquad \Omega=a/A.
\]
Use the off-shell Kerr metric
\[
 g=-\frac{\Delta}{\Sigma}(dt-a\sin^2\theta\,d\phi)^2+
 \frac{\Sigma}{\Delta}dr^2+\Sigma d\theta^2+
 \frac{\sin^2\theta}{\Sigma}(A\,d\phi-a\,dt)^2 .
\]
This choice keeps the minimal scalar separable. No arbitrary conformal multiplier is used.

## Explicit construction

Let \(e(z)=\exp(-1/z)\) for \(z>0\), zero elsewhere, and \(s(z)=e(z)/(e(z)+e(1-z))\). Put
\[
 P=(r-1)^3(r-4),\quad f_\beta(r)=\frac{P}{P+r^2(8r+\beta)},\quad \beta=4,8.
\]
Here and below values of rational functions in switched terms are needed only on the support of the switch. Define
\[
 \sigma=s(2a-1),\quad d=\sqrt{16-a^2},\quad r_K=4-d,\quad
 b=4+\sigma d,\quad L=\min(1,(b-r_K)/3).
\]
For \(r\ge b-L\) use the exterior continuation
\[
 F_E=(1-\sigma) f_\beta(r+4-b)+\sigma\frac{(r-b)(r-r_K)}{A}.
\]
Set \(\chi=s(2(r-b+L)/L)\), \(F_0=(1-\chi)B(r)+\chi F_E\), using only \(B\) below \(b-L\). The stretched inner profile is
\[
 B(r)= f_\beta\!\left(1+(r-1)\left[1-s(2r-4)+\frac{3s(2r-4)}{b-1}\right]\right).
                                                                    \tag{1}
\]
Put \(\rho=a/(8(1+a))\), \(F=1+s((r-\rho)/\rho)(F_0-1)\). Equivalently set \(m=A(1-F)/(2r)\) away from zero and set \(m=0\) on the central neighborhood. At \(a=0\) use \(F=f_\beta\) exactly. Smoothness in spacetime is asserted for each nonzero spin. The minimum used in \(L\) concerns variation of the parameter only.

The denominator of \(f_\beta\) is \(r^4+r^3+(15+\beta)r^2-13r+4>0\) on \(r\ge0\). The argument in (1) lies strictly between 1 and 4 for \(1<r<b\), first by convexity up to \(5/2\), then by the linear map. The two exterior terms are negative on the overlap below \(b\), positive above it. Consequently there are exactly two positive roots. The asymptotic expansion is \(F=1-8/r+O(r^{-2})\), giving angular momentum \(4a\). On the four examples \(\sigma=1\) and the metric is **exact Kerr throughout the exterior and on a two-sided event collar**. This permits importing the state on a common spacelike interior slice. At the two roots
\[
 \Delta=(1+a^2)c_\beta(r-1)^3+O((r-1)^4),\quad c_\beta=-3/(8+\beta),
 \quad \kappa_-=0,\quad
 \kappa_+=(1-\sigma)\frac{27}{32(32+\beta)}
        +\sigma\frac{b-r_K}{2A(b)}>0 .
\]
For the four examples \(\kappa_+=d/(8b)\). The core has \(m=0\) on \(0\le r\le\rho\). There the metric is Minkowski in oblate coordinates, with cylindrical radius \(\sqrt A\sin\theta\) and height \(r\cos\theta\). Fill the coordinate disk with the single ordinary Cartesian patch. Its ring has a flat open neighborhood, so the Kretschmann scalar there is **zero**. This avoids inferring smoothness from bounded invariants along selected paths. The axis has the usual regular \(2\pi\) period. The exterior has the usual stationary asymptotically flat end, and the trapped strip has decreasing \(r\) on future causal curves in the black-hole block. The term regular refers to metric regularity at the core and horizons. No maximal-extension completeness claim enters.

The oblate chart is used only away from its coordinate degeneracies. The solid ellipsoid bounded by the surface at any fixed radius strictly between 0 and \(\rho\) can be filled in Cartesian coordinates, with a flat overlap of positive thickness. In particular no second sheet is glued along the disk. In the outgoing chart the determinant away from the polar axes is \(-\Sigma^2\sin^2\theta\), even at a root. The axial vector extends smoothly and vanishes at each pole.

For \(0<a\le1/2\) one has \(F=f_\beta\) everywhere outside the shrinking central cutoff. Thus at every fixed positive radius the zero-spin metric and all radial jets recover IE4 or IE8 exactly in the limit. The limit need not be uniform in a central Cartesian neighborhood. Kerr itself tends to Schwarzschild and cannot also have this two-root IE limit. A Kerr exterior for *every* nonzero spin of fixed mass would already conflict with the requested limit at \(r=6\). The interpolation is a modeling choice. [Small spin](SMALL_SPIN.md) addresses the stronger assertion about the flux integral.

## Null direction and affine normalization

Let \(ds_*/dr=1/F\), \(u=t-s_*,\ v=t+s_*,\ \varphi=\phi-\int a\,dr/\Delta\). The outgoing metric has \(g_{rr}=0\) and \(g_{r\mu}dx^\mu=-du+a\sin^2\theta\,d\varphi\), independent of \(r\). The remaining coefficients are smooth at each root, with the Kerr coordinate poles canceled. Hence \(\Gamma^\mu_{rr}=0\). On fixed \((u,\theta,\varphi)\) take remaining affine distance \(V=r-1\) and future tangent \(k=-\partial_r\). In the trapped strip the null derivative appropriate to the incoming flux is
\[
 D=\tfrac12(\partial_{s_*}+\partial_t+\Omega(r)\partial_\phi)
  =\tfrac F2\,\partial_r|_{u,\theta,\varphi},\qquad
 T(k,k)=\frac{4A^2}{\Delta^2}T(D,D).
\]
This is a null frame contraction along a geodesic. A parallel frame containing \(k\) exists along each ray. It does not specify a timelike observer's energy density. The principal congruence generally twists. The surfaces \(u=\mathrm{const}\) need not be null. Using the fixed rotation rate \(\Omega_-\) in place of \(\Omega(r)\) in the exact identity drops an angular term, a particularly dangerous operation at a cubic root.

For \(\Delta\sim d_p V^p,\ T(D,D)\to C\ne0\) one obtains \(V^{2p}T(k,k)\to4A_-^2 C/d_p^2\). For (1) the multiplier is \(64\) or \(1024/9\). The new affine coordinate \(W=\alpha V\), \(\alpha>0\), multiplies the coefficient by \(\alpha^{2p-2}\), since \(T_{WW}=\alpha^{-2}T_{VV}\). A smooth coordinate with the same first derivative has the same leading finite-order transformation. Only an affine reparameterization remains affine. No coordinate exponential at zero surface gravity is used.
