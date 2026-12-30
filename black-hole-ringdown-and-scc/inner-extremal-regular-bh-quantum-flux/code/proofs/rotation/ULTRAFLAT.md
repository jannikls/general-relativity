# An infinitely flat horizon

Use a spherical metric \(-f\,dt^2+dr^2/f+r^2d\Omega^2\), with \(x=r-r_->0\) on the trapped side. Thus the sign on this side is negative. Write \(f\sim-b\exp(-g/x^k)\), \(b,g,k>0\). The static-side sign may be reversed smoothly through the flat zero. An unsigned positive function on both sides does not separate a static core from a trapped interval.

## Exact map and sharp condition

For fixed \(u=t-\int dr/f\), \(g_{ur}=-1,\ g_{rr}=0\). The remaining affine distance with \(dr/dV=1\) is **exactly \(V=x\)**. Ingoing time \(v=t+\int dr/f\) obeys \(dv/dV=2/f\). For the exact profile the inverse map and affine flux are
\[
 v(V)-v(V_0)=\frac{2}{b}\int_V^{V_0} e^{g/t^k}\,dt,\qquad
 T_{VV}(V)=\frac{4}{b^2} e^{2g/V^k}T_{vv}(V)|_u .                 \tag{10}
\]
The strictly monotone integral defines \(V(v)\) uniquely. For a profile given only asymptotically the exact integrand is \(-2/f\), and the exact flux factor is \(4/f^2\). The leading late-time map follows by differentiating the equivalent integral endpoint expression or by squeezing between constant multiples of the exact profile.
\[
 v\sim\frac{2V^{k+1}}{b g k}e^{g/V^k},\quad
 V\sim(g/\log v)^{1/k},\quad
 T_{VV}\sim C k^2g^{-2/k}v^2(\log v)^{2+2/k}
\]
in the last relation assuming \(T_{vv}\to C\ne0\). Units inside the logarithm are fixed by any single positive reference time. In affine distance \(V^n |T_{VV}|\to\infty\) for **every** fixed \(n\), since \(u^{n/k}e^{-2u}\to0\) with \(u=g/V^k\). The same statement holds for every isolated smooth infinite-order zero with nonzero limiting flux, by Taylor's theorem. For \(W=\alpha V\) the exact exponential becomes \(e^{2g\alpha^k/W^k}\) and the component gains \(\alpha^{-2}\). For nonlinear regular coordinates the rate class persists, while subleading changes inside the exponent can matter.

A bounded affine component is equivalent to \(T_{vv}=O(f^2)\). A finite limit requires convergence of the quotient. A flat *metric* alone cannot decide the stress. The assignment \(T_{vv}=f^2/4\) gives 1 and disproves a purely Jacobian-based inference. This is a tensor-component control, with no assertion that a particular Unruh covariance realizes it.

## A four-dimensional example with a positive coefficient

Keep the IE4 or IE8 exterior and the entire event neighborhood. With \(r_-=1\) take the profile \(-b\,{\rm sgn}(x)e^{-g/|x|^k}\) near zero, with value zero at zero. To be precise, on the trapped side keep it through \(x=1\), then interpolate convexly to \(f_\beta\) with \(s(2(x-1))\) from [GEOMETRY](GEOMETRY.md). On the core side interpolate to \(+1\) with \(s(4(-x-1/4))\). There is a flat central neighborhood and exactly two positive roots. Use the complete matched spherical scalar prescription. The exterior and event continuation are identical to the spherical benchmark, so the state on a common finite interior slice is the same. Alternatively use [SMALL_SPIN](SMALL_SPIN.md) at \(a=0\). The refined [monopole estimate](BANDS.md) uses only the unchanged exterior and the ratio of endpoint radii in the interior. Consequently the limiting flux satisfies
\[
 C_{\rm flat,4}>3.6071\,10^{-12},\qquad C_{\rm flat,8}>3.2344\,10^{-12}.
\]

These floors are for \(C=\lim T_{vv}|_u\). The leading affine coefficient has the additional factor \(4/b^2\), with \(b\) here the flat-profile amplitude. For prior infinitely degenerate geometry and classical perturbations see [Agrawal et al., §3.4, Eq. (3.19)](https://arxiv.org/pdf/2604.15260#page=18). Here the sign changes across the flat zero, and the quantum state is specified at a distinct simple outer horizon.
It remains to justify the uniform comparison for the new inner end. Here are the changes to [LOCAL](LOCAL.md).

For \(\ell\ge1,\ n=\sqrt{\ell(\ell+1)+\omega^2}\), put \(h=b e^{-g/x^k}\). Now
\[
 K^2/n^2=P^2=(\omega/n)^2+h\,[\ell(\ell+1)+rf']/ (r^2 n^2)
      \asymp(\omega/n)^2+h.
\]
At sufficiently small \(x\), all fixed \(i\)-th derivatives of \(P\) are bounded by \(C_iP x^{-i(k+1)}\), since the same relative estimates hold for \(h\) and its differentiated factors times powers of \(x^{-1}\). The phase cost is \(\epsilon/n=h/(nPx^{k+1})\). The counterpart of (8) is
\[
 \int \epsilon^2 P\,dx/h\ \le C\int_0^{x_*}\sqrt h\,x^{-2k-2}dx<\infty.
\]
Thus (9) holds to arbitrary fixed order. The high monopole has \(P\asymp1\) in its own frequency scale, and at low frequency the factored bound is unchanged. For the scaled collar \(dr/d\eta=-h/\lambda_0\), \(\lambda_0=\sqrt{h(x_0)}/r_0\). As long as \(x\ge x_0/2\) and \(1/2\le h/h(x_0)\le2\), the logarithmic derivative of this ratio is \(O(\sqrt{h(x_0)}\,x_0^{-k-1})=o(1)\). A first-exit argument gives both bounds on every fixed scaled interval for small enough \(x_0\). Repeated differentiation gives all fixed uniform jet bounds by the same small factor. The fixed switch and the finite-radius subtraction now apply unchanged. This establishes the positive limit in this prescription for any **fixed** \(b,g,k>0\). An arbitrary asymptotic equivalent can have different derivative bounds and is covered only by the conditional map unless separately checked.
