# Which power, and what actually focuses?

## The two parameters

Use \(ds_2^2=-f\,du\,dv\) and a fixed ray \(u=u_0\) in the trapped region. In outgoing Eddington–Finkelstein coordinates the metric is \(-f\,du^2-2\,du\,dr\) on the quotient. Both Christoffel symbols with lower indices \(rr\) vanish. Thus \(V=r-a>0\) on the ray is remaining affine distance, in the chosen normalization, with future tangent \(-\partial_V\). For a double-null chart use \(V(v)=r(u_0,v)-a\). The metric coefficient involves the ratio \(f(r(u,v))/f(r(u_0,v))\), the derivative of the finite smooth flow \(r_u=-f/2\) in its initial radius. It has a finite nonzero limit, including at a simple zero.

Suppose \(f=cV^p(1+O(V)),\ c<0\), and \(T_{vv}|_u\to C\ne0\) in this normalization. Then
\[
 V_v=f/2,\qquad T_{VV}=4T_{vv}/f^2,\qquad
 \boxed{V^{2p}T_{VV}\longrightarrow 4C/c^2.}
\]
For \(p>1\), \(d(V^{1-p})/dv\to b=-(p-1)c/2>0\). Integration gives \(V\sim(bv)^{-1/(p-1)}\). For \(p=1\), integration of \(2/f\) gives \(V\sim D e^{-\kappa_- v}\), \(\kappa_-=|c|/2,\ D>0\). The exponential choice \(e^{-\kappa_- v}\) degenerates when \(\kappa_-=0\).

| order | affine \(T_{VV}\) | same component as a function of advanced time | signs of \(f\) across the root |
|---:|---|---|---|
| 1 | \(C/(\kappa_-^2 V^2)\) | \(C e^{2\kappa_- v}/(\kappa_-^2D^2)\) | opposite |
| 2 | \(4C/(c^2V^4)\) | \((4C/c^2)(bv)^4\) | equal |
| 3 | \(4C/(c^2V^6)\) | \((4C/c^2)(bv)^3\) | opposite |
| 4 | \(4C/(c^2V^8)\) | \((4C/c^2)(bv)^{8/3}\) | equal |

The power \(2p/(p-1)\) belongs to growth in **advanced time** of the affine component. It does not describe the covariant component after a change back to \(v\). The boost preserves sign. With metric \(-N^2 f\,du^2-2N\,du\,dr\) and smooth positive \(N\), take \(V=\int_a^r N\,dr\). Then \(V_v=N^2 f/2\) and the displayed result uses \(cN(a)^{2-p}\) in place of \(c\). Only odd \(p\) can directly separate a trapped region from a static regular point core.

The universal assertion is conditional. If \(T_{vv}\sim C_j V^j\), the affine exponent becomes \(j-2p\). For the massless 2D conformal incoming vacuum the leading affine geometric term is \(p(p-2)/(48\pi V^2)\). At a quadratic zero that term vanishes. For the four-dimensional Ward integral, exact cancellation \(I=2L\) with \(W=P'-\Theta'/2+(4P-\Theta)/r\sim w V^j\), \(j>-p-1\), gives \(T_{VV}\sim 2w V^{j+1-p}/[c(p+j+1)]\). These tests preclude inferring a nonzero fourth or eighth power just from a lapse jet. The two benchmark estimates supply a positive cubic coefficient in the specified stationary prescription.

The divergent quantity is the null contraction \(T(k,k)\) in a regular parallel frame along this ray. For \(N=1\) take \(k=-\partial_r|_u\) and the complementary null vector \(-\partial_u+(f/2)\partial_r\) in the outgoing chart. They have inner product \(-1\) and are parallel along \(k\). For another remaining affine parameter \(W=\alpha V,\ \alpha>0\), the limit of \(W^{2p}T_{WW}\) is \(\alpha^{2p-2}4C/c^2\). The sign and exponent are independent of this choice. The tables fix the scale by areal radius. This test alone gives no scalar polynomial curvature divergence.

## Raychaudhuri on an evolving ray

Let \(x>0\) be remaining affine distance in the evolving metric, \(k=-\partial_x\), and \(r^2\) the transported area density of a twist-free null pencil. In spherical symmetry \(r\) is the areal radius. With \(G_{ab}+\Lambda g_{ab}+H_{ab}=8\pi G(T^Q_{ab}+T^{\rm cl}_{ab})\), the exact null equation is
\[
 r''=-Q(x)r,\qquad
 Q=4\pi G(T^Q_{kk}+T^{\rm cl}_{kk})+(\sigma^2-H_{kk})/2.              \tag{R}
\]
Here \(\theta=2k(r)/r,\ \sigma^2\ge0\). This follows by cancellation of the expansion square. Shear vanishes in spherical symmetry. A leading \(C_6 x^{-6}\) in the quantum term alone gives the following result **if** the affine normalization and coefficient persist and the other terms are \(o(x^{-6})\) or provide a sufficient lower bound.

Suppose \(Q(x)\ge A x^{-6}\) with \(A>0\) on \([h,2h]\) and \(1024 h^4\le A\). Then \(Q\ge (4/h)^2\) throughout. If \(r>0\), put \(K=4/h\). Direct differentiation gives
\[
 \frac{d}{dx}\arctan\frac{r'}{Kr}
 = \frac{K(rr''-r'^2)}{K^2r^2+r'^2}\le -K.
\]
The angle cannot change by 4 inside an interval of length \(\pi\) in angle space. Thus no positive pencil covers that annulus. If initially positive and continued as a classical solution of (R) to its first zero, it focuses at **positive** remaining affine distance, before the proposed horizon. In spherical symmetry this is \(r=0\). A breakdown of the equation or of continuation first is a distinct possibility. The same proof for \(\liminf x^{2p}Q>0,\ p>1\) uses \(16\cdot 2^{2p}h^{2p-2}\le A\). For \(p=1\) there is a threshold. Constant \(x^2 Q=q\) has exponents \((1\pm\sqrt{1-4q})/2\), with oscillation in \(\log x\) only for \(q>1/4\).

For example if \(x^6 Q\to4\pi G C_6\), one may use \(A=2\pi G\,C_{6,\rm lower}\) from the [all-mode table](../../numerics/sphere/partial.csv) on sufficiently late annuli. This supplies an explicit comparison scale \((A/1024)^{1/4}\) in the specified units. It is not a prediction of the first focusing time. The proof uses no initial sign of \(r'\). Positive total \(Q\) excludes a positive local minimum in the focusing interval since \(r''<0\). It does not exclude dynamics which change the sign or remove the interval.

One can improve the sufficient constant in the written argument. With \(t=1/(2x^2)\), put \(r=x^{3/2}z(t)\). Then \(z_{tt}+(x^6Q+3x^4/4)z=0\). The transformed interval has length \(3/(8h^2)\), so the same angle test with frequency \(\sqrt A\) already works for \(A\ge(8\pi/3)^2h^4\). The Lean annulus statement retains the original sufficient constant.

**Limits of the implication.** The static metric has \(r=a+V\) and \(r''=0\) on the chosen ray. It already fails (R) with the uncompensated leading source. Also \(4\pi r^2(T_{uu}-T_{vv})>0\) is incompatible with a truly static diagonal metric sourced by that flux alone. The fixed-background tensor cannot itself be a conserved prescription on an arbitrarily changed spacetime. Even in the projected equation one could take \(H_{kk}=8\pi G T^Q_{kk}\) and no shear or classical source, giving \(r''=0\). This illustrates an algebraic missing bound, without claiming realization by a particular higher-curvature action. Neither a global singularity, an immediate disappearance of the core, a bounce nor the nonlinear fate of an evaporating black hole follows from fixed-background scattering.
