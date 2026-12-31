# Which negative modes are counted?

The unrotated Euclidean Einstein action has infinitely many conformal descent directions. For compactly supported \(g\mapsto e^{2u}g\), integration by parts gives a contribution \(-6\int e^{2u}|\nabla u|^2/(16\pi G)\). Arbitrarily high frequencies in disjoint small balls away from a wall dominate the algebraic terms. This is a reason to specify constraints and integration cycles. It does not count physical instabilities. Below, “index” always refers to the displayed quadratic form and domain. No zeta determinant or ghost measure for the full replica problem is assumed.

## A wall calculation with all angular harmonics

Consider the direct double of [JUNCTIONS.md](JUNCTIONS.md). Hold the two exterior solutions fixed and cut each along the same deformed graph. The intrinsic metrics and tangential magnetic forms match, and the glued form remains closed. For nonuniform cuts co-closure is not required off shell. Let u be proper normal speed pointing to larger r. Put \(\alpha=z/b\), \(y=q^2/b^2\), \(P=q^2/r^4\), and denote the second fundamental form by K and its trace by H. Up to constants independent of the graph, multiply the constrained action by \(4\pi G\) to get
\[
  \int_{\rm wall} H -2\alpha\,\mathrm{Vol}_3(\mathrm{wall})
    + \int_{\rm one\ exterior}P .
\]
Here \(\alpha\) is the **background** value fixed by the multiplier. For an outward normal variation \(\delta\sqrt h=Hu\sqrt h\), \(\delta H=-\Delta u-(|K|^2+{\rm Ric}_{nn})u\). The first derivative is the integral of u times
\[
 E=H^2-|K|^2-{\rm Ric}_{nn}-P-2\alpha H.
\]
At the round cut \(K=\alpha\mathbf1\), \({\rm Ric}_{nn}=-P\), and E vanishes. The first variation of \({\rm Ric}_{nn}+P\) also vanishes, since n is a radial Ricci eigenvector and the equality holds along the radial family. Thus \(\delta E=2\alpha\delta H\). On the mean-zero tangent space to fixed three-volume, the **second derivative** is
\[
 {\alpha\over 2\pi G}\int u\left(-\Delta_{S^1_{\beta z}\times S^2_b}
                   +{2y-1\over b^2}\right)u .
\]
The volume constraint is regular since \(H=3\alpha>0\), so every such velocity extends to a constant-volume path by a second-order uniform displacement. Identify each moving exterior with its background copy by a collar map equal to the identity far away. The two outward displacements point in opposite directions in a common signed normal coordinate. This construction varies the marked metric and preserves induced matching.

There is an intrinsic check against pure gauge. The induced perturbation is \(2\alpha u h\). In proper circle coordinate t the background intrinsic Ricci tensor has zero t row, so every tangential Lie derivative has zero tt component. The conformal variation in three dimensions gives
\[
 \delta {\rm Ric}^{h}_{tt}=-\alpha(\partial_t^2+\Delta_h)u.
\]
This operator has only constants in its kernel. Thus a nonzero mean-zero graph speed cannot arise from a reparametrization or a diffeomorphism preserving the marked wall. The background time and rotation Killing fields have zero normal speed. This test is specific to this space of matched graphs. The induced trace does not prescribe a rotation of the bulk conformal factor.

In units \(\alpha/(2\pi G b^2)\) with the induced \(L^2\) norm, all eigenvalues for these deformations are
\[
 a_{j\ell}=\ell(\ell+1)+2y-1+{12\pi^2 b^2 j^2\over \beta^2(1-y)},\qquad
 j,\ell\ge0,\quad (j,\ell)\ne(0,0).
\]
Multiplicity is \((2-\delta_{j0})(2\ell+1)\). Every angular mode with \(\ell\ge1\) has gap at least 1. For \(y\ge1/2\) the index is zero. Otherwise set
\[
 J={\beta\sqrt{(1-y)(1-2y)}\over 2\pi\sqrt3\,b}.
\]
The index is \(2\max(0,\lceil J\rceil-1)\), with two zero modes at a positive integer J. For a spherical radius perturbation \(\eta=zu\) use the \(1/\sqrt{2}\) Fourier convention of (4.49). Half the second derivative for one nonzero pair is \(\beta a_{j0}|\eta_j|^2/(Gb)\). The nonconstant spherical result agrees with [2611.33415, (4.50)–(4.54)](https://arxiv.org/pdf/2611.33415). Uniform displacement at fixed exterior mass is excluded. The constant mass-adjusted radial variation at fixed volume has positive Hessian as derived separately. For \(q=0,\beta=4\pi R,x=b/R\), absence of negative directions requires \(x\ge2/\sqrt3\). Equal mass gives \(a_{10}=11/16\). A negative direction here demonstrates descent of a restricted real functional. Positivity on graphs does not settle the coupled bulk operator, and a negative direction need not lie on a particular complex integration cycle.

The count uses real functions on the cover. Restricting the graph itself to be invariant under the exchange in [EXCHANGE.md](EXCHANGE.md) imposes evenness in circle time. Only the cosine survives from each nonconstant Fourier pair. At the formal equal-weight radius this leaves two negative directions, with the same threshold. At threshold the full first pair is marginal. Positivity on that pair would require a strict radius inequality.

## Schwarzschild radial control with an infinite-end certificate

Take as analytic input the gauge-invariant reduction of [Kol](https://arxiv.org/abs/hep-th/0608001) in the form of [Asnin et al., (2.2)](https://arxiv.org/pdf/0706.1555). In horizon units let \(r\ge1\), \(p=r(r-1),D=4r-3\), weight \(r^2 dr\). The equation for a negative eigenvalue is
\[
 -(pY')'-6Y/D^2=-k r^2 Y,\qquad
 \lambda_{\rm GPY}=-k/R^2 .
\]
Use the regular bolt solution \(Y(1)=1,\ Y'(1)=k-6\). The logarithmic solution has infinite form energy. At infinity require normalizability. Use the regular finite-energy realization, with smooth compactly supported test functions permitted to be nonzero at the bolt. The threshold of essential spectrum is zero. For example, on any exterior tail the potential relative to the weight tends to zero, the kinetic form is nonnegative, and interior truncations have compact resolvent (near the bolt use the radial disk coordinate \(\sqrt{r-1}\)). Weyl sequences far out give the free threshold. Only the absence of essential spectrum below zero is needed.

At k zero the bolt solution is \(Y_0=(3-2r)/D\), with **one** zero. For a solution at general k set \(w=pY'/Y\). Direct differentiation gives
\[
 p u'^2+(kr^2-6/D^2)u^2=p(u'-wu/p)^2+(wu^2)' .
\]
At k zero use this identity on both sides of \(r=3/2\) for tests vanishing there. The simple pole in w leaves no boundary term for such smooth tests. The term at 1 vanishes by regularity. Thus a codimension-one subspace is nonnegative, giving index at most one by the variational principle and form density.

[The Arb code](cpp/gpy.cpp) proves the following endpoint signs, evaluating the regular solution at 40.

| k | Y | Y' |
|---|---|---|
| 0.767657050092100429344004376 | negative | negative |
| 0.767657050092100429344004379 | positive | positive |

At the lower k there is a first zero before 40. Cutting the solution off at that zero gives a nonzero test of zero shifted energy. The shifted form must have negative infimum since a zero minimizer would satisfy the weak equation across the cut, impossible by its nonzero normal derivative. At the higher k there cannot be two zeros. Two nodal pieces ending at the second zero would give two independent negative directions for the **unshifted** form. No interior zero can be double. Positivity at 40 thus implies positivity up to 40. Beyond 40 the right side of \((pY')'=(kr^2-6/D^2)Y\) is positive while Y is positive. Y stays positive and growing. The square identity gives nonnegative shifted form everywhere, with no normalizable zero mode. These two signs prove a unique negative eigenvalue of this master problem and an infinite-domain bracket. In particular
\[
 -0.19191426252302510733600109475
 < (GM)^2\lambda_{\rm GPY}
 < -0.19191426252302510733600109400 .
\]
The output CSV is rounded outward again. This check is independent of the saddle-point curvature of a conical free energy. It relies on the cited physical reduction. It does not reprove separation of the full tensor and ghost problems.

### Enclosing the shooting calculation

Use \(r=c+hX\), \(Y=\sum a_n X^n\), \(P=pD^2, T=h(2r-1)D^2, U=h^2(6-kr^2D^2)\). For \(P Y_{XX}+T Y_X+U Y=0\) take \(e=1\) at the bolt (\(P_0=0,P_1=T_0\)), 0 elsewhere. At \(n\ge2-e\) solve for \(a_n\) with divisor \(n(n-1+e)P_e\) and numerator the negative sum of
\[
 [m(m-1)P_{j+e}+mT_{j+e-1}+U_{j+e-2}]a_m,
 \quad m=n-j,\quad 1\le j\le\min(n,6-e)
\]
using zero for absent coefficients. At each step with \(N=180\) check
\[
 \sum_{j=1}^{6-e}2^j\left(|P_{j+e}|+|T_{j+e-1}|/N+|U_{j+e-2}|/N^2\right)<P_e.
\]
For \(n>N\) these dominate all recurrence multipliers after removing \(P_e\). With \(B_0=\max_{0\le j<6}|a_{N-j}|2^{-j}\) induction gives \(|a_{N+i}|\le B_0 2^{-i}\) for \(i>0\). Add errors \(B_0,(N+2)B_0\) to value and X derivative at 1 before rescaling by h. Arb carries the initial data balls forward. Steps are exact powers of two except possible exact endpoint clipping. A development run with repeated fractional mesh growth was rejected when a coordinate lost exactness. The corrected mesh ends exactly at 40. A secant guess selects the decimal endpoints only. No root-solver convergence assumption enters the inequalities.

## Three-form perturbations

For the round solution adopt the fixed-charge reduction of [Marolf–Missoni, (3.19)–(3.22)](https://arxiv.org/pdf/2505.21118) with imaginary momentum contour and both parities at the neck. For scalar harmonic index \(j\ge3\), let \(L=j^2-1,D=L-3,u=b^4/a^4\). In conformal coordinate the quadratic form, up to a common positive normalization, is
\[
 \int (K |v'|^2 + B_s |v|^2)d\eta,\quad
 K={a^2 D\over L(3h^2+2a^4D)},\quad
 B_s={a^2D(2a^4D-h^2)\over(3h^2+2a^4D)^2}.
\]
Since \(h^2=6b^4\), \(2D-6u\ge4\) across the entire neck. In \(L^2(K\,d\eta)\), \(B_s/K=L(D-3u)/(D+9u)\ge L/7\). The fixed-flux homogeneous variable is constant with zero allowed change, and the dipole is bulk gauge with the boundary prescription of that reduction. Thus the propagating scalar index is zero including even modes. This addresses the sign dispute only for that action and contour. The dipole boundary term has the stable sign on the imaginary momentum contour of that reference. A larger space allowing cut-and-glue deformations can have additional global data invisible to linear bulk variables. See [Hallsten et al., §§4–5](https://arxiv.org/pdf/2611.23392), especially (5.1) and the cubic action dependence. This calculation provides no justification for dropping boundary terms in other variables. The tensor block with volume-preserving spatial metric \(a^2\exp(t)\) for transverse traceless t is also nonnegative. The trace of the extrinsic curvature and the tangential flux norm are unchanged, the ADM shear gives \(a^2|t'|^2/4\), and the negative spatial scalar integral gives \(a^2(|\nabla t|^2+2|t|^2)/4\) at quadratic order on the unit three-sphere (the linearized mixed Ricci on TT tensors is \((-\nabla^2+2)t/2\)). Gauge, measure and contour choices remain relevant to any determinant.

For the thermal solution an exactly decoupled sector consists of static circle-radius perturbations in \(e^{2U}d\tau^2+e^{-2U}\gamma_3\), with fixed \(H=d\tau\wedge h\omega_2\). The volume and inverse-metric factors cancel all U dependence of the flux action. Up to a divergence cancelled by the GHY term, the Einstein integrand is \(\sqrt\gamma(-R_3+2|\nabla U|^2)\). At \(U=0\) this scalar has no bilinear mixing with changes of \(\gamma\). In harmonic \(\ell\) conjugation by r gives
\[
 -\partial_x^2+{b^2\over (x^2+b^2)^2}+{\ell(\ell+1)\over x^2+b^2}.
\]
The spectrum as a set is \([0,\infty)\) by positivity and translated free Weyl sequences, with no normalizable zero eigenfunction. This is a sector test only. In particular the round solution's scalar result cannot be imported into the thermal time-dependent problem.
