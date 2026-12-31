# Finite-entropy theorem

**Threshold in the hole's own entropy:** \(S_{\min}=10^{26}\) nats. The separate symbol \(S_{\rm Sch}=S/f\) denotes the entropy at the same mass for Schwarzschild. Under the channel, full soft-only demand and **sharp-band** map of §6,
\[
 \boxed{\quad \log(T_{\rm obs}/T_{\rm evap})\ \ge\
          fS^2/3.492^3\ >\ 0.02348428\,f S^2 .\quad}
\]
Here \(f=1\) for Schwarzschild and \(f=(1+\sqrt{1-\chi^2})/2\) for Kerr. The proof uses a quantitative comparison with clamped squares. It does not import the old finite threshold by changing its denominator.

## 1. Spherical convention

Assume a vacuum input displaced by the leading field controlled by orthogonal hard labels, traced out after the interaction. Each real angular harmonic has one common radial profile, proportional to \(\omega^{-1/2}\) on a nonzero frequency band. Use natural units. The identification with evaporation is an assumption. No uniform estimate of subleading radiation is used.

Set \(N^3=S_{\rm Sch} L\), where \(L\) is the effective logarithmic band. Use a round sphere of radius \(R=\sqrt{N/(4\pi)}\) and area \(N\). Each flux word is a positive measure \(\nu\) of mass at most \(N\). Allowing an arbitrary dipole enlarges the class. Subtracting a common background changes no entropy. For real tests of degrees \(\ell\ge2\) use the norm and pairing
\[
 \|h\|_*^2=\int\big[(\Delta h)^2-2R^{-2}|\nabla h|^2\big]\,dA,\qquad
 4\int h\,d\nu .
\]
On a harmonic \(Y_{\ell m}\) normalized in unit solid angle, this gives amplitude \(4R\nu(Y_{\ell m})/\sqrt{W_\ell}\), where \(W_\ell=(\ell-1)\ell(\ell+1)(\ell+2)\). Squaring and writing \(\nu=N p\) gives \(4N^3|p(Y_{\ell m})|^2/(\pi W_\ell)\), the stipulated occupation \(16GM^2L|p(Y_{\ell m})|^2/W_\ell\) for \(S_{\rm Sch}=4\pi GM^2\). The conditional states are coherent. The per-word mass cap is used for low harmonics.

Take \(N\ge N_*=25\cdot10^{24}\), so \(R>1.4\cdot10^{12}\). Write \(J=14\cdot10^9\). The split is at fixed **degree** \(J\), independent of \(N\).

## 2. Low harmonics

For \(2\le\ell<J\), the addition theorem and the mass bound imply squared amplitude at most
\(16R^2 N^2(2\ell+1)/(4\pi W_\ell)\le N^3\).
A mode of mean number \(n\) has entropy at most \(1+\log(1+n)\). Subadditivity gives
\[
 H_{\rm low}/N\le J^2(2+3\log N)/N\le0.001391152<0.0014 ,
\]
using decrease for \(N\ge N_*\). There are fewer than \(J^2\) such real modes. Keeping this cutoff fixed prevents a growing \(\log N\) loss in the ratio.

## 3. Quantitative atlas

Divide the sphere into six closed faces by the dominant signed Cartesian coordinate, assigning ties arbitrarily for area counting. Each boundary consists of four great-circle arcs of length \(R\arccos(1/3)<1.24R\). On each face use stereographic coordinates from the opposite pole, normalized at the face center. The metric is \(\Omega^2 dx^2\) with \(\Omega=(1+|x|^2/(4R^2))^{-1}\). Thus \(\Omega\le1,\ |\partial_x\Omega|,|\partial_x\log\Omega|\le1/(2R)\), where the derivative denotes the Euclidean gradient norm.

In each chart take all grid squares of side \(d=0.00032 R\) meeting the face. Enlarge each by margin \(w=0.00030d\) on each side to side \(D=d+2w\). Let \(M_i\) be the supremum of \(\Omega\) over that enlarged square. There \(\Omega\ge0.77\), since on the face it is at least \((1+1/\sqrt3)/2\) and the additional coordinate distance is at most \(\sqrt2 D\).

For \(\delta=\sqrt2 d/R\), each original square extends outside its face by spherical distance at most \(\delta R\), by the straight segment in the chart. The excess is contained in the union of edge tubes. On the unit sphere an edge tube is bounded by the two-sided normal strip of area at most \(2(1.24)\delta\) and two endpoint disks of total area at most \(2\pi\delta^2\), by considering a nearest edge point. Count 24 such tubes, even with repetitions. Original squares in one chart have disjoint interiors. The log gradient controls the ratio of \(M_i^2\) to \(\Omega^2\) at every original point. Consequently
\[
 \mathcal A=\sum_i M_i^2D^2/N
 \le\left(1+\frac{24[2(1.24)\delta+2\pi\delta^2]}{4\pi}\right)
 (D/d)^2 e^{\sqrt2 D/R}
 <1.004 .
\]
This covers all polar and edge regions.

## 4. Smooth localization

Let \(\beta_i\) equal one on its original square and taper by a product of one-dimensional factors \(1-3s^2+2s^3\), where \(s\) is distance outside the original interval divided by \(w\), clamped to \([0,1]\). Extend by zero. The first derivatives match on all seams, so the piecewise second derivatives are the weak ones. Put \(\chi_i=\beta_i/|\beta|\), where \(|\beta|\) is the pointwise Euclidean norm of the vector. Everywhere \(|\beta|\ge1,\ \sum_i\chi_i^2=1\). There are at most four supports per chart at a point.

In two dimensions \(\Delta_g=\Omega^{-2}\Delta_x\). The first and second scalar taper derivatives are bounded by \(1.5/w,6/w^2\). Differentiating the normalization gives
\[
 \sum|\nabla\chi_i|^2\le \sum|\nabla\beta_i|^2 \le
 \frac{24\cdot 2\cdot1.5^2}{0.77^2 w^2}<183/w^2,\qquad
 |\Delta_g\chi|_{\ell^2}<650/w^2.
\]
Indeed the latter is bounded by \(|\Delta_g\beta|/|\beta|+3|\nabla\beta|^2/|\beta|^2\), using the orthogonal projection onto \(\chi^\perp\), and \(|\Delta_g\beta|\le\sqrt{24}\,12/(0.77^2w^2)\). Both the cutoff and its normal derivative vanish on the enlarged square boundary.

For \(h\) supported in degrees \(\ell\ge J\), let \(k_0=J/R\). Then \(\|h\|_2\le k_0^{-2}\|\Delta h\|_2,\ \|\nabla h\|_2\le k_0^{-1}\|\Delta h\|_2\). In the sum of squared Laplacians of \(\chi_i h\), the leading cross term with \(2\nabla\chi_i\cdot\nabla h\) vanishes. The other leading cross term uses \(\sum\chi_i\Delta\chi_i=-\sum|\nabla\chi_i|^2\). With \(z=k_0w=1344\), the triangle inequality for the remaining sum of squares yields
\[
 \sum_i\|\Delta_g(\chi_i h)\|_2^2\le
 \frac{1+366/z^2+(2\sqrt{183}/z+650/z^2)^2}{1-2/J^2}\|h\|_*^2
 <1.0007\|h\|_*^2 .
\]
The bound extends by density from finite harmonic sums.

## 5. Returning to the plane

Put \(P=\sqrt{1.0007}\). Map the high tests to the direct sum of flat clamped tests \(\chi_i h/(P M_i)\) in their chart coordinates. This is a contraction because \(\int|\Delta_x g|^2dx=\int\Omega^2|\Delta_g g|^2dA\). The corresponding input measures are the coordinate pushforwards of \(P M_i\chi_i\nu\). The adjoint reconstructs the high amplitudes by \(\sum\chi_i^2=1\). The positivity of these measures is essential.

Rotate the atlas once for the ensemble. If \(m_i=\mathbb E\int\chi_i\,d\nu\), the rotation average of \(\sum m_i\) is at most \(\int\sum\chi_i\,dA\). By Cauchy–Schwarz this is at most \(\sqrt{N\sum_i\operatorname{area}(\operatorname{supp}\chi_i)}\le N\sqrt{\mathcal A}\). Choose such a rotation. The direct sum input need not have independent cell words. Apply subadditivity, the all-budget square theorem with \(B_i=4DPM_i m_i\), and Hölder to obtain
\[
 H_{\rm high}\le U\sum_i(DPM_i m_i)^{2/3}
 \le U P^{2/3}(\mathcal A N)^{1/3}(N\sqrt{\mathcal A})^{2/3},
 \qquad U=3.479151 .
\]
Thus \(H_{\rm high}/N<3.48924\). Including the low part gives \(H_{\rm soft}/N<3.49064<3.492\). The slightly looser last number is the clock denominator. The scalar checks are in [scalars.py](../code/scalars.py).

## 6. Demand, inversion and scope

Require that the entropy of the specified soft marginal itself be at least \(S\) nats. This is necessary if that system alone purifies a hard state of entropy \(S\) in a pure bipartite state. A bound on accessible information of a detector alone would not justify this step.

If \(0<N<N_*\), the signals of the same normalized words are obtained by attenuating those at \(N_*\) by amplitude ratio \((N/N_*)^{3/2}\). Data processing bounds their entropy by \(3.492N_*<10^{26}\). This excludes all smaller \(N\) when the channel must supply \(S\ge10^{26}\) nats. The vacuum case is immediate. Otherwise \(S\le3.492N\), so \(fN^3=SL\) gives \(L\ge fS^2/3.492^3\). For \(L=\log(\omega_{\max}/\omega_{\min})\), one sufficient pair of assumptions is \(\omega_{\max}T_{\rm evap}\le1\) and \(\omega_{\min}T_{\rm obs}\ge1\). The sharp-band clock requires \(L\le\log(T_{\rm obs}/T_{\rm evap})\).

For a common nonnegative normalized rectangular news pulse of duration \(T_{\rm evap}\) inside the observation window, the assumed finite-news comparison has allowance \(2\int_0^1(1-s)(-\log s)\,ds=3/2\). Its operational conclusion bounds a restricted Holevo quantity. Applying the clock requires the demand on that quantity or on the pure-signal simulator entropy. With the assumed effective bound \(L\le\log(T_{\rm obs}/T_{\rm evap})+3/2\) the exact reciprocal-cube log bound loses \(3/2\). Even then the rounded coefficient \(0.02348428\) holds since \((3.492^{-3}-0.02348428)f S^2>3/2\) on the stated range. Other profiles require their own allowance. In fixed-mass units the Kerr factor is \(f^3\) multiplying \(S_{\rm Sch}^2\). These are necessary conditions for the stipulated soft-only demand, without a claim about a physical decoding protocol.
