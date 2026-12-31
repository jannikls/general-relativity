# Four derivatives and the sign question

Set \(I=I_0+\alpha\,\mathcal E+\gamma\,\mathcal W+W\), with real dimensionless Euclidean coefficients. Define
\[
 \mathcal E=\int (R_{abcd}^2-4R_{ab}^2+R^2)+\text{Euler boundary completion},
 \qquad \mathcal W=\int C_{abcd}C^{abcd}.
\]
All bulk integrals use the Riemannian volume measure. The chosen Euler convention is \(32\pi^2\chi\) on a compact cutoff with boundary. A common per-end reference cancels in matched comparisons. The Weyl entries below are bulk integrals with no additional finite surface functional. They are first-order action insertions at fixed boundary and constraint data. A higher-order boundary-value problem requires its own boundary conditions, boundary actions and, for sharp junctions, a prescription for the wall. Neither Wilson coefficients nor the finite counterterms of the matter determinant are fixed by the Hawking rate.

| Background | \(\mathcal E\) | \(\mathcal W\) |
|---|---:|---:|
| One neutral smooth cigar | \(64\pi^2\) | \(64\pi^2\) |
| Two neutral cigars | \(128\pi^2\) | \(128\pi^2\) |
| Round three-form cylinder | 0 | 0 |
| Thermal three-form cylinder | 0 | \(8\pi^2\beta/b\) |
| Direct neutral volume-constrained double | 0 | \(128\pi\beta/(9b)\) with the prescription below |
| Sphere over genus-zero n-ended core including exteriors | \(64\pi^2(2-n)\) | core contributes zero, add exterior integrals |

The two cylinders have compact cutoffs which retract onto odd-dimensional closed cross sections. Each cigar retracts onto a two-sphere. For the round cylinder the **bulk** Euler integral is \(-64\pi^2\), using \(E_4=-48 b^8/a^{12}\) and \(\int_{-\infty}^\infty\operatorname{sech}^4(2\eta)d\eta=2/3\). The boundary completion matters. A constant completed Euler term has identically zero first and second variations at fixed smooth topology. On a smooth branched cyclic cover of a compact base with a smooth interior fixed locus \(\Sigma\), cell counting would instead give \(\chi_n=n\chi_1-(n-1)\chi(\Sigma)\). This requires specifying the cover. An Euler weight for the doubled cylinder cannot be assigned to an unknown sewn saddle.

For one magnetic exterior \(C^2=48(m/r^3-q^2/r^4)^2\). Integration from b gives
\[
 \mathcal W_{\rm ext}=64\pi\beta\left({m^2\over b^3}-{3mq^2\over2b^4}+{3q^4\over5b^5}\right).
\]
The neutral cigar follows by taking \(m=R/2,b=R,\beta=4\pi R\). The equal/opposite curvature product core is conformally flat. The thermal cylinder has \(C^2=16 b^4/(3r^8)\). These contractions have separate [symbolic checks](identities.py).

### What is defined at a wall?

In Gaussian normal coordinates the singular part is \(R_{ninj}=-[K_{ij}]\delta\). In four dimensions the Weyl projection of this term depends only on the jump's trace-free part. In particular \(C_{ninj}^{\rm sing}=-([K_{ij}]-h_{ij}[K]/3)\delta/2\). It vanishes on all the pure-tension background seams above. Take smoothings with bounded K and bounded trace-free normal derivative of K, bounded tangential derivatives, and width tending to zero. Such a smoothing is possible by interpolating the trace jump over width \(\epsilon\) and the continuous trace-free part with bounded slopes (or mollifying the background in normal distance). Weyl curvature is bounded there, so the collar contribution tends to zero. This yields the sum of open bulk integrals in the table. The completed Euler term uses topology throughout.

A general deformation can generate a trace-free jump, with a square term of order \(\epsilon^{-1}\) in the Hessian. Thus differentiating the finite background table does **not** give the full fluctuation problem. Wall coefficients or a resolved matter model can change that problem. Even the background smoothing need not be within a derivative expansion when the Ricci curvature in the layer grows without bound.

### Tests of dominance and instability

For the neutral double versus two cigars, \(x=b/R\) and \(\beta=4\pi R\), the background correction in this convention is
\[
 \delta\Delta I=-128\pi^2\alpha+128\pi^2\gamma\left({4\over9x}-1\right).
\]
At equal mass the Weyl coefficient becomes \((1024/27-128)\pi^2\). Either sign is possible by varying coefficients. A positive correction delays exchange in the fixed-rate model if other inputs and x are held fixed and the crossing persists. At the one-copy crossing a correction bounded in absolute value by \(3B\) cannot overcome the shape-stable action gap even allowing the entire outgoing von Neumann entropy as the advantage. If one formally balances the released neutral b slope using just the Weyl term, one obtains \(b^2=32\pi G\gamma/3\) for positive \(\gamma\). There the two action terms are equal. First-order perturbation theory around an Einstein family does not control that prediction.

On a smooth Ricci-flat background use
\(C^2=E_4+2R_{ab}^2-2R^2/3\). For a decaying transverse traceless perturbation of Schwarzschild, \(\delta R=0,\ \delta R_{ab}=(\Delta_L h)_{ab}/2\). With positive principal symbol of \(\Delta_L\), the Einstein quadratic coefficient is \(\langle h,\Delta_L h\rangle/(64\pi G)\). The additional coefficient is \(\gamma\|\Delta_L h\|^2/2\). On the GPY mode the sign is therefore that of
\[
 \lambda_{\rm GPY}(1+32\pi G\gamma\lambda_{\rm GPY}).
\]
The formal sign flip at \(\gamma G/R^2=1/(32\pi k)\) lies at unit **relative** correction. Perturbatively small insertions preserve the negative mode. Treating the polynomial at arbitrarily high momenta, particularly with negative \(\gamma\), would exceed the EFT's range. On the conformally flat round background the leading Weyl action and first variation vanish but its second variation contains \(2\gamma\|\delta C\|^2\). Nothing here fixes a universal turnover shift or proves a new fatal physical mode of the unknown radiation saddle.
