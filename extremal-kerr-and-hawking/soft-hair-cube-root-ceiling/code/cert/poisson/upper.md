# A common angular predictor for the entire quantum output

In the conventions of the paper let \(N=(S_0L)^{1/3}\), \(X=N^3/\pi^2\), \(W_\ell=(\ell-1)\ell(\ell+1)(\ell+2)\). The real harmonics \(\phi_{\ell m}\) are orthonormal for probability area. The coherent amplitudes are \(\sqrt{X/W_\ell}\,\mu(\phi_{\ell m})\) for \(\ell\ge2\), with \(\mu\) a probability measure. The bound also permits nonzero dipoles.

**Theorem.** For \(N\ge10^{24}\) every ensemble has entropy at most \(5.521055N\). Hence \(C_{1/3}<5.52106\). The large threshold simplifies the error estimates. At smaller \(N\) one may attenuate the threshold channel or use the earlier finite bounds.

## 1. Conditional entropy and the dual cost

Given the classical word \(M=\mu\), generate an auxiliary classical record \(Y\) independently of the quantum output \(Q\). Data processing and purity give
\[
 S(Q)\le I(M:Y)+\mathbb E_Y S(Q|Y=y).
\]
In fact the exact first term in the entropy decomposition is \(I(Q:Y)\). Thus a stochastic record may use continuous coordinates. Its cost is mutual information. The construction below bounds it by a relative entropy to a reference distribution, then uses a Gaussian entropy dual on the residual. It charges one record for all angular modes.

Subtract any real prediction of the amplitudes using \(Y\). A mode with remaining mean square \(v\) has entropy at most
\[
 G(v)=g\!\left(\frac{\sqrt{1+4v}-1}{2}\right),\qquad
 g(x)=(1+x)\log(1+x)-x\log x .
\]
Indeed the quadrature variances are at most \(1/2+2v,1/2\). The centered Gaussian with those covariance bounds gives the claim by the quadratic Gibbs inequality, or by squeezing to equal variances and applying the thermal entropy bound. The function is increasing and concave. Use subadditivity and Jensen over the record and over the \(2\ell+1\) rows of a shell. All steps can first be done for finite ensembles and harmonic prefixes. At fixed \(X\) the untouched tail is bounded by the summable \(\sum(2\ell+1)G(X/W_\ell)\) using the addition theorem. Empirical approximation and entropy lower semicontinuity extend the bounds. All logarithms are natural.

## 2. A marked Poisson experiment

Use the constants
\[
 s=0.29,\quad p_j=(11/12)12^{-j},\quad r_j=s p_j,\quad
 h_j=92\,256^j,\quad c_j=2.5\,4^j,\quad j=0,1,\ldots
\]
For each \(j\) take an independent Poisson number of mean \(r_j N\) of points \(x\) sampled from \(\mu\). For each point record a cell tag of its true direction and an independently blurred direction \(y\), with density relative to uniform area
\[
 K_\kappa(x,y)=\frac{\kappa}{\sinh\kappa}\exp(\kappa x\cdot y),\qquad \kappa=h_jN .
\]
Keep the lists by cell, with their level labels. The total number of entries is finite almost surely. The partitions use independent Haar rotations, public and included in \(Y\). Equivalently one can use a common independent rotation. Nothing in this sampling experiment is assumed physically available to a soft detector.

### Cell geometry

Write \(d=\sqrt{4\pi/(c_jN)}\). Use \(m=\lceil\pi/d\rceil\) equal colatitude bands of width \(w=\pi/m\). For a band with maximum sine \(b\), use \(\lceil 2\pi b/d\rceil\) equal longitude sectors. The cell reference point \(z\) uses the angular midpoints. With \(\eta=1.00001\),
\[
 K_{\rm cells}\le \eta c_j N,\qquad
 \mathbb E_{\rm rot}(1-x\cdot z)\le\eta\,d^2/12 .
\]
Indeed \(w\sum b\le2+\pi w\) by the Lipschitz bound, and the count is at most \(m+(2\pi/d)(2/w+\pi)\). Chord distance squared is at most squared colatitude deviation plus \(b^2\) times squared longitude deviation, by the cosine formula. The latter averages to at most \(d^2/12\). Integrating the former against \(\sin\theta/2\) and replacing the sine by each band maximum gives at most \(w^2(2+\pi w)/24\). Divide their sum by two. Here \(d<3\cdot10^{-12}\), including the coarsest level.

### Tag and continuous costs

At one level put \(r=r_j,h=h_j,c=c_j\). The tag counts have total mean \(rN\). The geometric maximum-entropy bound and concavity give their cost divided by \(N\) at most
\[
 \eta c\,g(r/(\eta c))\le r[1+\log(\eta c/r)+r/(2c)].
\]
Use that \(a g(r/a)\) increases and \((1+x)\log(1+x)\le x+x^2/2\).

Conditionally on the counts and the input, the directions are independent samples from the corresponding cell laws followed by the blur. By the relative entropy identity with an arbitrary product reference and convexity, a sample costs at most the average divergence from \(K_\kappa(x,\cdot)\) to \(K_b(z,\cdot)\). Here \(b=\kappa/(1+\kappa D)\), \(D=\eta d^2/12\). Writing \(A=\coth\kappa-1/\kappa\), the divergence is
\[
 \log(\kappa/b)+\log\frac{1-e^{-2b}}{1-e^{-2\kappa}}
 -(\kappa-b)(1-A)+b A(1-x\cdot z).
\]
Averaging with the expected counts restores the original distribution of \(x\), times \(rN\). Average also over the rotation. The second logarithm is nonpositive, \(0<A<1\), and \(-(\kappa-b)/\kappa+bD=0\). The leftover \(2\kappa/(e^{2\kappa}-1)<10^{-10}\). Since \(d^2=4\pi/(cN)\), we have \(\kappa D=\eta\pi h/(3c)\). Thus the additional rate per \(N\) is at most \(r[\log(1+\eta\pi h/(3c))+10^{-10}]\).

Sum the two bounds over \(0\le j\le12\). The omitted bracket per sample is bounded by \(29+50j\) directly from the geometric parameters, so the remaining rate is at most \(12^{-13}(29+50(13+1/11))s<10^{-10}\). Total record rate is below **2.23159483**. One can use the inequalities for finite level lists and take the increasing information limit. Correlations of different tags and levels cannot increase the sum of these separate costs.

**Check on the angular list cost.** With a uniform single jet, let \(J\) be its tag and \(Y\) one blurred mark, conditional on the public rotation. The blur is rotationally invariant after averaging the jet. Thus
\[
 I(\omega;Y\mid J)\ge \log(2\kappa)-1-\log K_{\rm cells}
 \ge \log(2h_{\rm level}/(\eta c_{\rm level}))-1 .
\]
Here \(h_{\rm level}=\kappa/N\) and \(c_{\rm level}\) is the nominal cell density per \(N\). The first inequality uses the divergence of a single blur from uniform area and the entropy bound for the tag. This already exceeds the old per-mark estimate on the coarsest level. The check concerns a single marked direction in the varying-dipole domain. It gives no lower bound of this size per entry of a correlated list.

## 3. Unbiased prediction of every harmonic

The blur eigenvalue \(b_\ell(\kappa)\) is the Legendre mean of \(P_\ell(t)\) under density proportional to \(e^{\kappa t}\) on \([-1,1]\), by rotation covariance and the addition theorem. It obeys
\[
 b_\ell^2\ge \exp[-\ell(\ell+2)/\kappa].
\]
Here is a short proof. Set \(Z_a=\int_{-1}^1 e^{\kappa t}(1-t^2)^a\,dt\). Rodrigues and integration by parts give \(b_\ell=\kappa^\ell Z_\ell/(2^\ell\ell!Z_0)\). For \(l\ge1\) the ratio \(R=b_l/b_{l-1}=\kappa Z_l/(2l Z_{l-1})\) equals the mean of \(t\) for \(Z_{l-1}\), again by integration by parts. Differentiating gives \(R'=1-R^2-2lR/\kappa\). For \(a=l+1/2\), put \(q=\exp[-\operatorname{arsinh}(a/\kappa)]\). Then \(1-q^2=2a q/\kappa\) and \(q'<q/\kappa\). The difference solves
\[
 (R-q)' +(R+q+2l/\kappa)(R-q)=q/\kappa-q'>0.
\]
Integrate from a positive cutoff and let it go to zero, using boundedness and the integrating factor proportional to \(\kappa^{2l}\) there. Thus \(R\ge q\ge e^{-a/\kappa}\). Multiply and square.

Let \(D_\ell=\sum_j p_j b_\ell(h_jN)^2\). Ignoring the tags for prediction, use
\[
 \widehat\mu_{\ell m}=\frac{\sum_{(j,y)\in Y} b_\ell(h_jN)\phi_{\ell m}(y)}
 {sND_\ell}.
\]
It is conditionally unbiased. A Poisson sum has variance equal to its intensity times the raw second moment of one summand. Summing over \(m\) uses \(\sum_m\phi_{\ell m}(y)^2=2\ell+1\) exactly. Hence the mean prediction error per amplitude in a shell is \(v_\ell=X/(W_\ell sND_\ell)\). This holds for singular measures as well. The predictor uses the same samples in every shell. Independence of its errors across shells is unnecessary.

## 4. Certified summation

For \(2\le\ell<10^6\) skip prediction. The normalized cost is bounded by \(10^{12}(1+\log(1+N^3))/N<10^{-8}\), decreasing in the stated range. For larger \(\ell\), use a variable \(u\) on \([\ell^2/N,(\ell+1)^2/N]\), whose width equals the normalized multiplicity. On this interval
\[
 v_\ell\le\frac{\eta}{\pi^2s u^2 D(u)},\qquad
 D(u)=\sum_{j\ge0}p_j\exp[-\eta u/h_j].
\]
Indeed \(\ell(\ell+2)\le\eta\ell^2\) and \((\ell+1)^4/W_\ell\le\eta\). Integrate the upper envelope over the full positive line.

* For \(u<e^{-32}\), \(D>1/2\) and \(G\le 2-2\log u\), costing less than \(70e^{-32}\).
* [The Arb integrator](upper.inc) uses bins \([e^{i/2048},e^{(i+1)/2048}]\) from log coordinate −32 to 62. Bound \(u^2\) from the left and \(D\) from the right, retaining just levels 0 through 12 with exponent magnitude certified below 160. Discarding any exponential is safe. Every bin checks a strictly positive denominator. The product of bin width and the resulting \(G\) is accumulated in balls.
* For \(u>e^{62}\), take the first \(h_j\ge\eta u\). Then \(h_j<256\eta u\) and \(12^{-j}\ge16^{-j}=\sqrt{92/h_j}\). This gives \(D(u)>u^{-1/2}/36\), so use \(v=13u^{-3/2}\). From \(G(v)\le g(v)\le v(2-\log v)\) here the integral costs at most \(26e^{-31}(2+93+3)<10^{-9}\).

The integral with tails is below **3.28945966**. Adding the low and record allowances gives \(5.52105448806149\ldots\) for the majorizing sum. This is a finite-window bound. No numerical experiment with random skies enters it.

## 5. Uniform angular truncation

For any \(\epsilon>0\) the modes above \(\ell^2>K N\) alone have entropy below \(\epsilon N\) for sufficiently large fixed \(K\) and then all sufficiently large \(N\), uniformly in the ensemble. Repeat the record proof with arbitrarily small fixed \(s>0\), retaining \(p,h,c\). Its rate is \(O(s(1+|\log s|))\). For each such \(s\) the high-frequency integral tends to zero by the same \(u^{-3/2}\) majorant with a constant depending on \(s\). This order of choices is important. By subadditivity the retained \(O(KN)\) modes lose at most this much entropy. This estimate is used in the local news result in Section XI of the paper.
