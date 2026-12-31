# A coupled entropy and variance bound on the sphere

**Theorem.** For \(N\ge10^{24}\), the entropy of every mixture of the real coherent signals in the paper is at most \(4.654609N\). The dipole may vary. Consequently \(C_{1/3}<4.65461\).

The record here is a proof device. It is generated from the word using independent randomness. The change from [the Poisson construction](../poisson/upper.md) is to round the conditional mean of a cell count to one of the two neighboring integers. A random count reduces the information charged for the record. A nearly deterministic count improves the simultaneous predictor. A joint inequality ensures enough total benefit for *every* cell mass and spatial spread.

## 1. Conditional entropy

Let \(M=\mu\) be the input probability, \(Q\) the quantum output and \(Y\) the record. The chain rule and data processing give
\[
 S(Q)\le I(M:Y)+\mathbb E_Y S(Q\mid Y=y).
\]
Displace each conditional output by any real prediction. With residual second moment \(v\), a real coherent mode has entropy at most
\[
 G(v)=g(n),\qquad n=(\sqrt{1+4v}-1)/2,\qquad
 g(n)=(1+n)\log(1+n)-n\log n .
\]
This follows by squeezing the quadrature variance bounds \(1/2+2v,1/2\) and applying the thermal entropy inequality. Use subadditivity and concavity of \(G\) over \(Y\) and the \(2\ell+1\) rows of a shell. Its slope is \(\log(1+1/n)/\sqrt{1+4v}\). These operations suffice for finite words and harmonic prefixes. Lower semicontinuity on taking limits of empirical mixtures and prefixes passes the bound to general laws. At fixed \(X\) the untouched tail is summable by \(\sum_\ell(2\ell+1)G(X/W_\ell)\).

## 2. The record and its rate

Use one primary level and independent auxiliary levels. The three entries below are rate per \(N\), concentration divided by \(N\), and nominal cell count divided by \(N\).

| Level | Rate | Blur | Cells |
|---|---:|---:|---:|
| Primary | \(r_0=0.342\) | \(h=113.5\) | \(c=16.25\) |
| Auxiliary \(j\ge0\) | \(y_j=0.01545/14^j\) | \(a_j=72000\cdot256^j\) | \(b_j=17\cdot4^j\) |

Use the rotated cells of the Poisson construction with \(\eta=1.00001\). For any nominal density \(c'\), set \(d=\sqrt{4\pi/(c'N)}\). Divide colatitude into \(\lceil\pi/d\rceil\) bands of width \(w\). In each band take \(\lceil 2\pi b/d\rceil\) equal sectors with \(b\) the maximum sine. Let \(z\) be the angular midpoint. The number of cells is at most \(\eta c'N\), and for any point \(\omega\)
\[
 1-\omega\cdot z\le d^2/4,\qquad
 \mathbb E_{\rm rot}(1-\omega\cdot z)\le\eta d^2/12 .
\]
Indeed \(w\sum b\le2+\pi w\). Squared chord distance is at most the sum of squared latitude offset and \(b^2\) times squared longitude offset. The uniform averages are at most \(w^2(2+\pi w)/24\) and \(d^2/12\) respectively. Divide by two. The rotation is independent public randomness.

For a primary cell \(i\) of positive mass define
\[
 x_i=r_0 N\mu_i,\quad u_i=x_i-\lfloor x_i\rfloor,\quad
 d_i=1-\frac{u_i(1-u_i)}{x_i},\quad
 t_i=\frac{\mathbb E_i(1-\omega\cdot z_i)}{\eta\pi/(3cN)} .
\]
Here \(\mathbb E_i\) is conditional on the word and cell. Independently take count \(\lfloor x_i\rfloor+\mathrm{Bernoulli}(u_i)\). Its variance is \(x_i(1-d_i)\). Ignore empty cells. Write \(\langle f\rangle\) for the average with weights \(\mu_i\), then over word and rotation. Thus \(0\le t_i\le3\), \(\langle t\rangle\le1\). Auxiliary counts are conditionally independent Poisson of means \(y_jN\mu_i\) in their own partitions.

For each count draw that many independent conditional points, blur each point, and keep the resulting lists by cell and level. Include the independent rotations in the record. The blur of concentration \(\kappa=h'N\) around \(\omega\) has density \((\kappa/\sinh\kappa)e^{\kappa\omega\cdot y}\) relative to probability area. The total count is finite almost surely.

Geometric maximum entropy on the counts, followed by subtraction of their conditional entropy on the primary level, gives the primary count rate at most
\[
 \eta c\,g(r_0/(\eta c))-r_0\langle h_2(u_i)/x_i\rangle ,
\]
where \(h_2\) is binary entropy in nats. On auxiliary levels discard the conditional entropy and use \(\eta b_jg(y_j/(\eta b_j))\le y_j[1+\log(\eta b_j/y_j)+y_j/(2b_j)]\).

For the lists compare each blurred sample to the same family centered at \(z\) with concentration \(b'=\kappa/(1+\kappa D)\), \(D=\eta\pi/(3c'N)\). The divergence for a fixed point is
\[
 \log(\kappa/b')+\log\frac{1-e^{-2b'}}{1-e^{-2\kappa}}
 -(\kappa-b')(1-A)+b'A(1-\omega\cdot z),\quad A=\coth\kappa-1/\kappa .
\]
Convexity permits averaging over the source points. Expected counts restore the original point distribution. Average over rotation and use \(-(\kappa-b')/\kappa+b'D=0\), \(0<A<1\). Here \(\log(\kappa/b')=\log(1+\kappa D)\) with \(\kappa D=\eta\pi h'/(3c')\). The extra factor \(1/2\) in the Legendre estimate below applies only to prediction. The cost per sample is at most \(\log(1+\eta\pi h'/(3c'))+10^{-10}\), including the correction \(2\kappa/(e^{2\kappa}-1)\). These reference distributions give mutual information upper bounds without independence across output lists after mixing. For auxiliary \(j>12\) the combined bracket per sample is below \(29+50j\), with total below \(10^{-10}\). Thus
\[
 I(M:Y)/N\le R-r_0\langle h_2(u_i)/x_i\rangle,\qquad R<2.67376995.
\]

**Check on the angular list cost.** With a uniform single jet, let \(J\) be its tag and \(Y\) one blurred mark, conditional on the public rotation. The blur is rotationally invariant after averaging the jet. Thus
\[
 I(\omega;Y\mid J)\ge \log(2\kappa)-1-\log K_{\rm cells}
 \ge \log(2h_{\rm level}/(\eta c_{\rm level}))-1 .
\]
Here \(h_{\rm level}=\kappa/N\) and \(c_{\rm level}\) is the nominal cell density per \(N\). The first inequality uses the divergence of a single blur from uniform area and the entropy bound for the tag. This already exceeds the old per-mark estimate on the coarsest level. The check concerns a single marked direction in the varying-dipole domain. It gives no lower bound of this size per entry of a correlated list.

## 3. One predictor, with count corrections

For any level let \(B_\ell\) be the blur multiplier, the mean of \(P_\ell(\omega\cdot y)\). We use \(B_\ell^2\ge e^{-\ell(\ell+2)/\kappa}\). For completeness, with \(Z_j=\int_{-1}^1e^{\kappa z}(1-z^2)^j\,dz\), Rodrigues gives \(B_j=\kappa^j Z_j/(2^j j!Z_0)\). The ratio \(R_j=B_j/B_{j-1}\) equals the mean of \(z\) under \(Z_{j-1}\) by integration by parts. Differentiation gives \(R_j'=1-R_j^2-2jR_j/\kappa\). For \(q=\exp[-\operatorname{arsinh}((j+1/2)/\kappa)]\),
\[
 (R_j-q)' +(R_j+q+2j/\kappa)(R_j-q)=q/\kappa-q'>0 .
\]
The integrating factor vanishes at zero and the difference is bounded. Multiply \(R_j\ge q\ge\exp[-(j+1/2)/\kappa]\) and square.

Use the shell vector \(\Phi=(\phi_{\ell m})_m/\sqrt{2\ell+1}\) of unit norm. In cell \(i\) the normalized trace variance of the sum of blurred rows is exactly
\[
 x_i\big(1-d_i B_\ell^2\|\mathbb E_i\Phi\|^2\big).
\]
This follows from the conditional variance decomposition of a random sum. For Poisson counts the correction vanishes. By the addition theorem and \(P_\ell(z)\ge 1-\ell(\ell+1)(1-z)/2\), the projection onto \(\Phi(z_i)\) controls the norm. The polynomial bound follows by telescoping \(P'_{k+1}-P'_{k-1}=(2k+1)P_k\) and using \(|P_k|\le1\).

For \(\ell\ge10^6\) assign multiplicity coordinate \(u\in[\ell^2/N,(\ell+1)^2/N]\). On any integration bin \([l,b]\) containing \(u\), put
\[
 e=e^{-\eta b/h},\quad e_j=e^{-\eta b/a_j},\quad z=\eta\pi b/(6c),\quad
 L(t)=(1-zt)_+^2 .
\]
Here the notation \(e\) denotes a multiplier. One may set any of the multipliers to zero to discard that level. They lower bound the respective \(B_\ell^2\), and \(\|\mathbb E_i\Phi\|^2\ge L(t_i)\). The elementary comparisons are \(\ell(\ell+2)\le\eta\ell^2,\ (\ell+1)^4/W_\ell\le\eta\).

Take \(p=0.354,\ Z=1-p e L(1),\ D=r_0 e/Z+\sum_j y_je_j\). Multiply each primary observed harmonic by \(e/(Z B_\ell)\) and each auxiliary harmonic by \(e_j/B_{\ell,j}\). Sum and divide by \(ND\) to estimate the word harmonic. The estimate is unbiased given the word and rotations. For a primary sample the factor multiplying its intensity in the trace variance is bounded by \((e-e^2 d_i L(t_i))/Z^2\). The auxiliary factors are at most \(e_j\). Including the channel scale, the mean residual per row therefore obeys
\[
 V\le v\left[1+\frac{r_0e^2}{Z^2 D}\big(pL(1)-\langle d_i L(t_i)\rangle\big)\right],
 \qquad v=\frac{\eta}{\pi^2l^2D}.
\]
The bracket is nonnegative by the original variance majorant. The record is shared by every mode. A shell crossed by a bin edge may use either estimate on the corresponding fraction of its multiplicity interval, since each bounds the same conditional entropy.

## 4. Joint dual and interval proof

Use \(G(V)\le G(v)+G'(v)(V-v)\). With \(\Delta=b-l\) define the following sums over the middle bins
\[
 E=\sum\Delta G(v),\qquad w=\Delta\,vG'(v)e^2/(Z^2D),\qquad
 K(t)=\sum w L(t).
\]
At this point the entire input dependence is bounded by the mass-weighted average of two scalar functions. The following uniform inequality is the key numerical certificate
\[
 \boxed{\quad h_2(\{x\})/x+
 \left(1-\{x\}(1-\{x\})/x\right)K(t)+0.204(t-1)>3.068
 \quad(x>0,\ 0\le t\le3).\quad}
\]
Since \(\langle t\rangle\le1\), the first two terms average to at least 3.068.

[The verifier](upper.inc) uses exactly 192,512 log bins with endpoints \(\exp(i/2048)\) from log coordinate −32 to 62. It retains auxiliary indices through 12, dropping exponentials whose exponent magnitude is not certified below 160. It checks all denominators. For \(a=k/8,\ k=1,\ldots,25\) accumulate the lines
\[
 A_a-B_at=\sum_{za<1} w[1-z^2a^2-2z(1-za)t].
\]
Convexity of the squared positive part makes these lower bounds for \(K(t)\) on the whole line. An omitted term can always be replaced by zero. The code accumulates three prefix moments of \(z\) per worker. Every logged slope magnitude is strictly positive.

* For \(0<x<1\), the factor of \(K\) is \(x\), and \(h_2(x)/x\) decreases by concavity. A rectangle \([x,y]\times[t,u]\) therefore has lower bound \(h_2(y)/y+x\max(0,\max_a(A_a-B_au))+0.204(t-1)\), including the continuous value at \(y=1\). The algorithm never divides by the left endpoint zero.
* For \(x\ge1\), \(d_i\ge0.82\) since \(v(1-v)\le0.18(1+v)\) for \(0\le v\le1\). Also \(h_2(v)\ge4\log(2)v(1-v)\ge2.77v(1-v)\). To see the first bound, expand \(\log 2-h_2((1+y)/2)=\sum_{n\ge1}y^{2n}/[2n(2n-1)]\) and use that the coefficients sum to \(\log2\). The resulting expression \(2.77(1-d)+dK(t)\) is affine in \(d\), so the two endpoints suffice.
* Bisection closed 85,393 boxes including internal nodes, at maximum depth 24, with strict ball comparisons. Raising the target to 3.070 fails the certificate. The search for multipliers was floating point. The coverage proof is for the local inequality over all cell inputs, with fixed certified multipliers. It does not enumerate the finite grid words.

The principal values are \(E=2.60830999316906\ldots,\ K(1)=3.48386886117475\ldots\). The combined deduction is \(r_0(3.068-pK(1))=0.62747096471529\ldots\).

## 5. Tails and finite threshold

For \(\ell<10^6\) use the unpredicted entropy bound \(10^{12}(1+\log(1+N^3))/N<10^{-8}\), decreasing in range. For \(u<\exp(-32)\) use only the primary sample sum, discarding the count improvement. The variance bound is below \(1/u^2\), costing at most \(70\exp(-32)\) by \(G(1/u^2)\le2-2\log u\). For \(u>\exp(62)\) use the first auxiliary \(a_j\ge\eta u\). Since \(a_j<256\eta u\) and \(14^{-j}\ge16^{-j}\), its precision is at least \(0.01545\exp(-1)\sqrt{72000/(256\eta u)}\). Thus \(20u^{-3/2}\) majorizes the variance. Integrating \(g(v)\le v(2-\log v)\) costs below \(40\exp(-31)\cdot99<10^{-9}\). These tails use the actual infinite list of levels, of finite total intensity.

Finally the majorant including a \(2\cdot10^{-8}\) allowance is
\[
 R+E-r_0(3.068-pK(1))+2\cdot10^{-8}
 =4.65460899077783524773\ldots .
\]
This is a finite-window estimate. The computed number is an upper expression for the supremum.
