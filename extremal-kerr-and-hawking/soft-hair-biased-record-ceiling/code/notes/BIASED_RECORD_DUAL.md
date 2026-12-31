# A seven-row record with a joint bound on the pair costs

This is a fixed feasible construction. All parameters are exact decimals in [params.json](../code/params.json). The verifier is [certify.py](../code/certify.py). It uses the mode convention, intercept \(E_0\) and slope \(w\) in [PROOF.md](PROOF.md), with
\[
 S_*(u)=m_0\left(1+(c-1)\frac{u}{u+t_0}\right).
\]
Here \(c\) is a spectral parameter unrelated to the spherical cell count. In formulas with argument \(k\), evaluate \(w\) at \(u=k^2/(4\pi)\).

## 1. Record and reference

Shift a grid of squares of side \(a\) by a public uniform vector modulo one square. In an occupied cell of mass \(m=bx\) set \(\mu=\nu_i/m,\ n=\lfloor x\rfloor,\ u_f=x-n\). The mark mass \(b\) differs from the variational budget. Independently between cells, report row \(j\) and \(K=n+\operatorname{Bernoulli}(u_f)\). An empty cell deterministically reports \((0,0)\) and no samples. Use the lower row at shared endpoints. The verifier allows both rows.

| Row | Range of \(x\) | Bias scale \(s_j\) | Fine probability | Count slope |
|---|---|---:|---:|---:|
| 0 | 0 to 2 | 1 | 0 | individual weights |
| 1 | 2 to 3 | .76631944 | .07542818 | 1.06737792 |
| 2 | 3 to 5 | .57158410 | .14548931 | .96283433 |
| 3 | 5 to 8 | .42910458 | .21876175 | .93197752 |
| 4 | 8 to 14 | .32786203 | .21876175 | .58144835 |
| 5 | 14 to 26 | .21761301 | .21876175 | .40484617 |
| 6 | 26 to infinity | 0 | .285 | .395 |

Use unnormalized row-zero weights \(1,q_1,q_2\) for counts 0, 1, 2. In other rows allocate total weight \(\omega v^{j-1}\), divided among integer counts \(k\) from the lower endpoint \(l_j\) through the upper endpoint inclusive, proportionally to \(\exp[-L_j(k-l_j)]\). Row 6 has no upper endpoint. Denote these **joint** weights by \(q_{jk}\). Set
\[
 Z=1+q_1+q_2+\omega\sum_{j=1}^6 v^{j-1}.
\]
The product reference pays \(\log Z/a^2\) per unit area even for empty cells. The residual count charge per mass is
\[
 H_j(x)=\frac{u_f\log u_f+(1-u_f)\log(1-u_f)
 -(1-u_f)\log q_{jn}-u_f\log q_{j,n+1}}{bx}.
\]
Terms with zero coefficient are omitted, including at a terminal integer.

For each of \(K\) independent samples from \(\mu\), report a level and a blurred point in unwrapped coordinates relative to the cell center. Level 0 has probability \(1-p_j\), level \(h\ge1\) has probability \(3p_j4^{-h}\); use independent isotropic Gaussian noise with variance \(\sigma^2\rho_j^{-h}\) **in each coordinate**. Take \(\rho_6=20\), otherwise the JSON value of `rho`. The reference samples are independent conditional on the row and count. The reference has the identical level law and a centered Gaussian of per-coordinate standard deviation \(a\tau\), with \(\tau=\) `width[j]` except for \(j=0,K=2\), where `width2` applies.

Writing \(z\in[-1/2,1/2]^2\) for a point's centered position divided by \(a\), convexity in the input mixture gives the per-mass position allowance
\[
 P_{j,\tau}(z)=\frac{1}{b}\left[
 2\log(a\tau/\sigma)-1+
 \frac{\sigma^2}{a^2\tau^2}\left(1-p_j+\frac{3p_j}{4\rho_j-1}\right)
 +\frac{|z|^2}{2\tau^2}+\frac43p_j\log\rho_j\right].
\]
This follows from the trace, mean and determinant terms of the two-dimensional Gaussian divergence, with \(\mathbb E K=x\). For \(1\le x\le2\) mix the two row-zero charges with weight \(2(x-1)/x\) on `width2`, by size-biasing the count law. Call the resulting function \(P_j(x,z)\). In particular the coefficient in the executable is \(1/(2b\tau^2)\) for scaled coordinates. The fine-level mean conditional on choosing a fine sample is \(3\sum_{h\ge1}h4^{-h}=4/3\). The position term is integrated against \(\mu\). No uniform distribution of points conditional on \(j\) is assumed.

## 2. Biased estimator

Write
\[
 K_b(d)=\sum_i e_i(1-d/r_i)_+^2,\quad k_c=37.5,\qquad
 B(k)=\begin{cases}\sqrt{\widehat K_b(k)/w(k)},&0<k<k_c,\\1,&k\ge k_c.\end{cases}
\]
Here the kernel subscript indicates bias. It is independent of the mark mass. We allow \(B>1\) below cutoff. Only \(wB^2\le\widehat K_b\) is needed. The tail and positivity proof is below. Put \(A_j=1-s_jB\), \(g_h(k)=\exp(-\sigma^2\rho_j^{-h} k^2/2)\), \(D_j=\mathbb E_h g_h^2\).

For frequency vector \(\xi\) of length \(k\), each recorded point \(Y\) contributes \(bA_j g_h e^{i\xi\cdot Y}/D_j\), including the cell-center phase. Sum and divide by \(\sqrt V\) for the orthonormal torus coefficient. Suppress this common normalization for a single cell. The mean is \(mA_j\widehat\mu\). With \(t=1-u_f(1-u_f)/x=(n+u_f^2)/x\), the variance per mass is
\[
 b A_j^2/D_j-bt A_j^2|\widehat\mu|^2 .
\]
Indeed \(\mathbb E[K(K-1)]-x^2=-xt\). This is an exact variance identity for the marked count. Set
\[
 W_j^+=\int_0^\infty w A_j^2/D_j\,du,\qquad
 W_j(r)=\int_{2^{-16}\le k<k_c} w A_j^2 J_0(kar)\,\frac{k\,dk}{2\pi}.
\]
Only the negative term is restricted in frequency. The removed quadratic form is positive semidefinite because the multiplier is nonnegative. One must make this restriction on the entire cell energy before evaluating individual pairs.

Errors in distinct cells are independent after centering, conditional on flux and shift. Before any expectation over fluxes, the squared bias of the normalized coefficient is
\[
 V^{-1}B(k)^2\left|\sum_i s_{j_i}\widehat\nu_i(\xi)\right|^2 .
\]
Here the transforms of the measures are unnormalized. Summing with weights \(w\), the squared bias is bounded by the energy of \(\sum_i s_{j_i}\nu_i\) against the periodized \(K_b\), by the Fourier inequality. Adding zero frequency to this majorant is harmless. Fourier coefficients are absolutely summable on a fixed torus by the \(k^{-3}\) bound proved below.

### Passage from sums to integrals

For the positive variance, divide the lattice sum by \(V\). There are only seven fixed multipliers. Each is bounded near zero and piecewise continuous on compact annuli. With \(\alpha_j=\log4/\log\rho_j<1\) the large-\(u\) bound is \(O(u^{-2+\alpha_j}\log u)\) for \(j>0\). Row zero vanishes past cutoff. For the intercept the bounds are \(O(1+|\log u|)\) at zero and \(O(u^{-2})\) at infinity. Counting lattice points in dyadic annuli by \(O(Vk^2)\) for \(k\ge2\pi/L\) gives uniformly negligible end regions. On the compact negative annulus, convergence of Fourier sums is uniform for all point differences of length \(\le\sqrt2 a\) by uniform equicontinuity in the difference and a finite net. Hence the total replacement error is \(o(1)\) per expected unit mass or area, uniformly in the ensemble. The bias uses exact periodization. Its expected energy is finite even with only mean mass controlled. For large tori each cell has at most eight neighbors and \(m_i s_{j_i}^2\le26b\). Splitting the cross terms by squares thus bounds the energy by \(9K_b(0)26b\sum_i m_i\). This removes any dependence on the order of the mass and volume limits.

## 3. Coupling the two pair terms

Set \(Q=xs_j^2\). For same-cell points \(z,z'\) the joint per-mass contribution before averaging is
\[
 b[QK_b(a r)-tW_j(r)],\quad r=|z-z'|.
\]
For different cells only edge or corner neighbors interact because all \(r_i<a\). For a specific component, project each point's distance to the shared edge onto the normal and divide by \(r_i\). For a corner take the sum of the two distances to the corner edges divided by \(\sqrt2 r_i\). In either case the two numbers \(p,q\) are nonnegative and their sum is at most the scaled separation. Thus
\[
 (1-p-q)_+^2\le(1-p)_+^2(1-q)_+^2.
\]
After integration the unordered cross pair has the factor 2. Apply \(2AB\le A^2+B^2\) to \(A=m_i s_{j_i}\mathbb E_{\mu_i}(1-p)_+^2\) and its neighbor, then Jensen. This charges each point \(bQ\,C(z)\) with
\[
 C(z)=\sum_i e_i\left[\sum_{p\in X_i\sqcup Y_i}(1-p)_+^4+
 \sum_{p\in X_i,q\in Y_i}\big(1-(p+q)/\sqrt2\big)_+^4\right],
\quad X_i=\{a(1/2\pm z_1)/r_i\},\quad Y_i=\{a(1/2\pm z_2)/r_i\}.
\]
The sets count multiplicity. There is no global replacement of \(Q\) by its maximum.

At a mass node choose any \(B_0\ge0\), unrelated to the filter \(B(k)\), and a certified intercept \(J\) satisfying
\[
 QK_b(ar)-tW_j(r)\le J+B_0r^2\quad(0\le r\le\sqrt2).
\]
Two independent draws satisfy \(\mathbb E|z-z'|^2\le2\mathbb E|z|^2\). The cell cost is therefore bounded by the \(\mu\)-average of
\[
 H_j(x)+P_j(x,z)+b\big[W_j^++J+2B_0|z|^2+Q C(z)\big].
\]
A common pointwise maximum of such planes can be integrated over the public shift **after** taking the maximum. Each original mass element is uniform within its shifted square. This step handles arbitrary correlations between mass, position and row.

## 4. Enclosing the continuum

* **Radius.** At \(r_i=\sqrt2\,i/512\) evaluate a lower bound for \(W_j\). With \(L\ge\int w A_j^2(ka)^2 du\) on the negative annulus, \(|W_j''|\le L\). The compact kernel is convex in nonnegative radius, so the maximum of \(QK_b-tW_j-B_0 r^2\) is at most the maximum node value plus \((L+2B_0)/(4\cdot512^2)\). The slope proposal uses floating point, but is then a fixed exact dyadic tested by this inequality.
* **Mass.** On each fixed integer interval subdivide with steps \(1/128,1/64,1/32\) for \(n<3,\ 3\le n<8,\ n\ge8\), respectively. Multiply the original cell cost per mass by \(x\) and interpolate between adjacent nodes \(l,h\). The count numerator is convex, the size-weighted position numerator is affine, and both bias charges have a nonnegative \(x^2\) coefficient. The only unfavorable chord error comes from \(-[n+(x-n)^2]\) times the cell energy. It is at most \(bI_j(h-l)^2/(4l)\) per mass, with \(I_j\ge W_j(0)\). Both adjacent planes include this allowance, using the leftmost incident endpoint. Equivalently interpolate the per-mass costs in \(1/x\). For \(0<x\le1/64\), discard the negative energy, use \(H\le\log(1/(64q_1))/b\), and bound \(Q\le1/64\).
* **Infinite tail.** For \(x\ge26\), \(Q=0,\ t\ge1-1/104\). If \(A=-\log q_{6,26}\), then \(H\le\max(A/26,L_6)/b\). The reduced \(t\) is applied to the nonnegative cell energy. This gives one plane on the whole half-line.
* **Shift.** Round each of the three plane coefficients upward to multiples of \(10^{-11}\). The coefficients of \(|z|^2\) and \(C(z)\) are nonnegative. The pointwise maximum is convex in each coordinate and invariant under sign changes and interchange. Use upper tensor trapezoids over one quadrant with 128 panels per axis. The corner values of both variables are also rounded upward. Remaining products, maxima and sums are exact integers. The normalizer \((2\cdot128\cdot10^{11})^2\) includes both factors of fixed-point scaling.

## 5. Spectral and quadrature certificates

For \(q=kr_i\), radial integration twice by parts yields
\[
 \widehat K_b(k)=\frac{4\pi}{k^3}\sum_i(e_i/r_i)\Psi(q),\qquad
 \Psi(q)=\int_0^q J_0(z)\,dz-2J_1(q),\quad\Psi'=J_2 .
\]
For integer order the angular representation gives \(|J_m|\le1\). On the tail let \(Y=\sqrt q J_1(q)\), \(p=1-3/(4q^2)\). The Bessel equation gives \(Y''+pY=0\). Thus \((Y^2+Y'^2/p)'=-p'Y'^2/p^2\le0\) for \(q\ge2\). The value at 2 is checked below 1. Hence \(|J_1|\le q^{-1/2}\). From \(J_0=J_1'+J_1/q\) the tail integral has modulus at most \(3/\sqrt q\). Its full integral is 1, obtained by inserting \(e^{-\epsilon q}\) in the angular representation, integrating to \(1/\sqrt{1+\epsilon^2}\), and using convergence as \(\epsilon\downarrow0\). Therefore \(\Psi\ge1-5/\sqrt q\). For \(k\ge128/\min r_i\) compare with \(w k^4\le32\log(1+k^2/(4\sqrt{m_0}))\), whose right side divided by \(k\) decreases there. Below this endpoint down to \(k_c\), interval subdivision uses the midpoint hypergeometric primitive \(q\,{}_1F_2(1/2;1,3/2;-q^2/4)\) and the unit Lipschitz bound for \(\Psi\). The primitive uses at least 420 bits to guard cancellation.

Below cutoff the transform uses the degree-118 expansion of \(J_0\) integrated against the kernel. For \(|k|\le40,\ |kr_i|<11\), the absolute tail is bounded by \(2(11/2)^{120}/(60!)^2\) since the total kernel integral is below 1. The derivative tail at a real center \(m>10^{-6}\) is bounded by \(10^{10}\) times this error by the differentiated geometric series. On a complex disk about \(m\) of radius \(d\), use the first-order Taylor bound with second derivative at most \(\sum_i e_i\pi r_i^4 e^{r_i d}/6\) from the angular integral. The interval analytic square root certifies a positive real branch. In the low-frequency node loop the last weight (index 14) is the radial measure times \(w\), since \(s_6=0\). For the omitted head \(k<2^{-16}\), positivity follows from the angular cosine integral and \(B\le1\) follows from \(\widehat K_b\le\sum_i e_i\pi r_i^2/6<1/(4S_{\max})\) and the integral formula for \(w\).

Integrate in \(k\) over \([2^{-16},37.5]\) and \([37.5,2^{20}]\) using separate analytic formulas. For each panel of half-width \(d\), complex balls on the circumscribed square of the radius-\(4d\) disk certify modulus \(<10^6\), including the factor \(e^{4da\sqrt2}\) for the angular integral when needed. The positive 18-node Gauss rule integrates polynomials through degree 35. Cauchy's bound on the Taylor remainder and positivity of both integrals and weights give total error at most
\[
 2\,(\text{length})\,10^6\,4^{-36}(4/3).
\]
For the second derivative allowance multiply this by \((40a)^2\) on the low panels. Moments of the three weights \(w,wB,wB^2\) at the quadrature nodes implement the real \(J_0\) lower polynomial through index 45. The odd-index cosine sum is a global lower bound by integrating the alternating inequalities starting from \(\cos x\le1\) twice per step, then averaging over angles. The analytic error estimate is for the true integrand. Polynomial substitution only lowers its positive-weight node sum.

For \(E_0\) use the head bound \(1+\log(1+\sqrt{S_{\max}}/(\pi u))\) and tail bound \(2S_{\max}/(\pi u)^2\). For \(W_j^+\), retaining levels through 12 lowers \(D_j\), enough on the integrated interval. The head allowance in the code conservatively keeps only \((1-p_j)e^{-\sigma^2k^2}\) in the denominator. The full law also gives \(D_j\ge e^{-\sigma^2 k^2}\). Beyond \(U=2^{40}/(4\pi)\) put \(T=4\pi\sigma^2,\ \alpha=\log4/\log\rho_j\). Taking level \(\lceil\log(Tu)/\log\rho_j\rceil\) in the actual infinite law gives \(D_j\ge(3p_j/4e)(Tu)^{-\alpha}\). Integrate \(2\log(1+\pi u/\sqrt{m_0})/(\pi u)^2\) times this inverse bound and \((1-s_j)^2\), using \(\log(1+cu)\le\log(1+cU)+\log(u/U)\). Row zero has no tail.

## 6. Outward bounds

| Quantity | Upper used |
|---|---:|
| Tangent intercept | 0.914494220 |
| Record normalizer | 0.247081061 |
| Integrated envelope of 1,287 planes | 2.317574823 |
| Total | **< 3.479151** |

The six primary runs are recorded in the certificates directory. Their printed total encloses the calculated **upper sum**, with all the preceding one-sided allowances. The radius is not an error bar on the unknown optimum.
