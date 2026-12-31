# Positive caps and a scalar entropy dual

**Result.** Write \(A=4\pi,\ X=S_0 L/\pi^2,\ B=\sqrt{AX},\ Y=S_0 L\).
For the zero-dipole probability channel,
\[
 H_*(X)\le U_* Y^{1/3}+R(X),\qquad U_*<6.18531119,
\]
\[
 R(X)=\sum_{\ell=2}^\infty(2\ell+1)
 \min(1,18/(5\ell^2))\,G_1(X/W_\ell)
 =O(1+\log^2(2+X)).
\]
Here \(W_\ell=(\ell-1)\ell(\ell+1)(\ell+2)\),
\(G_1(n)=g((\sqrt{1+4n}-1)/2)\) and
\(g(v)=(1+v)\log(1+v)-v\log v\). The leading constant applies to arbitrary nonnegative subprobabilities, including variable dipoles, by the last section. The finite remainder matters when inverting the bound.

## Entropy inequality for a frame

Use the real one-particle space with its usual complexification. If
\(\int |v\rangle\langle v|\,d\omega=I\), a finite ensemble of real displacements \(a_i\) obeys
\[
 S(\rho)\le\int \|v\|^2 S\big(\{p_i,\langle a_i,v\rangle/\|v\|\}\big)\,d\omega .
\]
Inside the entropy on the right is a one-mode coherent ensemble. Zero vectors contribute zero. For a finite normalized frame with weights this is the geometric case of [De Palma and Trevisan, Theorems 1 and 3](https://arxiv.org/abs/2105.05627). Apply each real unit row to both quadratures. The maps preserve the canonical commutation relation for the output and the weighted sum of their transpose products is the identity. The classical Gaussian determinant constant is zero on the log scale. Indeed, for each compression, concavity of log gives \(\log\det(B_i V B_i^t)\ge {\rm tr}(B_i\log V B_i^t)\), and \(V=I\) attains equality.

For a continuous frame project the rows to the finite real span of the actual signals first. For the displayed inequality, replacing the projected norm by the full norm is justified as follows. If \(S(t)\) denotes the entropy after scaling the one-mode amplitudes by \(\sqrt t\), strong subadditivity for three splits of intensities \(x,y,z\) gives \(S(x+y)+S(y+z)\ge S(y)+S(x+y+z)\). Each subset is unitarily equivalent to its combined mode and vacua. Thus \(S\) is concave by midpoint concavity and finite-Gram continuity. Since \(S(0)=0\), \(a^2 S(1/a^2)\) increases with \(a>0\). The projected rows give an identity resolution there. Their squared norms integrate to the dimension. Push that finite measure to unit directions and preserve simultaneously the matrix average and the average one-mode entropy by finite convex combination on the compact sphere. Continuity follows from the finite Gram formula. Thus the finite theorem applies with the **projected norm** in the inequality. We use only upper bounds on that norm below. This step avoids applying positivity to a harmonically truncated flux, which could take negative values.

## An almost exact resolution with a controlled spectral defect

Use harmonics orthonormal for area, so the displacement coordinates are \(B\mu(Y_{\ell m})/\sqrt{W_\ell}\). Put
\[
 \phi(u)=(1-u)_+^4\ (u\ge0),\quad f_{x,t}(y)=\phi((1-x\cdot y)/t),
 \quad 0<t<\infty .
\]
The row consists of \(\sqrt{W_\ell}\langle f_{x,t},Y_{\ell m}\rangle_{d\Omega}\), \(\ell\ge2\). Its pairing is \(B(\mu(f_{x,t})-\sigma(f_{x,t}))\) since the dipole vanishes. The common constant can be displaced away in each marginal. Define
\[
 I=\int_0^1u\phi'^2\,du=2/7,\quad
 D=8\pi\int_0^1u^2\phi''^2\,du=8\pi(144/105).
\]
The zonal trace-free Hessian identity in the paper gives
\[
 \|v\|^2=2\pi\int_{-1}^1(1-z^2)^2
 \phi''((1-z)/t)^2\,dz/t^4\le D/t.
\]
Also \(\int f_{x,t}(y)d\Omega_x\le 2\pi t/5\). Both inequalities include \(t>2\).

Give these rows measure \(d\Omega_x\,dt/(16\pi^2 I t)\).
By the addition formula the frame operator has eigenvalue
\[
 \rho_\ell={W_\ell\over16\pi^2 I}\int_0^\infty
 |2\pi\int_0^2 P_\ell(1-u)\phi(u/t)\,du|^2\,{dt\over t}.
\]
For clarity, let \(g_0(v)=-e^v\phi'(e^v)\) and put
\(dP(y)=|\widehat g_0(y)|^2dy/(2\pi I)\). This is a probability by Plancherel, with
\[
 \mathbb E_P y^2=I^{-1}\int_0^1 u(\phi'+u\phi'')^2du=4/5.
\]
The inner integral without \(2\pi\) tends to zero at both ends for \(\ell\ge1\). Its log-scale derivative is convolution with \(g_0\). In Fourier variables differentiation contributes \(iy\), and the other multiplier has modulus
\[
 \left|\int_0^2P_\ell(1-u)u^{s-1}du\right|
 =\left|\frac{2^s}{s}\prod_{j=1}^\ell\frac{j-s}{j+s}\right|,
 \qquad s=1-iy .
\]
The formula follows by Rodrigues and integration by parts first for large real part, then continuation to positive real part. Squaring telescopes to \(4y^2/[(\ell^2+y^2)((\ell+1)^2+y^2)]\). The single zero frequency has zero Lebesgue measure. Hence
\[
 \rho_\ell=\mathbb E_P
 \frac{W_\ell}{(\ell^2+y^2)((\ell+1)^2+y^2)},\qquad
 0\le 1-\rho_\ell\le\frac{2+2\mathbb E_P y^2}{\ell^2}=\frac{18}{5\ell^2}.
\]
The pointwise inequality is `frameDefect` in Lean. Complete the frame with the original harmonic rows of weights \(1-\rho_\ell\). For these rows after projection to the signal span, a row of norm \(a\le1\) contributes at most \(a^2G_1(n/a^2)\le G_1(n)\) by concavity, where \(n\) is the original second moment. Shell Jensen and the addition theorem give \(R(X)\). Up to \(1+X^{1/4}\) use \(G_1(n)\le g(n)\le 1+\log(1+n)\). Above this cutoff use \(g(n)\le n(2+\log(1/n))\) for \(n\le1\), or use this with the larger argument \(X/\ell^4\). These estimates give the stated remainder and an elementary series tail.

## Scalar certificate for nonnegative real amplitudes

Let \(z\ge0\) be a real coherent amplitude. For every \(\beta>0\) the one-mode entropy of a mixture is bounded by
\[
 S\le \beta\,\mathbb E z+\log Z(\beta),
\quad Z=1+\sum_{k=1}^{10}e^{-\beta d_k}
 + e^{-80\beta}\left(49+\frac1{1-e^{-\beta}}\right)
 + w\frac{e^{-4\beta}}{1-e^{-\beta}},\quad
 w=e^{G_1(1/4)}.
\]

Here is the complete construction of the observable behind the bound.

1. For \(0\le z\le4\) take the vacuum at energy zero. On Fock levels 1 through 60 use energy \(d_k\) on the ten orthonormal columns obtained by ordered Gram–Schmidt from [basis.txt](basis.txt), with the first line supplying the energies. On the other 50 directions use 80. For \(n>60\) use \(n+20\). This gives all the partition terms except the last. The entropy inequality is relative entropy to the Gibbs state, equivalently dephase in this basis and use classical Gibbs.
2. With the orthonormal columns \(u_{nk}\), write \(P_k(z)=\sum_{n=1}^{60}u_{nk}z^n/\sqrt{n!}\). The verifier proves positivity on \([0,4]\) of the polynomial
\[
 (1-10^{-8})\sum_{n=0}^{60}\frac{z^{2n}}{n!}
 -80\sum_{n=1}^{60}\frac{z^{2n-1}}{n!}
 +\sum_k(80-d_k)P_k(z)^2/z .
\]
The quotient is polynomial at zero. Each interval uses a midpoint Taylor shift and subtracts the absolute coefficient bound on all higher terms. Bisection closed 29 leaves. After multiplying by \(ze^{-z^2}\) this bounds the first block's expected cost by \((1-10^{-8})z\). The rest divided by \(z\) is at most \((3/2)\,81\cdot 16^{61}/(4\cdot61!)<10^{-8}\) by the term ratio, even dropping \(e^{-z^2}\). Thus the observable costs at most \(z\) pointwise.
3. For \(z>4\) split into unit bins starting at integers \(j\ge4\). The variance inside one bin is at most \(1/4\). The real Gaussian entropy bound gives \(G_1(1/4)\) there. The mixing entropy plus conditional entropies is an upper bound. Classical Gibbs on the block labels with weights given by the first partition and \(w e^{-\beta j}\) gives the displayed \(Z\).

The small finite basis was proposed by diagonalizing a weighted coherent mixture and optimizing trial costs. Only the decimal file and the verified inequalities matter. No optimality claim about the observable is needed.

## Integration and error accounting

For any positive \(\beta\) depending on \(t\), a projected cap row of norm \(a\) contributes at most
\(\beta a B\mathbb E\mu(f_{x,t})+a^2\log Z\).
Replace \(a\) by \(\sqrt{D/t}\), integrate \(x\), and use
\[
 m=\frac BA\frac{2\pi}{5\sqrt D}t^{3/2}.
\]
With \(A^{1/3}B^{2/3}=16^{1/3}Y^{1/3}\) the resulting upper coefficient is
\[
 U_*=\underbrace{16^{1/3}\frac{2D}{16\pi^2I}
 \left(\frac{2\pi}{5\sqrt D}\right)^{2/3}}_{K=1.37763314791698\ldots}
 \int_0^\infty [\beta(m)m+\log Z(\beta(m))]\frac{dm}{3m^{5/3}},
\]
where the two tails may be replaced by the following majorants. On the middle interval take the 9,984 log bins \([e^{j/128}, e^{(j+1)/128}]\), \(-6144\le j<3840\). `proposal` in [cert.cpp](cert.cpp) picks a positive binary slope. A floating calculation only selects a slope. The affine integral in each bin is then enclosed by Arb using the exact slope. For \(t_j=e^{j/384}\) it equals
\[
 \beta(t_{j+1}-t_j)+\tfrac12\log Z\,(t_j^{-2}-t_{j+1}^{-2}).
\]
At \(m<e^{-48}\) use \(\beta=-\log m\), \(\log Z\le100m\) from \(d_k>1.5,\ w<1.74\). At \(m>e^{30}\) use \(\beta=1/m,\ Z\le100m\) by \((1-e^{-x})^{-1}\le1+1/x\). The two contributions are bounded by \(151e^{-16}\) and \((32.5+\log100)e^{-20}/2\). The integral including these allowances is below \(4.4898100711\). The six runs give \(U_*=6.18531118156915\ldots\) for the majorized expression. This number is a dual bound.

## Variable dipoles, signed data and finite windows

For arbitrary positive subprobabilities pad to total mass one. To accommodate a variable dipole append three auxiliary coordinates \(B\mu(Y_{1m})/\sqrt{2}\). Give their cap rows coefficients \(\sqrt 2\langle f,Y_{1m}\rangle\). The same multiplier integral with numerator 2 at degree one is at most \(1/2\). The extra squared row norm is at most \(2\|f\|_2^2\le 8\pi\), and also at most \(4\pi t/9\). The completion costs \(O(\log(2+X))\). Tracing the extra three modes contracts the pure-state ensemble. For fixed rescaled \(m\), \(t\to0\) so the change in the normalized cap bound tends to zero. For \(t\ge1\) use \(\|f\|_2^2=O(1)\) only after removing the constant. In fact \(|f-1|\le8/t\) there, so the degree-one squared norm is \(O(t^{-2})\). Thus the enlarged norm is everywhere at most a fixed multiple of \(\sqrt{D/t}\), proving domination under the integrable majorant. This gives the same leading coefficient.

For a signed signal with fixed zero mass and dipole and mean variation at most one, the same proof with absolute amplitudes and the \(\sqrt{\hat N}\) observable gives \(3g(m/3)\) in the integral. The resulting signed coefficient is \(K\,3^{1/3}\sqrt3\pi<10.812\) by integration by parts. With only a mean variation constraint the Gaussian second moment completion requires replacement, for example by single-mode absolute-moment bounds \(3g(\mathbb E|a|/3)\). Their shell mean amplitudes are bounded by \(\sqrt{X/W_\ell}\), so the correction still grows at most quadratically in the logarithm. This auxiliary estimate does not identify a photon channel with gravity.
