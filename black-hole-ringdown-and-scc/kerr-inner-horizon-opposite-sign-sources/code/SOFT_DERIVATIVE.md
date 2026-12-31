# A derivative bound for the soft shift

Over the entire closed spin bracket in [Critical spin](CRITICAL_SPIN_CERT.md) the calculation gives
\[
                  -6.164<S'(a)<-6.163 .
\]
This supplements the values at the endpoints. The [optical derivative](MONOTONICITY.md) has a separate proof. The following is an analytic reduction for [slope.cpp](src/slope.cpp), with the same current and continuation assumptions as [Proof](PROOF.md). The last section concerns the derivative of an infinite series.

## 1. Finite degrees

Use center \(a_0=0.949211779505\), half-width \(h=5\,10^{-11}\) and 110 first-kind Chebyshev roots. Throughout the disk \(|a-a_0|\le10^{-6}\) continue \(d\) from its positive value, \(w=(1+d)/a\). Then \(aw=1+d,\ H=0,\ K=4dw,\ \sigma=2w,\ X=4\pi w\). In particular
\[
 |d-d_0|<3.1\,10^{-6},\quad |w-w_0|<5\,10^{-6},\quad
 |dw-d_0 w_0|<6\,10^{-6}.
\]
These follow by differentiating \(d,w,dw\) on the disk, using \(|d|\ge0.314,\ |a|>0.949\). Here \(0.31463<d_0<0.31465,\ 1.38497<w_0<1.38499\).

For each \(2\le\ell\le20\) interpolate the numerator
\[
 N=\frac{g(J-K\kappa/(2\pi))(4d^2+4K^2)(4d^2+K^2)w^5}{16\pi b\kappa}
\]
and the two real components of \(A_\infty\). The soft summand is \(N/|A_\infty|^2\). Continue squared moduli and real components by reflection. The angular perturbation from any real node has norm below \(3\,10^{-5}\), so the verified inertia gaps give a simple holomorphic branch, \(|E|\le427,\ |Q|<440,\ |g|<10^6\) by the graph estimate in §3 of [Proof](PROOF.md).

Here are deliberately loose bounds on the analytic functions. In the two outgoing Frobenius series we have \(\mu,\nu\) equal to \(2,2+2iw\) in either order. The denominator \(2n(n+2\mu-2)\) has modulus at least \(2n^2\). In the notation of the radial header one has \(|A|<14, |B_0|<600, |B_1|<30\). Bound each next coefficient by the larger of the preceding two times
\[
 (1+31/n+1000/n^2)/2 .
\]
For \(n\le80\) we may replace this by \((1+34/n)^2\). The product is at most \(2^{228}\) by the binomial theorem. Thereafter the factor is below 0.8, giving geometric decay every two indices. Even after an Euler derivative, the two jets have entries below \(10^{75}\). Thus the squared determinant is below \(10^{301}\). The denominator in \(J\) has modulus above \(10^{-6}\) by \(H=0,\ |K-1.7431|<0.001\). The Starobinsky polynomial has modulus below \(10^{23}\) by substitution. With the angular and elementary factors these give \(|N|<10^{375}\).

For (2) in [Proof](PROOF.md) we have \(|L|>0.86,\ |A|<14,\ |C|<500\). At \(t=0.1\) the scaled regular recurrence has denominator at least \(0.8 n^2\) in modulus. The sum of the two lag factors, with a weight 2 on the earlier lag, is at most \(0.13(1+15/n+510/n^2)\). This is below 70 initially and below 0.5 after 20. Both entries of the initial Euler jet are below \(10^{40}\). For \(0.1\le t\le32\), use the log-coordinate frame in §3 with scale 24. Since \(H=0,\ B+L(A+2L)=3L,\ |t-L|>0.86,\ |t/(t-L)|<1.01\), its bounds satisfy \(u<0,\ v<60\). Growth is at most \(320^{30}\). At 32 the constants in §2.2 have \(\alpha>1,\ \beta<700\). This gives \(|A_\infty|<10^{160}\) and holomorphy by uniform convergence.

Ellipse \(10^4\) in the interpolation coordinate lies inside the disk. If the sup bound is \(M\), the absolute function and first derivative errors in that coordinate are each bounded by \(32 N_0^2 M\,10^{-4N_0}\) for \(N_0=110\). Indeed each omitted coefficient is bounded by \(2M\,10^{-4j}\), and both the original and its alias have derivative at most \(j^2\). Sum the geometric second moment from \(N_0\). The code checks this is below \(10^{-42}\) even with \(M=10^{375}\). Enclose the value by the constant coefficient plus the absolute rest and the derivative by coefficient one plus the \(j^2\)-weighted rest, including the interpolation error and dividing by \(h\) for a spin derivative. Perform the quotient rule only after the real squared denominator is bounded away from zero.

## 2. Analytic end of the degree sum

The small real tail in [Proof §6](PROOF.md) alone gives no derivative estimate. Here we control the continuation on the same complex disk. For \(\ell\ge21\), the bounded perturbation of the spherical operator has norm below 7. A circle of radius \(\ell\) about \(\ell(\ell+1)\) separates the branch. Consequently
\[
 |E-\ell(\ell+1)|\le7,\qquad |g|\le4\ell^4.
\]
Use the Riesz projection bound \(\ell/(\ell-7)\) and the graph bound \(1+\ell(\ell+1)+14\) for the latter.

At \(Y=0\) the exact trace formula reduces the soft summand to
\[
 S_\ell=\frac{g e^X(2e^{-X}-\mathcal T)}{8\pi^2 b(e^{2X}+M)}.                 \tag{6}
\]
In the contour formula of [Proof §5](PROOF.md), restore the factor \(w^2\), take \(\cosh h_c=4\) and a constant frame \(\sqrt{\ell(\ell+1)}\). The sum of its square and the potential has modulus below 50. For example the polynomial terms cost at most \(7+7(1.39)^2+1/4+16(0.315)(1.39)(1.72)+16(0.44)^2\), and the poles cost at most \(((4(1.39)+2)^2+4+1/2)/6\), using \(\sigma=2w\). Hence \(|2e^{-X}-\mathcal T|\le2e^{50\pi/21}+2e^{-17}<5000\).

### Vertical comparison on the complex disk

For the first vertical solution use \(s=2,\tau=1\). For the reflected conjugate of the second use \(s=-2,\tau=-1\). Write \(C=\cosh v,\ S_v=1/C,\ H_v=\tanh v\). The equations in the normalized vertical coordinate are \(\phi''=P\phi\), where
\[
\begin{split}
 P={}&E+1/4+(a^2-4-4H_v^2)w^2+(wdC)^2
    +(\sigma^2-15/4)S_v^2+2swd\sinh v+2s\sigma S_v H_v\\
 &+i\tau(4w\sigma S_v H_v-4w^2d\sinh v-4sw S_v^2).
\end{split}
\]
This is the substitution \(\theta=\pi/2-iv\) in the signed current analysis, conjugating the coefficients for the second solution. Normalize the recessive solutions by \(e^{-z}z^{-s-1/2+2i\tau w}\) with \(z=wd e^v/2\) and powers continued from positive real \(z\). In this normalization the normalized Wronskian gives
\[
 |M|=\tfrac12 |e^{\pi\sigma}|
       \left|\phi'_+(0)\phi_-(0)+\phi_+(0)\phi'_-(0)\right|.
\]
To see continuation of the formula, on the real slice the omitted two asymptotic constants are \(e^{iw-\pi w}i^{-s}w^{s-2iw}\sqrt{wd}\) and the conjugate for the other spin. Their product is \(e^{-2\pi w}wd\). At zero the two ray derivatives have opposite orientations in the radial Wronskian. This gives the displayed expression before taking absolute values up to a fixed sign, with \(X-2\pi w=\pi\sigma\). Use that analytic expression for \(M\) in (6).

Holomorphy follows also from the vertical equation itself. For large positive real \(z\), division by \(z^2\) gives drift \(1/z\) and potential \(1+2(s-2i\tau w)/z+O_\ell(z^{-2})\). Factoring out the prescribed profile \(F\) leaves a residual \(O_\ell(z^{-2})\). Integrate the equation for the remaining factor twice from infinity with integrating factor \(zF^2\). Its quotient at \(y\ge z\) over its value at \(z\) is bounded by \(C e^{-(y-z)}\) for large \(z\). The integral map has norm \(O_\ell(1/z)\) uniformly on the disk. Iteration and ordinary continuation to \(v=0\) give the analytic normalized solutions, including the differentiated asymptotic. The following path is used only for modulus estimates.

Set \(v=x-i\arg(wd)\chi(x)\), \(x\ge0\), with \(\chi=10x^3-15x^4+6x^5\) up to 1 and 1 thereafter. Apply the equation to \(\phi(v(x))/\sqrt{v'(x)}\), preserving its jet at zero. Its potential is
\[
 P_*=(v')^2 P-v'''/(2v')+3(v''/v')^2/4.
\]
Let \(Z=|wd|e^x/2,\ s_*=s+2\tau\Im w\). Then
\[
 \Re P_*\ \ge\ 0.999\ell(\ell+1)-90 + Z^2+2s_*Z .
\]
For \(x\le1\), \(|\arg(wd)|<2\,10^{-5}\), so \(|v'-1|<4\,10^{-5}, |v''|<0.0002, |v'''|<0.0013\) on the smooth pieces. Use \(|S_v|,|H_v|<1.001,\ |wd C|<0.69,\ |wd\sinh v|<0.53\) to get \(|P-\ell(\ell+1)|<83\), while \(Z^2+2s_* Z<3\). For \(x\ge1\), \(wd C=Z+J_0,\ wd\sinh v=Z-J_0,\ |J_0|\le0.22e^{-x}\). The terms \(Z^2+2s_*Z\) are exact in the real part. Using \(|S_v|\le0.65,\ |H_v|\le1.001\) the remaining terms differ from \(\ell(\ell+1)\) by less than 60.

Take \(n=0.52\ell,\ c=0.315\ell\). A positive comparison function is
\[
 B_s=e^{-Z}Z^{-s_*-1/2}(1+c/Z)^n .
\]
Its second \(x\)-derivative divided by itself, less \(Z^2+2s_*Z\), is at most
\((n+3)^2+2nc+n/4\). This is smaller than \(0.999\ell(\ell+1)-90\) at 21 and the difference increases thereafter. Apply the modulus Wronskian comparison of [Proof §4](PROOF.md) to each solution. The ratio tends to one at infinity, so its value is at least one and its outward logarithmic derivative is nonpositive. At zero each inward logarithmic slope of the modulus is at least \(Z+s_*+1/2+nc/(Z+c)>8\). The real parts add in the Wronskian. Since \(s_{*,+}+s_{*,-}=0,\ Z(0)<0.22,\ 1+c/Z(0)>30,\ \pi\Re\sigma>8\), it follows that
\[
                   |M|\ge e^8\,30^{1.04\ell}.
\]
This exceeds \(2|e^{2X}|\) everywhere on the disk. There is no transmission pole there for these terms.

### Summation

Together the estimates give
\[
 |S_\ell|\le 4\ell^4\,e^{18}\,5000\,e^{-8}\,30^{-1.04\ell}.
\]
The ratio is at most \((22/21)^4\,30^{-1.04}\). Cauchy's derivative estimate on radius \(5\,10^{-7}\) at any spin in the bracket now bounds the derivative of the omitted sum. The code evaluates the geometric sum and charges less than \(9.76\,10^{-13}\). This argument uses the complex bounds only on the tail. It requires no nonvanishing assertion on a large disk for the low-degree exterior denominators.
