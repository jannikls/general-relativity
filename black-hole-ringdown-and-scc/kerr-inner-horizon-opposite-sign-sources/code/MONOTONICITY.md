# A uniform derivative enclosure on the bracket

The main issue with differentiating a small numerical error is that it need not have a small derivative. Here we use an analytic estimate for the whole integral up to a fixed frequency in a rescaled coordinate. Its sup bound can be very large. Fourteen values and a differentiated interpolation remainder suffice. The remaining frequency tail has its own derivative bound.

Use [Proof](PROOF.md) and [the vertical continuation](SOFT_DERIVATIVE.md), including the current and recessive-solution assumptions in [Scope](SCOPE.md). The auxiliary C++ program is [guard.cpp](src/guard.cpp). All estimates below refer to the two polar azimuths. This section gives the quantitative bounds in place of the unspecified constants in [the regularity argument](OPTICAL_REGULARITY.md).

## 1. Choice of coordinate and analytic disks

Let \(a_0=0.949211779505\). In the optical integral set \(\omega=a_0 w/a\). Include \(a_0/a\) in the weight \(f\). The entire angular problem at fixed \(w\) is now independent of spin. In particular there is no need for a uniform angular eigenvalue gap at high frequency. Put \(d_0=\sqrt{1-a_0^2}\), and use subscript 0 for other quantities evaluated at \(a_0\). Recall the exact density
\[
 E_v=\frac{p e^X(e^{-4\pi\omega}+e^{-2\pi\sigma}-\mathcal T)}
                  {2\sinh Y\,(e^{2X}+M)},\qquad \mathfrak D=e^{2X}+M.
 \tag{1}
\]
The ratio through \(Y=0\) is continued. The signed transmission equals \((e^{2X}-1)/\mathfrak D\). For real parameters \(M\ge-1\). This follows from the reflection formula and \(R_{\rm refl}\ge0\), using \(\mathfrak D>0\). The sign of \(M\) after proving a large modulus follows from this same bound.

Use the large testing disk \(|a-a_0|\le\rho=0.0004\). Our integration disks have much smaller radii. For \(w\le12\) use \(R=2\,10^{-8}\) about \(a_0\). For \(w\ge12\) use \(10^{-8}/w\) about **each** real \(a_r\) within \(10^{-10}\) of \(a_0\). This covers the interpolation points and the bracket. Denote the center by \(a_r\) also for the first disk. The following denominator estimate is sufficient throughout these smaller disks:
\[
 |\mathfrak D|\ge \tfrac14 e^{2X_r}.                                    \tag{2}
\]
For \(\ell\ge60,\ \ell\ge15w\) we will gain a further factor \(e^\ell\) in (2). The arguments use the vertical representation of \(M\) on the large disk. The normalized solutions are holomorphic there by the Volterra construction for each fixed \(w>0,\ell\). The taper is used only to estimate their magnitudes.

## 2. Numerical tests for the vertical pair

Write \(L=1\) or \(w\), \(W=w/L,\ u=1/L,\ e=E/L^2,\ \Omega=\omega/L,\ \Sigma=\sigma/L\). Use the vertical formula of [Soft derivative §2](SOFT_DERIVATIVE.md) for \(s=\pm2,\ \tau=s/2\), with the general \(\sigma\). Now use \(v=x-i\arg(\omega d)\chi(x/2)\) with the same quintic, so the taper ends at 2. This retains the initial value and first derivative. Let
\[
 Z=|\Omega d|e^x/2,\quad Z_c=\Omega d e^v/2,\quad J=\Omega d e^{-v}/2,
 \quad b_s=su-2i\tau\Omega .
\]
Before the Liouville correction the scaled vertical potential is
\[
 Z_c^2+2b_s Z_c+R_s,\qquad
 R_s=e+u^2/4+(a^2-8)\Omega^2+B_0\operatorname{sech}^2v+
 B_1\operatorname{sech}v\tanh v+2Z_cJ+J^2-2b_s J,
\]
\[
 B_0=4\Omega^2+\Sigma^2-15u^2/4-4i\tau s u\Omega,\qquad
 B_1=2su\Sigma+4i\tau\Omega\Sigma .
\]
Let \(P\) denote the scaled transformed potential. On the taper multiply by \(v'^2\) and add \(u^2[-v'''/(2v')+3(v''/v')^2/4]\).

The disk bounds used by the program follow by the triangle inequality, \(d^2=1-a^2\), \(d_0>0.3146\), \(|d-d_0|<0.00122\), and \(|a|>0.9488\). In particular
\[
 |\Omega-W|\le0.00043W,\quad |a^2-a_0^2|<0.00077,\quad
 |\Sigma-\Sigma_0|\le0.005|\Sigma_0|+0.003(W+u).
\]
The relative change of \(\Omega d\) is below 0.0044. Put \(y=0.0046\). The argument has magnitude below \(0.0045\). Relative errors \(y,2y\) about the real \(Z,|\Omega d|e^{-x}/2\) cover \(Z_c,J\), respectively. For \(2Z_cJ\) the program uses relative radius \(2y\) about its original value. The complex hyperbolic functions differ from their real-axis values by at most \(y\operatorname{sech}x\) and \(y\operatorname{sech}^2 x\), respectively, by integrating the derivatives over the imaginary displacement and using \(|\cosh v|\ge\cosh x\cos(0.0045)\). The taper correction costs at most 0.0094 times the uncorrected modulus plus \(0.018u^2\), by the three derivative bounds \(0.9375,1.45,7.5\) for the scaled quintic.

### Two tests

A positive lower bound on \(\Re P\) for both legs implies \(M\ne0\) on the large disk by the modulus comparison. Beyond \(x=5\), \(Z_c=Z\) and the minimum of the two growing powers is at the left endpoint when \(Z+\Re b_s>0\), and is always at least \(-\min(0,\Re b_s)^2\). The code uses the latter for the small-frequency test. Positivity persists for every higher angular energy because \(\Re v'^2>0\).

For an upper bound on \(\log|M|/L\), use a positive, continuous piecewise linear frame \(k(x)\) up to 5, followed by \(k=Z\). Use the vector \((\sqrt{Lk}\phi,\phi'/\sqrt{Lk})\) for the transformed solution, with derivative in \(x\). The largest Hermitian eigenvalue of the system in either direction divided by \(L\) is
\[
 \mu=\sqrt{(uk')^2+|P+k^2|^2}/(2k).
\]
Compute an upper integral on 100 or 200 intervals by enclosing \(P\) on each whole interval and \(k\) by its endpoint hull. The frame choices use binary64 only as seeds. A jump costs \(|\log(k_{\rm left}/k_{\rm right})|/2\) in log norm. At zero allow this cost between the initial frames of the two columns when estimating the Wronskian. Using the full jump costs after division by \(L\ge1\) is conservative.

At infinity the product of the two normalized jet norms is asymptotic to \(2e^{-2LZ}\) since the two power exponents cancel in the frame. The factor 2 cancels the Wronskian half. Thus an upper bound is
\[
 \pi\Re\Sigma-2 Z(0)+\sum_s\int_0^\infty(\mu-Z-\Re b_s)\,dx
\]
plus jumps. In the last integral the subtracted constant terms add to zero across the legs. Beyond 5 the integrand is at most \((u^2/8+|b_s|^2/2+\sup|R_s|/2)/Z\), by the triangle inequality and square root concavity. Its integral uses \(1/Z(5)\). This proves the formula in the function named upperM.

### Coverage

The guard logs report the positive and upper-bound tests separately. Subdivision bisects the same real coordinate on both children. Each initial rectangle must either pass or contribute two children, checked by counting calls, accepted leaves and initial boxes.

* Below \(w=1/4\) use the lowest eigenvalue and 50 panels for each azimuth. Positivity suffices for all higher eigenvalues. The small test gives \(\Re P>0.79\) including the end.
* On \([1/4,1.6]\) take \(L=1\) with initial frequency step 0.05. Enclose eigenvalues of degrees two through six from a verified central eigenvalue and the perturbation norm \((2+ w_{\rm hi})\Delta w\). Degree six must pass positivity, covering all higher degrees. For \(m=2,\ell\ge3,w\le0.799\) require positivity also at the lower degrees. In any cell using the upper test require \(\log|M|<2X_0+8\), except for \(m=2,\ell=2,w\le0.8\) where the required bound is 8.
* Above 1.6 take \(L=w\), with \(u\) from \(1/12\) to \(5/8\) in 12 slabs and from 0 to \(1/12\) in three slabs. Min-max gives \(e\ge6u^2-4a_0u-a_0^2>-2\). Cover \([-2,32]\) in steps of two, and require positivity at 32 for every larger energy. In the upper test require \(\log|M|<2X_0+8\) in the first range and \(\log|M|<2X_0-0.1w\) in the second.
* On the exceptional degree-two band \([1/4,0.8]\), check \(\mathfrak D(a_0)>1\) directly. By (3) of [Proof](PROOF.md) this is \((e^{2X_0}-1)/K_0\) divided by the exterior ratio. Use \((e^z-1)/z\ge1/(1+\max(0,-z))\), valid by the elementary exponential inequality. Use 22 equal panels with the same amplitude interpolant and derivative displacement test as the optical integral. The lower bound reported as DEN exceeds 1.12. This removes any need to presume a small superradiant amplification.

## 3. From the tests to nonvanishing

First set aside \(\ell\ge60,\ \ell\ge15w\) and \(w<10^{-9}\), treated below. When \(m=2,\ell\ge3,w\le0.799\) the real \(M\) is positive. The same argument applies for \(m=2,\ell=2,0<w\le1/4\) by the small test. Positivity of the vertical potentials precludes zeros all the way from small positive frequency where \(M>1\). Continuity at fixed spin along the real angular branch suffices. For \(m=-2\) or \(w\ge0.799\) we have \(e^{2X_r}>50\). Thus the real denominator is at least \(0.98e^{2X_r}\) there. In the exceptional band use \(\mathfrak D(a_0)>1\) and \(M\ge-1\), hence \(\mathfrak D(a_0)\ge\max(1,e^{2X_0}/2)\).

In the upper test at \(w\le12\), Cauchy's estimate for the Taylor coefficients gives
\[
 |M(a)-M(a_0)|\le \frac{R}{\rho-R}\sup|M|<0.15
\]
times \(e^{2X_0}\) on ordinary cells and the same absolute bound on the exceptional band. At \(w\ge12\), use \(|M|\le e^{2X_0-0.1w}<0.31e^{2X_r}\) directly. Variations of \(2X\) from the integration disk center are below 0.001 by the elementary formulas. This proves (2) when using the upper test.

### A bound for the analytic logarithm in the positive test

Here \(M\) has no zero on the large disk. Write \(B=\ell+20w+30,\ Z=|\omega d|e^x/2\) without scaling. On this disk
\[
 |P-Z^2-2b_sZ|\le B^2,\qquad |b_s|\le B/8.
\]
For instance \(|E|\le\ell(\ell+1)+4w+w^2,\ |\sigma|\le6.5(1+w),\ |J|\le0.159w\). The two hyperbolic moduli are below 1.001. On the taper \(Z<1.17w\). Substitution into §2, including the taper and the difference \(Z_c-Z\), bounds the remainder by \(1.02(\ell+1)^2+120(1+w)^2\), at most \(B^2\) since here \(\ell\le\max(60,15w)\).

Use a constant frame \(B\) until \(Z=B\), then the frame \(Z\). Up to the change, \(\mu\le B+Z^2/(2B)+|b_s| Z/B\). After it, use the same end bound as above. With \(Z(0)>0.156 w\) this gives
\[
 \log |M|\le H=21(1+w)+2.25B\log(B/(0.156w))+2B .
\]
For \(10^{-9}\le w\le1\) use \(B\le110\), for \(1\le w\le12\) use \(B\le450\), and above 12 use \(B\le37.5w\). The resulting bounds are \(H<9400\) on the compact part and \(H<600w\) on the infinite part. In the exceptional band \(H<1000\).

Apply the Schwarz argument in [Optical regularity §2](OPTICAL_REGULARITY.md) on radius \(0.000399\) about \(a_r\) to a branch of the logarithm. Its change is bounded by
\[
 \tau (H+1-\log |M_r|),\qquad \tau=2r/(0.000399-r)
\]
where \(r\) is the integration disk radius. If \(|M_r|\ge0.01\) the change is below 1 and in the exceptional band below 0.102. If \(|M_r|<0.01\), then \(|M(a)|\le |M_r|^{1-\tau}e^{\tau(H+1)}<0.03\). For positive \(M_r\ge0.01\) the continued real part is positive. For smaller positive \(M_r\) and possibly very small \(e^{2X_r}\), use the same split at \(0.01e^{2X_r}\) instead when \(X_r<0\). The exponent change bound stays below 1 since \(2X_r>-39\), and the small case costs less than \(0.03 e^{2X_r}\).

If \(M_r<0\), then \(|M_r|\le1\). For \(e^{2X_r}>50\) its continued modulus is at most 3. On the exceptional band its change is below 0.12, using the preceding split at 0.01. Together these prove (2).

### The two ends set aside above

For \(\ell\ge60,\ \ell\ge15w\) work directly on the small integration disk. Use \(Z=|\omega d|e^x/2\). The scaled formula of §2 with \(L=1\) gives
\[
 \Re P\ge0.70\ell^2+Z^2+2\Re b_s Z .
\]
For clarity, \(|\sigma|\le0.54\ell\), \(|\Im\sigma|<10^{-6}\ell\), \(\Re(\sigma^2\operatorname{sech}^2 v)\ge-10^{-5}\ell^2\). Use \(|\operatorname{sech}v\tanh v|\le0.501\) and \(E\ge\ell(\ell+1)-4w-w^2\). The remaining constant and hyperbolic terms after removing \(E\) and the nonnegative square cost less than \(0.20\ell^2\) downwards, by \(|J|\le0.159w\), \(|b_s|\le2+2.01w\) and \(w\le\ell/15\). The taper costs less than \(0.01\ell^2\) on this smaller disk.

Use the positive comparison of [Soft derivative §2](SOFT_DERIVATIVE.md) with \(n=0.52\ell,\ c=0.315\ell,\ s_*=\Re b_s\). Its excess quotient is at most \((n+3+10^{-7}\ell)^2+2nc+n/4<0.70\ell^2\). Here \(1+c/Z(0)>30\) and the sum of the two initial inward slopes exceeds \(2Z(0)\). Hence
\[
 \log |M|\ge \pi\Re\sigma-2Z(0)+1.04\ell\log30>2X_r+\ell .
\]
For the last inequality use \(2X_r-\pi\Re\sigma<32.6w+19\) and \(2Z(0)<0.316w\). This proves (2) with the extra \(e^\ell\) factor.

For \(w<10^{-9}\) and the remaining degrees use the small test on the integration disk. When \(x\ge5\), \(E\ge6-5\,10^{-9}\), \(|\operatorname{sech}v|<0.014,\ |\sigma|<6.1\), so the constant remainder above \(Z^2+2\Re b_s Z\) exceeds 5.8. For \(Z\ge2\) the two comparisons of [Proof §4.2](PROOF.md) give values at 2 above 0.004 and positive inward derivatives. For complex parameters use the powers \(-\Re b_s-1/2\) instead of \(-s-1/2\), differing by less than \(10^{-10}\). Their quotient excess remains below 5.1 by direct differentiation. Propagate down to \(Z=0.1\) by positivity, then to \(x=5\) with potential at least 4 for length exceeding 15. Both values and inward derivatives at 5 exceed \(0.001 e^{30}\) and can only increase before reaching zero. It follows that \(|M|> e^{\pi\Re\sigma}10^{-6}e^{60}>2e^{2X_r}\). In particular on the real slice \(M>1\) at small frequency, as used in the continuity argument.

## 4. A trace bound for all degrees

Use the contour in [Proof §5](PROOF.md), at height with hyperbolic cosine \(H\), and a constant real frame \(L A\). Keep \(L,u,W\) as in §2. Use \(L=1\) below 12 and \(L=w\) above. At the real center \(a_0\) set
\[
 e_0=6u^2-4a_0 Wu-a_0^2 W^2,\quad b=7W^2-u^2/4-e_0,
\]
\[
 J=4d_0W\sqrt{W^2+u^2}H+d_0^2 W^2(H^2-1/2)+
 \frac{\Sigma_0^2+4W^2+17u^2/4}{\sqrt{H^2-1}} .
\]
Then \(|\mathcal T|\le2e^G\) with
\[
 G/L\le\pi (|A^2+b|+J+0.01)/A .
\]
Indeed \(|z|\le H\), the mean of \(|z|^2\) is \(H^2-1/2\), and \(|1\pm z|^{-1}\) has mean \(1/\sqrt{H^2-1}\) by the elementary cosine integral. The pole numerators at real parameters cost at most their squared complex magnitudes before adding \(u^2/4\). Since \(E/L^2\ge e_0\), absorb the upward energy shift into the frame square as in [Proof §5](PROOF.md). This works also at complex spin because the angular operator is fixed.

The allowance 0.01 covers the change of the scaled potential on the integration disks. For \(H\le16\), use \(|d-d_0|<7\,10^{-8}, |\Omega-W|<3\,10^{-8}W,\ |\Sigma-\Sigma_0|<4\,10^{-6}(W+u)\). One can check the bound with \(W\le12,\ u\le1,\ |\Sigma_0|\le83,\ |1\pm z|\ge1\). For example each squared pole changes by at most \((2(83+24+2)+0.001)0.000053\), but for the actual denominator use \(1/[2(H-1)]\). For \(H=2\) or any height a sharper direct bound is
\[
 |\Sigma-\Sigma_0|\le(6\,10^{-8}W+4\,10^{-8}u)/0.314+
             (7\,10^{-8}/0.314)|\Sigma_0| < 2.2\,10^{-5} .
\]
The two poles together thus cost less than 0.0051, the constant term less than 0.00007, the linear term less than 0.001 and the quadratic term less than 0.002. These bounds also apply for the high-frequency disks about nearby real centers.

The numerical test takes the best certified bound among eight heights on each of 2400 frequency intervals below 12 and 100 inverse-frequency intervals above it. With \(Y_0=\pi(\sigma_0-2w)\) the tests give
\[
 G-X_0-|Y_0|<20\quad(w\le12),\qquad
 G-X_0-|Y_0|<-5w\quad(w\ge12).
\]
The recorded upper bounds in the second range are below \(-5.56w\), allowing the changes in the exponent when moving the center. In fact (1) with (2) involves \(\Re X-2X_r-|\Re Y|\) in place of \(-X_0-|Y_0|\). For the compact part the change is below 0.001. Above 12 the scaled change is below 0.001.

## 5. Integrable majorants with explicit constants

On the compact part the absolute prefactor including the Jacobian is below 0.36. The elementary thermal bound is
\[
 |p/(2\sinh Y)|\le (|p|+0.1)e^{-|\Re Y|}.
\]
For \(|\Re Y|\ge0.1\), use \(|\sinh Y|\ge\sinh|\Re Y|\), \(|\Im Y|<0.001\) and \(2x/(e^{2x}-1)\le1\). Below 0.1 use the power series bound on \(Y/\sinh Y\) and \(|\kappa|<0.24\). For the high-frequency part \(\Re Y\) is uniformly large and the same estimate holds directly with \(2w\) in place of \(|p|+0.1\).

Write the factor supplied by the large-degree improvement of (2) as \(q_\ell=e^{-\ell}\) for \(\ell\ge60,\ell\ge15w\) and 1 otherwise. For each azimuth,
\[
 \sum_\ell g q_\ell\le
 \begin{cases}
 10^6 & (w\le1),\\
 9\,10^7 & (1\le w\le12),\\
 51000 w^3 & (w\ge12).
 \end{cases}
\]
Use \(g\le13(\ell+w)^2\), the sum of squares up to 60 in the first case, and the number of terms times the largest square in the others. The exponential remainder is bounded by the first term multiplied by two.

After extracting \(4q_\ell (|p|+0.1)\) using (1) and (2), the joint trace costs at most \(2.01 e^{20}\) on the compact part. The first exponential costs at most 1.01 as \(X_0+|Y_0|\ge0\). For the second exponential the adverse exponent is \(-X_0-|Y_0|-2\pi\sigma_0\). It is nonpositive except possibly for \(m=2,w\le1\), where it is \(-2X_0\le 38-52w\). Allow a factor 1.01 for changes. In that exceptional integral \(|p|+0.1<1.5\), and throughout the compact part it is below 14. Consequently the holomorphic contribution \(F\) from \(w\le12\), including the full degree sum, satisfies
\[
 |F|\le 0.36\cdot 4\left(
  10^6\cdot1.5\cdot1.01\,e^{38}/52+
  2\cdot12\cdot9\,10^7\cdot14(2.01 e^{20}+2.02)\right)<2\,10^{21}.
\]
All changes of a spin parameter under the integral are justified by the common majorants and continuity or Cauchy's formula.

Above 12 both elementary exponentials after normalization are bounded by \(e^{-5w}\) and the trace costs at most \(2e^{-5w}\). A common bound on the summed integrand is \(5\,10^6 w^4 e^{-5w}\). The derivative costs a further factor \(10^8w\) by Cauchy on the high-frequency disks. Writing \(C_{\rm opt}=F+H_\infty\), we have on the real interpolation range
\[
 |H_\infty|<10^{-14},\qquad |H_\infty'|<10^{-6}.
\]
For either integral use \(12^j e^{-60}/(5-j/12)\) for the integral of \(w^j e^{-5w}\) from 12. This estimate needs no common holomorphic extension of the infinite frequency tail.

## 6. Differentiated interpolation with exact arithmetic

Take \(t=10^{12}(a-a_0)\) and nodes \(t_i=\pm9,\pm27,\pm45,\pm60,\pm72,\pm80,\pm84\). The primary bracket is \(t\in[-45,45]\). The two endpoints come from the three fine runs. The other twelve values are supplementary full integrals from linux-A at both precisions. Each value used in [monotone.py](src/monotone.py) is the interval for the directed raw subtraction plus the interval for the soft shift, widened by \(10^{-14}\) for the removed high-frequency tail. The optical value and sum of all 259 cells plus initial budget are checked separately for overlap. The addition recovers the optical value without the extra decimal conversion cost of printing that value at low relative resolution.

Let \(P\) interpolate the exact \(F\) at the nodes. Let \(d_j>0\) run over the seven positive node offsets in spin units, \(D=45\,10^{-12}\), \(h_j=\max(d_j^2,D^2-d_j^2)\). The nodal polynomial in the centered spin coordinate is \(Q(z)=\prod_j(z^2-d_j^2)\). For real \(|z|\le D\), \(|Q|\le\prod h_j\), \(|Q'|\le(\prod h_j)\sum 2D/h_j\). Differentiating the Cauchy interpolation remainder on the circle of radius \(R\) gives
\[
 |F'-P'|\le
 2\,10^{21}\frac R{R-D}
 \prod_j\frac{h_j}{R^2-d_j^2}
 \left(\frac1{R-D}+\sum_j\frac{2D}{h_j}\right)<0.00121 .
\]
This estimate concerns the exact interpolant. Numerical node errors are treated separately by linear interval arithmetic.

Form the derivative of each cardinal polynomial exactly, including the factor \(10^{12}\). On each of six equal subintervals of \([-45,45]\), convert to the Bernstein basis of degree 12. On the unit interval the conversion of the monomial of order \(j\) uses coefficient \(\binom{k}{j}/\binom{12}{j}\) at index \(k\ge j\), by the binomial theorem. Apply each of the 78 linear functionals directly to the node intervals and use positivity and partition of unity. This gives
\[
 0.9259<P'<1.2782,\qquad 0.90<C_{\rm opt}'<1.30.
\]
The first, narrower interval uses the exact rational computation on the original node intervals. The separate Arb calculation starts with a rounded hull and adds interval rounding in the basis conversion. Its printed Bernstein lower bound on the first piece is about 0.9258883. Both computations imply the displayed optical derivative interval.

Combining [the independently bounded soft derivative](SOFT_DERIVATIVE.md) and this estimate proves \(7.06<R_{\rm raw}'<7.47\) on the whole bracket. In particular there is a unique zero in the open bracket. No assertion about additional zeros at remote spins follows from this argument.
