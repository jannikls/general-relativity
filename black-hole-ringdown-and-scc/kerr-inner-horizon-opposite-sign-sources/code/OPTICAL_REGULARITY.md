# Spin differentiation of the optical integral

Here is a qualitative regularity argument at the pole. It uses the same radial equation, sectorial normalizations, signed current and real mode stability as [Proof](PROOF.md). On a neighborhood of the small bracket the prescribed optical integral is smooth in spin. In particular a finite curvature bound exists on the bracket. The argument below provides **no numerical value** for that bound. The onset of the high-frequency estimates and the constants on the remaining compact part matter for [the quantitative monotonicity proof](MONOTONICITY.md).

## 1. Hold the angular operator fixed

In the integral change variable to \(c=a\omega\). Then \(d\omega=dc/a\) and for each \(c,\ell,m\) the angular quantities \(E,g,Q\) are independent of spin. Fix any real center \(a_r\) in \([0.9492,0.9493]\), let \(w=c/a_r\), and use \(\omega=c/a\) on a complex neighborhood. Write \(n=2+\ell+w\). All constants below are uniform in the real center and \(m=\pm2\). We have \(0.314<d_r<0.315\), \(|E|\le C n^2\), \(E\ge\ell(\ell+1)-4c-c^2\) and \(g\le13(\ell+w)^2\).

Use \(X,Y,K,p,\sigma,\mathcal T\) of [Proof](PROOF.md) at the moving frequency. Combining the signed trace identity with the vertical invariant gives
\[
 E_v=\frac{p e^X}{2\sinh Y}
              \frac{e^{-4\pi\omega}+e^{-2\pi\sigma}-\mathcal T}{e^{2X}+M}.
 \tag{7}
\]
The two sign changes when \(K<0\) or \(p<0\) are handled by the signed \(\Gamma\) and the signed hyperbolic functions. The factor \(p/\sinh Y\) has a removable singularity. For real \(K\ne0\) the denominator is positive by the sign of transmission. On compact sets with positive frequency the regular horizon jet and exterior amplitude of (3) give a continuous positive denominator through \(K=0\) by real mode stability. Indeed it is \((e^{2X}-1)/K\) divided by (3). Ordinary analytic parameter dependence on these compact sets follows from the same recurrence and damped limit as in [Proof §§2–3](PROOF.md), continuing reflected products. Alternatively use the vertical representation below. Thus every compact positive frequency region with finitely many degrees has a uniform complex neighborhood, possibly small.

## 2. A vertical bound on the logarithm

Use the vertical pair and the normalized Wronskian in [Soft derivative §2](SOFT_DERIVATIVE.md), replacing \(w\) there by \(\omega\) and retaining \(\sigma=(2\omega-am)/d\). The formula for \(P\) there did not use the soft specialization. Work initially on a disk of radius \(\epsilon n^{-2}\) with a small fixed \(\epsilon\). Use the same tapered path for modulus estimates. Beyond \(x=1\) set \(Z=|\omega d|e^x/2\). Then
\[
 P_*=Z^2+2(s-2i\tau\omega)Z+O(n^2).
\]
In fact \(\omega d\cosh v=Z+J_0,\ \omega d\sinh v=Z-J_0,\ |J_0|\le C w e^{-x}\). The remaining coefficients use bounded hyperbolic functions.

Normalize at \(Z=T=C_0 n^3\) with \(C_0\) large. The Volterra construction of [Soft derivative](SOFT_DERIVATIVE.md) is uniform there. The profile after division by \(Z^2\) leaves a relative residual at most \(C n^2/Z^2\). Its integrating factor ratio for \(y\ge Z\ge T\) has modulus at most \(e^{-2(y-Z)}(y/Z)^{Cn}\le e^{-(y-Z)}\). The double integral costs \(Cn^2/T\), less than \(1/2\) for suitable \(C_0\). The derivative in \(Z\) of the relative factor costs \(O(n^2/T^2)\). In particular both terminal jets, in \(x\), are bounded by \(C n^C e^{-T}\), since \(|\Im\omega|=O(1/n)\). This construction depends holomorphically on the parameters by first using the real \(Z\) coordinate at infinity and continuing in \(v\) along paths in a strip avoiding zeros of \(\cosh v\). The taper does not enter the analytic definition.

Back to zero the system on the unscaled jet has norm \(O(n^6)\) and length \(O(1+\log n+|\log w|)\). Including the normalization gives
\[
 \log^+|M|\le C n^6(1+\log n+|\log w|)=:B_* .
\]
This very large bound will only be used as a bound for a logarithm. When \(\Re P_*>0\) for both equations the modulus is convex and strictly decreasing outwards, by comparison from infinity. Thus no solution vanishes and the real parts of the two inward logarithmic slopes add. This excludes a zero of \(M\) on the disk.

Suppose also \(M(a_r)>1\). Choose its analytic logarithm real at the center. On the disk of radius \(r=\epsilon n^{-2}\), the real part of \(H=\log M-\log M(a_r)\) is at most \(B_*+1\). Apply the disk Schwarz lemma to \(H/(2(B_*+1)-H)\), of modulus at most one. On a concentric disk of radius \(r/[100(B_*+1)]\), the logarithm changes by less than \(1/10\). Decrease \(\epsilon\) so \(2X\) does too, since its spin derivative is \(O(n)\). Therefore
\[
 |e^{2X}+M|\ \ge\ \tfrac12\big(e^{2X_r}+M(a_r)\big).                 \tag{8}
\]
Cauchy estimates on this smaller disk cost only powers of \(n\) and \(1+|\log w|\) at any fixed derivative order.

## 3. Large degree and small frequency

When \(\ell\ge B(1+w)\) for a sufficiently large fixed \(B\), the real part of the tapered potential is bounded below by
\[
 0.9\ell^2+Z^2+2(s+2\tau\Im\omega)Z,\qquad Z=|\omega d| e^x/2 .
\]
Indeed the angular lower bound is \(\ell(\ell+1)-O((1+w)^2)\). All other terms after the displayed growing powers are removed cost \(O((1+w)^2)\), and on the tapered unit interval the change of coefficients costs \(O(\epsilon n^{-2})\) times \(O(n^2)\). For real parameters [Proof §4.2](PROOF.md) with \(\beta=\ell/2\) implies
\[
 \log M(a_r)\ge \ell\log(\ell/(1+w))-C\ell .
\]
The contour with \(\cosh h_c=5\) and constant frame \(\sqrt{\ell(\ell+1)}\) gives \(\log^+|\mathcal T|=O((1+w)^2/\ell+1)\), by cancellation of the angular term. In (7) the other numerator factors grow at most as \(C(1+w)e^{C(1+w)}\). The ratio \(p/\sinh Y\) is bounded on bounded \(w\) by shrinking the disk, and decays at large \(w\). Increasing \(B\) once, (8) gives a bound \(C e^{-\ell}\) on the smaller disk, before polynomial angular factors. Powers of \(1+|\log w|\) are integrable at zero.

For bounded degree as \(w\to0\), the real-part positivity of the tapered potentials also holds uniformly on a small disk. For \(Z\le1/4\) use the completed square in the small-frequency comparison of [Proof §4.2](PROOF.md). At real spin the lower bound is \(6.25-4-1-o(1)>1\), and the perturbation on the disk is \(O(\epsilon)\) in this region since all growing quantities are bounded. For \(Z\ge1/4\), \(x\to\infty\) uniformly as \(w\to0\). The remainder after \(Z^2+2(s+2\tau\Im\omega)Z\) tends uniformly to \(\ell(\ell+1)+1/4\). The minimum of the two growing powers is at least \(-4-o(1)\). On the real slice constant-potential comparison from \(Z=2\) to \(Z\asymp w\) gives \(M(a_r)\to+\infty\) by the growing transfer length and the signed lower bound \(M\ge-1\). Hence (8) applies. The numerator of (7) stays bounded. Derivatives cost at most powers of \(1+|\log w|\).

## 4. High frequency with bounded ratio of degree to frequency

It remains to consider \(w\to\infty,\ \ell\le B(1+w)\). First the contour bound is uniform on the original radius \(\epsilon n^{-2}\). Take \(\cosh h_c=5,\ A=\sqrt{E+15w^2}\). Then \(A/w\ge\sqrt{14}-o(1)\). For the unscaled potential \(V\) of [Proof §5](PROOF.md), the angular terms in \(V+A^2\) cancel, and
\[
 \frac{|V+A^2|}{w^2}
 \le 22+20(0.315)+25(0.315)^2+
 \frac{(2/0.314+2)^2+(2/0.314-2)^2}{8}+o(1)<43 .
\]
The terms linear in \(w\) are uniform at fixed azimuth. Hence \(|\mathcal T|\le2e^{37w}\) for all sufficiently large \(w\). Since \(X_r+Y_r=(4\pi/d_r)w+O(1)>39w\) eventually, a lower bound \(|e^{2X}+M|\ge e^{2X_r}/2\) suffices for exponential decay in (7).

If \(E\ge8w^2\), the leading real vertical potential divided by \(w^2\) is
\[
 \frac{E}{w^2}+a_r^2-8+(4+4/d_r^2)\operatorname{sech}^2 x+d_r^2\cosh^2 x .
\]
It is bounded below by a positive constant plus \(d_r^2\cosh^2 x\). Lower orders cost \(O(w)(1+\cosh x)\) before division. On the disk the extra error before division is \(O(\epsilon)(1+\cosh^2 x)\), also on the tapered part. Thus \(\Re P_*>0\). At the real center direct comparison with \(e^{-Z}Z^{-s-1/2}\) works because the residual constant \((s+1/2)^2\) is absorbed by the positive margin of order \(w^2\). Its two inward slopes at zero add to \(2Z(0)+1\). This gives \(M(a_r)\gtrsim e^{\pi\sigma_r-d_rw}>1\). Use (8).

If \(E<8w^2\), bound the two vertical solutions above. On the tapered path use
\[
 A_v=w\sqrt{1.1+45\operatorname{sech}^2 x+D^2\cosh^2 x},\qquad D=|\omega d|/w .
\]
Here \(0.313<D<0.316\). With the \(Z^2\) growth aligned by the taper, the leading real potential is as above with \(D^2\) in the last term. Write \(F=A_v/w\). There is also a leading **imaginary** potential \(i\tau w^2 J\), where
\[
 J=(8/d_r)\operatorname{sech}x\tanh x-4D\sinh x .
\]
This follows from the imaginary line of the vertical potential in [Soft derivative §2](SOFT_DERIVATIVE.md), since \(\sigma=2w/d_r+O(1)\). After retaining both leading parts the remainder is \(O(w)(1+\cosh x)\) uniformly up to the terminal point. For \(x\ge1\), alignment gives \(\omega d\sinh v=Z-J_0\) and the difference between \((\omega d\cosh v)^2\) and \(w^2D^2\cosh^2 x\) is \(O(\epsilon)\). On the taper the displacement and the changes in the first three derivatives are \(O(\epsilon n^{-2})\). The leading real part lies between \(-3 A_v^2\) and \(A_v^2\), using \(E/w^2\ge-1\) eventually and \(45\operatorname{sech}^2 x+D^2\cosh^2 x\ge2\sqrt{45}D\).

For the frame \((\sqrt{A_v}\phi,\phi'/\sqrt{A_v})\) the Hermitian growth rate in either direction is bounded by
\[
 \frac{\sqrt{(A_v')^2+|P_*+A_v^2|^2}}{2A_v}
 \le w\frac{\sqrt{4F^4+J^2}}{2F}+O(1)
 \le A_v+w\frac{J^2}{8F^3}+O(1).
\]
To bound the extra integral split at \(x_*=\operatorname{arsinh}4\). Below the split, \(|J|\) is bounded by its first positive term, above by the magnitude of the second. Indeed their ratio is \(2/(d_rD\cosh^2 x)\), with \(1<17d_rD<4\). Use \(F\ge\sqrt{45}/\cosh x\) below and \(F\ge D\cosh x\) above. This yields
\[
 \int_0^\infty\frac{J^2}{8F^3}\,dx
 \le \frac{8(4-\arctan4)}{0.314^2\,45^{3/2}}
   +\frac{4}{0.313(4+\sqrt{17})}<0.73+1.58.
\]
Here the first integral uses the primitive \(\sinh x-\arctan(\sinh x)\) of \(\cosh x\tanh^2 x\). The second uses \(\operatorname{sech}x\le2e^{-x}\).

The integral of the bounded remainder costs \(O(\log w)\). With \(x_T\) the terminal point and \(Z(x_T)=T\), use the square root triangle inequality and then \(\sqrt{q^2+1.1}\le q+1.1/(2q)\) to obtain
\[
 \int_0^{x_T}(A_v-Z)\,dx
 \le w\left(\sqrt{45}\,\pi/2+0.316/2+1.1\pi/(4\cdot0.313)\right)<13.5w .
\]
Since \(\int Z\,dx=T-Z(0)\), the terminal \(e^{-T}\) cancels. Including the imaginary term, both jets at zero cost at most \(e^{16w+O(\log w)}\). Consequently
\[
 \log |M|-2\Re X\le 32w+\pi\Re\sigma-2\Re X+O(\log w)
      \le [32-2\pi/0.315-4\pi]w+O(\log w).
\]
The right side tends to minus infinity. The required denominator bound follows on the original disk by taking \(w\) sufficiently large and \(\epsilon\) small.

## 5. Conclusion and limitation

In every unbounded region the derivative of any fixed order has an integrable summable majorant by Cauchy's inequality, including \(g\), the smooth prefactor and the Jacobian \(1/a\). In the high-frequency part only \(O(1+w)\) degrees remain at a given frequency. The scaling \(w=c/a_r\) is uniformly comparable to \(c\), so the bounds give common integrable envelopes in \(c\) after slightly weakening their exponential rates. Differentiation under the integral and sum proves the stated regularity. [Monotonicity](MONOTONICITY.md) gives the separate numerical estimates needed to prove strict increase. The endpoint and soft derivative certificates do not require this qualitative argument.
