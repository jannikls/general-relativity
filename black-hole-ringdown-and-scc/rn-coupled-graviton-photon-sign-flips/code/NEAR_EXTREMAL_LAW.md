# Extremal limit of the canonical ingoing sum

Here the superscript \(B\) denotes the coupled bosonic sum in the Unruh prescription. With the normalization of [PROOF.md](PROOF.md), the result of the following analytic argument is
\[
 \lim_{d\downarrow0} T_{vv}^{B}/d^{10}=-59/(5544\pi^2).
\]
The transfer and limit arguments are on paper. [Lean](src/RN.lean) checks algebraic steps and the rational moment, and [Arb](src/moments.cpp) evaluates the moments via zeta on three machines. Neither numerical agreement nor reflectionlessness alone justifies the limit.

## Interior and thermal domination

Set \(\omega=d\sigma\). In \(s=(r-1)/d\) the radial equation for the physical solution is
\[
 ((s^2-1)\psi_s/r^2)_s+
 [\sigma^2r^2/(s^2-1)-U(r)]\psi=0 .
\]
For fixed \(\ell,\sigma>0\), \(U\to j(j+1)\), with \(j=\ell-1\) on channel 2 and \(\ell+1\) on channel 1. The stripped outer solution tends to
\[
 P_j(s)={}_2F_1(-j,j+1;1-i\sigma;(1-s)/2).
\]
Indeed the limit equation is \((s^2-1)P''+(2s-2i\sigma)P'-j(j+1)P=0\). The horizon recurrences converge on a common small disk by the absolute-series argument in the [bounds](TAIL_AND_QUADRATURE_BOUNDS.md), in the scaled coordinate. The same holds at the inner horizon. Continuous dependence on the remaining compact segment and the nonzero basis determinant at positive \(\sigma\) give convergence of scattering magnitudes. The polynomial is regular at the other horizon, hence \(|A|\to0\) and \(n_-\to(e^{2\pi\sigma}-1)^{-1}\).

For all sufficiently small \(d\), the fixed ellipse \(y=3/2\) of the continuity proof has bounded geometry even as \(d\to0\). Its energy estimate yields \(|\tau|\le C e^{17\omega}\) uniformly in \(\ell\). Since \(S=2\pi(1+d^2)/d\), (1) gives
\[
 |a-n_-|\le C(1+\sigma^{-2})e^{-c\sigma},\qquad a=|A|^2
\]
with positive constants independent of the mode.

## Exterior estimates uniform enough for the limit

Write \(z=r-1,\ B_d=\Delta/r^2\) and use the physical equation. Here are details controlling both overlaps of the matched expansion. The log-radius system for \(Z=(\psi,z\psi_r)\) has matrix
\[
 \begin{pmatrix}0&1\\z^2(U-\omega^2/B_d)/B_d&1-z B_d'/B_d\end{pmatrix}.
\]
For fixed \(\ell\) on \(K(d+\omega)\le z\le\epsilon\) it equals the constant Euler matrix with lower row \((j(j+1),-1)\) plus
\(O_\ell(z+(d^2+\omega^2)/z^2)\).
On \(R\le z\le\delta/\omega\) the lower row is \((L,1)\) plus \(O_\ell(1/z+\omega^2 z^2)\). The errors in log-radius \(L^1\) are bounded by \(C_\ell(\epsilon+K^{-2})\) and \(C_\ell(R^{-1}+\delta^2)\). All estimates follow by the displayed matrix, \(b(d)=b(0)+O_\ell(d^2)\), and \(B_d=(z^2-d^2)/(1+z)^2\).

For either constant matrix \(M\) with larger eigenvalue \(\alpha=j\) or \(\ell+1\), divide transfer across length \(h\) by \(e^{\alpha h}\). Its difference from \(e^{(M-\alpha)h}\) is at most \(C^2\eta e^{C\eta}\) for integrated perturbation \(\eta\), by variation of constants with \(C=\sup_{u\ge0}\|\exp((M-\alpha)u)\|\). The latter semigroup tends to the growing eigenprojection. Its projection of \((1,0)\) has both components positive.

In particular for each fixed mode
\[
 t\le C_\ell\,\omega^{2\ell+2}(d+\omega)^{2j}
 \quad(d+\omega\ \text{small}).
\]
To see this take \(\epsilon,\delta\) small and \(K,R\) large in the two estimates. Both intervals and their connecting compact segment are forbidden. Indeed at extremality \(U>0\) for \(r\ge1\) as follows from the quadratic, and the asymptotic lower bounds follow from the two matrices. There is only one barrier for small \(\omega,d\), since \(V\) increases sufficiently near \(p\) and decreases sufficiently far out uniformly, and stays positive between these regions. Start with \((1,0)\) at the left of the first interval. Its value at the right is bounded below by a constant times \((d+\omega)^{-j}\). Positivity in \((\psi,\psi_x)\) carries this to the far interval. The second projection gives at least a constant times \((d+\omega)^{-j}\omega^{-\ell-1}\) in the second log component at its end. Multiplication by \(B_d/z\) gives the derivative required in the determinant bound.

For large \(\ell\) the far interval alone suffices. On \(10\le r\le\lambda/(4\omega)\) one has \(fU-\omega^2\ge\lambda^2/(4r^2)\) for \(\ell\ge10\) by direct substitution (\(f\ge0.8\)). The positive system in \((\psi,\psi_x)\) dominates in \(r\) the equation \(v''=\lambda^2 v/(4r^2)\) with data \((1,0)\). Its Euler exponents are \((1\pm\sqrt{1+\lambda^2})/2\). At radius ratio \(H=\lambda/(40\omega)\ge2\) its derivative is at least \(c\lambda H^{(\lambda-1)/2}\) with an absolute constant. Consequently \(t\le C\omega^2\lambda^{-2}H^{1-\lambda}\). For \(\ell\ge10\) take six powers of \(H^{-1}\) for \(\omega^6\) and keep the remaining geometric decay. If \(H<2\), use \(t\le1\), \(\lambda<80d\sigma\) and \(d^{-8}<(80\sigma/\lambda)^8\). These inequalities and the thermal bound dominate the sum of \(\lambda\sigma t|a-n_-|/d^8\) by an integrable function, with a summable angular majorant (in the second region use \(\lambda^{-7}\)). For the finitely many remaining modes use the fixed-mode bound and \(t\le1\) outside its small-frequency range, where \(1/d=O(1+\sigma)\). Only \(j+\ell=3\) can survive.

## Matching constants for the two survivors

Normalize the incoming exterior solution at \(p\). At \(s=A_0\gg1\) its limiting log data, modulo a phase, are \(c_j A_0^j[(1,j)+O_\sigma(1/A_0)]\), where
\(c_j=(2j)!/[2^j j!(1-i\sigma)_j]\).
The stripped phase contributes \(O_\sigma(1/A_0)\) in the log derivative. For clarity, take \(d\to0\) first at fixed cuts. Apply the first normalized transfer from \(z=d A_0\) to \(\epsilon\), now with error \(O_\sigma(\epsilon+(1+\sigma^2)/A_0^2)\). After scaling by \(d^j\), the data there are \(c_j\epsilon^j(1,j)\) with relative vector error tending to zero as \(A_0\to\infty,\epsilon\to0\). At any fixed exterior radius the limit is therefore \(c_j p_\ell/N_\ell\) with
\[
 p_1=(r-1)^2(r+2)/r,\quad p_2=(r^2-1)(2r^2+r+2)/(2r),\quad (N_1,N_2)=(3,5).
\]
These solve the static equation, grow as \(r^{\ell+1}\) and start as \(N_\ell z^j\). Error transport from \(\epsilon\) costs \(O(\epsilon^{-j})\) by the same normalized bound at \(d=\omega=0\), cancelling the prefactor. One may choose the constant phase at \(s=A_0\) to match the limiting horizon phase continuous at \(s=\infty\).

Apply the second transfer from \(R\) to \(\delta/\omega\), scaling additionally by \(\omega^{\ell+1}\). In \(\rho=\omega z\), the resulting log data at \(\delta\) differ from \((c_j/N_\ell)\delta^{\ell+1}(1,\ell+1)\) by \(O_\sigma(\delta^{\ell+1}(R^{-1}+\delta^2))\) in the limit superior. At fixed \(\delta>0\) the map to asymptotic amplitudes converges to the free centrifugal one up to phases. On compact scaled intervals the coefficients converge, and from scaled radius \(B\) onward the plane-wave Volterra cost \(\int |U|dr/\omega=O_\ell(1/B)\) is uniform. From \(\delta\) to 1 the limiting transfer costs \(O(\delta^{-\ell-1})\) by the same Euler estimate. Thus taking \(R\to\infty,\delta\to0\) identifies the free regular solution \((c_j/N_\ell)(2\ell+1)!!\,\rho j_\ell(\rho)\). The last factor has incident magnitude \(1/2\) by the elementary spherical Bessel recurrence. Inverting the incident magnitude squared gives
\[
 t\sim\frac{4N_\ell^2\sigma^{2\ell+2}d^{2(\ell+1+j)}}{[(2\ell+1)!!]^2|c_j|^2}.
\]
Combining with the interior limit under the proved domination yields
\[
 -\frac1{9\pi^2}\int_0^\infty\frac{12\sigma^5+20\sigma^7+8\sigma^9}{e^{2\pi\sigma}-1}d\sigma
 =-\frac{59}{5544\pi^2}.
\]
Expand the positive Bose kernel geometrically and use Euler's even zeta values. The three moments are \(1/504,1/480,1/264\). Thus the extra outgoing contribution is lower order, directly from the current identity. The same leading magnitude follows for the exterior Hawking luminosity divided by \(4\pi\) from [Brown et al., Eqs. 3.6–3.9](https://arxiv.org/pdf/2411.03447#page=30). Identifying the inner influx also requires the interior and uniform estimates above. The result is a limit, with no claimed effective onset charge.
