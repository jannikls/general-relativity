# Axis reduction and spin bracket

## Why this is the polar reduction

Rotational smoothness at the fixed point forces every regular component of azimuth \(m\ne0\) to vanish. Equivalently its angular eigenfunction behaves as \((1-x^2)^{|m|/2}\) times a smooth factor, \(x=\cos\theta\). The regular Frobenius exponent gives that factor at \(x=\pm1\). This removes the terms for the spectral functional evaluated exactly on axis. It does not justify restricting the unrenormalized two-point distribution to the axis, nor any exchange of a horizon limit with an infinite sum.

Set \(M=1\), \(D=d^2=1-a^2\), \(r_\pm=1\pm d\), \(A=r^2+a^2\), \(\Delta=A-2r\). Write \(A_i,B_i\) for inner minus and plus amplitudes of the event minus wave, \(\rho\) for up reflection, all with unit amplitudes for \(Z=\sqrt A R\). For \(m=0\) both horizon frequencies equal \(\omega>0\). Put \(\alpha_\pm=2\pi r_\pm/d\), \(z=e^{-\alpha_+\omega}, h=e^{-\alpha_-\omega}\). Expanding the norm and substituting \(|A_i|^2=1+|B_i|^2\) gives
\[
\begin{aligned}
 I/\omega &= (1-|\rho|^2)|A_i|^2+
 \frac{(1+z^2)(|\rho A_i|^2+|B_i|^2)+4z\Re(\rho A_i B_i)}{1-z^2}
 -\frac{1+h^2}{1-h^2}\\
 &=2\left(\frac{|\bar B_i+z\rho A_i|^2}{1-z^2}-\frac{h^2}{1-h^2}\right).
\end{aligned}
\]
The cleared polynomial identity has degree at most one in each real input \(|B_i|^2,|\rho|^2,\Re(\rho A_i B_i)\), at most two in each of \(z,h\).  For angular modes normalized to unit mass in \(dx\), with a separate \(1/\sqrt{2\pi}\) azimuthal factor, the shared normalization is
\[
 F=\frac{1-d}{\pi D}\sum_{\ell=0}^{\infty}\int_0^\infty S_{\ell0}(1)^2 I\,d\omega,\qquad
 T=\frac{D}{16\pi(1-d)^2} F.
\]
Indeed the prefactor on the unscaled sum is \(1/(8\pi^2 A(r_-))=1/(16\pi^2 r_-)\).

## The three polar quadratures

Use the finite inclusion proof in FLUX. The high-accuracy calculation at spin .90 uses the mesh and the four remainder estimates in POLE. The degree range is 0 through 14. The index ranges from 16 to 100. At each index the file paired.tsv gives the interval of the corresponding integral in units of $10^{-32} F$. Here and below the unit refers to the integer endpoints. Use the formulas in axisPole.cpp for the partition above the geometric mesh. Add the absolute error $(2700+10+11000+20)10^{-21}$ in $F$ before rescaling.

For the polar spin bracket take the uniform estimates in TAILS, including its continuity argument. Use the start indices of that chapter decreased by four at each degree. Equivalently use
$(16,16,16,27,34,38,41,44,44,47,47,49,49,51,51)$.
The last index included is 90. The 1,590 rows in refine.tsv cover the two endpoint spins $.8619698595246$ and $.86196985952495$. Both use a $6\cdot10^{-16}$ allowance in $F$ recomputed for the smaller lower edges. See axis/verify.py. The enclosing intervals for the functional are respectively $[1.62060,4.14710]10^{-17}$ and $[-3.78581,-1.25931]10^{-17}$.

At .95 and .99 the grid.tsv records cover degrees 0 through 9 with start indices $(33,33,33,44,47,49,51,52,53,54)$ and last included index 73. Both this and the spin bracket use $e_j=10^{-10}(3/2)^j$ through 57 and seven equal steps to 2.5. The final ten grid steps are .2 each. For the refined bracket take 27 equal steps from 2.5 to 7.8. For the grid take $W=4.5$, $N=10.5$, $q=.45$. Thus $q(N-1)<W<qN$. NEGATIVE gives the general parameter bounds. The following estimates specialize the grid to each of the two spins.

## Directed bounds for the grid

Here budget.py evaluates fresh rational inequalities at each spin. It uses the axisymmetric contour and real-energy lemmas of [TAILS §§2–6](TAILS.md), with the changes detailed below. Constants \(S,H,K,L_*\) respectively bound \((1-d)/(\pi D)\) above, \(\alpha_-,\alpha_+\) below and their sum above. The angular bound \(2(\Lambda+a^2\omega^2+1)\) on the sum of endpoint squares for \(E\le\Lambda\) follows from Cauchy–Schwarz against \((\Lambda+a^2\omega^2+L_0)^{-1}\) and telescoping as in §2. Use \(16\) for each low infrared mode, \(3n^2\) for each barrier and intermediate mode. The signs in the exterior derivative polynomials of NEGATIVE give the one maximum of \(V\). Thus \(|Z_*|\le2\omega\) throughout the exterior by §2. The lower continuation of the up wave gives current \(J\), with
\[
 I=\frac{zh\,\omega(1-|\rho|^2)-J}{2\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)} .
\]

**Infrared, degrees 0 to 2.** On \([1.62,2]\) and \([2,4]\), \(V>\epsilon^2\), with \(\epsilon=e_{j_0}\). Each tortoise length is below 180, each integral of \(dr/A\) above .076 and each drop of \(r^2/A^2\) above .040. Project \(Z\) onto its phase at 2 in the direction with nonnegative initial projected derivative. The projected second derivative is \((V-\omega^2)\) times its value. Integrating gives \(|Z(2)|\le B_\ell\omega\) with \(B_\ell=51,11,5\). Consequently \(1-|\rho|^2\le2 B_\ell\omega\) by the current. Use the static continuation of §6 with \(|E-\ell(\ell+1)-\omega^2 A^2/\Delta|\le36\omega^2\) on \(r-1=e^{-i\phi}\). Put \(W_0=a^2(2\ell+1)\), \(b=1,1,(1+D/3)/(1-D/3)\) respectively. The static coefficient norm squared at the start is at most \(D_\ell=2b^2[B_\ell^2/A(2)+16 A(2)/W_0^2]\). Variation of constants bounds \(|J-\omega(1-|\rho|^2)|\) by \(J_\ell\omega^4\), \(J_\ell=36\pi D_\ell e^{144\pi b\epsilon^2/W_0}\). Since \(1-zh\le L_*\omega\), the total bound is
\[
 \frac{16S}{2HK}\sum_{\ell=0}^2(J_\ell\epsilon^3/3+L_* B_\ell\epsilon^2).
\]

**Low strips, high degrees and intermediate ratios.** Use the lower-ellipse barrier lemma of §3 with the seven finite-strip pairs and nine high-degree pairs of [NEGATIVE](NEGATIVE.md). For each of the seven degrees take \(0\le t\le e_{j_\ell}/n\), and for \(n\ge N\) use nine .02 bands through .18. The checker bounds the height and length anew, including the endpoint derivative signs, and retains the actual \(J_u=\pi D/(4 B(u)^2)\) in the exponent. On a band \([s,T]\) with \(s>0\) take the lower bound \(e^{H\omega}(1-e^{-2Hsn_0})/2\) for the inner hyperbolic sine and likewise with \(K\) for the outer. At \(s=0\) use the linear lower bounds. The single-degree or geometric moments in §3 then apply.

For \(n\ge N,\ .18\le t\le q\), start at \(u=.75\) through .862, .60 above. There \(V<\omega^2/2\), so \(|Z|<3\). Use 64 equal subintervals in \(u\) to 3, each contributing at most the larger endpoint \(A/B\) times \(\Delta u/u_{\rm left}\) to the tortoise length. Use the resulting energy bound of GRID at 3 with actual \(q\), as encoded in lower_arc. Apply §4 on successive .01 bands and the preceding hyperbolic-sine bounds. The lower exponential rate on each band is obtained at an endpoint by concavity. Every infinite moment tests a ratio strictly below one.

**Upper semicircle, \(\omega\ge W,\ t>q\).** An integrated logarithmic norm improves the global constant of §5. Write \(\beta=E/\omega^2,\ b=q^{-2}+a^2\), so \(0\le\beta\le b\). Take \(r=1+x+iy,\ x^2+y^2=D,\ y\ge0\), \(z_0=\Delta/A^2\), and \(G=2r(r^2-a^2)+a^2\Delta\). On each box the checker obtains \(c\le1-b\max(0,\Re z_0)\), \(c>.85\), and \(2(1+x)\Re A>b\max(0,x)\). The first bound extends with the global minimum to the half-disk by harmonicity. Hence \(p_0=\omega\sqrt{1-\beta z_0}\) on the positive-real branch satisfies the leading-phase conditions of §5. The derivative of \(\beta/|1-\beta z_0|\) is \((1-\beta\Re z_0)/|1-\beta z_0|^3>0\). The Hermitian part of a matrix with only one off-diagonal entry has norm half the entry modulus. Thus the integrated correction for the column \((\sqrt{p_0} Z,Z_*/\sqrt{p_0})\) is at most
\[
 g=\int\left(
 \frac{b|\Delta' A-4r\Delta|}{4 |A|\, |A^2-b\Delta|}
 +\frac{|G|}{2W |A|^3\sqrt c}\right)|dr|.
\]
For an upper sum use \(x=\pm d(1-t^2)/(1+t^2)\), \(y=2dt/(1+t^2)\), with \(t\) now an arc parameter in \([0,1]\), 128 cells on each chart and \(|dr|=2d\,dt/(1+t^2)\). The cell extrema of \(x,y\) occur at endpoints. The numerator polynomials are those displayed in NEGATIVE. Lower-bound \(|A^2-b\Delta|\) by the distance to the enclosing rectangle, using \(\Im(A^2-b\Delta)=2y[2(1+x)\Re A-bx]\ge0\). This explains the arithmetic in upper_arc.

By §5 the endpoint waves then satisfy \(|B_i|\le e^{g-H\omega/2}\), \(|A_i|<2\). The code checks \(e^{HW},e^{(K-H/2)W}>10^6\) and \(e^{HW/2-g}>2\). The completed square gives
\[
 |I|\le 2(1.01^2 e^{2g}+.001)\omega e^{-H\omega}.
\]
Multiply by the angular **sum** bound \(2(b+a^2+W^{-2})\omega^2\), integrate the cubic times exponential exactly, and charge \(S\) times the result. For a lower endpoint also use \(I\ge-2\omega/(e^{2H\omega}-1)\) and \(\omega^3\le W^3 e^{3(\omega-W)/W}\) to reduce the potential loss by the same exponential comparison.

All rational square roots use integer floors. Logarithms are bounded below by the positive odd series for \(2\operatorname{atanh}((v-1)/(v+1))\) after powers-of-two reduction. For \(e^x\) on \([0,256]\) take degree 24 at \(x/256\), adding twice the next term for an upper bound, then square eight times with directed rounding. Lower estimates can saturate at 256 in the argument. Each displayed charge rounds upward.
