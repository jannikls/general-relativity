# Matching the local subtraction to the signed stationary integral

Background for the matched Kerr input on a common open slab. Statements about the simple Kerr inner end apply only to the reference Kerr spacetime.

Use the real scalar field, volume normalization and tortoise origin of [ADVANCED](ADVANCED.md), the interior coordinates and subtraction of [INTERIOR](INTERIOR.md), and $M=\hbar=1$. The argument below concerns fixed subextreme spin with the absolute angular majorant of REGULARITY. In particular it applies at each of the three certified spins. Write $A_-=2r_-$, $p=\omega-m\Omega_-$, $q=\omega-m\Omega_+$, $x=\pi q/\gamma$, $y_0=\pi p/\kappa$. Reserve $y,y'$ for points of the inner corotating sphere. Use $A_i,B_i$ for the inner minus and plus amplitudes of the event minus wave $f_e$.

The target is the **local** identification
\[
 \lim_{r\downarrow r_-}\langle T_{vv}\rangle_{\rm ren}(r,\theta)=
 \frac{1}{16\pi^2 r_-}\sum_{\ell,m}\int_0^\infty
 |S_{\ell m}(\theta;a\omega)|^2 I_v\,d\omega=\mathcal T(a,\theta).
\]
We work with both points free until we have subtracted and obtained a continuous representative. The unprojected calculation in [the local normal form](NORMAL.md) applies before coincidence.

## 1. The positive form

With $c=\coth x$, $s=\operatorname{csch} x$, $R=(f_e,\bar f_e)$ and $J$ as in ADVANCED S3, put
\[
 M=\frac{1}{2q}
 \begin{pmatrix}
  1-|\rho|^2+c|\rho|^2&s\rho\\
  s\bar\rho&c
 \end{pmatrix},\qquad d\nu=\sum_{\ell\ge0}\sum_{m=-\ell}^{\ell}d\omega\big|_{\omega>0}.
\]
This $M$ is a matrix, unrelated to the black-hole mass. On real tests the symmetric covariance is $\int J^*M J\,d\nu$. Indeed the bank matrix in S2 acts on $(-\bar\rho J_f,J_g)/(2iq)$, the infinity term contributes $\omega |T_{\rm up}|^2 |J_f|^2/(4q^2)$ and folding multiplies by two. The off-diagonal entry carries $+\rho$. Both $q(c\pm s)$ are positive for either sign of $q$, and the infinity contribution is nonnegative by the flux identity. This proves positivity by congruence. Keep the matrix together through every integration. Null frequency sets cause no extra term by ADVANCED S2 and S5.

Thus the bulk kernel is the real part of
\[
 \int e^{-ip(t-t')}Y_{\ell m}(y)\overline{Y_{\ell m}(y')}
 R(\tau)M R(\tau')^*\,\frac{d\nu}{2\pi}.                   \tag{1}
\]
Here $Y=S e^{im\psi}/\sqrt{2\pi}$ with its parameter $a\omega$. Returning to BL angles gives the equivalent oscillation $e^{-i\omega(t-t')}$. The $1/(2\pi)$ comes from the two normalized time transforms. Initially (1) means equality on products by real polarization. Its distributional use at individual radii requires a bound.

## 2. Cauchy mass including the moving thresholds

Fix the late finite slice $\tau_0$ of INTERIOR. Put $R_j=\partial_\tau^j R(\tau_0)$ and $|v|_M^2=v M v^*$. For integers $k,L\ge0$ there are common constants such that
\[
 \int_{k\le\omega\le k+1,\ \ell\le L}
  [|R_1|_M^2+(1+\omega^2+E)|R_0|_M^2]d\nu\le C(1+k+L)^N .    \tag{2}
\]
The left includes the lowest bin, the superradiant sector and both shifted thresholds. No lower bound on $|p|$ or $|q|$ enters.

To prove this, restrict $\partial_\tau^j\partial_{\tau'}^j G^s$ for $j=0,1$ to the double slice. Any nonzero conormal has a timelike slot, excluded by the interior wavefront condition. Moreover these restrictions depend smoothly on the two radial times as tangential distributions. In compact coordinate patches the Fourier transform decays rapidly where the two normal frequencies dominate the tangential ones by a sufficiently large factor, by conormal exclusion. In the complementary region the normal frequencies are bounded by a constant times one plus the tangential frequency. The localized Fourier transform has polynomial growth there by finite distribution order. Integration over the two normal frequencies costs at most two further powers, and every fixed normal derivative costs another fixed power. Rapid decay of the tangential test absorbs them all. We use BL angles for this step, which stay fixed also under the radial differentiation at fixed $t,y$.

Test the restricted quadratic form on $g=\chi(t)e^{-i(k+1/2)t}Y^0_{dh}$, with ordinary unit spherical harmonics of degree $d$ and all orders $|h|\le d$. Choose $\chi$ smooth, nonnegative, of integral one supported in $(-1,1)$, so $|\widehat\chi|\ge c_0>0$ on $[-1/2,1/2]$. Finite distribution order on the fixed compact support bounds this pairing by $C(1+k+d)^b$ uniformly in $h$, by elliptic estimates and Sobolev embedding on the sphere. Approximate it by the bulk tests
\[
 g\,(-\partial_\tau)^j\eta_\lambda(\tau-\tau_0)/(\Sigma|dr/d\tau|)
\]
for real approximate identities $\eta_\lambda$. This cancels the Jacobian before integration by parts. The quadratic pairing of the real kernel on a complex test is half the sum of the positive expressions for the test and its conjugate. Keep the first. Fatou as $\lambda\to0$ gives
\[
 \frac{c_0^2}{2}\int_{k\le\omega\le k+1}
 |\langle Y^0_{dh},Y_{\ell m}\rangle|^2 |R_j|_M^2\,d\nu
 \le C(1+k+d)^b.
\]
Thus equality between two ways of taking mode traces was unnecessary. By the angular form,
$\sum_{dh}(1+d(d+1))|\langle Y^0_{dh},Y\rangle|^2\le1+E$.
For the target bin at least half the unit mass is below or at
$D=\lceil\sqrt{2(1+L(L+1)+a^2(k+1)^2)}\rceil$. Sum over $(D+1)^2$ tests and pay another quadratic factor for the weight. This proves (2).

## 3. The weak limit of the state

INTERIOR §4 gives, uniformly in labels and $\tau\ge\tau_0$,
\[
 |(R_\tau-ipR)/2|_M^2\le C[|R_1|_M^2+(1+\omega^2+E)|R_0|_M^2].
\]
On compact radial intervals one also bounds $R$ by integrating $R_\tau$ from the initial slice. Higher derivatives cost polynomial factors by the equation. For any compact smooth tangential test in both points, integrate by parts in the first slot using
\[
 1-D_0^2-\Delta_{S^2}-a^2\sin^2\theta\,D_0^2,\qquad
 D_0=\partial_t-\Omega_-\partial_\psi
\]
in corotating coordinates. This is formally symmetric and acts by $1+\omega^2+E$ on the oscillatory harmonic. Its powers give inverse powers of this number in the pairing, with a fixed seminorm cost by unit angular norms. Using $\partial_t$ alone here would see $p$ instead of $\omega$. Apply Cauchy–Schwarz in $M$ and (2) with $L=\ell$. Taking $2b'>N+2$ powers in the sense of applying the operator $b'$ times suffices for the two sums in $k,\ell$ for the mixed derivative. Additional powers suffice for each compact radial derivative. This constructs a smooth family of tangential distributions agreeing with (1) by density of bulk product tests. In particular it gives the actual differentiated restrictions and a common summable majorant after tangential testing.

At fixed labels away from $pq=0$, inner Frobenius asymptotics give
\[
 (R_\tau-ipR)/2=(-ip/\sqrt{A_-})e^{-ip\tau}(A_i,\bar B_i)+o(1).
\]
On equal slices the radial phases cancel. Dominated convergence therefore gives the limit of $D_vD_{v'}G^s$ as
\[
 \frac{1}{4\pi A_-}\Re\int e^{-ip(t-t')}Y(y)\bar Y(y')\,D\,d\nu,
 \quad D=\frac{p^2}{q}\left[
 (1-|\rho|^2)|A_i|^2+c(|\rho A_i|^2+|B_i|^2)
      +2s\Re(\rho A_i B_i)\right].                             \tag{3}
\]
This is a distributional limit. In particular evaluating either side separately on an angular point is unwarranted.

## 4. The local parametrix and its normalization

Here is the precise use of the unaveraged [local normal form](NORMAL.md). Its proof uses only the regular bifurcation metric, local Hadamard form and timelike slice conormals, all verified in INTERIOR §§1–2. Its variables $p,q$ in L7 denote rescaled normal coordinates, unrelated to spectral labels. Set $\tau=T+s,\tau'=T+s'$, $\lambda=e^{-\kappa T}$ and
$P=e^{\kappa(t-s)}, Q=e^{-\kappa(t+s)}$. On compact time sets, in an angular neighborhood the squared distance has normal form
\[
 2\sigma=|Y_*|^2+\lambda^2 F_\lambda,\qquad
 F_0=-c(y)(P-P')(Q-Q')
\]
where $c(y)>0$ is the metric coefficient of INTERIOR §2. Completing the square at the angular critical point gives $Y_*$ by the positive square root of the integrated Hessian. The limiting angular Jacobian for $d\Omega'$ is $1/A_-$ because the area form is $A_-d\Omega$. At the crossing $t-t'=s-s'=0$, $F_\lambda$ and its first difference derivatives vanish for all $\lambda$. The limiting difference Hessian has positive time entry and negative Schur complement. As in L7, completing the time square gives two smooth factors with simple roots in $t-t'$ even through their crossing. The logarithm of the absolute value is then the sum of two translated logs and a smooth term. This gives smooth dependence in tangential distributions on $s,s',\lambda$. For example, after a shift $z\mapsto z+z_\pm$ in a localized integral against $\log|z-z_\pm|$, each parameter derivative falls on the translated smooth test and amplitudes. Both translated logs can be treated separately, even at a double root. No division by the distance between roots is used.

For clarity the singular angular integral uses $d^2 Y_*=\frac12\,d(|Y_*|^2)d\varphi$. For a circular average $a(u)$, $u=|Y_*|^2$, put $d_0=\lambda^2 F_\lambda$. The real finite part on $[0,b]$ is
\[
 a(-d_0)(\log|b+d_0|-\log|d_0|)
       +\int_0^b\frac{a(u)-a(-d_0)}{u+d_0}\,du .
\]
The average has a smooth extension through zero to the required orders by even Taylor expansion. The vertex argument of L8 justifies this prescription also for a Wightman regulator. In normal coordinates with Euclidean radius $r_0$, the cone on the direction sphere has a simple defining function. Freezing the smooth coefficient and the nonvanishing temporal regulator on it gives the odd principal part, with remaining angular integral bounded by a fixed first-derivative seminorm. The factor $r_0^{-2}$ against $r_0^3 dr_0$ gives vanishing mass at the vertex. Thus a contact term cannot be selected by comparing solely off the cone. The Hadamard log term contributes only a smooth part and $O(d_0)\log|d_0|$, by integrating its amplitude once. The leading pole carries $2/(8\pi^2)$, angular integration contributes $\pi$ and the leading amplitude at coincidence is one. Altogether the part depending on times and offsets is
\[
 -\frac{\delta_{S^2}(y,y')}{4\pi A_-}
     (\log\lambda^2+\log|F_0|)+O_{\mathcal D'}(\lambda(1+|\log\lambda|)),
\]
modulo an offset- and time-independent distribution. The same remainder holds through fixed offset derivatives by the translated-log argument. Off the angular diagonal, smooth convergence in the regular chart leaves a time-independent term. The conormal exclusion permits applying both $(\partial_t+\partial_s)/2$ and its primed version **before** setting the offsets to zero.

Only $\log|Q-Q'|$ contributes. With $z=t-t'$ the resulting factor is
\[
 \partial_z\left(\frac\kappa2\operatorname{pv}\coth(\kappa z/2)\right)
   =\int_0^\infty k\coth(\pi k/\kappa)\cos(kz)\,dk
\]
as distributions. Differentiate the product expansion of $\sinh$, using the Abel limit for $\operatorname{pv}(1/z)$ and the summable densities $2k e^{-2\pi j k/\kappa}$ for $j\ge1$. This fixes the value on tests crossing zero. Include the factor $\delta_{S^2}/(4\pi A_-)$.

Now write the cosine integral as half the full line, with the even multiplier $k\coth(\pi k/\kappa)$. For **each fixed $k$**, expand the sphere identity in the basis that in sector $m$ uses parameter $a(k+m\Omega_-)$. This works by orthogonality of distinct azimuthal sectors and completeness separately in each. For products of tests the absolute sum of the paired coefficients at fixed $k$ is bounded by the product of angular norms of the two temporal Fourier transforms, rapidly decreasing in $k$. Thus one can change variables separately in each summand to $\omega=k+m\Omega_-$, then fold by $(\omega,m)\mapsto(-\omega,-m)$. This produces exactly (3) with $D$ replaced by $p\coth y_0$. Keeping $k>0$ while setting $\omega>0$ in every sector would lose part of the subtraction.

## 5. Identification and packets

By the current $p(|A_i|^2-|B_i|^2)=q$ and the hyperbolic identities in [DERIVATION §3](DERIVATION.md),
\[
 D-p\coth y_0=2\left(\frac{|p\bar B_i+e^{-x}\rho p A_i|^2}
 {q(1-e^{-2x})}-\frac{p}{e^{2y_0}-1}\right)=I_v.
\]
Subtract the two tested limits on products. The majorant for $|I_v|$ with any polynomial angular cost implies absolute convergence with two independent angular arguments by $2|S S'|\le |S|^2+|S'|^2$. The resulting continuous function, by density and the uniform convergence of INTERIOR §6, equals
\[
 K_\infty(z,y,y')=\frac1{4\pi A_-}\Re\int e^{-ipz}
             Y(y)\overline{Y(y')} I_v\,d\nu
\]
**everywhere**. At equal angles and $z=0$, the remaining factor $1/(2\pi)$ gives $1/(16\pi^2r_-)$. Equal slices already determine every $z$. The transport estimate then covers bounded unequal offsets as well.

For a fixed smooth unit-mass profile in the separation charts of INTERIOR §6, with the density included, this gives
\[
 |\langle K_{\epsilon,\theta},\chi_\delta\rangle-\mathcal T(a,\theta)|
 \le C_\chi [\epsilon(1+|\log\epsilon|)^3+\delta],
 \qquad
 |K_{\epsilon,\theta}(0)-\langle K_{\epsilon,\theta},\chi_\delta\rangle|
 \le C_\chi\delta .
\]
In particular at fixed $\delta$ the first limit is the average of $K_\infty$, generally different from its center. Both iterated limits follow, as does convergence when both scales shrink together in these charts. These estimates are uniform on the sphere for fixed spin using finitely many regular charts. INTERIOR §7 removes the traced contraction and smooth local terms. This proves the claimed stress identification under the stated scalar and analytic inputs. The constructions and estimates here are mathematical arguments outside the proof assistant. The kernel checks in Lean cover specified implications and algebra only.
