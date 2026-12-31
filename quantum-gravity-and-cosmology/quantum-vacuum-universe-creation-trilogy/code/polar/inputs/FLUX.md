# The polar observable and the finite integration proof

The numerical theorem is about the thermally subtracted stationary mode functional. This document fixes its normalization and derives its finite integration rules. [TAILS.md](TAILS.md) derives the bounds outside the computed region including the continuity needed for a zero. [GRID.md](GRID.md) and [NEGATIVE.md](NEGATIVE.md) specify parameter changes. No published flux table or state identification supplies a numerical input. The integration workers use the grproof ball wrappers for the original tables. The calculation below reuses those tables and extends two meshes. See [SPIN](../SPIN.md) for the extended calculations.

## Which null flux?

Use units $M=1$, so $a$ means spin divided by mass. With $x=\cos\theta$ write $\Sigma=r^2+a^2 x^2$, $A=r^2+a^2$, $\Delta=A-2r$, $d=\sqrt{1-a^2}$. The Boyer–Lindquist metric has $t,\phi$ block
\[
 -dt^2+(1-x^2)A\,d\phi^2+
 \frac{2r}{\Sigma}[dt-a(1-x^2)d\phi]^2
\]
and orthogonal $r,x$ entries $\Sigma/\Delta,\Sigma/(1-x^2)$. Inverting the block gives $\Sigma g^{tt}=-A^2/\Delta+a^2(1-x^2)$ and $\sqrt{-g}=\Sigma$. Inserting $e^{-i\omega t}S(x)R(r)$ into the divergence-form wave equation of a neutral real minimally coupled massless scalar yields the two equations of [TAILS §1](TAILS.md). A smooth field of nonzero azimuthal number vanishes at a pole because the point is fixed by all rotations. This statement can be applied to smooth differences. It gives no rule for evaluating a singular distribution on the axis.

Let $u=t-r_*,\,v=t+r_*$ with $dr_*/dr=A/\Delta$. The generator derivative in the spectral prescription is $\partial_v$ at fixed $u$. Put $r_\pm=1\pm d,\ c_\pm=r_\pm/d,\ \kappa_\pm=1/(2c_\pm)>0,\ \alpha_\pm=2\pi c_\pm$, $z=e^{-\alpha_+\omega}, h=e^{-\alpha_-\omega}$. Write $A_i,B_i$ for the transmitted minus and converted plus amplitudes of the interior event minus wave, and $\rho$ for exterior reflection, all for $Z=\sqrt A\,R$ as in TAILS. The $u$ wave drops out. The two event inputs in the surviving row have coefficients $\rho A_i,\bar B_i$. The infinity vacuum input has squared modulus $\tau |A_i|^2$ by reciprocity. Indeed the conserved determinant of the left- and right-incident exterior waves evaluated at opposite ends is $-2i\omega$ times the transmission amplitude from either direction. The normalized angular mode is $S/\sqrt{2\pi}$. The null product $i\int \bar f_\omega\overleftrightarrow{\partial_v} f_{\omega'}\,dv$ gives $4\pi\omega$ times a delta for the unnormalized minus wave, fixing the scalar factor $1/\sqrt{4\pi\omega}$. The radial factor is $1/\sqrt{A(r_-)}$ and the two derivatives supply $\omega^2$.

For precision about the thermal convention, on the two banks $U=\pm e^{-\kappa u}$ take the symmetrized vacuum derivative kernel with Fourier multiplier $|\omega|$ in $U$. Its kernel off the diagonal is $-1/(\pi(U-U')^2)$ by inserting $e^{-\epsilon|\omega|}$ and integrating. With absolute Jacobians this gives $-\kappa^2/(4\pi)$ times the finite part of $\operatorname{csch}^2(\kappa s/2)$ on a bank and times $\operatorname{sech}^2(\kappa s/2)$ across banks, $s=u-u'$. On one bank the distribution is the derivative of $\kappa\,{\rm pv}\coth(\kappa s/2)/(2\pi)$, equivalently from two derivatives of the logarithmic covariance. The product for $\sinh$ gives the partial fractions $\pi^{-1}({\rm pv}(1/s)+\sum_{j\ge1}2s/(s^2+(2\pi j/\kappa)^2))$ for that primitive. Differentiating and Fourier transforming gives $\omega(1+2\sum_{j\ge1}e^{-2\pi j\omega/\kappa})$ for $\omega>0$. Across banks, substitution $t=e^{\kappa s}$ gives $-\kappa\int_0^\infty t^{i\omega/\kappa}(1+t)^{-2}dt/\pi=-\omega/\sinh(\pi\omega/\kappa)$ by the beta integral and reflection identity. To pull back the derivative field to increasing $u$ on both banks one must now restore the signs of the Jacobians. On $U=-e^{-\kappa u}$ the derivative is $+\kappa e^{-\kappa u}$, on $U=+e^{-\kappa u}$ it is $-\kappa e^{-\kappa u}$. Their product reverses exactly the across-bank sign. Both $u$-derivatives have the same frequency normalization in the stationary row, so its mixed weight is positive. This specifies the horizon prescription, including orientation. It does not construct an absolute renormalized state in the bulk.

Use the event weights above, the unit vacuum input at infinity and the one-bank inner subtraction. By the two current identities,
\[
\begin{aligned}
 I_v/\omega
 &=\tau |A_i|^2+\frac{1+z^2}{1-z^2}(|\rho A_i|^2+|B_i|^2)
 +\frac{4z}{1-z^2}\Re(\rho A_i B_i)-\frac{1+h^2}{1-h^2}\\
 &=2\left(\frac{|\bar B_i+z\rho A_i|^2}{1-z^2}-\frac{h^2}{1-h^2}\right),\\
 M^4 T_{vv}^{\rm mode}/\hbar
 &=\frac{1}{8\pi^2 A(r_-)}\sum_\ell\int_0^\infty S_\ell(1)^2 I_v\,d\omega
 =\frac{d^2}{16\pi(1-d)^2} F .
\end{aligned}
\]
The mixed term is invariant under any common change of origin of $r_*$ because $\rho$ and $B_i$ then acquire opposite phases. Both poles agree by parity. A limit performed separately on modes could lose a contribution carried to ever higher modes in a joint coincidence and horizon limit. We have no theorem excluding this for the covariant stress. The observable above is defined before any such identification.

## Infinite angular operator, finite tests

In ordinary Legendre coefficients, apply $xP_j=((j+1)P_{j+1}+jP_{j-1})/(2j+1)$ twice. With $C=a^2\omega^2$ and $p_j=j^2/(4j^2-1)$ the diagonal is $D_j=j(j+1)+C(1-p_j-p_{j+1})$. Entries at offsets $-2,+2$ are
\[
 -L_j=-\frac{Cj(j-1)}{(2j-1)(2j-3)},\qquad
 -U_j=-\frac{C(j+1)(j+2)}{(2j+5)(2j+3)} .
\]
In each parity the operator is symmetric after normalization. Above the last index $J$ the orthonormal block minus trial energy $e$ is bounded below by $b=(J+2)(J+3)-e>0$. Completing its square subtracts a Schur correction in $[0,C^2/b]$ at $J$ since the coupling has norm at most $C$. Successively completing squares from the two ends subtracts products of opposite entries divided by their pivots. These products are unchanged by normalization. Each negative pivot contributes one negative direction. We require counts $\lfloor\ell/2\rfloor,\lfloor\ell/2\rfloor+1$ at the lower and upper test points, and repeat the count at offsets $-4,+4$ at every panel center. The real bracket is centered on a disposable predictor. Its radius is $10^{-68}$. Counts include the last pivot and reject ambiguous signs. The index is that of the regular $\ell$ branch by continuity from $C=0$ and simplicity. At a node normalize the coefficient at $\ell$ to one. The two chains give ratios $L_j/\mathrm{pivot}$ from above or $U_j/\mathrm{pivot}$ from below. The omitted ordinary ratios have modulus bounded by $2C/b<1/2$ by the compressed inverse and the norm conversion between adjacent parity degrees. Thus charge $|c_J|$ and $2|c_J|^2$ for the omitted sums in
\[
 S_\ell(1)^2=\frac{(\sum c_j)^2}{\sum 2 c_j^2/(2j+1)}.
\]

For each panel let $c,s$ be the frequency center and halfwidth. On the disk of radius $\delta=17s/8<c$ set $w_*=c+\delta$, $m_0=c-\delta$, $C_*=a^2 w_*^2$, $E_*=\ell(\ell+1)+C_*$. The disk contains the Bernstein ellipse of parameter 4 after rescaling. Subtract the scalar $(C(\omega)-C(c))/2$ from the perturbed operator. The remaining perturbation has norm at most $b_1=a^2\delta(2c+\delta)/2<1.9$. On a circle of radius $1.9$ about the center eigenvalue the unperturbed inverse has norm at most $1/1.9$ by the gap tests, including the predictor error. The Neumann series gives a holomorphic contour projector of norm at most $1.9/(1.9-b_1)$, rank one by continuity. The same inverse exclusion and restoring the scalar shift give $|E-\ell(\ell+1)|\le C_*$. The endpoint evaluation vector damped by $(1+L_0)^{-1}$ has squared norm at most one by the telescoping sum in TAILS §2. By transpose symmetry, multiplying the projector on each side by $1+L_0$ is equivalent to using $1+E-C(1-x^2)$ there. Thus the analytic endpoint square is bounded by $(1+E_*+C_*)^2\,1.9/(1.9-b_1)$. The damped evaluation vectors converge in norm, so finite endpoint truncations in this argument converge uniformly.

## Radial basis and a residual at infinity

Set $b=-i\omega$ in the minus solution $R=e^{b r_*}y$. Differentiation gives
\[
 \Delta y''+(\Delta'+2b A)y'+(2br-E)y=0.
\]
At step origin $x$, increment $v$, use $y=\sum p_j((r-x)/v)^j$. At either root $p_0=A(x)^{-1/2}$ and comparing powers $j-1$ gives
\[
 j[2j(x-1)+2b A(x)]p_j
 =-v[j(j-1)-E+2bx(2j-1)]p_{j-1}-2bv^2(j-1)p_{j-2}.
\]
Negative subscripts vanish. On the frequency disk the diagonal modulus is at least its value at $c$ minus $2j\delta A(x)$. At ordinary exterior points take $p_0=y(x),\,p_1=v y'(x)$. Comparing powers $j-2$ with $m=j-1, q=v/\Delta(x)$ gives
\[
 -j m p_j=q m[2m(x-1)+2bA(x)]p_{j-1}
 +vq[m(m-1)-E+2bx(2m-1)]p_{j-2}+2bv^2q(m-1)p_{j-3}.
\]
The implementation reuses complex storage. In particular only the imaginary part of the last multiplier is nonzero for real samples. Both ordinary fundamental columns are propagated and combined by linearity. Their determinant is checked against $\Delta(x)e^{2i\omega\Delta r_*}/\Delta(x+v)$ by the first derivative coefficient of the equation.

For final order $J$, take $\rho_t=3/4$ at a root and $4/5$ elsewhere. For each recurrence the worker verifies that for $j>J$ the sum of absolute lag multipliers weighted by $\rho_t^{-k}$ for lag $k$ is less than the diagonal modulus. Divide through by $j^2$, replace $1/j$ in positive costs by $1/J$, and use $1-1/J$ on the ordinary diagonal. The root diagonal uses $2|x-1|-2\delta A(x)/J$. Consequently $|p_{J+i}|\le B\rho_t^i$ by induction with $B=\sum_{k=0}^{\#\text{lags}-1}\rho_t^k|p_{J-k}|$. Bound the remaining value by $B\rho_t/(1-\rho_t)$ and the scaled derivative by this times $J+1/(1-\rho_t)$.

Use columns $(y,\Delta y'+b A y)$ with the phase removed. Denote the two minus columns evaluated at $r=1$ from the event and inner roots by $f,g$. The true determinant of the inner minus and plus columns is $2i\omega$ by their horizon normalization. Hence
\[
 U=\det(f,\bar g)/(2i\omega)=A_i,\qquad
 B=\det(g,f)/(2i\omega)=e^{2i\omega r_*(1)}B_i .
\]
At exterior radius $R_0$ let $e$ be the event minus column and $o$ the infinity plus column. Requiring the up combination to be proportional to $o$ gives
\[
 \rho_0=e^{-2i\omega r_*(1)}\rho=
 -e^{2i\omega[r_*(R_0)-r_*(1)]}\det(\bar e,o)/\det(e,o).
\]
Thus $\rho_0 UB=\rho A_i B_i$. At $\omega\ge2.5$ simply enclose $\rho_0$ by modulus one. Below that frequency use the following approximation to $o$, fixed in order and matching radius on each panel.

Take $b=+i\omega$ and $y=\sum_{j=0}^J b_j r^{-j-1}$, $b_0=1$. The stripped operator on a monomial gives four factors beginning at $r^{-j}$,
\[
 -2bj,\quad j(j+1)-E,\quad -2(j+1)(j+1+ba^2),\quad a^2(j+1)(j+2).
\]
Cancel rows through $J$. If $v_j$ are the remaining three coefficients, a bound for the integrated absolute $Z$ defect in $dr_*$ is $J_0=\sum_{j=J+1}^{J+3}|v_j|/(jR_0^j)$ because the transformed measure is $dr/\sqrt A\le dr/r$. The worker majorizes these rows by the triangle inequality. On the real exterior $0<G/A^2<3$ by the expression in TAILS §1 and $\Delta+r\Delta'<3A$. Thus $\int_{R_0}^\infty |V|dr_*/\omega\le T=(E_{\max}+3)/(\omega_{\rm left}R_0)$. Iterating the sine kernel of TAILS §6 and differentiating once bounds $Z,Z_*/\omega$ by $e^T$, and their errors by $J_0 e^T/\omega_{\rm left}$ since the finite wave shares the free outgoing data. In the exact outgoing and incoming basis the finite wave has coefficients $\alpha,\gamma$ satisfying $|\alpha-1|,|\gamma|\le\eta=J_0 e^{2T}/\omega_{\rm left}$ by dividing the determinants by $2i\omega$. After division by the true denominator the approximate numerator and denominator are $\alpha\rho_0+\gamma p,\alpha+\gamma q$ with $|p|=1,|q|=|\rho_0|\le1$ by conjugation. Subtract the true quotient to get error at most $2\eta/(1-2\eta)$ with the denominator checked positive.

## Between the nodes

Interpolate five analytic columns. These are the endpoint square, $U,B$, and denominator and numerator for $\rho_0$ with **finite** infinity data. On the disk, real conjugates extend by $f(\omega)\mapsto\overline{f(\bar\omega)}$. The angular bound and root majorants above bound the first three columns using $|\omega|\ge m_0$. The finite infinity column is bounded by the four-term majorant with upper and lower frequency moduli. No analytic continuation of the exact reflection quotient is used.

For the event wave start at $x_0=r_++d$. Write $r=1+d\cosh\xi$, $H=d\sinh\xi$, $m=A/H$, $\lambda=n+cm$, $f=\sqrt H R$. Then
\[
 f_{\xi\xi}=D f,\qquad D=n^2+E-\ell(\ell+1)-\omega^2m^2-d^2/(4H^2).
\]
The top Hermitian eigenvalue for $(\lambda f,f_\xi)$ is bounded by
\[
 (\log\lambda)'_++\frac{|\lambda^2+D|}{2\lambda}
 \le(\log\lambda)'_++n+\frac{C_*+d^2/(4H(x_0)^2)}{2n}
       +(\delta+\delta^2/(2c))m .
\]
Here the positive part is applied to the derivative. Expand $\lambda^2+n^2-c^2m^2=2n\lambda$ and bound $|\omega^2-c^2|\le\delta(2c+\delta)$. The single minimum of $m$ proved in TAILS §3 bounds the positive variation factor by $\lambda(R_0)/n$. Also $\int m\,d\xi=r_*(R_0)-r_*(x_0)=t_0$. A full column $(y,p)$ changes to $(\sqrt H y,[(r-1)y/2+p]/\sqrt H)$ with determinant one. Thus the propagated norm times $|f_o|+|f_{o,\xi}|/\lambda(R_0)$ bounds the full determinant. Restoring stripped phases costs at most $\exp[\delta(t_0+2|r_*(x_0)-r_*(1)|)]$ because the conjugated event phase combines with the matching phase above. This gives the two remaining bounds in the worker.

At $N_c$ roots of $T_{N_c}$ the cosine interpolation error of a column bounded by $M_c$ on the ellipse is less than $8 M_c4^{-N_c}$. The Laurent series under $x=(z+1/z)/2$ on $|z|=4$ bounds each Chebyshev coefficient by $2M_c4^{-j}$, and every higher cosine aliases to zero or to a signed lower cosine. Sum twice the tail. The worker charges the radii of the transformed coefficients before changing the midpoint basis. On each dyadic leaf keep 28 powers, charging the absolute sum of every discarded term. Product errors include both operand errors times full bounds. For $a/b$ divide the full residual norm of a candidate polynomial $\|a-bq\|$ by $|b_0|-\sum_{j>0}|b_j|-e_b>0$. An exponential $e^{-\alpha(c'+s'x)}$ has uniform Taylor remainder bounded by $e^{-\alpha(c'-s')}(\alpha s')^{29}/29!$. Form the correlated numerator
\[
 (1-h^2)|\bar B+z\rho_0 U|^2-h^2(1-z^2)
\]
before dividing by $(1-z^2)(1-h^2)$. Include the factor $2\omega S(1)^2(1-d)/(\pi d^2)$. The integral of the leaf is twice its halfwidth times $\sum_j p_{2j}/(2j+1)$ enlarged by the uniform error. Failure of the divisor test or average diameter causes subdivision or job failure. Outward rounding to integer multiples of $10^{-32}$ completes each signed panel. No truncation or interpolation error is estimated by comparing sample grids.
