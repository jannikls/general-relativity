# Enclosing complete frequency integrals of finitely many degrees

The [panel worker](../src/main.cpp) extends the polar radial scheme to signed $m$. See also BANDS for the higher-degree variants and IR for the low-frequency sector.

## Angular Schur complements

Suppressing the harmless azimuthal phase, the unit associated Legendre functions $P_j$ obey
\[
 xP_j=a_{j+1}P_{j+1}+a_jP_{j-1},\qquad
 a_j^2=(j^2-m^2)/(4j^2-1),\qquad x=\cos\theta .
\]
These identities follow by differentiating the Legendre recurrence and normalizing by $\sqrt{(2j+1)(j-|m|)!/[2(j+|m|)!]}$. Start at $P_0^0=1/\sqrt2$ and multiply by $\sqrt{(2k+1)(1-x^2)/(2k)}$ for $k=1,\ldots,|m|$ to get the lowest member, choosing a common real sign. In each parity the angular matrix has diagonal $j(j+1)+C(1-a_j^2-a_{j+1}^2)$ and upper entry at offset two $-Ca_{j+1}a_{j+2}$, $C=a^2\omega^2$.

At trial energy $e$ and last retained index $J$, the omitted self-adjoint block minus $e$ is at least $b=(J+2)(J+3)-e>0$. Completing its square subtracts a number in $[0,C^2/b]$ at the last diagonal. Eliminate toward $\ell$ from both sides, subtracting each coupling squared divided by the last pivot. Congruence preserves the negative index. The endpoint counts must be $\lfloor(\ell-|m|)/2\rfloor$ and one more at the two trial values about a predictor with radius $10^{-49}$. The predictor alone has no authority. At panel centers the same counts at offsets $\pm3$ certify the local isolated branch. Pivot signs must be strict. Solving back from unit coefficient at $\ell$ uses the coupling magnitude divided by the signed pivot. In the omitted part each successive absolute ratio is at most $C/b<1/4$ by inversion of the corresponding compressed block. If the last coefficient is $v$, the squared mass tail is below $|v|^2$. The omitted function at any angle costs less than $10|v|$ since $|P_j|\le\sqrt{j+1/2}$ by the spherical addition identity, $J\le100$, and $\sum_{k\ge1}4^{-k}\sqrt{101+2k}<10$. Divide the squared evaluation by the positive mass. The five cosine arguments are $1,\sqrt{3}/2,1/\sqrt2,1/2,0$.

For center $c$, halfwidth $h$, take the complex frequency disk of radius $\delta=17h/8$. Write $W=c+\delta$, $C_*=a^2 W^2$, $E_*=\ell(\ell+1)+C_*+2|am|W$. The perturbation of the angular operator after subtracting the scalar shift $(C(\omega)-C(c))/2$ has norm at most $b_1=a^2\delta(2c+\delta)/2$. The resolvent on the circle of radius 1.4 about the true center eigenvalue has norm at most $1/1.4$ before perturbation by the gap tests. For $b_1<1.4$ the Neumann expansion gives a holomorphic rank-one projector of norm at most $1.4/(1.4-b_1)$. The same spectral exclusion within the circle gives $|E-\ell(\ell+1)|\le C_*$ after restoring the shift. Evaluation damped by $(1-\Delta_{S^2})^{-1}$ has squared norm at most one by the telescoping comparison in UV §4 with $P=1$ before its $4P^2$ factor. The transpose symmetry of the projector and the eigenvalue equation on both sides bound the analytic diagonal by
\[
 (1+E_*+C_*)^2\frac{1.4}{1.4-b_1}.
\]
In the infrared the last factor is below two. This diagonal continues the real square. The same argument applies to the real conjugate of any analytic column via $f^\#(z)=\overline{f(\bar z)}$.

## Radial recurrences

For $R=e^{-i\Phi}y$, use
\[
 \Delta y''+(\Delta'-2i K)y'+(-2i\omega r-\lambda)y=0.
\]
At a root $x$, expand in $(r-x)/v$ with coefficients $p_j$ and $p_0=D_x^{-1/2}$. Comparing degree $j-1$ gives, with $b=-i\omega$,
\[
 j[2j(x-1)-2iK(x)]p_j
 =-v[j(j-1)-\lambda+2bx(2j-1)]p_{j-1}-2bv^2(j-1)p_{j-2}.
\]
At ordinary $x$ use $p_0=y(x),p_1=v y'(x)$ and compare degree $j-2$. With $k=j-1,h_0=v/\Delta(x)$ obtain
\[
 -jk p_j=h_0 k[2k(x-1)-2iK(x)]p_{j-1}
 +vh_0[k(k-1)-\lambda+2bx(2k-1)]p_{j-2}
 +2bv^2 h_0(k-1)p_{j-3}.
\]
Nonexistent terms vanish. At the roots the complex-disk majorant takes $W,E_*$ for absolute $\omega,\lambda$ and reduces the central diagonal modulus by $2j\delta D_x$. After the last order $J$ bound the sum of absolute lag multipliers weighted by $\rho_t^{-k}$ for lag $k$ strictly below the diagonal, with $\rho_t=3/4$ at roots and $4/5$ elsewhere. The checks divide by $j^2$, using $1/j\le1/J$ on positive costs, $2|x-1|-2\delta D_x/J$ and $1-1/J$ for diagonal lower bounds. Then $|p_{J+i}|\le B\rho_t^i$ by induction, with $B=\sum_{k=0}^{\#\text{lags}-1}\rho_t^k|p_{J-k}|$. Charge $B\rho_t/(1-\rho_t)$ to the value and this times $J+1/(1-\rho_t)$ to the scaled derivative. Ordinary steps propagate both fundamental columns at real nodes. The determinant check uses $\Delta(x)e^{2i(\Phi(x+v)-\Phi(x))}/\Delta(x+v)$.

The stripped column is $(y,\Delta y'-iK y)$. The event and inner minus columns matched at 1 give $U,X$ of DERIVATION §4. At exterior match radius $R_0$, use the event stripped column $e$ and stripped outgoing infinity column $o$ with the opposite phase. Then $D=\det(e,o)$, $N=-e^{2i\Phi(R_0)}\det(\bar e,o)$ and $\rho=N/D$. In the code these exterior letters refer to the **finite** infinity approximation until the explicit error below is added.

## Infinity error including negative event frequency

Strip $e^{i\Phi}$ and expand $y=\sum_{j=0}^J b_j r^{-j-1}$, $b_0=1$. The monomial in the stripped equation contributes four rows from $r^{-j}$ with factors
\[
 -2i\omega j,\quad j(j+1)-\lambda,\quad
 -2(j+1)[j+1+i(\omega a^2-am)],\quad a^2(j+1)(j+2).
\]
Cancel rows through 50. For the last three residuals $v_j$ the integrated absolute defect of the $Z$ equation is bounded by $J_0=\sum |v_j|/(jR_0^j)$, since the measure is $dr/\sqrt{D_r}\le dr/r$. The real panel endpoints are $a_0,b_0'$ with $a_0>0$. Here $R_0=(30+\ell)/a_0>4$ whenever the infinity calculation is needed. With $E_b=\ell(\ell+1)+a^2(b_0')^2+2|am|b_0'$,
\[
 T=\frac{E_b+3+4|am|b_0'+2(am/R_0)^2}{a_0 R_0}
 \ge\int_{R_0}^\infty |V|\,dr_*/\omega .
\]
Indeed $V=\Delta(\lambda+G/D_r^2)/D_r^2+2am\omega/D_r-(am)^2/D_r^2$, $0<G/D_r^2<3$ and $\Delta\ge r^2/2$ there. The infinity solution satisfies
$Z(t)=e^{i\omega t+i\mathrm{const}}+\int_t^\infty \sin(\omega(s-t))V(s)Z(s)ds/\omega$.
Iterating gives $e^T$ for $Z,Z_*/\omega$ by ordered integration, and $J_0 e^T/a_0$ for their errors since the trial and exact waves share leading data. At the match the trial wave is $\alpha o_{\rm true}+\gamma\bar o_{\rm true}$ in physical columns with $|\alpha-1|,|\gamma|\le\eta=J_0 e^{2T}/a_0$ by determinants divided by $2i\omega$.

In physical columns $|D|^2-|N|^2=4q\omega(|\alpha|^2-|\gamma|^2)$. Invert the two by two mixing matrix to express the true quotient as $(\bar\alpha N+\gamma\bar D)/(\bar\alpha D+\gamma\bar N)$ using phased determinants. Subtract $N/D$. On a leaf where $|D|\ge d_0>0$, put $R_b^2=1+4b_0'(|c-m\Omega_+|+h)(1+\eta)^2/d_0^2$. The resulting error divided by $|q|$ is at most
\[
 \frac{4b_0'\eta(1+\eta)^2}{d_0^2[1-\eta(1+R_b)]}.
\]
Positivity of the bracket is checked. This estimate avoids using a unit reflection disk in the superradiant range. If $\alpha_+(a_0-m\Omega_+)>24$ with $\alpha_+=2\pi c_+$, current conservation instead allows $|\rho|\le1$. In that case $D=1,N=0$ in the trial, with the entire reflected term charged as uncertainty.

## Whole-panel interpolation

The five angular squares, $U$, $D$ and
\[
 H=(fXD+gNU)/q,
 \qquad(f,g)=
 \begin{cases}(1,e^{-\alpha_+q})&c\ge m\Omega_+,\\
 (e^{\alpha_+q},1)&c<m\Omega_+
 \end{cases}
\]
are interpolated. The infrared variant adds a ninth column for the impedance. At $q=0$, $N=-\zeta D$ even for the finite infinity trial, by linear dependence of the event columns. Thus the numerator vanishes exactly. The same holds for the infrared trial $D=e.y$, $N=-e^{2i\Phi(R_0)}\overline{e.y}$. If the disk contains this point, apply the maximum principle to the **removable** quotient. Only on the boundary do we use $|q|\ge||c-m\Omega_+|-\delta|$. For the unit-disk omission branch the frequency disk must exclude $q=0$. No holomorphic extension of a true reflection quotient is assumed.

Here are the exterior majorants used for $D,N$. Start at $x=r_++d$ with the root bounds above. Use the real path $r=1+d\cosh\xi$, $B=d\sinh\xi$, $m_0=D_r/B$, $F=\sqrt B R$ and $\Lambda=n+c m_0$. Then
\[
 F_{\xi\xi}=D_0 F,\quad D_0=n^2+\lambda-\ell(\ell+1)-(K^2+d^2/4)/B^2.
\]
The logarithmic norm of $(\Lambda F,F_\xi)$ is bounded by $(\log\Lambda)'_++|\Lambda^2+D_0|/(2\Lambda)$ using the Hermitian part. Expand the central term as $2n\Lambda$. Combine the linear terms in $am$ before taking moduli, giving $4am\omega r/B^2$. For the frequency variation use $|\omega^2-c^2|\le\delta(2c+\delta)$. The resulting exponent above the variation cost is at most
\[
 (n+C_*/(2n))\Delta\xi+(\delta+\delta^2/(2c))\Delta r_*+
 \frac{4|am|W(I+1/B_x)+[(am)^2+d^2/4]I}{2n},
 \quad I=((x-1)/B_x-1)/d^2 .
\]
Here $\int_x^\infty B^{-2}d\xi=I$, $\int_x^\infty r B^{-2}d\xi=I+1/B_x$. The derivative of $m_0$ has the sign of $r^3-3r^2+a^2r+a^2$, negative at $r_+$ with strictly increasing derivative on $r>r_+$. Thus the positive variation factor is at most $\Lambda(R_0)/n$. Restoring the phases of either determinant costs at most $\exp(\delta[\Delta r_*+2|r_*(x)-r_*(1)|])$ since the starting phase and the infinity phase enter with either relative sign. The change to $(F,F_\xi)=(\sqrt B R,[(r-1)R/2+\Delta R']/\sqrt B)$ has unit determinant. The propagated norm times $|F_o|+|F_{o,\xi}|/\Lambda(R_0)$ bounds the full determinant. The infinity trial is majorized by its monomial recursion with upper $W$, lower $c-\delta$ for frequency moduli. For the infrared stripped columns a further factor $\exp(\delta|\Phi_\omega(R_0)|)$ safely covers removal of the final phase.

At the roots of $T_N$ on the scaled interval, cosine interpolation of any column of disk bound $M$ costs less than $8M\,4^{-N}$. Indeed the ellipse of parameter 4 lies in this disk, the Laurent expansion under $x=(z+1/z)/2$ bounds each cosine coefficient by $2M4^{-j}$, and the higher cosines alias to signed lower cosines or zero. Sum twice the tail. Charge coefficient radii before the midpoint basis change. On each dyadic leaf keep powers through 28 and charge absolute sums of every removed coefficient. Products include each error times a full norm of the other operand. Division by $b$ requires a gap $|b_0|-\sum_{j>0}|b_j|-e_b>0$ and charges the full residual norm divided by this gap. After dividing $H/D$ add the reflection error above times $g|U|$, or $g|U|/q$ on the unit-disk branch. The IR inequality is in [IR.md](IR.md).

With $b(\beta,t)=t/(e^{\beta t}-1)$ the scalar factor is
\[
 2\left[b(2\alpha_+,\mp q)|H/D|^2-b(2\alpha_-,p)\right],\qquad \alpha_-=2\pi c_- ,
\]
where the first branch uses $-q$. Near zero divide one by the series for $(e^{\beta t}-1)/t$. Else use the decay exponential and an ordinary division. The uniform exponential series remainder is the absolute first omitted term evaluated with the maximum argument modulus times its exponential, including the center exponential separately on a shifted series. The code multiplies by $S^2/(16\pi^2 r_-)$ and integrates even powers with their exact factors $2/(j+1)$ times leaf halfwidth. The average diameter test $10^{-9}$ applies outside the infrared. It selects subdivision only. Every returned error enters the outward endpoints in units of $10^{-23}$. Multiple rows at one base index are disjoint dyadic children up to endpoints.
