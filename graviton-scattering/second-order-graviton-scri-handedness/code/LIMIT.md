# Taking the axial soft limit

This note supplies an analytic estimate for the Regge–Wheeler integral (4) in [PROOF.md](PROOF.md). It concerns the fixed-carrier axial source (3), with $W>0$. It does not assign an interval radius to the computed finite-frequency quadrature. Constants below are real-axis bounds defined by norms. No numerical enclosure of those norms is claimed.

## Normalization at small output frequency

Let $h_W$ have unit horizon amplitude, and $P_W=h_W/A_{\rm in}(W)$. The static regular solution $h_0$ tends to one at the horizon. For $c\ge2$ the potential is positive outside the horizon. The static equation $D^2h_0=V h_0$ makes $h_0$ positive and increasing. The indicial powers at spatial infinity are $c+1,-c$. The growing coefficient $A$ is strictly positive by monotonicity and
$$
 h_0=A r^{c+1}(1+O(r^{-1})),\qquad D\log h_0=(c+1)/r+O(r^{-2}).
$$
A possible logarithm at the subleading indicial power does not affect these estimates. At fixed $R\ge4$ the value and derivative of $h_W$ differ from their static limits by $O(W)$ by the horizon Frobenius expansion and regular ODE continuation.

Let $X=Wr$ and $g(X)=(2c+1)!!\,j_c(X)/X^c$. This regular function has $g(0)=1$, $g'=O(X)$ on $[0,2]$ and $g''+2(c+1)g'/X+g=0$. On $R\le r\le 2/W$, write $h_W/h_0=g+e$. The ratio equation is
$$
 D(h_0^2 D e)+W^2 h_0^2 e=-h_0^2 E,\quad
 E=W^2(1-f^2)g+
 W\big[Df+2fD\log h_0-2(c+1)f^2/r\big]g' .
$$
Thus $|E|\le C W^2/r$ with $C$ independent of $W$. Two integrations of the ratio equation give
$$
 |e(r)|\le C_1(W+W^2r)+C_2 W^2\int_R^r t|e(t)|dt .
$$
Indeed $h_0(t)^2\int_t^\infty h_0(u)^{-2}du/f(u)\le C_3t$ and $1/f\le2$. Gronwall gives $e=O(W)$ on this entire interval. A single integration also gives $|De|\le C_4(Wr^{-2c-2}+W^2+W^3r)$. These estimates control the value and scaled derivative at $X=1$.

For $X\ge1$ use $Y=1+W[s(r)-s(1/W)]=X+2W\log[(X-2W)/(1-2W)]$. In $Y$ the difference between the scaled potential $V/W^2$ and $\lambda_c/Y^2$ is bounded by $C W(1+\log Y)/Y^3$. For example, $X\le Y\le 2X$ for sufficiently small $W$ and $Y-X=O(W\log X)$. The sine and cosine kernels for free propagation are bounded. Variation of constants and Gronwall with the integrable comparison potential now give uniform $O(W)$ differences in value and $Y$ derivative between $W^{c+1}h_W$ and $A(2c+1)!!\,Yj_c(Y)$. The plane-wave coefficients in $Y$ have the same error, by the absolutely integrable tail of the potential. The incoming coefficient of $Yj_c(Y)$ is $i\,i^c/2$, which is nonzero. Returning to $Ws$ adds a phase of order $W|\log W|$.

Put $P_*(X)=-2i\,i^{-c}X j_c(X)$ and $L=1+|\log W|$. These estimates imply, for $X\ge WR$,
$$
 |P_W-P_*(X)|\le C_5 W
 \begin{cases}
 L X^{c+1}+X^c & X\le1,\\
 L+\log X & X\ge1 .
 \end{cases}                                                     \tag{8}
$$
In the inner region $|D^jP_W|\le C_6 W^{c+1}r^{c+1-j}$ for $j=0,1,2$ through $X=2$ by the ratio equation and the RW equation. On the fixed interval down to the horizon $P_W=O(W^{c+1})$ in modulus. A horizon Frobenius envelope is uniformly bounded there even though its plane-wave phase does not converge uniformly on the half-line.

## Source estimates

After removing the real carrier phases, Jost envelopes equal $1+O(1/r)$, with the $j$th derivatives of the remainder of order $r^{-1-j}$ for the finite derivative orders needed here. One justification is to take the asymptotic polynomial through order six, apply the residual Volterra estimate in [NUMERICS.md](NUMERICS.md) at every sufficiently large radius, then use the ODE for higher derivatives. The carriers stay away from zero. The same construction gives local Lipschitz dependence on the carrier at a fixed radius. In the differentiated residual equation a factor growing like $s'$ from the phase is integrable against the residual and against the potential times the decaying remainder. Continue to fixed $R$ by the regular ODE. Unitarity keeps the normalization nonsingular.

For $r\le R$ the source is integrable in $ds$ uniformly in small $W$. The cancellation in (3) occurs in the divergence. Put $v=\Psi$. The ingoing envelopes are regular, so $Dz=az+O(f)$, $Dv=bv+O(f)$ and $D(rv)=brv+O(f)$. Since $H=-adz+O(f)$, the terms proportional to $A d$ cancel in each current. The terms proportional to $G$ give
$$
 j_t=-bGzv+O(f),\qquad j_s=bGzv+O(f),\qquad j_x=O(f).
$$
A tortoise derivative preserves these remainder orders by the regular ingoing Frobenius expansions and $Df=2f/r^2$. Thus $Dj_s=(a+b)bGzv+O(f)$ cancels the leading $(a+b)j_t$. The remaining $-2fj_s/r$ is $O(f)$ as well. This gives $\mathcal J_c=O(f)$ with $ds=dr/f$, uniformly for carriers in the stated compact range and sufficiently small $W$. In an integration by parts one must retain the oscillatory lower endpoint of $P_W j_s/r$ until this cancellation has been implemented. Thus the compact and horizon part of (4) is $O(W^c)$. In the outer region split the four products of the two Jost pairs.

* For a common direction the phase is $e^{i\epsilon Ws}$. The envelope is $f[C_\epsilon+O(W+r^{-1})]/r^2$ with $C_\epsilon$ the limiting coefficient **including** the appropriate incident or reflected product. Inserting (8) in (4), the errors after rescaling are integrable against $dX/X^2$. The $X^c$ term at zero requires $c>1$. The phase difference is bounded by $2W|\log(r/2-1)|$. Extending the limiting integral over $0<X<WR$ adds $O((WR)^c)$.
* For opposite directions the phase is $e^{\pm 2i\omega s}$. The envelope $H$ satisfies $|D^j H|=O(r^{-1-j})$ for $j\le2$ by (3). Split it smoothly with $\chi(Wr)$, equal to one up to $X=1$ and zero past 2. Integrate the inner part twice by parts. The lower boundary is $O(W^{c+1})$ before division by $W$. The integrated second derivative is bounded by a constant times $W^{c+1}\int_R^{2/W} r^{c-2}dr=O(W^2)$. In the outer part split $P_W$ into its two exact Jost waves. Absorb their phases into the rapid exponential whose frequency now has modulus at least $\omega$ for $W<\omega$. Their envelopes and first two $D$ derivatives are $O(1),O(r^{-1}),O(r^{-2})$. For these weaker bounds the outgoing Volterra equation on $X\ge1$ gives a bounded envelope and first derivative bounded by a constant times $\int_s^\infty V\,ds'=O(1/r)$. One integration by parts in its oscillatory derivative integral gives $O(1/(Wr^2))$ for that derivative, using $DV=O(r^{-3})$. The envelope equation then gives the second derivative bound. The two integrations by parts in the rapid phase cost $O(\int_{1/W}^\infty r^{-3}dr)=O(W^2)$ before division by $W$. No artificial junction boundary survives with the smooth split.

For clarity, a conservative norm-dependent version is
$$
 |\mathcal S_c(W)-\mathcal S_c(0)|\le
 100\,A_0^3(1+R^{c+1}+2^{c+1})(1+\omega^{-1}+\omega^{-2})\,W L .
$$
Here $0<W\le W_0<\min(1/R,\omega,1/4)$ is small enough for (8). Take $A_0\ge1$ dominating all of the following bounds uniformly up to $W_0$.

1. The coefficient in (8), the inner derivative bounds including the compact bound divided by $W^{c+1}$, the bounds on $|P_W|,|P_*|$ divided by $\min(X^{c+1},1)$ for $X\ge WR$ and the analogous $P_*$ bound below $WR$.
2. The compact $L^1(ds)$ source norm, $|C_\epsilon|$ and the common-direction envelope error after factoring $f/r^2$ and dividing by $W+1/r$.
3. For each rapid product the bounds on $r^{1+j}|D^j(\chi H)|$ and $r^{1+j}|D^j((1-\chi)H g_\pm)|$ through $j=2$, where $g_\pm$ include the Jost coefficients of $P_W$ after stripping their phases.

For example, the inner rapid integral of the second derivative is bounded by $8A_0^2\,2^{c-1}W^2/(c-1)$ and each outer one by $A_0W^2$. The common-direction estimate uses $\int_0^1 X^{c-2}dX\le1$ and $\int_1^\infty(1+\log X)X^{-2}dX=2$. This supplies an asymptotic rate under the stated regularity assumptions. The uniform constant and onset have no certified numerical values. In particular it does not prove that the three-point extrapolation is accurate to its observed residual, or justify complex contour truncations. The unrestricted angular problem requires its own source estimates.
