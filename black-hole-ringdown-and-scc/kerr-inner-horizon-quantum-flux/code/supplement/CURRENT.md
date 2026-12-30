# A lower bound from the trace around both horizons

We treat $n=\ell+1/2\ge6.5$, $t=\omega/n\ge .18$, $|y|\le Y(n)=12+3\log(n/6.5)$. Use [SMALLQ §1](SMALLQ.md). Write $\beta=\alpha_-$, $O=\Omega_-$, $h=1/n$, $u=m/n$, $b=y/n$, so $t=Ou+b/\beta$. Here $x-y=4\pi\omega$, and $x>0$ since $Y(n)/n\le12/6.5$. The argument bounds the negative part of the integrand, so any subset may be kept. The constants in [trace.cpp](../src/trace.cpp) apply at the three stated spins.

## 1. The trace controls exactly the current we need

Use logarithms of absolute values on the interior segment for both root phases. Work off $pq=0$. A local Frobenius basis exists since the exponents differ by a nonzero imaginary number. Inserting powers into $(\Delta R')'+(K^2/\Delta-\lambda)R=0$ gives exponents $\mp i r_+ q/d$ at $r_+$ and $\pm i r_-p/d$ at $r_-$ for the minus and plus wave respectively. The analytic prefactors can be obtained from the convergent recurrence of [PANELS](PANELS.md). The only finite singularities for $R$ are these roots.

The unit event minus wave has inner amplitudes $A,B$. Continuing it above the inner root increases the argument of $r-r_-$ by $\pi$. The minus and plus multipliers have moduli $e^{-y/2},e^{y/2}$. The current $\Im(\bar R\Delta R')$ on the new real segment is therefore $J_e=p(e^y|B|^2-e^{-y}|A|^2)$. Since $p(|A|^2-|B|^2)=q$,
\[
 I_0=2\left(\frac{|pB|^2}{q}-\frac p{e^{2y}-1}\right)
   =W_p J_e/q,\qquad W_p=\frac{p}{\sinh y},\qquad W_0=\frac1\beta .
\]
This is the cancellation from [ELLIPSE](ELLIPSE.md).

Let $2T$ be the trace of continuation counterclockwise once around **both** roots, called the monodromy. At an interior base point the two local circuits act in their respective bases by $D_+=\mathrm{diag}(e^x,e^{-x})$ and $D_-=\mathrm{diag}(e^{-y},e^y)$. The change from event to inner data is
\[
 C=\begin{pmatrix}A&\bar B\\B&\bar A\end{pmatrix},\qquad \det C=q/p .
\]
Indeed the second solution is the conjugate on the real segment. Shrink the outside loop onto the two small circles connected along that segment. Changing the starting point conjugates the product, and interchanging the cyclic order preserves the trace. Consequently the determinant is one and
\[
 T=\tfrac12\operatorname{tr}(D_- C D_+ C^{-1})
   =\cosh x\cosh y-\sinh x\sinh y\,p(|A|^2+|B|^2)/q
   = e^{-x}\cosh y-\sinh x\,J_e/q .
\]
If both multipliers have moduli at most $e^L$, then $T\le\cosh L$. Their moduli are reciprocal and the trace is real. In particular
\[
 J_e\ \ge\ q\,\frac{e^{-x}\cosh y-\cosh L}{\sinh x}.                 \tag{1}
\]
The closed path eliminates the need to normalize the wave at a point on the ellipse. No division by the inner frequency occurs in the resulting lower bound.

## 2. Passing from the current to the signed integrand

Put $U_0=pA$, $X=p\bar B$, $Z_0=\rho U_0$ and $z=e^{-x}$. For $x\ge |y|$,
\[
\begin{split}
 |X+zZ_0|^2 &-(1-ze^y)(|X|^2-ze^{-y}|U_0|^2)\\
 &=ze^{-y}|e^y X+Z_0|^2
     +z(e^{-y}-z)(|U_0|^2-|Z_0|^2)\ \ge0 .
\end{split}
\]
Here $|\rho|\le1$ follows from the exterior current because $q>0$. Substituting $|U_0|^2-|X|^2=pq$ into the completed square for $I_v$ gives
\[
 I_v\ge \frac{\cosh x-\cosh y}{\sinh x}I_0
    -W_p\,\frac{1-e^{-x}\cosh y}{\sinh x}
 \ \ge -W_p\,\frac{\cosh L+1}{\sinh x}.
\]
The coefficient of $I_0$ belongs to $[0,1]$ since $e^{-x}\le\cosh y$. In the second inequality use (1) before taking an absolute value. If $x\ge |y|$ then $x\ge 2\pi\omega>7$. Enlarge $L$ to at least 6. With any certified $g\le (x+|y|-L)/n$ this proves
\[
 I_v^-\ \le\ \frac{1.01}{\beta}(1+2|y|)
                \exp[-\max(2|y|,ng)].                              \tag{2}
\]
Indeed $(1+e^{-L})^2/(1-e^{-2x})<1.01$ and $W_p e^{|y|}\le (1+2|y|)/\beta$ by $e^v\ge1+v$. The alternative exponent $2|y|$ follows from $I_v^-\le 2 b_*(|p|)=W_p e^{-|y|}$ in [SMALLQ](SMALLQ.md). For $x<|y|$ this alternative suffices by $ng\le x+|y|$. The inequalities hold almost everywhere and their right sides remain finite at $p=0$. No neighborhood is deleted. More explicitly, $W_p=\beta^{-1}y/\sinh y$ is positive, even and at most $1/\beta$, with removable value $1/\beta$ at zero. Since $\beta>8$, this bound is uniform across all three spins and all mode labels. No estimate on $A$ or $B$ separately at $p=0$ is implicit here.

## 3. A periodic norm

On a full ellipse set $\xi=s+i\phi$ with $s>0$ fixed and $0\le\phi\le2\pi$,
\[
 r=1+d\cosh\xi,\quad B_0=d\sinh\xi,\quad f=\sqrt{B_0}R,\quad
 M=(OD_r-a)/B_0,\quad P=D_r/(\beta B_0),\quad v=(\lambda+1/4)/n^2.
\]
Use $D_r=r^2+a^2$. The positive orientation follows by starting at the rightmost point and moving up. Since $dr/d\xi=B_0$, $\Delta=B_0^2$, the radial equation becomes $R_{\xi\xi}+\coth\xi\,R_\xi+(K^2/B_0^2-\lambda)R=0$. Removing the first derivative and switching to $\phi$ gives
\[
 \ddot f=n^2 U f,\qquad U=(Mu+Pb)^2-v+h^2d^2/(4B_0^2).
\]
Let $W$ be any positive continuous piecewise linear function on $[0,\pi]$, extended to the full circle by reflection. Take the vector $(W^{1/4} f,W^{-1/4}\dot f/n)$. Its equation has diagonal entries $\pm\dot W/(4W)$ and off-diagonal entries $n\sqrt W,n U/\sqrt W$. The largest eigenvalue of the Hermitian part is $nF/2$, where
\[
 F^2=\frac{|W+U|^2}{W}+h^2\left(\frac{\dot W}{2W}\right)^2 .
\]
Differentiating the squared norm and integrating on each piece bounds the norm gain by $e^{L}$ with
\[
 L=\max\left(6,\ n\int_0^\pi F\,d\phi\right).
\]
Both halves have identical cost by complex conjugation. The coordinate change between this vector and the radial column is the same at the two ends up to the **common sign** of the continued square root. Every eigenvector of radial continuation therefore obeys the multiplier bound in §1. The same proof works when the matrix is defective.

## 4. A quadratic majorant with a rigorous quadrature error

Divide $[0,\pi]$ into 192 intervals of length $\delta$. For $\eta=(1,u^2,ub,b^2,v)$ define $A_*=(W,M^2,2MP,P^2,-1)$. On a cell replace $W+U$ by $(\mathcal I A_*)\eta$, where $\mathcal I$ denotes linear interpolation, omitting the $h^2$ term. In $F$ this costs at most the modulus of the error divided by $\sqrt W$, by the triangle inequality. If $|u|\le M_1$, $|b|\le B_1$, $n\ge N$, the integrated error on a cell is at most
\[
 \frac{\delta}{\sqrt{W_{\min}}}
 \left\{\frac{\delta^2}{8}\left[
 M_1^2\sup|(M^2)''|+M_1B_1\sup|(2MP)''|+B_1^2\sup|(P^2)''|\right]
 +N^{-2}\sup\left|\frac{d^2}{4B_0^2}\right|\right\}.
\]
For the interpolation bound, solve the zero-endpoint second derivative problem by integrating twice. Its Green kernel has one sign with absolute integral $z(\delta-z)/2$ at distance $z$ from the left endpoint, also bounding complex errors. The worker encloses derivatives on the entire cell by Acb. For $G=M,P$ one has $G_\xi=2c r-G\coth\xi$, $G_{\xi\xi}=2c B_0-G_\xi\coth\xi+G/\sinh^2\xi$ with $c=O,1/\beta$ respectively. Second $\phi$ derivatives differ by a sign.

For any cell weight $w>0$, bound the interpolated square root by $w/2+F_{\mathcal I}^2/(2w)$, using $N^{-1}$ for $h$. The square $F_{\mathcal I}^2$ is convex along a cell. In fact $|z|^2/W$ is jointly convex for $W>0$ by weighted Cauchy–Schwarz, and $1/W^2$ is convex. Hence the trapezoid is an upper bound. With indices $i=0,1$ for the endpoints and $D_W=(W_1-W_0)/(2\delta)$ the cell contributes at most
\[
 \frac{\delta w}{2}+\frac{\delta}{4w}
 \sum_{i=0,1}\left[\frac{|A_{*,i}\eta|^2}{W_i}
       +\frac{D_W^2}{N^2 W_i^2}\right].
\]
Summing yields a convex quadratic in $\eta$ plus a constant. In the code the lower triangle contains the full cross coefficients, and the derivative charge is stored separately as $H/N^2$. The four error coefficients above are stored as `err`. The 256 choices of ellipse, nodal $W$ and $w$ in `Form` are trial values only. Midpoints set exact positive weights. A floating calculation selects one form per rectangle. Every term in the selected inequality is evaluated with balls. No optimality claim or assumption about a WKB approximation is involved.

## 5. Angular parameter and continuous coverage

Write $A_0=at$. Always $1-2uA_0\le v\le v_H=1-2uA_0+A_0^2$ by comparison with the spherical problem. When $u>0$ and $0\le c\le1$ obeys $(1-c^2)u^2\ge A_0^2$, a better lower bound is
\[
 v\ge v_H-2(1-u)u(1-c).
\]
To see this, compare the angular form to the spherical operator of real order $k=cm$, adding the constant $(1-c^2)m^2+(a\omega)^2$. The potential difference is
$\cos^2\theta[(1-c^2)m^2/\sin^2\theta-(a\omega)^2]\ge0$.
In $z=\cos\theta$ write a test function as $(1-z^2)^{k/2}P$. After removing the factor, the spherical operator is
$-(1-z^2)P''+2(k+1)zP'+k(k+1)P$.
It is symmetric on polynomials with weight $(1-z^2)^k$ by integration by parts. It preserves degree with leading multipliers $(k+j)(k+j+1)$, so orthogonalizing the monomials gives a complete eigenbasis by density of polynomials. These are form eigenfunctions in the regular extension. For $k>0$ cutoffs over distance $\epsilon$ from the endpoints cost $O(\epsilon^k)$ in squared form norm, and for $k=0$ logarithmic cutoffs from $\epsilon^2$ to $\epsilon$ cost $O(1/|\log\epsilon|)$. The form domain for $m$ is contained in the comparison domain by the potential inequality on compactly supported tests and closure. Min-max at rank $j=\ell-m$ gives the claim after adding $1/4-2am\omega$ and dividing by $n^2$.

In each rectangle $[u_0,u_1]\times[b_0,b_1]$ use the better bound when $u_0>\max A_0>0$, with $c$ rounded down from $\sqrt{1-(\max A_0/u_0)^2}$. The upper and lower bounds for $v$ are then quadratic polynomials. Each rectangle has one sign of $b$. Thus $4\pi t+b+|b|=(x+|y|)/n$ is affine there.

Here is why the finite tests in `gap` cover the rectangle. Take either polynomial endpoint for $v$. Express $\eta$ in the tensor Bernstein basis of degree two on each interval. For an interval $[l,r]$, the basis is $(1-z)^2,2z(1-z),z^2$ in fractional distance $z$. The controls for a linear variable are $l,(l+r)/2,r$, and for its square $l^2,lr,r^2$. Products in different coordinates use products of controls. These identities follow by expansion. Hence the vector at every point is a convex combination of the nine controls, using just three when $u$ is fixed. Include the affine term in the same combination. By convexity of §4 and of the maximum with $6/N$, subtracting the bound for $L/n$ from the affine term gives a **concave** function of these coordinates. Its minimum is bounded below by the least control value. Interpolating between the two $v$ endpoints works by the same reasoning, even if some individual controls have reversed order. All error charges are constant on the rectangle. This yields $g$ in (2) without a frequency sampling assumption.

## 6. Integrating the loss

Use $z=\cos\theta\in[0,\sqrt3/2]$. Normalization and reflection parity give half the mass and half the kinetic energy on either hemisphere. The angular equation and $E\le\ell(\ell+1)+(a\omega)^2$ imply
\[
 \int_{-1}^1(1-z^2) S_z^2\,dz\le
 n^2-m^2+\max(0,(a\omega)^2-m^2)\le D^2,
\]
where $D$ uses $\omega=Om+Y(n)/\beta$ on a nonempty band. Indeed $m^2/(1-z^2)\ge m^2(1+z^2)$. Integrate the derivative of $(1-z)S^2$ from $z$ to 1. Cauchy–Schwarz and $(1-s)^2/(1-s^2)\le(1-z)/(1+z)$ for $s\ge z$ give
\[
 S^2(\theta)\le\frac1{2(1-z)}+\frac D{\sqrt{1-z^2}}.              \tag{3}
\]
At the equator use zero for odd $\ell-m$.

For $6\le\ell<88$ the code loops over every signed $m$, excluding the labels sent to quadrature through degree ten. For the other degrees we compute estimates even for labels subsequently integrated. Skip a whole mode or a subinterval only if the upper endpoint has $t<.18$. For either sign of $y$ use cells $[l,r]$ in $|y|$ from zero to $Y(n)$, with step $1/4$ if $\ell<42$ and $\ell-m\le3$, 1 otherwise below degree 42, and 2 thereafter. The final cell is clipped. Since $Y(n)<25$, 100 steps suffice. Use $N=n$ in §4 and $b=y/n$. The reported `mode` bound before (3) sums
\[
 \frac{1.01(r-l)(1+l+r)}{16\pi^2r_- \beta^2}
       e^{-\max(2l,ng)}
\]
by integrating (2) with $d\omega=dy/\beta$. A partly active cell pays the full amount. Bounds for extra quadrature labels are dropped **only** when the corresponding integral is included.

For $n\ge N=88.5$, $Y(n)/n<1/4$ by monotonicity, and $t\ge.18$ implies $0<u\le1$ as $\beta>8$. Use the $100\times20$ subdivision of $[0,1]\times[-1/4,1/4]$. Skip only rectangles strictly below the $t$ threshold. For each remaining rectangle the worker certifies
\[
 g>\min(1,.26+2.35(1-u_0))\ge\min(1,.26+2.35(1-u)).
\]
Formula (3) gives $S^2\le4n$ since $t_{\max}=Ou+Y(n)/(n\beta)\le .80+.25/8$, $D\le n\sqrt{1+t_{\max}^2}$ and $1/[2(1-z)]\le 2+\sqrt3$. Take 90 percent of the $ng$ exponent and 10 percent of $2|y|$ in (2). The integral over the full real line of $(1+2|y|)e^{-.2|y|}$ is 110. With $r=.9\cdot .26$, $s=.9\cdot 2.35$, the bound at fixed $n$, apart from $4\cdot1.01\cdot110/(16\pi^2r_-\beta^2)$, is
\[
 2n^2 e^{-.9 n}+\frac{n e^{-rn-s/2}}{1-e^{-s}}.
\]
We used $e^{-\min(A,B)}\le e^{-A}+e^{-B}$ and summed the geometric series in $\ell-m$. Sum each term by its first successive ratio, which decreases. This proves a one-sided estimate **to infinity**, including degrees beyond $10^{17}$. For absolute convergence and angular continuity we retain the independent estimates in [DERIVATION §4](DERIVATION.md).
