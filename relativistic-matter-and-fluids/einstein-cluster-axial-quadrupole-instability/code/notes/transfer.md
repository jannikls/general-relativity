# Radial transfer and low-frequency limit

**Certified computation for the finite disk.** The inputs are $K=1331/1536$, the exact center $z_0$ in the matching note, and $R=10^{-6}$. The indices 2–4 below describe [the first transfer](../cold/transfer.hpp). The numbering of the low-frequency argument is retained for cross-reference. That argument is an **analytical proposal**.

## 2. Columns and matching

Put $u=m/r$, $k=\sqrt{1-2u}$, $w=u/k^2$, $d=m_r$, $\alpha(5)=k_5$, $(\log\alpha)'=w/r$ with prime here denoting $d/dr$. In the shell put
\[
 p=(\Lambda r/\alpha)^2,\quad g=p+w,\quad t=2k(1-w)w/g,\quad
 B=d(1+4w)-6wu,\quad C_0=d(1+2w-w^2/2)-6wu,\quad
 \Delta=(p+B)(p+C_0)+4wp.
\]
Write $h=rq_t/\alpha$, $j=W/r^2$. The system being integrated is
\[
 \frac{d}{dr}\binom h j=
 \frac1{rk}
 \begin{pmatrix} k(1-w)+U&T\\ V&-2k-U\end{pmatrix}\binom h j,
\]
\[
\begin{split}
 T&=1+p/4-2dw[C_0+p(1-w)-pw(p+B)/16]/\Delta,\\
 U&=-2dwt[3p+C_0+p(p+B-2w)/4]/\Delta,\\
 V&=4+2dw[3/g+(1-w)(p-w)/g^2]\\
  &\qquad+2dt^2[wC_0+5wp-p(p+B)]/\Delta .
\end{split} \tag{1}
\]
In vacuum use $T=1+p/4,U=0,V=4$. At both edges transmit $(h,j)$ continuously. At 5 the differentiated position current makes $W=C+8\pi NL X_D$ continuous, where $C$ denotes the invariant curl variable of the operator note. Imposing continuity of $C$ would change the matching test.

At 1 use the regular core solution with $j/r^2\to1$,
\[
 a_0=1,\quad a_i=a_{i-1}\frac{p(1)}{2i(2i+5)},\qquad
 (h_c,j_c)=\sum_{i\ge0}((4+2i)/4,1)a_i .
\]
On the frequency disk of radius $R=10^{-6}$ around $z_0$, $\alpha(1)>0.7$ from the lapse calculation and $|\Lambda|<0.0035$, hence $|p(1)|<10^{-4}$. Both sums have modulus below 2. The tails after index 18 are below $10^{-72}$ even using only $|a_i|\le10^{-4i}$.

Set $M=16K/25$, $f=1-2M/r$, and choose $z=r-5+2M\log((r-2M)/(5-2M))$ in vacuum. Thus $z(5)=0$ and $dz/dr=1/f$. The decaying solution is fixed by
\[
 \Psi_{zz}=(\Lambda^2+V_e)\Psi,\quad V_e=f(6/r^2-6M/r^3),\quad v=e^{\Lambda z}\Psi,
\]
\[
 v(z)=1+\int_z^\infty \frac{1-e^{-2\Lambda(y-z)}}{2\Lambda}V_e(y)v(y)\,dy . \tag{2}
\]
The kernel has modulus at most $\min(y-z,1/|\Lambda|)$ for $\Re\Lambda>0$. Ordered Volterra iteration gives locally normal convergence by the exponential series, also after differentiating once in $z$ with kernel $-e^{-2\Lambda(y-z)}$. The vacuum relation $j=\Psi/r$ and $4h=k(rj'+2j)$ gives the column multiplied by the constant 5 at the matching radius,
\[
 (h_e,j_e)(5)=\big((k_5\Psi+5\Psi_z/k_5)/4,\Psi\big).
\]
Integrate this column **inward** through (1) to 1. The scalar tested is
\[
 F(\Lambda)=\Lambda^2\,[h_cj_e(1)-j_ch_e(1)] . \tag{3}
\]
Liouville's formula gives a nonzero factor $5\alpha(5)/\alpha(1)$ for moving the determinant of two shell columns from 5 to 1. The extra factors 5 and $\Lambda^2$ in the exterior convention and (3) are nonzero on the disk. All normalizations are analytic and fixed before propagation. There is no frequency-dependent norm division.

## 3. Large-radius endpoint and the vacuum transfer

Here is the tail construction in **far_data**. Simply setting the integral in (2) to zero even at a large radius is too inaccurate for the small winding contours. Use a finite inverse-power expansion as a trial solution and estimate its defect with the same Volterra operator. Set $r_0=32768$, $N=215$ and
\[
 v_N=\sum_{n=0}^N a_n r^{-n},\quad a_{-1}=0,\quad a_0=1,\quad
 2\Lambda(n+1)a_{n+1}=[6-n(n+1)]a_n+2M(n^2-4)a_{n-1}.
\]
The coefficient stored at $r_0$ includes $r_0^{-n}$. No convergence of the infinite expansion is assumed. The residual of
\[
 (f v')'-2\Lambda v'-6(r-M)v/r^3=0
\]
is the sum of the two monomials with powers $-N-2,-N-3$ and coefficients
\[
 [N(N+1)-6]a_N-2M(N^2-4)a_{N-1},\qquad
 -2M[N(N+2)-3]a_N.
\]
Let $D$ be the sum of their absolute integrals in $dr$ on $[r_0,\infty)$. Multiplication of the residual by $f$ for the $z$ equation is canceled by $dz=dr/f$. With $L=0.0034<|\Lambda|$ the error bounds at $r_0$ are
\[
 |v-v_N|\le D e^{6/(Lr_0)}/L,\qquad
 |v_z-f v_N'|\le D e^{6/(Lr_0)}.
\]
Indeed, iterate the inhomogeneous Volterra equation with one residual insertion, using $\int_{z(r_0)}^\infty V_e\,dz\le 6/r_0$. With $j$ potential factors before that insertion their integral is bounded by $(6/r_0)^j/j!$. The outermost kernel in the differentiated series costs 1, the other $j$ kernels each cost $1/L$. The two shots give $De^{6/(Lr_0)}<4\,10^{-103}$. Convert the enclosed data by $\Psi=e^{-\Lambda z}v$, $\Psi_z=e^{-\Lambda z}(v_z-\Lambda v)$.

For the transfer set $b=\Psi_z$. In the radius variable clear the denominators,
\[
 (r-2M)\Psi'=rb,\quad
 r^3(r-2M)b'=[\Lambda^2 r^4+6(r-M)(r-2M)]\Psi .
\]
At radius $r$ use $s=\min(r/16,512,r-5)$, Taylor-expand in $(r'-r)/(-s)$ to degree 144 and evaluate at 1. Propagate the two basis vectors separately and multiply the endpoint matrix by the incoming balls. For the complex radius disk of size $D_s=4s$ put $a=r-D_s,\ H=1-2M/a,\ m_*=0.0035+3/r$. In norm $\max(|\Psi|,|b|/m_*)$ the coefficient row bound is
\[
 Q=\max\{m_*/H,\ [0.0035^2/H+6(1+M/a)/a^2]/m_*\}.
\]
This follows from $|r'|\ge a$ throughout the disk. Integrating on straight segments gives the growth bound $e^{D_sQ}$. Cauchy's geometric tail after degree 144 is at most $e^{D_sQ}/(3\cdot4^{144})$ times the initial norm. The code includes both initial basis norms and the conversion back to unweighted coordinates. This takes 163 steps to exactly 5.

## 4. Matter intervals, lapse and simultaneous frequency coverage

Use the norm $\max(|h|,|j|/2)$. At current radius $x$ keep the logarithmic lapse $A=\log\alpha(x)$ as a real ball. For each trial inward step $s$ test the **product** of the whole frequency box $|\Re(\Lambda-z_0)|,|\Im(\Lambda-z_0)|\le R$ and the complex radius disk $|r-x|\le8s$. The second shot uses its own box of the same size. In **bounds** use
\[
 u'=K(r-1)(3-r)/r^4,\qquad d'=2K(3-2r)/r^4,\quad
 p(r)=\Lambda^2 x^2 e^{-2A}\exp\left(\int_x^r 2(1-w(t))\,dt/t\right).
\]
Enclose each integral by the complex displacement times the rectangular range of its integrand, valid by convexity along a straight segment. Require $\Re(1-2u)>0$ for the chosen square root, and exclude zero from both $g$ and $\Delta$. The disk may extend across a material edge. Use only its one-sided shell formula for analytic extension. Accepted steps cover exactly the shell. Failure to resolve a predicate forces halving or aborts the certificate.

Let $Q_a$ bound the weighted matrix row sums in (1) over that product, $D_a$ bound $|w/r|$, and $Q_b$ be the analogous matrix bound using radius $s$. Require $8sQ_a<10$, $sQ_b<1/4$. For each of the two point shots use ordinary Taylor coefficients at $x$ in $r-x$ through degree 65. With $A(r)=A+\int_x^r w(t)\,dt/t$, elementary polynomial operations with ball coefficients give (1)'s matrix coefficients $M_j$. Use
\[
 y_n=\frac1n\sum_{j=0}^{n-1}M_jy_{n-1-j}.
\]
At $-s$ the added errors are bounded in column norm and logarithmic lapse respectively by
\[
 \frac{\|y_0\| e^{8sQ_a}}{7\cdot8^{65}},\qquad
 \frac{8sD_a}{7\cdot8^{65}} .
\]
These are Cauchy tails at ratio $1/8$. The second bound uses the increment of the logarithmic lapse. Both are added at every step before continuing. All choices of subdivisions are verified by the tests themselves. The lapse calculation yields $\alpha(1)=0.72897795594314303\ldots$ to the precision displayed in the record. Each shot takes 2,498 shell steps. The first shot also proves the whole-disk bound $\sum s Q_b<11$. The geometry and lapse are independent of frequency. This last total bounds the logarithm of the norm amplification by integrating the row sum on the real radius interval.


## 7. A sharper exterior boundary estimate

One can control the **normalized exterior column all the way to zero**, even for nearly imaginary approach. This estimate is independent of the numerical proof on the smaller disk. Use $t=z+5$ here as a spatial variable. Set $q=|\Lambda|$, $0<q\le1/5$, $\Re\Lambda\ge0$. At the exterior endpoint,
\[
 \Lambda^2(h_e,j_e)(5)
  = \left(\frac{k_5}{4}(U_0+5\partial_r U_0),\, U_0\right)_{r=5}
       +O\!\left(q(1+|\log q|^2)\right),\qquad
 U_0(r)=15r^3\int_r^\infty \frac{ds}{s^6(1-2M/s)}.                \tag{5}
\]
The two limiting entries are strictly negative and strictly positive, respectively. On the imaginary boundary away from zero use (2) to define the exterior solution by continuity. There its current satisfies
$\Im(\Psi_z\bar\Psi)=-\Im\Lambda$ since the potential is real and the plane wave at infinity has this current. Thus neither exterior entry at 5 vanishes there. These are boundary data for an eventual shell estimate. The real-radius shell denominator can still vanish on that boundary.

Here are details of the uniform estimate. Split
\[
 V_e=6/t^2+B_e(t),\qquad |B_e(t)|\le C(1+\log t)/t^3.
\]
Indeed $t=r+2M\log((r-2M)/(5-2M))$, so $t\asymp r$ and $t-r=O(\log t)$. Write $K_\Lambda(a)=(1-e^{-2\Lambda a})/(2\Lambda)$, with $K_0(a)=a$. Resolve just the $6/t^2$ part of (2) to obtain the kernel
\[
 G_\Lambda(t,y)=K_\Lambda(y-t)+
   \int_t^y K_\Lambda(s-t)\frac6{s^2}G_\Lambda(s,y)\,ds .
\]
At fixed $q>0$ the Volterra series converge absolutely by $|K_\Lambda|\le1/q$ and integrability of both potentials. The renormalized solution $U_\Lambda=\Lambda^2v$ satisfies
\[
 U_\Lambda(t)=\Lambda^2+\frac{3\Lambda}{t}+\frac3{t^2}
       +\int_t^\infty G_\Lambda(t,y)B_e(y)U_\Lambda(y)\,dy .       \tag{6}
\]
The free term solves the equation with $6/t^2$ alone, as follows by substitution in $v''-2\Lambda v'=6v/t^2$ with the normalization at infinity. For imaginary frequencies the same identity follows by the absolutely convergent integrals or a limit from the right.

Since $|K_\Lambda(a)|\le a$, iteration on a finite interval gives
\[
 |G_\Lambda(t,y)|\le G_0(t,y)=\frac{y^3/t^2-t^3/y^2}{5},\quad
 |G_\Lambda-G_0|\le q(y-t)G_0 .
\]
For the formula solve $\partial_t^2 G_0=6G_0/t^2$, $G_0(y,y)=0$, $\partial_t G_0(y,y)=-1$. For the difference telescope each product in the series, using $|K_\Lambda(a)-a|\le q a^2$ and the fact that its step lengths sum to $y-t$.

Put $R_q=1/q$, $A_q(t)=t^{-2}+q^2$. Uniformly for $5\le t\le y$,
\[
                |G_\Lambda(t,y)|\frac{A_q(y)}{A_q(t)}\le C y .   \tag{7}
\]
For $y\le R_q$ use $G_0$. For $t\ge R_q$ use the simplex bound $R_q\exp(6R_q/t)\le e^6 R_q$. For $t<R_q<y$, the direct kernel plus all iterates with first integration point at least $R_q$ cost at most $e^6R_q$. For the rest, iterate on $[t,R_q]$ with kernel $(s-t)6/s^2$. The resulting bound is
\[
 e^6 R_q\left(1+\int_t^{R_q}G_0(t,s)6/s^2\,ds\right)
          \le C R_q^3/t^2 .
\]
This gives (7).

The integrable majorant $Cy|B_e(y)|$ proves $|U_\Lambda|\le C A_q$ by ordered iteration in (6). The same argument at zero gives a unique solution with $|U_0(t)|\le Ct^{-2}$ and $t^2 U_0(t)\to3$. To see the rate, subtract (6) at zero and divide by $A_q(t)$. The free difference divided by this weight is at most $C\min(qt,1)$. In the kernel difference acting on $U_0$, use the telescoping bound for $y\le R_q$ and (7) for $y>R_q$, with $G_0(t,y)y^{-2}/A_q(t)\le Cy$. This gives an error bounded by
\[
 C\int_5^\infty \min(qy,1)y|B_e(y)|\,dy\le Cq(1+|\log q|^2).
\]
Resolving the remaining difference by (7) adds at most a fixed multiple of this bound to the free difference estimate, since every term with at least one integration has that same weighted integral at the last point. Hence
\[
 |U_\Lambda(t)-U_0(t)|\le C A_q(t)
          [\min(qt,1)+q(1+|\log q|^2)] .
\]
At $t=5$ the differentiated equation
$U'_\Lambda(t)=-\int_t^\infty e^{-2\Lambda(y-t)}V_e(y)U_\Lambda(y)\,dy$
gives the same convergence rate for the derivative by integration, using $|e^{-2\Lambda a}-1|\le2\min(qa,1)$. The formula at zero follows by dominated convergence at every fixed $t$ or by differentiating (6).

Finally $U_0$ solves $(f\partial_r U_0)'_r=6(r-M)U_0/r^3$. One solution is $r^3$, so reduction of order and the coefficient $3$ at infinity give (5). The integral there is positive and at most $1/(5r^5 f(r))$. This gives $U_0+r\partial_r U_0\le-3/(r^2 f(r))$. At 5 the extra $-\Lambda U_\Lambda$ in $\Lambda^2\Psi_z$ costs $O(q)$, proving the claimed limit.
