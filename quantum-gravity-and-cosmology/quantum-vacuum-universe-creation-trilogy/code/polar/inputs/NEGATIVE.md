# Absolute omissions for the test of negative polar flux

This test concerns the stationary polar mode functional. The panel complement has absolute contribution below $1.024466\cdot10^{-6}$ in $F$ units **uniformly** over $.87\le a\le .99$. The allowance used for reduction is $1.1\cdot10^{-6}$. The finite integrals must still be enclosed separately at every reported spin. Uniform control of the tails does not certify the signs between grid points.

Use the definitions, differential equations and current normalizations of [TAILS §§1–3](TAILS.md), all with $M=1$. [negative.py](negative.py) independently sets the mesh and bounds, sharing only the rational interval class, first edge formula, directed exponential and log lower bound from [tails.py](tails.py). The wider parameter interval has
\[
 .141<d=\sqrt{1-a^2}<.4931,\qquad
 \alpha_->H=6.45,\quad \alpha_+>K=19,\quad
 \alpha_++\alpha_-<90,\quad (1-d)/(\pi d^2)<D_f=14 .
\]
In particular $d(.87)>.493$. Put $W=4.5$, $N=10.5$, $n=\ell+1/2$, $t=\omega/n$, $L=\ell(\ell+1)$. The panels cover $[e_{j_\ell},W]$ for $\ell=0,\ldots,9$, where $e_j=10^{-10}(3/2)^j$ for the starting indices
\[
 (33,33,33,44,47,49,51,52,53,54).
\]
Since $.45(N-1)<W<.45N$, the following partition covers the complement up to shared edges.

| Region | Absolute upper bound in units $10^{-12} F$ |
|---|---:|
| $\ell=0,1,2$ and $0<\omega<e_{33}$ | 23991 |
| $3\le\ell\le9$ and $0<\omega<e_{j_\ell}$ | 157936 |
| $n\ge N$, $0<t\le.18$ | 4973 |
| $n\ge N$, $.18<t\le.45$ | 3679 |
| $\omega\ge W$, $t>.45$ | 833887 |

## Common estimates

For $A=r^2+a^2$, $\Delta=A-2r$, $G=2r(r^2-a^2)+a^2\Delta$ and $B_1=\Delta A^2$, $B_0=\Delta G$, the exterior potential is $V=(EB_1+B_0)/A^4$. Expand $B_i'A-4B_i A'$ in $r-r_+$. The constant through quadratic coefficients are positive for both polynomials. For example the coefficient of degree two for $i=0$ is
\[
 8(1+d)^2[3+d(12-22d)+2d^3].
\]
Every coefficient from degree four through the highest is negative. The checker verifies the exact factorizations by comparing integer coefficients at nine values of $d$, sufficient since the degrees in $d$ are at most eight. It evaluates the factored forms on the entire parameter interval. Dividing by $(r-r_+)^3$ proves strict decrease from positive to negative infinity, regardless of the cubic term. Consequently the exterior energy $|Z_*|^2+(\omega^2-V)|Z|^2$ is bounded above by its two end values $\le4\omega^2$. The same convexity argument as in TAILS §2 gives $|Z_*|\le2\omega$ also on $V>\omega^2$.

The angular span estimate $2(\Lambda+a^2\omega^2+1)$ there, for eigenvalues $E\le\Lambda$, gives $16$ per mode in the first row and $3n^2$ per mode in rows two through four, by $E\le L+a^2\omega^2$. In the fifth row $\Lambda=6\omega^2$ suffices since $.45^{-2}+a^2<6$, so the **sum** of angular endpoint squares is at most $15\omega^2$.

## Lower contours for rows two through four

The continuation identity of TAILS §3 is
\[
 I_v=\frac{zh\,\omega\tau-J}{2\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)}.
\]
Here $\omega\tau$ is the exterior current and $J$ is its value after continuation below both roots. Set $u=d e^\xi$, $B=(u-d^2/u)/2$, $r=1+(u+d^2/u)/2$, $m=A/B$, $g=m^{-1/2}$, $f=gZ$, $\nu^2=E+1/4$. The lower ellipse from $u_0$ to $-u_0$ has the bound
\[
 |I_v|\le
 \frac{\mathcal E(0)e^{(C_{u_0}\omega^2+.1)/n}}
 {\sinh(\alpha_+\omega)\sinh(\alpha_-\omega)},\quad
 \mathcal E(0)=\frac{|f_\xi|^2+\nu^2|f|^2}{2\nu}\bigg|_{u=u_0},
\]
with $C_{u_0}$ as in TAILS §3. Every center passes $\pi d^2/(4B(u_0)^2)<.1$.

For $s\le t\le T\le.18$ use the real intervals $[u_L,u_R]$, $u_R=u_0^2/u_L$. For row two the pairs $(u_L,u_0)$ from $\ell=3$ to $9$ are
\[
 (.85,17.8),(.75,10.8),(.70,7.9),(.70,5.9),(.65,5.3),(.70,4.8),(.75,4.5).
\]
Here $s=0$, $T=e_{j_\ell}/n$, $n_0=n$. For row three use $s=j/50$, $T=(j+1)/50$, $n_0=N$ with pairs for $j=0,\dots,8$ given by
\[
 (.65,5.3),(.8,4.3),(.95,3.9),(1.1,3.7),(1.3,3.5),
 (1.5,3.4),(1.7,3.4),(2,3.3),(2.45,3.3).
\]
The checker bounds $m$ by its larger endpoint upper bound $m_0$ since it has one minimum. It checks $g_\xi/g>0$ at the left endpoint and $<0$ at the right. With lower bounds
\[
 b\le\sqrt{1-m_0^2T^2-d^2/(4B(u_L)^2n_0^2)},\qquad
 \delta\le\log(u_0/u_L)
\]
it checks $b\delta n_0>1$. Thus the real equation for $f$ has coefficient at least $b^2n^2$. Projection onto the two center phases as in TAILS §3 bounds the center energy by
\[
 \mathcal E(0)\le P_b\omega^2 e^{-2b\delta n}/n,\qquad
 P_b=2m_0[4+9(1.02/b)^2].
\]
The factor $1.02$ bounds $\nu/n$. Write $L_p(k)=n_0^p e^{-kn_0}$ for row two. For a full tail divide this expression by $1-(1+1/N)^p e^{-k}$ as a geometric majorant, testing that the ratio is below one. Set $k=2b\delta-C_{u_0}T^2$. For $s=0$ use $\sinh x\ge x$. Otherwise $\omega\ge N/50$ and $e^{2HN/50}>12.5$, so $\sinh(\alpha_\pm\omega)\ge.46 e^{\alpha_\pm\omega}$. Since $e^{.1/n}<1.03<5(.46)^2$, integrating with width $n(T-s)$ gives respectively
\[
 3D_f P_b(T-s)\frac{1.03}{HK}L_2(k),\qquad
 15D_f P_b(T-s)T^2 L_4(k+(H+K)s).
\]

For row four start at $u=.6$. This lies outside the event horizon throughout the range. There $V\le(E+3)/m^2<\omega^2/2$ by $G/A^2\le2/r+a^2/r^2<3$ and the tested lower bound for $m(.6)$. Thus $|Z|<3$. The tortoise length to $u=3$ is at most $\max(m(.6),m(3))\log5<54$. At the contour start $u_0=3$,
\[
 |Z|\le3+108\omega<110\omega,\quad |f|<55\omega,\quad
 |f_\xi|<7\omega,\quad \mathcal E(0)<1900 n\omega^2 ,
\]
using $4<m(3)<2.3^2$, $f_\xi=(g_\xi/g)f+Z_*/g$, and $\nu^2/n^2\le1+.45^2a^2$. On each adjacent interval $[s,T]$ from $.18,.19,.21,.30,.45$ use the smaller endpoint value $k$ of the concave function $(H+K-C_3 t)t$. The cost is at most $15 D_f\cdot1900(T-s)T^2 L_6(k)$.

## Upper contour for row five

Use the upper arc $r=1+x+iy$, $x^2+y^2=d^2$ of TAILS §5. In this parameter range
\[
 \Re(\Delta\bar A^2)=8y^2[d^2(1+x)^2-(1-d^2)^2]\le0
\]
since $d(1+d)<1-d^2$. Thus $p=\omega\sqrt{1-\beta\Delta/A^2}$ with $\beta=E/\omega^2<6$ has $|p|\ge\omega$ throughout the half-disk by the harmonic minimum principle applied to $\Re(1-\beta\Delta/A^2)$, which is also at least one on the real diameter. On the arc $2(1+x)\Re A-\beta x>0$. Indeed $\Re A=2(1+x+x^2-d^2)>0$, and for $x\ge0$ the linear coefficient in $4(1+x)(1+x+x^2-d^2)$ exceeds $6$. Thus $\Im(p\,dr_*/d\phi)\ge0$ as required for the leading growth term.

For the other terms put $v=1+x$, $w=y^2$, $e=x^2+w$. Direct multiplication gives
\[
 \begin{split}
 |A|^2&=4[(v-w)^2+v^2w],\\
 |\Delta'A-4r\Delta|^2&=16[(xv+w(1+2x))^2+w(1-x^2+w)^2],\\
 |G|^2&=[4xv^2-(4v+2-2e)w]^2+w[4v^2+(6+4x-2e)x]^2.
 \end{split}
\]
As an independent algebra check, the script builds the original complex expressions with Gaussian integer arithmetic and checks all four polynomial identities on a nine-by-nine integer grid in $x,y$. The differences have degree at most eight in each variable, so this is an identity test. This caught a missing $4x^2$ in $\Im(G)/y$ in an early expansion. The corrected formula above passes with the same norm allowance.

Rational rectangle bisection in $x,w$ discards only boxes separated from the allowed interval of $d^2$. It checks the latter two expressions are strictly below $1.2^2|A|^6$ and $.9^2|A|^6$ respectively on every remaining box. Hence the integrated correction to the logarithmic norm of $(\sqrt p Z,Z_*/\sqrt p)$ is at most
\[
 \pi d\left(6\cdot1.2/4+.9/W\right)<3.1 .
\]
The leading integral and orthogonal endpoint waves as in TAILS §5 give $|B_i|\le e^{3.1-H\omega/2}$, $|A_i|<2$. Since $e^{HW},e^{(K-H/2)W}>10^6$, one obtains $|X|\le1.01 e^{3.1-H\omega/2}$ and $h^2/(1-h^2)\le .001e^{-H\omega}$. The resulting $|I_v|\le1020\omega e^{-H\omega}$ yields the row bound
\[
 15\cdot1020 D_f e^{-HW}(W^3/H+3W^2/H^2+6W/H^3+6/H^4).
\]

## Infrared cancellation for row one

Let $0<\omega<e_{33}<w=6.5\cdot10^{-5}$, $y=r_*(r)-r_*(2)$ and $h_0=r^2/A^2$. On each of $[1.52,2]$ and $[2,4]$, $V>w^2$ by the geometric term alone. The tortoise length is below $180$, $\int dr/A>.095$, and the endpoint drop of $h_0$ exceeds $.03$. Since $G/A^3\ge -h_0'$, projecting $Z$ on its phase at $2$ in the direction with nonnegative projected derivative gives
\[
 (.03+.095L-180w^2)|Z(2)|\le2\omega
\]
by integrating the real projected equation. The projection stays positive and nondecreasing unless the initial magnitude is zero, in which case the estimate already holds. Thus $|Z(2)|\le B_\ell\omega$ for $B_\ell=70,10,4$ respectively.

For $r\ge2$, $dy/dr\le1+6/(r-1)$ by $4/a^2<6$. Hence $y(10)<23$, $\omega y(.75/\omega)<1$, $\omega y(.5/\omega)<.65$ using $\omega\log(1/\omega)\le14w$. For $\ell=0$ the outgoing unit solution $g_0$ satisfies
\[
 g_0(y)=e^{i\omega y}+\int_y^\infty
 \frac{\sin(\omega(s-y))}{\omega}V(s)g_0(s)ds .
\]
The kernel norm beyond $1/\omega$ is bounded by $b=[(2+a^2/R)/(2R^2)+a^2\omega^2/R]/\omega$ with $R=.75/\omega$, by integrating the potential measure $Vdy$. This bound increases with $\omega$, and $b/(1-b)<.01$. The corresponding tail contribution to $g_0$ is below $.01$ in modulus and to its derivative below $.01\omega$. Iterating the remaining nonnegative kernel gives $\Re g_0\ge\cos(\omega y)-.01>0$ for $0\le y\le1/\omega$. Differentiating at zero and using the interval to $r=10$ gives
\[
 -\Re g_0'(0)\ge c(c-.01)(h_0(2)-h_0(10))-.01w>1/7,\quad c=1-(23w)^2/2.
\]
Since $Z$ is a multiple of $g_0$ with modulus $\sqrt\tau$, the exterior derivative bound gives $\tau\le196\omega^2$.

For $\ell=1,2$ put $r_b=.5/\omega$, $Y=y(r_b)$. On $[0,Y]$ one has $V\ge\omega^2$ by monotonicity of $\Delta/A$ there and $2\Delta(2)/A(2)>.25+a^2w^2$. The real solution $s$ with data $0,1$ at $y=0$ dominates
\[
 (1-\omega^2 y^2/2)\sqrt{A(r)A(2)}(r-1)
 \int_2^r\frac{du}{\Delta(u)(u-1)^2}.
\]
The unweighted expression is the increasing static solution at $E=2$ by reduction of order with $R=r-1$. Differentiation gives nonpositive residual of the weighted expression under $\partial_y^2-(V-\omega^2)$. The difference has zero initial data and nonnegative forcing. Its integral equation thus preserves nonnegativity. Replacing $\Delta(u)$ by $(u-1)^2$ gives $s(Y)>.13/\omega^2$. The identity $\Im(\overline{Z(0)}Z(Y))=s(Y)\omega\tau$ in $y$ coordinates and the derivative bound now give $\tau\le T_\ell\omega^2$ with $T_\ell=B_\ell(B_\ell w+1.3)/.13$. Take $T_0=196$.

To compare the two currents, continue on $r=1+e^{-i\phi}$, $0\le\phi\le\pi$. In $x=r-1$ the static polynomials normalized at $x=1$ are $1,x,(x^2-d^2/3)/(1-d^2/3)$ respectively. Their coefficient norms $p$ are $1,1,(1+d^2/3)/(1-d^2/3)$. A second static column is the decaying series $x^{-\ell-1}\sum_{k\ge0}a_k x^{-2k}$ normalized to one at $x=1$. Before normalization $a_0=1$, and substitution into $(\Delta R')'=LR$ gives
\[
 [m(m-1)-L]a_k=d^2(m-2)(m-1)a_{k-1},\qquad m=\ell+1+2k .
\]
The positive coefficients have limiting ratio $d^2<1$. Thus the normalized columns $P_s,Q_s$ are bounded by $p,1$ along the arc and real at both ends. At $r=2$, $u=\Delta P_s'\ge a^2\ell$, $v=-\Delta Q_s'\ge a^2(\ell+1)$, so $W_s=u+v\ge W_0=a^2(2\ell+1)$.

Write $(R,\Delta R')/\omega$ in the static columns with coefficients $c,b$, $F_0=R/\omega$ and $N_0=p|c|+|b|$. At the start
\[
 c=((v-\mu)F_0+D_0)/W_s,\quad b=((u+\mu)F_0-D_0)/W_s,\quad
 \mu=2\Delta(2)/A(2)<v,\quad D_0=\sqrt{A(2)}Z_y/\omega.
\]
Thus $N_0(0)^2\le D_\ell=2p^2[B_\ell^2/A(2)+16A(2)/W_0^2]$. On the circle $|L_1|=|E-L-\omega^2A^2/\Delta|\le34\omega^2$. Variation of constants gives $dc/dr=Q_s L_1 F_0/W_s$, $db/dr=-P_s L_1 F_0/W_s$. Thus $|F_0|\le N_0\le N_0(0)e^{2p\,34\omega^2\phi/W_s}$. At real endpoints the scaled current is $-W_s\Im(\bar c b)$. The derivative of this expression in $\phi$ has modulus at most $34\omega^2 N_0^2$ on the whole path, giving
\[
 |J-\omega\tau|\le J_\ell\omega^4,\qquad J_\ell=34\pi D_\ell e^{4\pi p\,34w^2/W_0}.
\]
Finally $1-zh\le90\omega$ gives $|I_v|\le(J_\ell+90T_\ell)\omega^2/(2HK)$ by the cancellation identity. Multiply by $16D_f$, sum and integrate with weight $e_{33}^3/3$ to obtain row one.
