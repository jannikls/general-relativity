# Every seed in the prescribed classical family forms a trapped sphere

For the unmodified matched-mass family in [the complete initial-data construction](foundations/CENTER.md) at $\ell=1/2048$, **every $1/5\le B\le2/5$ traps**. In particular there is no trapping versus global dispersion separatrix on this parameter interval. $J_\ell$ still marks the onset of trapping *inside the open homogeneous triangle*. It does not divide the global outcomes. The equality case also traps, outside that triangle.

Here is a computer-assisted proof for $1/5\le B\le J_\ell$. It follows the layer beyond the first contact with the homogeneous region. The trapped sphere lies on an outgoing ray with label $u<B$, launched before central contact. This avoids any assumption of regular evolution of the axis *after* contact. We prove neither the later central worldline's detailed fate nor a threshold on any larger parameter family.

## The short region that decides the stated problem

We use the dimensionless radius $r=H_f R_{\rm area}/\ell$ and measure the metric in $(\ell/H_f)^2$. Write $F(\psi)=\ell^2 V(\psi)$ for the potential in these units and $F'=dF/d\psi$. The included [foundation](foundations/CENTER.md) gives the connection calculation, construction of the initial data including their Schwarzschild end, homogeneous solution, domain of dependence and uniqueness at the regular axis. Its final open question is the one treated here.

On the signed initial line use signed areal radius $y$ in these units and launch double-null labels $u=-y$, $z=y$. Use the physical half $z>u$ and time increasing with both labels. The base metric is $-E\,du\,dz$ with $E=e^{2w}$. In the homogeneous core,
\[
 t=\tfrac12(u+z)=I(a),\qquad \chi=\tfrac12(z-u),\qquad r=a\chi ,
\]
where $D(a)=\sqrt{4-\ell^2+\ell^2a^6}$, $I(a)=\int_a^1 s\,ds/D(s)$ and $J_\ell=I(0)$. The protected edge is $z=B$. For the new result we require only
\[
 B\le z\le B+Y,\qquad -z\le u\le B(1-2\xi_*),\qquad
 0<\xi_*<1/2,\qquad B(1-\xi_*)<1/4 .
 \tag{1}
\]
Here $Y\le 1/20$. Every part of the backward cone to the data outside (1) is in the known core, including the reflected part through the regular axis. Indeed on $z=B$ the latest required conformal time is $B(1-\xi_*)<1/4\le J_\ell$. The order of the labels and the core solution give this assertion even if a point of (1) is later in coordinate time than $J_\ell$. We never use a homogeneous continuation past the singular time. The distant mass adjustment at $H_f R_{\rm area}>1$ is causally irrelevant here.

## A regular transport system through outgoing marginality

Set
\[
 d=-r_u,\qquad K=E/(4d),\qquad m=r(1+4r_ur_z/E),\qquad
 c=m/r,\qquad L=K(1-c),\qquad Q=r\psi_u,\qquad T=r\psi_z .
\]
The quantity $m$ is the doubled geometric Hawking mass in the new units. In $r,d,K>0$ the equations split into two transport families
\[
\begin{aligned}
 r_z&=L,&d_z&=dK(c-Fr^2)/r,\\
 m_z&=T^2/K+Fr^2 L,& Q_z&=dT/r-dKrF'/2,\\
 K_u&=-KQ^2/(dr),& T_u&=-LQ/r-dKrF'/2,\\
 \psi_u&=Q/r .
\end{aligned}
\tag{2}
\]
No equation divides by $L$. Accumulation of squared scalar flux can drive $m/r$ past one in the narrow incoming layer. The proof encloses this flux even when $T$ changes sign.

To derive (2), the base and spherical Ricci contractions, scalar wave operator and null constraints of the foundation in scaled units give
\[
 r_{uz}=E(Fr^2-1)/(4r)-r_u r_z/r,\quad
 \psi_{uz}=-(r_u\psi_z+r_z\psi_u)/r-E F'/8,\quad
 r_{ii}=2w_i r_i-r\psi_i^2\quad(i=u,z).
\]
Insert $r_u=-d$ and $r_z=K(1-c)$ in the mixed equation to get $d_z$. In the derivative of $m$ the terms with $E_z$ cancel the $2w_zr_z$ term, leaving $Fr^2 L-4r_u T^2/E$. The $u$ constraint gives $K_u/K=2w_u-d_u/d=-Q^2/(dr)$. Expanding the derivatives of $r\psi_u,r\psi_z$ now gives the remaining equations.

### Initial and characteristic data

Let $s=\sqrt A$, $p=\ell\Pi$ and $g_y=\partial_y\psi$ on the initial slice, using $A,v,\Pi$ from the foundation in $H_f=1$ units. Here $g_y$ is a scalar derivative, unrelated to the gravitational coupling. The initial lapse in $(t,x)=((u+z)/2,(z-u)/2)$ is $1/s$. Thus on $u=-z$ use
\[
 r=y=z,\quad d=(s-v)/(2s),\quad K=1/(4ds^2),\quad
 Q=y(p/s-g_y)/2,\quad T=y(p/s+g_y)/2.
\]
The field is the prescribed $\psi=\Delta T_1$ with $\Delta=1/512$. The cutoffs $T_j=1-S_0(40(y-B)-j)$ for $j=0,1$ use the normalized primitive of the compact bump from the foundation. The remaining data on the collar are
\[
 v=-2yT_0,\qquad p=\sqrt{12-3\ell^2}\,T_0,\qquad
 s^2=1+v^2-m/y,
\]
\[
 \frac{dm}{dy}=y^2(p^2+F+g_y^2)-y g_y^2 m,\qquad m(B)=4B^3.
 \tag{3}
\]
This is the Hamiltonian constraint since $v,p$ vanish wherever $g_y$ is nonzero.

On $z=B$ set $\xi=(B-u)/(2B)$, $\chi=B\xi$ and $I(a)=B-\chi$. Supply just the four variables transported in $z$,
\[
 r=a\chi,\quad d=a/2+\chi D/(2a),\quad
 m=\chi^3D^2/a^3,\quad Q=\sqrt{12-3\ell^2}\,\chi/(2a).
 \tag{4}
\]
These follow by differentiating $r=a\chi$ with $a_t=-D/a$, $\psi_t=\sqrt{12-3\ell^2}/a^2$. The three remaining variables agree with the core by ordinary uniqueness of their $u$ equations along that edge.

### Why these seven transports suffice

For a smooth solution of (2) define the possible discrepancies
\[
 A_1=r_u+d,\qquad A_2=\psi_z-T/r,\qquad
 A_3=m_u+dFr^2+(1-c)Q^2/d.
\]
All vanish on the known core boundary. On the initial line take the difference of the $z$ and $u$ derivatives. For $r$ it is one, with $L+d=1$. For $\psi$ use $T-Q=rg_y$. Substitution of the initial data gives
\[
 T^2/K+Fr^2 L+dFr^2+(1-c)Q^2/d
 =y^2(p^2+s^2g_y^2+F-2vpg_y).
\]
This is precisely $dm/dy$, proving $A_3=0$ there as well. Differentiating with (2) gives
\[
 (A_1)_z=K(c A_1-A_3)/r,\qquad
 (A_2)_u=T A_1/r^2,\qquad
 (A_3)_z=2FrL A_1+Fr^2(A_1)_z+dF'r^2 A_2 .
\]
For the last identity the terms from differentiating $T^2/K$ proportional to $TQ$ and $T^2Q^2$ cancel the corresponding terms from $\partial_z((1-c)Q^2/d)$. The remaining $F'$ terms combine into $d F'r^2 A_2$. Integration along the two families bounds the supremum of the discrepancies up to time $t$ by a constant times its own integral from zero. The integral multiplied by the corresponding decreasing exponential is nonincreasing from zero. All three vanish.

Now $E=4dK$ yields both null constraints, the first from $K_u$, the second by differentiating $L$ in $z$ using $m_z$. The angular and scalar equations hold by construction. Differentiating $r_{uu}-2w_u r_u+r\psi_u^2=0$ in $z$ and substituting those mixed equations leaves
\[
 2r_u\left(\frac{E+4r_u r_z}{4r^2}-\psi_u\psi_z-w_{uz}\right)=0 .
\]
Since $r_u=-d<0$, the remaining mixed Einstein equation follows. On the initial line subtracting the $u$ constraint from the $z$ constraint gives $w_t=(v_y+y p g_y)/s$ as required by the momentum constraint. This verifies all components and the Cauchy data. The [symbolic cross-check](center_cert/check.py) expands the transport identities independently.

### Existence and uniqueness on the verified domain

On any compact range with $r,d,K>0$ the right sides of (2) are smooth and Lipschitz. Integrate along the indicated straight characteristics from the data. On a sufficiently short strip in $t$, each integration length is at most twice its time height. A closed supremum ball about the transported boundary values stays in the smooth range. Take the height small enough for the height times twice the right-side bound to fit inside the ball and twice the height times the Lipschitz constant to be less than $1/2$. Iteration then converges by geometric summation and gives uniqueness. The same proof in a characteristic rectangle uses the lower and left sides, or the prescribed diagonal for a triangle.

For smoothness, the directional derivative of each component in its transport direction is its right side. Differentiate the integrated equations in the other direction. At each order the top derivatives occur linearly under integrals with bounded first derivatives of the right sides as coefficients. Boundary terms at a moving lower limit use at most one fewer derivative of the right side. Differentiating the prescribed trace supplies the remaining boundary term. At first order this computation can be made with difference quotients. The coefficient is then the integral of the derivative along the segment between nearby values. Continuity and the integral inequality for the difference from the differentiated system give uniform convergence on compact substrips. Induction applies to the differentiated equations, bounding each order by $C+C\int_0^t M(s)\,ds$ for its running supremum $M$. The integrated bound is at most $C e^{Ct}$. Thus no derivative can obstruct continuation while the range stays compact inside $r,d,K>0$.

At an edge adjoining the core the transverse derivatives agree to every order. The derivatives of the $z$-transported variables are given by (2), and the transverse derivatives of the other three satisfy the differentiated $u$ equations with matching corner values from the smooth Cauchy data. Equivalently, one can start with ordinary local data near the corner, then use uniqueness in successive rectangles. This gives a smooth off-axis extension and gluing to the core. Slight continuation through the final cell edges is permitted by strict positive margins.

## The finite certificate

The [validator and arithmetic proof](center_cert/README.md) enclose solutions of (2) with the full potential. On each of fourteen overlapping slabs write $B=b+\beta h$ with $-1\le\beta\le1$. Each step encloses the *entire* cell with a polynomial in the two coordinates and $\beta$ plus a uniform error. A strict integral comparison supplies the continuation margin. The computation does not need monotonicity in $B$. Each row below gives a witness
\[
 u=B(1-2\xi_*),\qquad z=B+Y,\qquad
 r,d,K>0,\qquad m-r>10^{-7}.
 \tag{5}
\]
The printed parameter centers and half-widths denote the binary64 literals in the source. The half-widths include overlap. We display $81920Y$ since it is an integer. The label $0.02$ in the $\xi_*$ column denotes the corresponding binary64 value.

| $b$ | $h$ | $\xi_*$ | $81920Y$ |
|---:|---:|---:|---:|
| 0.2005 | 0.00050001 | 0.00048828125 | 3520 |
| 0.202 | 0.00100001 | 0.001220703125 | 3200 |
| 0.204 | 0.00100001 | 0.00439453125 | 2880 |
| 0.206 | 0.00100001 | 0.004150390625 | 2464 |
| 0.209 | 0.00200001 | 0.00390625 | 2240 |
| 0.213 | 0.00200001 | 0.0087890625 | 2048 |
| 0.217 | 0.00200001 | 0.02 | 2096 |
| 0.221 | 0.00200001 | 0.02 | 1856 |
| 0.225 | 0.00200001 | 0.0205078125 | 1696 |
| 0.229 | 0.00200001 | 0.0205078125 | 1568 |
| 0.233 | 0.00200001 | 0.021484375 | 1472 |
| 0.237 | 0.00200001 | 0.025390625 | 1408 |
| 0.241 | 0.00200001 | 0.0224609375 | 1280 |
| 0.2465 | 0.00350001 | 0.0625 | 1568 |

Each backward domain through (5) lies in the certified cells and the known core. The first interval contains $1/5$, the last extends past $1/(2\sqrt{4-\ell^2})\ge J_\ell$. The [two](center_cert/x86a.log) [receipts](center_cert/x86b.log) give the 256- and 512-bit Arb checks on each host and build, including the strict comparisons in each of 209,939 cells per run. These are working precisions for the interval comparisons. The auxiliary power series and some analytic error bounds use binary64 with explicit roundoff allowances. Full replay is required to redo the PDE enclosures. The offline checks verify identities, coverage, mesh positions, receipts and mutation rejection.

## From (5) to a global fate statement

At the witness $r_u=-d<0$ and $r_z=K(1-m/r)<0$. Both future null expansions are strictly negative. Also $u>0$ and $u<B$. The outgoing characteristic started at the regular central event with both labels equal to $u$, in the exact homogeneous solution before contact. On that same characteristic the expansion has crossed zero by the witness. This is how trapping occurs even at $B=1/5$.

For clarity, the following conclusions concern smooth classical Cauchy development with the ordered radial families of the foundation. The null equation $r''=-r(\psi')^2$ for affine parameter keeps the inward derivative negative everywhere off the axis, excluding every expanding anti-trapped band. It also keeps the outward derivative negative along the future outgoing ray from the trapped sphere $S$. That ray is future incomplete, since after at most $r(S)/|r'(S)|$ additional affine parameter it would have to reach zero radius, impossible for an outgoing ray away from the regular axis. Any causal successor of the central emission event has $u_p\ge u_S$. If $z_p\ge z_S$, the point $(u_S,z_p)$ is in the backward cone of $p$. Radius decreases from $S$ to that intersection and then along the inward family to $p$. If $z_p<z_S$, the inward sign already bounds the radius by the largest initial radius up to $z_S$. The center itself has zero radius. Thus the central event cannot signal to arbitrarily large physical radius. The exactly Schwarzschild end has outgoing escape rays as proved in the foundation. These statements exclude global regular dispersion and give a black-hole region relative to that end.

For $J_\ell<B\le2/5$, the homogeneous proof suffices. At scale factor $a$ the condition for a trapped sphere there is $B>I(a)+a^2/D(a)$. The right side increases strictly with $a$ from $J_\ell$, so it is attained strictly for some small positive $a$ in this case. For equality, (5) supplies trapping outside the protected region in addition to the known divergence on the central geodesic. This classifies trapping on the whole prescribed parameter range. It leaves local energy decay for escaping observers and detailed singularity structure undetermined. It does not locate a critical solution for smaller seeds or for changed collar data, and it has no semiclassical source term.

