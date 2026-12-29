# Three radial profiles, their inverse and the complex strip

This appendix gives the scalar input for the radial argument. We use the interval producers for the first two shots in [cert/geometry](cert/geometry/), with their inputs, enclosures and replay records. The following proof explains which inequalities certify continua of initial conditions and complex points. The letter \(\alpha\) here denotes a **shooting value**, independent of the coefficients of the wave equation.

## 1. Scalar conclusions

For \(1\le \alpha\le45\) let \(Y_\alpha\) be the regular solution
\[
 Y''+2Y'/x=Y-Y^3,\qquad Y(0)=\alpha,\quad Y'(0)=0.
\]
The value 45 is the verified right endpoint of the initial-value sweep. No optimality is claimed. There are exactly three initial values \(\beta_j\) in this range giving decay to zero. Write \(Q_j=Y_{\beta_j}\). The index \(j=0,1,2\) counts the positive real zeros. For \(Q=Q_j\), the Dirichlet operator on the half-line
\[
 L_+=-\partial_x^2+1-3Q^2
\]
has a unique bounded inverse on bounded continuous sources. Its kernel and first derivative obey the estimates in §5. This is the radial linearization after multiplication by radius.

Each \(Q_j\) is holomorphic on \(|\Im x|<P_j\) and extends across the boundary away from \(\pm iP_j\), where it is unbounded. The following are lower endpoints. Add one unit in the last displayed place for the corresponding upper endpoint. The tighter enclosures are in [bounds.txt](cert/geometry/bounds.txt), [r21.tsv](shot/records/r21.tsv) and [a2.tsv](shot/records/a2.tsv).

| \(j\) | \(\beta_j\) | \(P_j\) |
|---|---:|---:|
| 0 | 4.33738767997699435652 | 0.60218361113661763563 |
| 1 | 14.10358440486898548586 | 0.18280788502562810077 |
| 2 | 29.13121157571049023015 | 0.08841493607653448389 |

With \(P=P_j,\ h=P+ix,\ q=Q/\sqrt2\), throughout \(0\le\arg h\le\pi/2\),
\[
 q=\frac1h+\frac1{3P}+O(h),\qquad
 \mathcal L Z=q^5,\qquad
 Z=\frac1{6h^3}+\frac1{h^2}\left(-\frac4{15P}\log h+C_Z+O(|h|(1+|\log h|))\right).            \tag{G1}
\]
Here \(\mathcal L=-\partial_x^2-(2/x)\partial_x+1-3Q^2\), \(Z\) is regular and decays, and the logarithm is real for positive \(h\). The real constant \(C_Z\) may depend on the shot. We justify these expansions in §7.

## 2. Interval propagation

Two integrations of \((x^2Y')'=x^2(Y-Y^3)\) give the regular fixed point, since the integrations cost at most \(r^2/6\) on \([0,r]\) and the polynomial is locally Lipschitz. Real continuation is global because
\[
 E(Y)=Y'^2/2-Y^2/2+Y^4/4,\qquad E'=-2Y'^2/x.
\]
In particular \(|Y|<46,\ |Y'|<1500\) for these real shots. For a solution tending to zero, \(u=xY\) and its derivative decay exponentially. In fact on any tail where \(|Y|\le1/2\), \(u''=(1-Y^2)u\). On \([R,S]\) compare \(\pm u\) by the maximum principle with \(|u(R)|e^{-(x-R)/2}+|u(S)|e^{-(S-x)/2}\), then let \(S\to\infty\) using \(u(S)=O(S)\). The equation gives the derivative estimate by integration. Thus \(E\ge0\) for any decaying shot.

For the real and imaginary axes the right side is \(f=\sigma(Y-Y^3)\) with \(\sigma=1,-1\), respectively. Propagate \(p=\partial_\alpha Y\) with right side \(\sigma(1-3Y^2)p\) and data \(1,0\). For either equation use ordinary power coefficients \(y_n,f_n\) at the current center \(a\). Multiplying by the radial variable gives, for \(a\ne0\),
\[
 y_{n+2}=\frac{f_n+f_{n-1}/a}{(n+1)(n+2)}-\frac{y_{n+1}}a,\qquad f_{-1}=0 .
\]
At zero use \(f_n/((n+2)(n+3))\). Take bounds \(M,H\) on the initial values and radius \(B\) times the initial slopes of \(Y,p\), respectively. With \(g=B/|a|\), or zero at the origin, the test
\[
 g+(1+g)B^2(1+3M^2)/2<1
\]
gives \(B^n|Y_n|\le M,\ B^n|p_n|\le H\) by induction. Indeed the number of ordered triples of degrees with sum \(n\) is \((n+1)(n+2)/2\). Without \(p\) the factor 3 can be replaced by 1. Strictness gives convergence in a neighborhood of the starting data as well, validating the shooting derivative. The germ is even at the origin by uniqueness.

For a step \(s\), let \(r=|s|/B<1\). After order \(N\) the value tail is at most \(M r^{N+1}/(1-r)\) and the derivative tail is bounded by that number times \((N+1/(1-r))/|s|\). Use \(H\) for the corresponding variation bounds. On the full step, sum the absolute nonconstant terms plus the tails. For the slope variation the factor \(2(n-1)\ge n\) suffices for \(n\ge2\). These are the tests in [Path::step](cert/geometry/shoot.hpp). All subsequent strict tests use the resulting outward balls.

## 3. Existence and exclusion away from three windows

Let \(s_j\) be the exact finite decimals in the function `seed` of [shoot.hpp](cert/geometry/shoot.hpp). For the third branch use [the new seed and tube code](shot/shoot.hpp). The two endpoint values are \(s_j\pm10^{-76}/2\). Each full bracket used for propagation encloses both 512-bit endpoint balls by an explicit inclusion test.

[axis.hpp](cert/geometry/axis.hpp) and [its third-profile version](shot/axis.hpp) use order 168 and 512 bits up to 48. Steps with a possible zero have strictly signed derivative and endpoint signs deciding the crossing. The full bracket has \(j\) zeros. For \(U=(-1)^jxY\) it gives \(0<U(48)<10^{-19}\), and \(U'+U>10^{-60}\) at 48 for the lower initial value, \(U'+U<0\) for the upper. The bounds just stated on the value and Robin margins refer to \(j=0,1\). For \(j=2\) replace the value bound by \(2\cdot10^{-19}\) and the positive Robin margin by \(10^{-59}\), with the same negative test. These are simultaneous strict limits on the [lower](shot/records/r20.tsv), [full](shot/records/r21.tsv) and [upper](shot/records/r22.tsv) runs. For \(a=U(48)\) and \(t=x-48\), solve
\[
 U(48+t)=ae^{-t}+\int_0^\infty G(t,v)\frac{U(48+v)^3}{(48+v)^2}\,dv,
 \qquad G(t,v)=\sinh(\min(t,v))e^{-\max(t,v)} .
\]
The positive interval \(0\le U\le2ae^{-t}\) is invariant with correction at most \(2a^3/48^2\) in the \(e^t\)-weighted supremum and contraction cost \(3a^2/48^2\), by \(e^tG\le e^v/2\). The Robin correction at zero is positive and at most \(2a^3/48^2\) (less than \(10^{-60}\) for the first two, less than \(10^{-59}\) for the third), using \(\partial_tG(0,v)=e^{-v}\). The fixed point depends continuously on \(a\) by this uniform contraction, so the intermediate value theorem matches a shot \(Q_j\) in the bracket. The positive tail adds no zero.

For the exclusion calculation use a reference \(Q=Y_\alpha\), its variation \(p\) and a displacement \(0<|\delta|\le w\). Write
\[
 v=x(Y_{\alpha+\delta}-Q)/\delta=xp+e,\qquad
 e''=(1-3Q^2)e-\delta(3Q+\delta v/x)(v/x)v.
\]
The initial data for \(e,e'\) vanish. On a step \([a,t]\), bound the Euclidean norm of \((ce,e')\) with a fixed positive rounded \(c\) near \(\sqrt{1+3Q(a)^2}\). The old bound is multiplied by \(\max(1,c/c_{\rm old})\) to obtain \(E_0\). The symmetric part of the linear system has largest eigenvalue \(|1+c^2-3Q^2|/(2c)\). Let \(L\) be its upper bound throughout this step. With trial radius \(T\) including previous derivative bounds, put
\[
 z=\sup|p|+T,\qquad y=\min(tz,t\sup|p|+T/c).
\]
Until the first exit, \(|v/x|\le z\) since \(|e(x)/x|\le\sup_{[0,x]}|e'|\), and \(|v|\le y\). The two arguments of this minimum are rounded upward separately. Gronwall gives the propagated bound
\[
 E_1=e^{L(t-a)}\{E_0+(t-a)(3\sup|Q|+wz)wzy\}.
\]
Acceptance requires \(E_1<T\), precluding the exit. The bounds are nondecreasing. At \(t\) the errors from the reference for value and slope are bounded by
\[
 w(|p|+E_1/(ct)),\qquad
 w\big(|p'|+E_1(1+1/(ct))/t\big).
\]
This proves the estimates of `Bundle::update` and `fall`.

The order-70, 224-bit test covers \([1,29.05]\) outside the two windows \(|\alpha-s_j|<10^{-14}\). Removing the two unit neighborhoods from \([1,21]\) leaves three intervals divided into 60, 160 and 120 pieces. On each side of each seed use eight pieces in each of 14 decades from distance 1 down to \(10^{-14}\). Add 224 pieces on \([21,29.05]\). The 1,012 starting intervals are closed. For every bisection the identical dyadic center is a shared endpoint, and the radius covers both outward distances. Thus the children cover their parent even if rounding shifts the center. Each leaf certifies, for its entire range at one common time \(x\le48\),
\[
 4E(Y_\alpha)(x)=2Y_\alpha'^2+Y_\alpha^2(Y_\alpha^2-2)<-10^{-18}.                     \tag{G2}
\]
Failure to cover aborts the producer. The 48 strides in [bounds.txt](cert/geometry/bounds.txt) and 2,128 tree addresses in [leaves.tsv](cert/geometry/leaves.tsv) are checked by [geometry.py](check/geometry.py). Each address consists of an initial 1 and successive left or right digits. Equation (G2) excludes decay by §2.


The [new shooting calculation](shot/tail.cpp) starts at \(s_2-1<29.05\), overlapping the old interval. Both sides of \(s_2\) use the same eight slices per decade in the 14 decades, and \([s_2+1,45]\) has 448 equal subdivisions. This gives another 672 closed starting boxes outside the third window, now with Taylor order 54 and the following two stopping tests in [tail.cpp](shot/tail.cpp). A leaf may certify (G2). Alternatively at a common \(R>0\) it certifies for every shot in the leaf
\[
  |Y(R)|<1/2,\qquad 4E(Y)(R)<0.002,\qquad
  |Y+R(Y'+Y)|-R|Y|^3>10^{-22}.                                  \tag{G2a}
\]

Here is a proof of the second test. For a decaying shot put \(u=xY\). Since \((u'^2-u^2+u^4/(2x^2))'=-xY^4\), the regular origin and exponential tail give \(\int_0^\infty xY^4\,dx=\alpha^2\). Also \(E(Y)(R)=2\int_R^\infty Y'^2/x\,dx\). If \(|Y|\) ever reaches \(1/2\) after \(R\), it attains its subsequent maximum at an interior critical point \(t\), with \(|Y(t)|\ge\sqrt2\) since \(E(t)\ge0\). Cauchy–Schwarz then gives
\[
 4E(R)\ge\frac{8}{\alpha^2}
   \left(\int_R^t |Y'|Y^2\,dx\right)^2
 \ge \frac{8(\,2\sqrt2-1/8\,)^2}{9\cdot45^2}>0.002.
\]
Thus \(|Y|<1/2\) on the tail. The equation \(u''=(1-Y^2)u\) and decay imply \(|u(x)|\le |u(R)|\) by the maximum principle applied to both signs. The bounded half-line Dirichlet formula from §3, shifted to \(R\), now gives
\[
 |u'(R)+u(R)|=\left|\int_R^\infty e^{R-x}\frac{u(x)^3}{x^2}\,dx\right|
 \le |u(R)|^3/R^2=R|Y(R)|^3 .
\]
This contradicts the third test in (G2a). The small-energy test alone would allow the true shot. The strict Robin discrepancy is essential.

The overlap makes a separate bridge unnecessary. A record of a rounded endpoint is never used to bridge a possible gap. The real centers of the defining formulas are inside the corresponding input balls by outward arithmetic, and each call to split covers the full range from its first to its last exact endpoint. [The rational check](check/geometry.py) also verifies the leaf addresses and the inclusion of the exact root endpoints in the recorded decimal intervals.

## 4. Transversality and no return

For each matched shot use order 148 and 480 bits in `branch` with the full bracket and \(w=3\cdot10^{-14}\). Take \(R=16,16,18\) for the three shots. On \([0,R]\) one has \(|Q|<31, |Q'|<1000\) and \(|p|+E_1<10^{10}\). At \(R\), \(u_*=xQ\) satisfies \(|u_*|,|u_*'|<2\cdot10^{-6}\). For \(j=1\) also \(u_*<-10^{-6}\). At this point \(xp,(xp)'\) have the same strict sign and magnitudes in \((10^5,10^6)\) and \(E_1<10^{-6}\) by [the first two branch rows](cert/geometry/bounds.txt) and [the third](shot/records/b2.tsv). Hence \(|e(R)|\le18\sup_{[0,R]}|e'|<1\) and \(|e'(R)|<1\). In particular, for \(\delta=\alpha-\beta_j\), \(0<|\delta|\le w\), the two components of
\[
 ((xY_\alpha-u_*)/\delta,(xY_\alpha-u_*)'/\delta)
\]
have that same sign and magnitudes in \((99999,1000001)\). Also \(|Y_\alpha-Q|\le10^{10}|\delta|\) on the core.

Suppose \(Y=Y_\alpha\) decays and is in one of the windows, allowing \(\delta=0\). At \(R\), \(u=xY\) has \(|u|,|u'|<3\cdot10^{-6}\), so \(|Y|<1/4\) and
\[
 E(Y)(R)\le\tfrac12(3\cdot10^{-6}\cdot17/256)^2+
              \tfrac14(3\cdot10^{-6}/16)^4<10^{-12}.
\]
The derivative of \(u'^2-u^2+u^4/(2x^2)\) is \(-xY^4\), whence \(\int_0^\infty xY^4\,dx=\alpha^2<1300\) (all three windows have \(\alpha<30\)). If \(|Y|\) reaches \(1/2\) at \(t>R\), take its last passage from \(1/4\) before the first hit. On this passage \(|Y'|>1/5\) by \(E\ge0\) and it lasts at least \(1/40000\) by §2. The quartic integral on just the last such length is at least \((t-1)/(40000\cdot256)\), so \(t<2\cdot10^{10}\). But then
\[
 E(Y)(R)\ge\int_{\rm passage} 2Y'^2\,dx/x
 \ge 2(1/5)(1/4)/t>10^{-12},
\]
a contradiction. Both \(Y\) and the matched shot therefore remain below \(1/2\) in absolute value on the tail.

The bounded Dirichlet formula from \(R\), with kernel \(G\) of mass at most 1, now gives \(\|u\|_\infty,\|u_*\|_\infty<5\cdot10^{-6}\) there by absorbing the coefficient \(Y^2\) or \(Q^2\). The Lipschitz constant of \(u^3/x^2\) there is below \(10^{-11}\). Hence \(z=u-u_*\) satisfies
\[
 \sup|z|\le 2|z(R)|,\qquad |z'(R)+z(R)|\le10^{-11}\sup|z|.
\]
For \(\delta\ne0\) the left side in the second inequality exceeds \(2\cdot99999|\delta|\) while its upper bound is at most \(2\cdot10^{-11}\cdot1000001|\delta|\). This proves uniqueness in each window. For \(0<\alpha<1\) the initial energy is negative, and the zero shot vanishes identically.

## 5. The scalar inverse

On \(x=R+t\), with the same \(R\) as in §4, the Dirichlet formula from §3 starting with \(u_*(R)\) contracts in \(\sup e^t |u|\le5\cdot10^{-6}\). Indeed the source is at most \((5\cdot10^{-6})^3 e^{-3t}/256\) with the corresponding derivative factor 3 and two powers of the radius in the Lipschitz bound. Unweighted uniqueness from §4 identifies the solution. In particular
\(3Q(R+t)^2\le10^{-11}e^{-2t}\).

Let \(p_0=xp\) for the variation at \(\beta_j\), and let \(w\) solve \(L_+w=0\), \(w(R)=1\), decaying on the tail. Solve \(w=e^{-t}+G(3Q^2w)\) in the same weighted norm. The bound \(e^t(|G|+|\partial_tG|)\le2e^v\) gives \(e^t(|w|+|w'|)\le4\) and \(|w'(R)+1|\le2\cdot10^{-11}\). Any bounded homogeneous solution on the tail is a multiple of \(w\) by the unweighted contraction. The Wronskian \(W=p_0'w-p_0w'\) satisfies
\[
 |W|=|p_0'w-p_0w'|\ge2\cdot10^5-2\cdot10^{-11}\cdot10^6>10^5 .
\]
The origin-regular Dirichlet solution \(p_0\) has slope one there. With \(F_*=10^{200000}\), both homogeneous Cauchy pairs have sum norm below \(4e^{2885\cdot18}<F_*^{1/2}\) on the core by the first-order system. On the tail, variation of constants with \(\cosh t,\sinh t\) gives
\[
 e^{-t}(|p_0|+|p_0'|)\le 2\cdot10^6
   \exp\Big(\int_R^\infty 3Q^2\Big)<3\cdot10^6.
\]
Thus
\[
 K(x,s)=p_0(\min(x,s))w(\max(x,s))/W,\quad
 |K|+|\partial_x K|\le F_*^{3/2} e^{-|x-s|}.
\]
On the diagonal take one-sided derivatives. The derivative jump is \(-1\), so this is the Dirichlet kernel. Integrating gives a value-plus-slope bound \(F_*^2\) for the inverse on unit bounded continuous sources. The Wronskian proves uniqueness. For \(\mathcal L\) use the same formula on the source multiplied by \(x\), then divide by \(x\). For a regular even analytic source near zero the solution before division is odd by ODE uniqueness. For a source with exponential decay, the formula and differentiation give decay at any rate below both its decay rate and 1. In particular \(Z\) in (G1) exists uniquely.

## 6. The strip

Put \(p(y)=Q(iy)\) in this section. The imaginary-axis run of [axis.hpp](cert/geometry/axis.hpp) and [the third run](shot/axis.hpp) use order 170 at 512 bits. They verify \(p>1\) up to \(2000<p<3000,\ y>0.085\), with \(|w|<16\) for \(w=p'/p-p/\sqrt2\). Since
\[
 w'=-(3w+2/y)p/\sqrt2-w^2-2w/y-1,
\]
the vector field points inward at both endpoints. At \(w=-16\) its lower bound is \((48-2/0.085)2000/\sqrt2-257>0\), and at \(w=16\) all terms are negative. Also \(p\) increases and \((1/p)'=-1/\sqrt2-w/p\) remains strictly negative and separated from zero. The ODE continues while \(p\) stays bounded. Thus it blows up at a finite \(P\) with
\[
 P\in y+1/(p(y)/\sqrt2+[-16,16]).
\]
Indeed the reciprocal derivative differs from \(-1/\sqrt2\) by at most \(16/p(y)\) from this point on. Applying this enclosure again at \(p>10^{18}\) proves the table. The first cone point has \(P-y>1/32768\). For \(0<d=P-y\le r_0=1/32768\), rearrangement gives
\[
 |p-\sqrt2/d|\le 16\sqrt2<23,\qquad d|p'-\sqrt2/d^2|<70.
\]
The second bound uses \(p'=p^2/\sqrt2+wp\).

For complex \(h=d\zeta\), \(|\zeta|=1,\ 0\le\arg\zeta\le\pi/2\), define \(V=dQ(iP-id\zeta)\). Then
\[
 V''=V^3+2dV'/(P-d\zeta)-d^2V.
\]
Subtract \(\sqrt2/\zeta\) and linearize the cube. For the resulting Euler pair \(\zeta^3,\zeta^{-2}\) the initial errors \(23d,70d\) generate a homogeneous error of at most \(153d\) in each of value and derivative, by solving for the two coefficients at 1. In fact for initial errors \(e,f\) the coefficients are \((2e+f)/5,(3e-f)/5\), so the derivative costs at most \([3(46+70)+2(69+70)]d/5<153d\). The derivative-data kernel
\((\zeta^3\eta^{-2}-\zeta^{-2}\eta^3)/5\) and its first derivative have modulus at most 1 on the arc. In a \(400d\) tube on each component, \(|V|,|V'|\le2\) and the residual costs at most
\[
 4d/0.08+2d^2+(3\sqrt2+400d)(400d)^2<72d .
\]
The arc length is below 2. This gives at most \((153+2\cdot72)d<400d\), strictly improves the tube and extends the solution to its endpoint by the analytic ODE. Uniqueness on nearby paths gives the same germ on intersecting patches, by deforming one arc to the next from the common axis. In particular
\[
 |Q-\sqrt2/h|\le400,\qquad |Q_h+\sqrt2/h^2|\le400/|h|.           \tag{G3}
\]

The remainder of \(0\le\Re x\le16,\ 0\le\Im x\le P\) outside the corner square of side \(\delta_g=1/65536\) at \(iP\) is certified by [grid.hpp](cert/geometry/grid.hpp) and [the third grid](shot/grid.hpp). Their 256-bit complex disks use §2 without the variation, order 76 with order 164 for the initial diagonal step. Centers subdivide \([0,\delta_g]\) and each dyadic interval from \(\delta_g\) to \(1/8\) into 32 pieces each. The next three intervals end at \(1/2,2,16\) with 96, 96 and 224 pieces respectively. The 865 centers per profile include the endpoint. Their nondecreasing outward spacings \(\Delta\) ensure the half-widths \(\Delta/2\) cover every gap. At real centers below \(1/64\) the initial disk, \(B=1/16,\ M<16\) on the first two and \(B=1/32,\ M<32\) on the third, covers up to height \(1/64\) including the horizontal margins by the ratio \(\sqrt2/(64B)\). Other centers are reached along the real axis. On every vertical step of height \(B/4\) the ratio at the farthest corner is
\[
 r=\sqrt{(B/4)^2+(\Delta/2)^2}/B<0.95.
\]
The full disk sums \(M/(1-r)\), \(M/(B(1-r)^2)\) bound value and slope by \(10^7,10^{14}\), respectively. The targets 0.602183612, 0.182807886 and 0.088414937 exceed the corresponding heights. Only for centers left of \(\delta_g\) is the target lowered by \(\delta_g\). See [columns.tsv](cert/geometry/columns.tsv) and the rational coverage check in [geometry.py](check/geometry.py). Adjacent columns agree from the bottom by analytic uniqueness, including shared edges since the disk tests are strict. The arc continuation agrees on the connected overlap from the axis below the corner. The square is covered because \(\sqrt2 \delta_g<r_0\).

For completeness the tail also continues at these heights. For the third shot continue the real decaying tail back from 18 to 16. In the norm \(|u|+|u'|\), \(u=xQ\), the bound at 18 is \(4\cdot10^{-6}\). As long as the norm is below \(10^{-4}\), the first-order system has growth rate at most \(1+10^{-8}\) in either direction. Thus the norm stays below \(3\cdot10^{-5}\) through 16. In fact throughout \(x\ge16\) all three shots obey \(|u|\le4\cdot10^{-5}e^{16-x}\), using §5 for \(x\ge R\). Write
\[
 u(x)=a e^{16-x}-\int_0^\infty\sinh v\,\frac{u(x+v)^3}{(x+v)^2}\,dv .
\]
The integral term solves the required inhomogeneous equation and is cubically decaying, leaving just the bounded homogeneous term. Evaluation at 16 gives \(|a|<5\cdot10^{-5}\). For \(\Re x\ge16\) this map contracts in \(\sup e^{\Re x-16}|u|\le10^{-4}\), by \(|x+v|\ge16\) and \(\int_0^\infty\cosh v\,e^{-3v}dv<1\). Holomorphic iteration and the analogous derivative formula give uniform decay and identify the real solution. It agrees with the grid on their overlap. Reflection in the real axis and evenness supply the other quadrants. This completes the strip proof.

## 7. Expansion at the upper singularity

Let \(D=h\partial_h\), \(v=hq-1\). Equation (G3) gives \(|v|\le300|h|,\ |Dv|\le600|h|\). Direct substitution gives
\[
 (D-4)(D+1)v=\frac{2h}{P-h}(D-1)(1+v)+6v^2+2v^3-h^2(1+v).
\]
The right side differs from \(-2h/P\) by at most \(6\cdot10^5|h|^2\) for \(|h|\le r_0\), since \(|P-h|>0.08\). Put \(e=v-h/(3P)\) and \(g=(D+1)e\). Integrating \((D-4)g\) inward along each radius with \(|g(r_0 e^{i\theta})|\le910r_0\) gives \(|g|\le(910/r_0+3\cdot10^5)|h|^2\). Inverting \(D+1\) from zero using \(e=O(h)\) gives \(|e|\le1.1\cdot10^7|h|^2\), \(|De|\le4.2\cdot10^7|h|^2\). This proves the first expansion in (G1) including an Euler derivative.

The linear equation extends \(Z\) throughout the regular strip and sector by analytic continuation of its even germ and uniqueness. For \(z=h^2Z\) one obtains
\[
 D(D-5)z=\frac{2h}{P-h}(D-2)z+
 [6((1+v)^2-1)-h^2]z+(1+v)^5/h.
\]
The unperturbed pair \((z,Dz)\) has bounded inward propagation, since the roots are 0 and 5. The perturbation is \(O(|h|)\), integrable in logarithmic radius. Gronwall on rays first gives \(|z|+|Dz|=O(1/|h|)\) from the \(O(1/|h|)\) forcing. Subtract \(1/(6h)\). The remaining forcing is bounded, giving an \(O(1+|\log h|)\) bound on the new pair. Using the first expansion in (G1), the constant term on the right after removing \(1/h\) is
\[
 -1/P+2/(3P)+5/(3P)=4/(3P),
\]
with error \(O(|h|(1+|\log h|))\). As \(D(D-5)\log h=-5\), the Euler derivative of \(z-1/(6h)+4\log h/(15P)\) is \(O(|h|(1+|\log h|))\) by inward integration of \(D-5\). Integration gives the finite constant and the stated error. Its value is real on the positive ray by evenness and reality, and independent of angle because the angular derivative equals \(iD\) on this sector.

More generally, one may continue either expansion to any fixed finite order in integer powers with polynomials in \(\log h\). For \((D-\alpha)y=f\) integrate \(h^{-\alpha}f\,dh/h\), keeping the homogeneous constant, integrating a remainder of order \(p\) from zero if \(p>\alpha\) and from a fixed radius otherwise. Equality costs one logarithm. In the first equation the difference of the nonlinear right sides has a factor \(O(h)\) on the value and Euler derivative. In the second the linear perturbation has this same gain and the known first expansion can be taken one order farther for its source. Thus reinsertion improves the residual one power at a time, retaining the free coefficients at resonant orders. The same estimates on sectors follow by propagation on arcs of bounded angle of the subtracted first-order systems. Further Euler derivatives follow from the equations. No assumption of meromorphicity enters (G1).
