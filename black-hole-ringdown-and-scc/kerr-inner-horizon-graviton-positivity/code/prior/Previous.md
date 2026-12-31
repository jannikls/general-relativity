# The preceding interval from 135/377 to 240/601

This derivation records the earlier parameter choices. Section numbers cited as Previous in the new proof refer here. Symbols B and C below refer to earlier analytic inputs. Historical filenames are descriptive references. Use the main proof for the current bands, denominator in the normalized residual and determinant up to a common phase.

Take the state, optical and scattering premises and the arithmetic assumptions below. Write **B** for the Lower analytic estimates and **C** for Middle's proof. We use their angular, trace and comparison lemmas. Every new numerical application is on the domains given here. The old positivity rows enter only in the final union.

## 1. Signed budget

Put $z=(1+d)/a$, $\kappa=(z^2-1)/4$, $t=(\omega-mz/2)/\kappa$, $\epsilon=2\omega=mz+(z^2-1)t/2$, $c=a\omega$, $Q=E+c^2-2mc$, $X=\pi z(2m+zt)$, $Y=\pi t$ and $J=(1+z^2)/(16\pi^2)$. In these coordinates the coefficient integrates $Jg\,E_v/\kappa$ against $dt$. The angular energy $E$ has spherical limit $\ell(\ell+1)$.

Use B §1 with $\mathcal R=-e^{-2\pi\epsilon}\mathcal T$ for the rescaled radial monodromy trace. On the ordinary sector off the thresholds set
$$
 A_*=\mathcal R+e^{-4\pi\epsilon}+e^{-2X},\quad
 h(t)=t/\operatorname{expm1}(2\pi t),\quad D=A_* h(t)/(1-e^{-2X}).
$$
Here $h(0)=1/(2\pi)$. The signed current gives $E_v/\kappa=\Gamma D$, with loss bounded by $\min(h(|t|),(-D)_+)$. For $A_*\ge0$ the positive part is at least
$$
 [uD-(1-u)t\coth(\pi t)/2]_+,\qquad u=\tanh(X/2).
$$
The superradiant sector has zero loss. Use $h$ decreasing, $s\coth(\pi s)$ increasing for $s\ge0$, and adverse interval endpoints. If a panel straddles $X=0$, allow only the thermal or comparison loss bound and no gain. Retaining a subset of positive parts and paying for all negative parts therefore gives a lower bound.

Use the integer partition and threshold argument. The direct band endpoints are in hundredths and chart endpoints in millionths. The ledger doubles the latter for the imported Lean spin map. The spin chart decreases from $240/601$ to $135/377$ as $z$ increases from $24/5$ to $27/5$.

## 2. Direct trace enclosures

### Spectral fit

Use C §2's residual method, implemented in angpoly.hpp and angular.hpp. The operator in the spherical basis is $D_s+4cX_0-c^2X_0^2$, with $D_s$ diagonal $j(j+1)$ and $X_0$ multiplication by $\cos\theta$. Fit the vector and energy by real Chebyshev polynomials on the whole $c$ hull. If there are $n$ coefficients, both defects have degree at most $2n$. The $2n+2$ root transform includes two spill rows. For normalization defect $\delta<0.1$, the componentwise coefficient norms bound the residual after normalization by $r_e$. The inertia and Schur tests and the partitioned Lipschitz estimate isolate the correct eigenvalue with separation $\ell/8$. Thus $|E-E_0|\le r_e$. The pointwise error after a sign choice is bounded by
$$
 \eta=(1+\max(c^2+4|c|)+\|E_0\|_1)(2r_e/(\ell/8)+2\delta)+3r_e .
$$
This is the graph norm estimate of C §2. Keep it unchanged for the amplitude. In the radial problem add the absolute sum of any discarded energy coefficients to $r_e$. The caps are 39, 36 and 32 coefficients at $m<26$, $26\le m<64$ and $m\ge64$ in field.cpp, and 30 on the admitted ridge.cpp bands.

### Real matching nodes

Safe.h implements C §2's outgoing Frobenius matching in $x=(r-r_-)/(2d)$. From small to large $m$ the choices of $x$ are

| First $m$ | 0 | 90 | 310 | 390 | 515 | 700 |
|---|---:|---:|---:|---:|---:|---:|
| $x$ | $1/4$ | $3/16$ | $5/32$ | $1/8$ | $7/64$ | $3/32$ |

For the outer expansion use the first difference $j_n=h_n-(1-x)h_{n-1}$, $s=4x/5$, $S=4\omega+t$. The code increases the truncation until, at $n=N+1$,
$$
 1+|t|+\frac{|2-Q|+6|(1-d)\omega|}{n}
 +4s|d\omega|(1+3/n)<s\sqrt{(n+2)^2+S^2}.
$$
Together with $q_o=(1-x)(1+s)<1$ this contracts $\max(|h_N|,|j_N|/s)$ by $q_o$. For the inner expansion require
$$
 x(1+3/n+|2-Q|/n^2+(4+6/n)|(1-d)\omega|/n)
 +4x^2|d\omega|(1+3/n)/(nq_i)<q_i,\qquad q_i=4/5.
$$
This contracts $\max(|h_N|,q_i|h_{N-1}|)$. Both tests persist for larger $n$. With the corresponding maximum $M$, add tails $Mq/(1-q)$ and $(N+1/(1-q))Mq/(1-q)$ to the ordinary and index-weighted sums $U,T$. The starting length only affects work.

The common phase drops out of the determinant
$$
W=2d^4[x(1-x)]^2[(1-x)U_+T_-+xT_+U_-].
$$
Use B §3's current weight $I$ from $|W|^2$ and the spin-reversal polynomial. The real-node value is
$$
\mathcal R=(1-e^{-2X})\operatorname{expm1}(2Y)I/(\kappa t)-1-e^{-8\pi\omega}.
$$
All accepted divided expressions are finite. The fixed-loop trace supplies analytic continuation through thresholds. Where the frequency interval crosses zero in $t$, the even frequency order avoids a central node.

### Continuous rectangles

For $\zeta=\cos(v-iH_0)$ the potential in circ.h is
$$
 V=7\epsilon^2/4-E_0-1/4+d\epsilon(\epsilon+2i)\zeta+
 (d\epsilon)^2\zeta^2/4-
 \frac{(2\epsilon+t-2i)^2+1/4}{2(1-\zeta)}
 -\frac{(t+2i)^2+1/4}{2(1+\zeta)} .
$$
The periodic positive piecewise affine frame $A$ gives $|\mathcal R|\le 2\exp(G-2\pi\Re\epsilon)$ with
$$
G=\int_0^{2\pi}\frac{\sqrt{A'^2+|A^2+V|^2}}{2A}\,dv.
$$
On a mesh segment of length $s$ with endpoint integrand bounds $U,W$ and $B_2\ge\sup|V''|$, use the B §5 bound
$$
 s\left[\frac{U+W}2+\frac{|\Delta A||U-W|/6+s^2(2A'^2+B_2)/24}{\min A}\right].
$$
It follows by interpolation of the vector in the norm and a correction for the affine denominator. On parameter segments pay each pure second derivative times squared segment length divided by eight. Convexity then allows the maximum of the integrated corner results after scalar subtraction. The polar second derivatives, mesh and parameter defects follow C §§2,4. The fixed direct heights are $0.69,0.57,0.515,0.465$ starting at $m=0,18,48,120$.

The unit energy disk over real parameters uses grids of $g/4$ by $g$ with $g=16,32,48$. For $r_e<1/2$, Cauchy's estimate costs $2M_e r_e$ with $M_e$ the disk modulus bound. Require this charge below $10^{-5}$ for field and $8\cdot10^{-6}$ for ridge. For each complex parameter separately, enclose the Bernstein ellipse by the affine image of a circumscribed regular polygon. Spin uses 12 sides and 10 real frequency intervals, changing to 20 sides at $m=110$. Frequency uses 20 sides and 4 real spin intervals, the latter becoming 8 at 110. Double both dimensions at $m\ge26$. The spin polygons stay in the positive real half-plane. Radii $\rho$ are columns 11 and 7 divided by ten. Use $4M\rho^{1-n}/(\rho-1)$ for the root interpolation error and the verified modulus $M$.

With budget $\tau=3\cdot10^{-7}$ for field or $1.3\cdot10^{-6}$ for ridge, allow $\tau/2$ in spin and $\tau/(4n)$ in frequency for spin order $n$. The spin interpolation norm is at most $2n$. The tensor transform pays the coefficient radii, both analytic errors and all trimmed terms. Before trimming, the certified total error must be below $10^{-3}$.

On tenth $i$ the first spin polynomial ranges over the interval with center $(2i-9)/10$ and radius $1/10$. Use $2x^2-1$ on this interval for the second polynomial and absolute bounds thereafter. In $t=t_c+t_r\cos\phi$ use midpoint cosine derivatives and a Taylor remainder $\sum_j|v_j|(j\Delta\phi/2)^5/5!$ per panel. Higher derivative terms permit absolute bounds in spin. This supplies a lower trace on every closed rectangle used in §1.

## 3. Latitude and angular costs

Apply C §3's amplitude inequality to every retained panel, with $s=\pi/512$. The starting squared spherical function is
$$
 (m+1/2){2m\choose m-2}((1-x)/2)^{m+2}((1+x)/2)^{m-2},
 \qquad x=\cos\theta .
$$
Use the multiplication recurrence at $x,-x$. For $Z=j(j+1)-m^2$, the three components of $J_y^2|j,m\rangle$ give the squared derivative norm
$$
 R_{jm}^2=Z^2/4+[(Z-m)(Z-3m-2)+(Z+m)(Z+3m-2)]/16 .
$$
In the affine angular parameter, evaluate each trial coefficient polynomial $u_j=\sum_i v_i T_i$ at the interval center $x_0$ and add $r|u'_j(x_0)|+r^2\sum_i |v_i| i^2(i^2-1)/6$ for radius $r$. This uses the checked center and the endpoint bound on $T_i''$. Three consecutive frequency panels at most share this angular enclosure, multiplied by the sum of their positive radial lower integrals.

For amplitude endpoint balls $a,b$ set $e=\eta+s^2\sum_j\sqrt{j+1/2}R_{jm}|u_j|/8$. The chord interpolation error is at most $e$. The lower bound for each helicity square is
$$
 [\max(0,\max(\min(\inf a,\inf b),\min(-\sup a,-\sup b))-e)]^2 .
$$
See the real inequality and panel coverage. Sum the helicities, then bands, then take the least panel. No integration in latitude occurs.

For losses let $D_a=\int(1-x^2)|S'|^2dx$ and $I_a=\int |S|^2/(1-x^2)\,dx$. The baseline ceiling uses B §4. On ridge sectorals let $c_1$ bound $c$ above, $e_1=\ell(\ell+1)+4$, $U=(m-2)^2$. C §3 gives $g\le2\sqrt{D_a I_a}$ and $UI_a\le e_1+c_1^2+4c_1$. Since $(1-x^2)^{-1}\ge1+x^2+x^4$, the potential is bounded below by
$$
 U-4c_1-(c_1^2-U)_+^2/(4U)
$$
using the quartic inequality. Subtract this from $e_1$ for an upper bound on $D_a$. If $c_1<m$, the square completion also gives $D_a\le e_1-m^2+4(m+c_1)/(m-c_1)$. Use the smaller available positive upper bound in the Sobolev estimate. This is a separate calculation on each frequency panel.

## 4. Grouped losses

Use stack.cpp with the signed summation of C §4. The key is $(z_0,z_1,b,b',k,K,n,N,100S,F,h)$ with chart endpoints in millionths. Take $m=b,\ldots,b'$ with $b'=0$ denoting infinity, offset from $k$ through $K$ or through $\ell=14m-1$ for $K=-1$. Put $y=t/m$ on $2n$ subintervals of $[-S/b,S/b]$, $w=\omega/m=z/2+\kappa y$, $C=aw$, $e=E/m^2$, $v=1/b'$ or zero and $u=1/b$. The worker tests $X/m,w,C>0$.

For $1-C_{\max}>4u$, let $P=1-C_{\max}^2$,
$$
 r^2=(P+\sqrt{P^2-16u^2(1+C_{\max})^2})/2,\qquad
 D_0=4((1+C_{\max})u/r)^2 .
$$
B §5 gives $e\ge1-D_0+k(k+1)v^2+(2k+1)vr$. The unrestricted upper comparison is $196+4u^2$. Finite groups through beginning azimuth 440, those failing the strict comparison, and rows marked $F=1$ also use inertia. Use the endpoint displacement $4|\Delta c|$ in the permitted direction and the same-offset transfer in C §4. The transfer from $i$ to $j\ge i$ for $E-i^2$ at fixed $C$ costs $8(j-i)(1+C)/((j+i)(1-C))$ when $2i(1-C)>6$. The code takes single indices when needed. Restricted upper bounds use min-max, the spherical trial vector for sectorals or inertia. A separate lower test for offset $k+2$ can limit the count to two.

For an energy slab ending at $e_1$ take $V_0=C_{\max}^2+4uC_{\max}$ and $h_1=\min(14,\sqrt{e_1+V_0})$. The degree bound $\ell(\ell+1)/m^2\le h_1^2$ follows by min-max. Counts are bounded by $K-k+1$ on a restricted range, $m[h_1-1+(1-k)v]_+$ on a finite terminal range with $k\ge1$, or $13m$ on the infinite range. The Jacobi count in C §4 can further reduce them. Repeated counting across slabs is safe. Use C §4's kinetic and reciprocal-moment bounds on $g/m$, with the enlarged $h_1$. In particular with $U=(1-2u)^2$, $W=e_1+V_0$, the moment inequality $UI_a+C_{\max}^2/I_a\le W$ follows from Cauchy–Schwarz. The positive larger quadratic root bounds $I_a$ when the discriminant test succeeds.

At slab starts below 3 with $\inf w>3/4$ and $b\ge h$, use the normalized contour with independent variables $d,y/w,(e-1+(C-1)^2)/w^2,1/\omega$. The scalar subtracted is $\pi(4+y/w+|y/w|)$, and the result is multiplied by the interval $w$. Otherwise use the unscaled contour with $z,y,e,1/m$ and scalar $\pi(4w+y+|y|)$. Both enclose $(G-X-\pi|t|)/m$ by the affine frame inequality of §2. The normalized pure quadratic defects are $\cosh^2(H_0)(\Delta d)^2/4+(\Delta(1/\omega))^2/16$ in the smooth part and $(\Delta(y/w))^2/4+15(\Delta(1/\omega))^2/16$ in each polar numerator. The unscaled defects use the derivatives of $w,dw$ in C §4. Each alternative height is a complete loop. Refinement replaces a slab by a shorter one, then continues from its endpoint.

The determinant-one period map bounds the trace by $e^G+e^{-G}$. For $s=|t|$ this gives
$$
 L=(-E_v/\kappa)_+\le \frac{s}{\sinh(\pi s)}
 \frac{e^{G-X}+e^{-X}}{2(1-e^{-2X})}.
$$
Use $s/\sinh(\pi s)\le(1/\pi+2s)e^{-\pi s}$. The first exponent per $m$ takes the minimum with $-2\pi\inf |y|$ by the thermal alternative. The second takes the smaller of this rate and $-\inf(X/m)-\pi\inf |y|$. Integrate with $J$, $m\Delta y$, angular bound and count. The prefactor scales at most as $m^4$ from $b$ onward. A rate $r$ permits ratio $(1+1/b)^4 e^r$. The code checks both ratios below one for the infinite group. Finite groups use explicit summation or a geometric majorant when the larger ratio is below 0.8.

## 5. Low azimuths and other finite degrees

Use the three-way split. For $1\le m\le7$ and the new central interval the potential in pocket.cpp is the unscaled one from §4 at a fixed $m$. No inertia transfer is needed. On a degree block $[\ell_0,\ell_1]$ use
$$
 (\ell_0(\ell_0+1)-c_1^2-4c_1)/m^2\le e\le(\ell_1(\ell_1+1)+4)/m^2 .
$$
For each frequency interval let $s_0,s_1$ bound $|t|$, $X_0=\inf X>0$, and $R$ be the contour upper bound on $G-X-\pi|t|$. An upper integrand bound before multiplication by $Jg$ is
$$
 \frac{(1/\pi+2s_1)(e^{\min(-2\pi s_0,R)}+e^{-X_0-\pi s_0})}{2(1-e^{-2X_0})}.
$$
Sum the individual angular ceilings throughout the degree block. Use the full frequency width. Subdivide degrees first, then frequencies, with depth eight. At a single degree the vertical estimate below may lower the result. Early termination always pays for the whole current block. The two outside portions through $|t|=14$ use recursion depths eight and seven.

Rest supplies the negative modes and $m=0$ remainder on $\omega/\kappa\in[0,14]$, and the remaining positive modes from degree 92 below 640 with $|t|\le14$. A negative mode already past $t=14$ is in the exterior. For the vertical comparison ray.hpp uses B §6. When
$$
\beta^2=(\ell+1/2)^2-8-4c-(15+a^2)\omega^2/2>25/4,\qquad \sigma=(2\omega-am)/d,
$$
use the lower bound
$$
M_v=\sqrt{1-4/\beta^2}\frac{(2\beta-3)(2\beta-1)}{(2\beta+3)(2\beta+1)}
 e^{\pi\sigma-\omega d}\left(\frac{4\beta}{e_{\rm Euler}\omega d}\right)^{2\beta}.
$$
Use adverse endpoints as in C §5. For $M_v>1$ take $v=1/(1+M_v)$ and allow $v s\coth(\pi s)+\sqrt v\,s/\sinh(\pi s)$. For $m\le0$ also allow $h(t)(e^{2X}-1)/(1+M_v)$. The thermal bound remains available. The optional numerical propagation on the ray is disabled.

## 6. Six exterior charges

Wings and the independent python-flint calculation use B §7 and C §5. Let $L=640$, $M=3401$, $A=0.32$, $f=J/\kappa^2$, and write $\mathcal G(b,r)=b/(1-r)$. The chart gives $\Omega_-<11/4$ and $3<\kappa<8$. All ratios are tested below one. Use the joint ceiling $g\le200(\ell+\omega)^4$, $h(s)\le2s e^{-2\pi s}$ for $s\ge2$ and $(s/T)^j\le e^{j(s-T)/T}$ for $s\ge T$.

1. For $\ell\ge L,\ m\le\ell/14,\ \omega\le A\ell$, the comparison allows $\beta=0.4\ell$ since $1-8/L^2-4A/L-8A^2>0.4^2$. Its prefactor exceeds $1/10$. As in C §5, minimizing with the thermal bound gives at most $2s/(\sqrt{M_v}\sinh(\pi s))$. Use $\sigma=2\omega+t$, $e^{-\pi\sigma/2-\pi s}\le1$ and $|p|\le3\ell$. For $B_0=e^{dA/2}(e_{\rm Euler}dA/1.6)^{0.4}$ the charge is
$$
 \mathcal G(3L f\,200((1+A)L)^4 AL(2\kappa/\pi)
 (1+6\pi L/\kappa)\sqrt{10}\,B_0^L,\ (1+1/L)^7B_0).
$$
2. Above that split $t\ge b_0\ell$ for $b_0=(A-\Omega_-/14)/\kappa$. Use $b_0 L>1$, $|p|\le\omega+3\ell$ and logarithmic growth of the fifth power at most $5/L$. Charge
$$
 \mathcal G(3Lf\,400((3+A)L)^5 e^{-2\pi b_0L}/(2\pi/\kappa-5/L),
 (1+1/L)^6 e^{-2\pi b_0}).
$$
3. The finite remainder for $s\ge14$ has $\ell+\omega\le4L+8s$. The exponential after polynomial growth decays at rate above 5. Charge $2L^2J\,400(4L+112)^4\,14e^{-28\pi}/5$ for both sides.
4. For direct modes use $T=2.75$ for sectorals from 165, otherwise $T=2.9$. Charge $Jg_{\rm ceil}(m+\Omega_-T)2T e^{-2\pi T}/(2\pi-6/T)$ per side by B §7's dilation bound. Only the positive side is needed through $m=8$ because the negative strip has reached the superradiant sector. From 9 charge both.
5. For $8\le m<M$ use $T=2.7,3.05,3.6,4.3,4.8,5.3,6.2$ starting at $8,9,11,13,16,38,1170$ respectively. The checker verifies $Sm/b\ge T$ for every finite group. Set $U=s/T\ge1$. Then $c/m\le(1+(11/4)6.2/8)U<4U$ and $\ell(\ell+1)<196m^2$. The energy bound gives $g\le300mU^2$ by exteriorWeight. Count all $13m$ degrees and sum $P(m,T)=13\cdot300m^2\,4JT e^{-2\pi T}/(2\pi-3/T)$.
6. From $M$ take $T=6.2m/M$. The same estimate gives $\mathcal G(P(M,6.2),(1+1/M)^5e^{-12.4\pi/M})$ since the denominator is increasing.

## 7. Numerical assumptions and implication

The C++ workers use Arb/Acb at 256 and 512 bits with the mixed-precision contour bounds of B §5. Assume IEEE binary64 round-to-nearest, correctly rounded square root, gradual underflow, no reassociation and disabled contraction. Binary64 guesses for trial vectors, truncations, heights and mesh orders select witnesses subject to independent tests.

The mesh conversion uses magnitude below 512 and absolute error below $10^{-12}$. For potential coefficients the bounds $B,\delta$, frame ceiling $A_0$ and per-component allowance are

| Kernel | $B$ | $\delta$ | $A_0$ | Allowance |
|---|---:|---:|---:|---:|
| Grouped | 512 | $10^{-12}$ | 256 | $5\cdot10^{-8}$ |
| Low positive azimuth | $10^5$ | $10^{-10}$ | 1000 | $3\cdot10^{-6}$ |
| Direct ellipses and energy disks | $1.2\cdot10^8$ | $2\cdot10^{-8}$ | 20000 | 0.015 |

Each allowance exceeds the input and operation error for a component of $A^2+V$,
$$
 \delta+8(512\delta+(B+\delta)10^{-12})
 +\gamma_{32}(A_0^2+B+8\cdot512B),\qquad \gamma_j=j2^{-53}/(1-j2^{-53}).
$$
Conversions and frame limits are checked. Spacing bounds are directed. The endpoint difference gets $10^{-10}(U+W)$, and final nonnegative sums are enlarged by $1+10^{-9}$ plus $10^{-20}$. The path count of B §5 still has $\gamma_{66000}<10^{-11}$ with mesh limit 32768. Even the direct potential products have elementary factors below $10^{12}$ in the underflow allowance. The audit separates these assumptions from Lean's role.

At fixed spin and angle the retained lower gain minus the four upper costs bounds $C_{\rm opt}$ below. Rounding the lesser gain down and each greater cost up across precisions yields the millionth budgets. Summing decimal ball endpoints as exact rationals independently reproduces the Arb ledger. Scaling the actual contributions by one million supplies the real witnesses of FiniteSpin.Estimate on each latitude panel. Previous.fromPanels and Previous.bridge give the closed interval. Applying Middle at and above the seam gives the half-open result.
