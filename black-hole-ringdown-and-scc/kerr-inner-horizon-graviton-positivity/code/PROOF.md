# Proof of the closed bridge

Use the [state, spectral and optical hypotheses](SCOPE.md). The analytic inputs are the trace, spectral, current, vertical and exterior lemmas specified in [the earlier bridge proof](prior/Previous.md), including the Lower and Middle results it invokes. The estimates below give the new application and changes. The older **positivity** premises first enter at the final union.

## 1. Coordinates and signed budget

Set
$$
 z=(1+d)/a,\quad a=2z/(1+z^2),\quad
 \kappa=(z^2-1)/4,\quad t=(\omega-mz/2)/\kappa,\quad c=a\omega,
$$
$$
 \epsilon=2\omega,\quad Q=E+c^2-2mc,\quad X=\pi(4\omega+t)=\pi z(2m+zt),
 \quad Y=\pi t,\quad J=(1+z^2)/(16\pi^2).
$$
The angular energy $E$ has spherical limit $\ell(\ell+1)$. The integrand in $dt$ is $J g E_v/\kappa$. On $27/5\le z\le6$ spin decreases from $135/377$ to $12/37$. There are ten closed chart cells of width $3/50$. Shared frequency endpoints carry no atoms.

For the continued rescaled trace $\mathcal R=-e^{-2\pi\epsilon}\mathcal T$ put
$$
 A_*=\mathcal R+e^{-4\pi\epsilon}+e^{-2X},\qquad
 h(t)=t/\operatorname{expm1}(2\pi t),\qquad D=A_* h(t)/(1-e^{-2X}).
$$
Use $h(0)=1/(2\pi)$. For $X>0$ and $t\ne0$ the signed current identity gives $E_v/\kappa=\Gamma D$ with $0\le\Gamma\le1$. The ordinary-sector loss $(-E_v/\kappa)_+$ is bounded by $\min(h(|t|),(-D)_+)$. For $A_*\ge0$ use the positive contribution
$$
 [uD-(1-u)t\coth(\pi t)/2]_+,\qquad u=\tanh(X/2).
$$
These are the signed current inequalities of Previous §1. Use adverse endpoints, monotonicity of $h$ and of $s\coth(\pi s)$ for $s\ge0$, and charge thermal or comparison loss alone across $X=0$. The superradiant sector requires zero loss. A discarded gain contributes zero to the lower bound. All negative parts must be covered.

## 2. Exhaustion of degrees and frequencies

For $0\le m\le7$ take direct degrees from $\max(2,m)$ through $14,18,22,25,28,31,34,37$ respectively. For $m\ge8$ and $k=\ell-m$ take direct modes up to azimuth
$$
 (720,360,219,140,100,75,56,45,34,27,22,18,16,14,13,12,11,10,9,8)_k
$$
starting at $k=0$. The [explicit list](data/wings.inc) contains 1,955 pairs.

* At zero azimuth integrate $[0,2.9]$. Degrees 4 and 5 use the [four closed bands](data/axis.txt) with cuts at 1.45, 2.20 and 2.60. All divided formulas are evaluated at interior nodes.
* For $1\le m\le9$ interpolate $[-0.32m,2.9]$ and charge $[-0.38m,-0.32m]$ once, on the band with negative left edge, by 24 comparison panels. Indeed $0.38z\ge2.052$ and $2-0.32z\ge0.08$. [Lean checks both signs](lean/Barrier.lean). Earlier frequencies require no loss.
* At $m\ge10$ the direct band is $[-T,T]$, with $T=2.75$ for sectorals from 165, otherwise $T=2.9$. Charge both exteriors. Split at zero when specified in [deck.py](src/deck.py). The resulting accepted total is 2,098 closed direct bands per precision.
* For $8\le m<3401$, the [grouped table](data/fine.txt) completes every offset below $\ell=14m$. The central infinite block begins at 3401. Each chart cell uses exactly 151 groups. Wider chart enclosures apply on both contained cells. The [checker](src/verify.py) reconstructs the integer intervals for every finite azimuth.
* For $1\le m\le7$ beyond the direct cutoffs through degree 91, use §5. Negative azimuths, remaining zero azimuth and the positive complement below degree 840 are also handled there. From degree 840 the remaining range $m\le\ell/14$ uses §6. The grouped sector continues without a degree truncation.

## 3. Direct enclosures

**Angular interpolation.** The angular operator in the spherical basis is $D_s+4cX_0-c^2 X_0^2$, where $D_s$ has entries $j(j+1)$ and $X_0$ multiplies by $\cos\theta$. Use the residual enclosure of Previous §2. [Fit](src/angpoly.hpp) constructs real Chebyshev polynomials on the whole $c$ hull. With $n$ coefficients the norm defect and residual have degree at most $2n$. The $2n+2$ root transform encloses their coefficients, including both spill rows. Require normalization defect $\delta<0.1$, and bound the normalized residual by $r_e$ by dividing the Euclidean norm of the componentwise coefficient $\ell^1$ norms by $\sqrt{1-\delta}$. The inertia count uses the positive tail Schur bound at the upper test and compression alone at the lower test. The additional subdivided Lipschitz check separates the trial energy $E_0$ from the other indices by $\gamma$. The error $|E-E_0|\le r_e$ and pointwise amplitude error after a sign choice is at most
$$
 \eta=(1+\sup(c^2+4|c|)+\|E_0\|_1)(2r_e/\gamma+2\delta)+3r_e.
$$

The main workers use inertia half-width $\ell/2$ and $\gamma=\ell/8$. The [compact fit](src/compact.inc) is admitted only at $165\le m\le557$ on sectorals. It changes the trial dimension and leaves both tests in place. From 558 the [larger fit](src/summit.cpp) replaces **all** compact attempts. At $(m,\ell)=(0,4),(0,5)$ the [narrow fit](src/narrow.inc) and [inertia code](src/tight.inc) use $\ell/16$ and $\gamma=\ell/64$, with a finer Lipschitz partition. All discarded energy coefficients are charged by absolute sum for the radial analysis. Caps are 39, 36 and 32 starting at $m=0,26,64$ respectively, with 60 on the four-band zero-azimuth jobs.

**Radial nodes.** [safe.h](src/safe.h) implements the two outgoing Frobenius expansions in the common gauge of Previous §2. The matching fraction is $1/4,3/16,5/32,1/8,7/64,3/32$ starting at $m=0,90,310,390,515,700$. The outer first-difference contraction has ratio $(1-x)(1+4x/5)$, the inner contraction ratio $4/5$. Both inequalities are tested at $N+1$ and persist beyond. From the corresponding terminal maximum $M$ and ratio $q$ add $Mq/(1-q)$ and $(N+1/(1-q))Mq/(1-q)$ to the ordinary and index-weighted sums $U,T$. After transporting the determinant to the midpoint, its representative up to a common phase is
$$
 W=2d^4[x(1-x)]^2[(1-x)U_+T_-+xT_+U_-].
$$
Use the stipulated current $I$ from $|W|^2$ and the [spin-reversal polynomial](src/radial.hpp). The node value is
$$
 \mathcal R=(1-e^{-2X})\operatorname{expm1}(2Y)I/(\kappa t)-1-e^{-8\pi\omega}.
$$
Every accepted divided evaluation must be finite. Even frequency order avoids the central node on symmetric intervals. Analytic extension through thresholds uses the fixed-loop trace identity.

**Entire rectangles.** Use the potential of Previous §2 with $\zeta=\cos(v-iH_0)$,
$$
 V=7\epsilon^2/4-E_0-1/4+d\epsilon(\epsilon+2i)\zeta+(d\epsilon)^2\zeta^2/4
 -\frac{(2\epsilon+t-2i)^2+1/4}{2(1-\zeta)}
 -\frac{(t+2i)^2+1/4}{2(1+\zeta)}.
$$
For a positive periodic piecewise affine frame $A$ the modulus of the rescaled trace $\mathcal R$ is bounded by $2\exp(G-2\pi\Re\epsilon)$ where
$$
 G=\int_0^{2\pi}\frac{\sqrt{A'^2+|A^2+V|^2}}{2A}\,dv.
$$
On mesh width $s$ with endpoint integrand bounds $U,W$ use
$$
 s\left[\frac{U+W}2+\frac{|\Delta A||U-W|/6+s^2(2A'^2+\sup|V''|)/24}{\min A}\right].
$$
Interpolate the vector inside the norm, including the affine denominator correction. Pay pure parameter second derivatives times squared widths divided by eight. Convexity permits the largest integrated corner result after the scalar subtraction. The [direct contour](src/circ.h) uses heights 0.645, 0.530, 0.445 and 0.393 starting at $m=0,18,48,120$.

The unit energy disk over real parameters uses grids $g/4$ by $g$ for $g=16,32,48$. With $r_e<1/2$ the Cauchy charge is $2M_e r_e$, where $M_e$ is the disk modulus bound. Require less than $10^{-5}$ on high sectorals and $2\cdot10^{-4}$ elsewhere. For each complex parameter separately use the circumscribed Bernstein polygon of Previous §2. Radii are fields 11 and 7 divided by 10. The checker verifies the spin polygons stay in the positive real half-plane. Require $4M\rho^{1-n}/(\rho-1)$ below the corresponding allowance. Take total interpolation budget $8\cdot10^{-8}$ on high sectorals and $3\cdot10^{-7}$ elsewhere, half for spin and $1/(4n)$ of the total for frequency, since the spin interpolation norm is at most $2n$. Add coefficient radii and disk charge. Require error below $10^{-3}$ before trimming. Pay for every trimmed coefficient.

For spin tenth $p$ use center $(2p-9)/10$ and radius $1/10$ in the affine coordinate, bound $T_2$ directly and the higher orders by one. In $t=t_c+t_r\cos\phi$ use midpoint cosine derivatives through fourth order and fifth-order absolute remainder. This gives lower trace enclosures on closed frequency panels, including their edges.

**Latitude.** Apply Previous §3 amplitude interpolation at both signs of cosine. Keep sectorals 2–28 on all 256 panels, 29–56 from panel 145 and 57–100 from panel 190. Also keep $\ell=m+1$ for $2\le m\le18$ throughout. This gives 116 distinct retained modes at the equator. Summing positive radial mass across up to three consecutive frequency panels uses the angular hull of all of them. For the trial coefficients $u_j$ use their midpoint values plus derivative and second-order Chebyshev bounds. Add to $\eta$ the chord error
$$
 (\pi/512)^2\sum_j\sqrt{j+1/2}\,|u_j|R_{jm}/8,\qquad
 R_{jm}^2=Z^2/4+[(Z-m)(Z-3m-2)+(Z+m)(Z+3m-2)]/16,
 \quad Z=j(j+1)-m^2.
$$
Use the positive part of the signed endpoint minimum minus this error before squaring, separately for both helicities. Losses use [ceilingG](src/ceiling.hpp) with the quartic and square-completion alternatives of Previous §3 for every $m>2$. At $m\le7$ the vertical comparison may further reduce a debit.

## 4. Grouped central loss

The [intermediate-mode argument](INTERMEDIATE_MODE_CLOSURE.md) proves the new backward energy comparison, thermal prefactor, polar estimate and paired budget. In [fine.cpp](src/fine.cpp) a key is $(z_0,z_1,b,q,k,K,n,N,100S,F,h)$ with chart coordinates in millionths. Index $q=0$ denotes infinity and $K=-1$ includes all offsets through $13m-1$. Use $2n$ subintervals of $|y|\le S/b$ where $y=t/m$, $w=\omega/m=z/2+\kappa y$, $C=aw$, $e=E/m^2$, $u=1/b$, $v=1/q$ or zero. Check $X/m,w,C>0$.

Use Previous §4's Jacobi bound when $1-C_{\max}>4u$. With $P=1-C_{\max}^2$ set
$$
 r^2=(P+\sqrt{P^2-16u^2(1+C_{\max})^2})/2,\quad D_0=4((1+C_{\max})u/r)^2 .
$$
Then $e\ge1-D_0+k(k+1)v^2+(2k+1)vr$. The finite lower inertia test applies for $b\le440$, failed Jacobi tests and $F=1$. Upper bounds use min-max, the sectoral trial, and the verified inertia alternatives. The terminal upper bound is $196+4u^2$. For a slab ending at $e_1$ put $V_0=C_{\max}^2+4uC_{\max}$, $h_1=\min(14,\sqrt{e_1+V_0})$. The counts are $K-k+1$ for restricted groups, $m[h_1-1+(1-k)v]_+$ for finite terminal groups and $13m$ for the infinite group. The Jacobi count or a lower test at $k+2$ can reduce them. Repeated counting only raises loss.

Use the kinetic and reciprocal-moment bounds of Previous §4, with the six additional bounds in [§3 of the closure](INTERMEDIATE_MODE_CLOSURE.md) on restricted groups starting at $b\ge150$. For slab starts below 3 with $\inf w>3/4$ and $b\ge h$ use [normalized variables](src/normalized.hpp) $d,y/w,(e-1+(C-1)^2)/w^2,1/\omega$. Subtract $\pi(4+y/w+|y/w|)$ then multiply by the interval $w$. Otherwise use [unscaled variables](src/unscaled.hpp) $z,y,e,1/m$ and subtract $\pi(4w+y+|y|)$. Both bound $(G-X-\pi|t|)/m$ by the contour inequality above with the pure quadratic defects of Previous §4. Each alternative height pays for the full loop. Refinement shortens the current slab before continuing from its new edge.

By the determinant-one bound on the trace, for $s=|t|$ the loss is at most
$$
 \frac{s}{\sinh(\pi s)}\frac{e^{G-X}+e^{-X}}{2(1-e^{-2X})}.
$$
The two exponents after extracting the thermal factor may each be capped by the thermal rate $-2\pi\inf|y|$ per index, since thermal loss alone is bounded by the common prefactor times that exponential. Include $J$, $m\Delta y$, angular ceiling and count. From $b$ the prefactor grows at most as $(m/b)^4$. A rate $r$ permits ratio $(1+1/b)^4e^r$. Both ratios must be below one at infinity. Finite groups sum explicitly or use a geometric upper bound when the larger ratio is below 0.8.

## 5. Other finite modes

[Low positive azimuths](src/pocket.cpp) beyond the direct cutoffs through 91 use three intervals bounded by $-14,-0.32m,4,14$. The middle has $2m+25$ panels of width 0.16 before subdivision. Use the unscaled contour at fixed $m$ with energy range $[\ell_0(\ell_0+1)-c_1^2-4c_1,\ell_1(\ell_1+1)+4]$ for a degree block, $c_1=\sup c$. In the preceding loss formula one may use $f(s)\le1/\pi+2s$. Sum the individual angular ceilings, subdividing degrees then frequencies as needed. The two outer intervals use vertical or thermal comparison.

[Rest](src/rest.cpp) covers negative modes and the $m=0$ remainder on $0\le\omega/\kappa\le14$, plus the remaining positive complement at degree 92 through 839 on $|t|\le14$. The third column below 92 is discarded, since the low positive modes there have already been covered. A negative mode that starts above $t=14$ is in the exterior. Use [ray.hpp](src/ray.hpp) and Previous §5. For $\beta^2=(\ell+1/2)^2-8-4c-(15+a^2)\omega^2/2>25/4$ take
$$
 M_v=\sqrt{1-4/\beta^2}\frac{(2\beta-3)(2\beta-1)}{(2\beta+3)(2\beta+1)}
 e^{\pi(2\omega-am)/d-\omega d}
 \left(\frac{4\beta}{e_{\rm Euler}\omega d}\right)^{2\beta}.
$$
For $M_v>1$ allow $v s\coth(\pi s)+\sqrt v\,s/\sinh(\pi s)$, $v=1/(1+M_v)$. At $m\le0$ also allow $v h(t)(e^{2X}-1)$. Thermal comparison remains available. Optional numerical propagation is off.

## 6. Six exterior costs

[Wings](src/wings.cpp) and the [independent Arb calculation](src/verify.py) use Previous §6 with enlarged constants. Take $L=840$, $M=3401$, $A=0.32$, $f=J/\kappa^2$, $\mathcal G(b,r)=b/(1-r)$. Throughout, $\Omega_-\le3$, $3<\kappa<9$. The code takes upper and lower endpoints in the adverse direction for each occurrence. Use $g\le200(\ell+\omega)^4$, $h(s)\le2s e^{-2\pi s}$ above 2, and $(s/T)^j\le e^{j(s-T)/T}$ for $s\ge T$. All geometric ratios are checked below one. The first large-degree charge below uses $|p|=\kappa s$ and the measure $J\,d\omega/\kappa^2$ for the physical flux $E_v$.

1. For $\ell\ge L$, $m\le\ell/14$, $\omega\le A\ell$, the comparison allows $\beta=0.4\ell$ since $1-8/L^2-4A/L-8A^2>0.4^2$. Its prefactor exceeds $1/10$. Minimizing with thermal loss bounds $(-E_v/\kappa)_+$ by $2s/(\sqrt{M_v}\sinh(\pi s))$. Use $1/\sinh v\le (1+2v)e^{-v}/v$ for $v>0$, $e^{-\pi(2\omega+t)/2-\pi s}\le1$, $(2\omega-am)/d=2\omega+t$, $|\omega-m\Omega_-|\le4\ell$, and $B_0=e^{dA/2}(e_{\rm Euler}dA/1.6)^{0.4}$. The charge is
$$
 \mathcal G(3L f\,200((1+A)L)^4 AL(2\kappa/\pi)
 (1+8\pi L/\kappa)\sqrt{10}\,B_0^L,\ (1+1/L)^7B_0).
$$
2. Above that split $t\ge b_0\ell$, $b_0=(A-\Omega_-/14)/\kappa$. Use $b_0 L>2$ (indeed $b_0 L\ge(0.32-3/14)840/9$), $|\omega-m\Omega_-|\le\omega+4\ell$ and logarithmic growth of the fifth power at most $5/L$. Charge
$$
 \mathcal G(3Lf\,400((4+A)L)^5 e^{-2\pi b_0L}/(2\pi/\kappa-5/L),
 (1+1/L)^6 e^{-2\pi b_0}).
$$
3. The finite remainder for $s\ge14$ has $\ell+\omega\le5L+9s$. The exponential after polynomial growth decays at rate above 5. Charge $2L^2J\,400(5L+126)^4\,14 e^{-28\pi}/5$ for both sides.
4. For direct modes charge $Jg_{\rm ceil}(m+\Omega_-T)2T e^{-2\pi T}/(2\pi-6/T)$ per required side by the angular dilation estimate of Previous §6. The negative strip through $m=9$ has already reached the superradiant sector.
5. For $8\le m<M$ use $T=2.55,2.9,3.5,4.2,4.8,5.3,6.2$ starting at $8,9,11,13,16,38,1170$ respectively. The checker verifies $Sm/b\ge T$ for each finite group. For $U=s/T\ge1$, $c/m\le(1+3\cdot6.2/8)U<4U$ and $\ell(\ell+1)<196m^2$. Thus $g\le300mU^2$ by [exteriorWeight](lean/Frequency.lean). Count all $13m$ degrees and sum $P(m,T)=13\cdot300m^2\,4JT e^{-2\pi T}/(2\pi-3/T)$.
6. From $M$ use $T=6.2m/M$. The preceding bound on $c/m$ persists. Charge $\mathcal G(P(M,6.2),(1+1/M)^5 e^{-12.4\pi/M})$.

## 7. Numerical assumptions

Use correct Arb/Acb enclosures at 256 and 512 bits, the stated analytic estimates, and the mixed-precision loop argument of Previous §7. Assume IEEE binary64 round-to-nearest, correctly rounded square root, gradual underflow, no reassociation and disabled contraction. Binary64 guesses for shifts, heights, frame values, mesh orders and truncations choose witnesses subject to subsequent inequalities.

The [mesh](src/mesh.hpp) conversion checks absolute error below $10^{-12}$. Its generic magnitude guard is 2048. For the actual nodes a tighter bound 512 follows analytically. For the unscaled and normalized loops $|H_0|\ge0.07$ and $|H_0|\le1.2$ from the height expressions, including all attempted shifts. For instance the normalized base is at least $1.68/6-0.4\cdot0.36-0.005$, with at most 0.06 subtracted. The unscaled height is at least $1.69/6-0.36\cdot0.38-0.01$. The fixed direct heights are inside these bounds too. Thus $|\zeta|\le\cosh(1.2)$ and $1/(2|1\pm\zeta|)\le1/(2(\cosh(0.07)-1))<205$. These bounds apply also to the low positive azimuth calculation.

| Potential | Coefficient ceiling $B$ | Absolute conversion error $\delta$ | Frame ceiling $A_0$ | Component padding |
|---|---:|---:|---:|---:|
| Grouped | 2048 | $10^{-12}$ | 256 | $2\cdot10^{-7}$ |
| Low positive azimuth | $10^5$ | $10^{-10}$ | 1000 | $7\cdot10^{-6}$ |
| Direct | $4\cdot10^8$ | $6\cdot10^{-8}$ | 48000 | 0.03 |

Each padding exceeds
$$
 \delta+8(512\delta+(B+\delta)10^{-12})
 +\gamma_{32}(A_0^2+B+8\cdot512B),\qquad
 \gamma_j=j2^{-53}/(1-j2^{-53}).
$$
The spacing bounds are directed. The endpoint difference gets $10^{-10}(U+W)$, and final nonnegative sums are enlarged by $1+10^{-9}$ plus $10^{-20}$. The Previous path count gives $\gamma_{66000}<10^{-11}$ with mesh limit 32768. The larger coefficients remain within this underflow allowance. Unused code paths do not supply estimates.

## 8. Implication

Add adverse decimal ball endpoints as exact rationals and independently with Arb. Round all gains downward and all losses upward in millionths. At each panel use the smaller gain across precisions. Use the larger charge for each region and each uniform category. The resulting local witnesses in units of one million satisfy [Bridge.Local](lean/Barrier.lean), using the actual positive and negative contributions and the signed bound above. The verified pair inequalities and chart tiling imply the [bridge and union](lean/Bridge.lean). This last implication is formal. Establishing the real estimates from the physics, spectral inputs and interval computations remains external.
