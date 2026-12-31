# Proof map and verification

The argument has three layers. The [geodesic reduction and sharp bound](KERR_PHOTON_RING.md) and [separation proof](DEGENERACY_BREAKING.md) give the continuous statements. The [Lean development](src/Proof.lean) verifies specified real-variable steps. Arb encloses numerical quantities and certifies sign, contraction and interpolation tests. Independent floating-point calculations check transcription.

## Formal scope

The [formal transcript](evidence/lean.log) records Lean 4.37.1, the file digest, all 20 theorem axiom lists and nine deliberately rejected mutations. The accepted file has no admissions. Its listed axioms are `propext`, `Classical.choice` and `Quot.sound`.

| Theorems | Content |
|---|---|
| `rad_pos`, `kernel_cont`, `kernel_lt`, `gamma_lt`, `schwarz` | Positivity, continuity, strict antitonicity of the actual half-period integral and its value at 1 |
| `shell_identity`, `kerr_factors` | Polynomial identities supporting the scalar reduction |
| `optimizer`, `envelope`, `global_band`, `saturation` | Sharp integral bound under explicit shell and cap hypotheses and equality in the scalar envelope |
| `polar_order` | Strict ordering of the polar exponent in the exterior radius |
| `separation`, `rn_strict`, `hayward_strict`, `bardeen_strict`, `transverse` | Separation given the strip, three rational model inequalities, and the implication of a nonzero transverse derivative |
| `twin_exists` | Existence of a zero under a half-radius step, half-Lipschitz bound and injective linear preconditioner on a closed three-coordinate ball |
| `exp_separates`, `finite_width` | Injectivity of contraction and a finite-prefactor obstruction |

The metric reduction, interval kernel, root searches, EHT interpretation, and the full physical claim are outside Lean. `src/algebra.py` uses exact rationals. For each positive-polynomial certificate on $[a,b]$ it substitutes $(a+bx)/(1+x)$ and clears the positive denominator. In multiple dimensions this is done separately in each coordinate. Nonnegative coefficients give positivity on the orthant interior, and the explicitly checked positive corner coefficients give it on all closed faces as well. See [the trace](evidence/replay.log). The same script verifies static metric substitutions and recalculates the EFT coefficients. The last column of the archived algebra log is $\dot U-5\dot D/2=2C$. Divide it by two for the fractional exponent response $C$.

## What the interval runs certify

The [driver](src/run.cpp) ran on three hosts at both 256 and 512 bits. FLINT Arb and Acb include rounding and argument uncertainty. Seeds from double precision or [mpmath](src/seeds.py) need not be trusted. The sign brackets and contraction are recomputed. The host tables retain printed radii. Intersections use exact decimal sums and differences at 380 digits. The finite-width tolerance and the interpolation residual tolerance are much larger than the underlying arithmetic rounding.

* [Darwin](evidence/darwin.log) used Apple Clang and FLINT 3.6.0 on Darwin arm64. Four `std::thread` workers process the sky. No OpenMP is used.
* [Linux A](evidence/linux-a.log) and [Linux B](evidence/linux-b.log) used GCC and FLINT 3.0.1 on Linux x86-64. The first Linux job used a 2 GiB limit and zero swap. The transcript reports a peak of 243,494,912 bytes.

The [common table](data/bounds.tsv) has 10,201 keys, including metadata such as cell counts, and 1,369 sky locations. `sky/9999/17/90/gamma` means spin $0.9999$, inclination 17°, normal angle 90°. `resLo` and `resHi` enclose separate lower and upper estimates on a supremum. `linear` contains signed derivatives, `finite` uses source indices 0 and 1, `model` uses matched static cases plus a Schwarzschild control, `twin` contains the coincidence certificate, `witness` encloses the extra impact radii and signed differences for the simultaneous width match, `fixed` and `minimax` use the specified decision rule, and `free` gives angular-scale counterexamples. A printed zero in a static dCS sensitivity denotes a branch with no signal. The [short sky table](data/sky.tsv) rounds for display.

### Scalar and finite roots

Every selected sky radius has a strict sign change above the horizon for the unique visible root of $N-2pu\sqrt J$. The exponent is evaluated both from the scalar formula and directly from $\kappa G_\theta$. Complete elliptic values use the real part of finite complex balls containing zero imaginary part on real domains. The pole branch takes the analytic rotation limit. At a static matched size, strict model monotonicity licenses interval bisection. For the one-parameter inner-extremal case the photon equation is bracketed at both trial parameter endpoints and again over their hull. Opposite signs of the size residual and continuity identify the required parameter inside.

Finite images use the [radial equations](EHT_BHEX_CONSTRAINTS.md). The quadrature callback uses `acb_sqrt_analytic` for the analytic-domain test, allowing subdivision near branch obstructions. All finite rays are subcritical with $\beta^2<27D$. The static maxima are certified from the exterior branches, and polar Kerr has a unique radial critical point outside its horizon. Each untrusted impact seed is perturbed by $\pm5\times10^{-13}$, and the two resulting travel residual balls must have opposite strict signs. The integral accuracy goals are 69 bits for root signs and 27 bits for derivative quadrature. Width derivatives are differenced over the impact brackets. The EFT coefficients of the finite ratios are widened outwards on a decimal grid. The [independent script](src/independent.py) switches to a real radial integral extending to infinity, Bardeen screen coordinates, numerical radial derivatives and Carlson symmetric forms. Its [58-digit check](evidence/replay.log) is numerical corroboration. The same transcript includes the direct polar quadratures and separate rejections of changes in each of the two signal magnitudes.

### Exact coincidence of the inner-extremal metric and polar Kerr

Let $m$ be the first three twin center entries in [the seed file](src/seeds.tsv) (lines 50–52 rounded to binary centers) and let $R$ be the following nine entries in row-major order. For $X=(r,u,h)$ define

$$
F(X)=(2A-rA',\ r^2/(27A)-D_K,\ A-r^2 A''/2-U_K).
$$

[The contraction code](src/static.hpp) recomputes $D_K,U_K$ from $r_K=27/10$, and uses forward derivatives of the rational expressions to enclose $J_F$ on $B_\infty(m,\rho)$, $\rho=2^{64-P}$ at arithmetic precision $P$. It checks the strict inequalities

$$
\|RF(m)\|_\infty<\rho/2,\qquad
\sup_{X\in B_\infty}\|I-RJ_F(X)\|_\infty<1/2.
$$

The map $X\mapsto X-RF(X)$ takes the closed cube into itself and contracts there. The second test also makes $R$ nonsingular since $RJ_F(m)$ is invertible. Banach's theorem therefore supplies an exact zero, unique within this cube. Both cubes use binary midpoints of the same decimal seeds. Their centers can differ. The decimal parse errors at the two precisions are negligible compared with the coarse radius $2^{-192}$, and the fine radius is $2^{-448}$. Hence the fine cube lies inside the coarse cube. The tests use the exact Kerr target through enclosing balls, without replacing the target by a displayed decimal.

The code checks $0<u<h<r$ and the strict denominator condition. For the exterior polynomial $(2A-rA')F_{\rm den}^2/[2(r-u)^2]$, with $F_{\rm den}$ the quartic metric denominator, the coefficients in descending powers of $r-h$ are

$$
\begin{gathered}
1,\quad 4(h-u)+1,\quad 6(h-u)^2+3h-4u,\\
[8(h-u)^3+4h^2-21hu+3u^2]/2,\\
[2(h-u)^4-4h^3-15h^2u+5hu^2]/2,\quad
-h^2(2h-u)(3h+u)/2,\quad -h^3(h-u)(2h-u)/2 .
\end{gathered}
$$

The signs are $+,+,+,+,-,-,-$ throughout the certified box. Descartes gives exactly one positive root. The matched $U_K>0$ confirms instability.

## Continuous residual enclosure

The upper residual over normal angle is certified by subdivision in $u=\cos\varphi$. At a fixed spin and inclination the support has

$$h''(u)=-2p^2/[x^2 f'(r)],\qquad f'(r)=x(3r^4-6zr^2-z^2)/(4J^{3/2}).$$

Each radius is monotone in $u$. Its endpoint hull encloses it throughout a cell. For the opposite support use $-u$. The trial width $c_0+\sqrt{A-Bu^2}$ has second derivative $-AB/(A-Bu^2)^{3/2}$. The normalized difference on a cell of length $l$ is bounded by the larger endpoint magnitude plus $l^2\sup|(\text{difference})''|/8$. Nonfinite bounds force subdivision. Sampled lower bounds and these continuous upper bounds are rounded outward in [the implementation](src/kerr.hpp). No passage from a finite fit grid to a continuum is assumed.

For the all-spin result interpolate the three fit coefficients linearly between $n$ equal steps in $a$. Choose the first circular fit's equal axes to equal the first positive knot's horizontal axis and choose its offset to give $6\sqrt3$. All positive knots have $0<c_0<d_H$. The first offset is also positive since $X_1<d_H\le6\sqrt3$. At 17° set $l=1.89,n=1024$, and at 30° set $l=1.49,n=512$. The code verifies the normal equation's left side at $r=l,u=-1$ is negative at the cap. This bounds all visible radii below by $l$, because $N+2p\sqrt J$ at $l$ increases with spin when $l^2>2z_{\max}$, also checked. If $l$ is under the horizon the bound is immediate.

For clarity denote the unoptimized support by $H_0(r,a)=2\sqrt J/x+pu(r+1)/x$. On the stationary solution $H_{0,rr}=2f'/x^2$. The envelope identity gives
$h_{aa}=H_{0,aa}-H_{0,ar}^2/H_{0,rr}$.
Write $s=\sin i$, $c=\cos^2 i$, $w=a_*^2 c/l^2$, $J_l=l^3(1-w)$, $X=l-1$. Then

$$
\begin{aligned}
f'&\ge S=\frac{X(3-6w-w^2)}{4\sqrt l}>0,\\
|H_{0,aa}|&\le T=\frac{2lc}{X\sqrt{J_l}(1-w)},\\
|xH_{0,ar}|&\le U=\frac{2s}{X}+\frac{2a_*c}{X\sqrt{J_l}}+
\frac{3a_*c}{l^{3/2}(1-w)^{3/2}} .
\end{aligned}
$$

These follow by differentiating $J=r(r^2-a^2c)$ and using $J\ge r^3(1-w)$ and monotonicity of $x/\sqrt r$. Thus $|d_{aa}|\le2H$ with $H=T+U^2/(2S)$. The norm in the interpolated trial width has second derivative in the unit interpolation variable bounded by $\max((\Delta X_0)^2,(\Delta Y_0)^2)/m$, with $m$ the smaller of the two neighboring horizontal axes. This follows by differentiating the Euclidean norm of the linearly varying vector $(X_0u,Y_0\sqrt{1-u^2})$. With absolute knot residual bounds $E_j$, the full normalized cell bound is

$$
\frac{\max(E_j,E_{j+1})+2H(a_*/n)^2/8+
\max((\Delta X_0)^2,(\Delta Y_0)^2)/(8m)}{9}.
$$

Here $d_V>9$ follows from the polar minimum. Each cell is compared strictly with the decimal ceiling in `continuum`. The logs show the peak estimates, approximately $2.381\times10^{-6}$ and $9.408\times10^{-5}$. The certified ceilings are $2.4\times10^{-6}$ and $10^{-4}$. The knots used to prove existence of a uniformly accurate fit need not agree with the separate fixed-spin fits away from those knots.
