# Numerical and formal verification

## What passed

The production checker [check.cpp](src/check.cpp) uses FLINT's Arb via [ball.hpp](src/ball.hpp). Its decimal inputs enter as intervals. It checks signs and inclusions before printing PASS. All 12 processes passed. [summarize.py](src/summarize.py) also checks source and input digests in each remote log against the sealed files.

| Host and log | Platform | FLINT | Release | ASan + UBSan | Largest checker RSS |
|---|---|---|---|---|---:|
| [arm64](logs/arm64.txt) | Darwin arm64 | 3.6.0 | 256, 512 | 256, 512 | 156,516,352 B |
| [linux-a](logs/linux-a.txt) | Linux x86-64 | 3.0.1 | 256, 512 | 256, 512 | 145,032 KiB |
| [linux-b](logs/linux-b.txt) | Linux x86-64 | 3.0.1 | 256, 512 | 256, 512 | 148,392 KiB |

Precision means working bits, not guaranteed final accuracy. Release used `-O3 -DNDEBUG`. Sanitized builds used `-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all` on the checker and linked system FLINT libraries. FLINT itself was not rebuilt with instrumentation. C++ toys and Python fitting are separate floating-point analyses. Platform logs give the checker output, digests and resource measurements. Clean Lean peaked at 1,730,628 KiB.

## 1. Stationary fits at fixed widths

[profile.hpp](src/profile.hpp) reads [the measured table](data/torque.csv) and [14 stations](results/stations.in). At each station the response for each of the 285 observations is a degree-five polynomial in normalized gap z and degree two in normalized overcut e. The 18 decimal coefficients per observation are in ascending z order, then ascending e order. These are **inputs** to this part of the proof. Other parameters, cosine responses, changing variances, residuals and penalties are evaluated by Arb. Four variables are active per observation. Second-order interval differentiation assembles the full seven-variable Hessian.

At a numerical centre p, evaluate $g=\nabla Q(p)$. On the box $|u_i-p_i|\le10^{-5}$, prove $H-0.1I$ positive definite by interval elimination with positive pivots. For $\lambda=0.1$, $\delta=10^{-5}$ the code also checks $4\|g\|^2<\lambda^2\delta^2$. Taylor's inequality implies

$$Q(p+h)\ge Q(p)+g^Th+\lambda\|h\|^2/2.$$

Every point on the radius-δ sphere has higher cost than p. Compactness yields an interior minimum. Strong convexity gives uniqueness in the box. Completing the square brackets the minimum between $Q(p)-\|g\|^2/(2\lambda)$ and $Q(p)$. This certifies a local minimum for the interpolated objective. Offset signs give equivalent solutions outside the positive branch.

The following fixed-width pairs straddle the named thresholds, each against the certified Newton station. Units are µm.

| Density | 2.705543454 pair | 3.84 pair | ΔQ at the latter pair |
|---|---|---|---|
| Gaussian | 35.19, 35.20 | 37.06, 37.07 | 3.837291, 3.844322 |
| Exponential | 32.94, 32.95 | 34.89, 34.90 | 3.833871, 3.840584 |
| Yukawa | 31.39, 31.40 | 33.39, 33.40 | 3.837968, 3.844529 |

Newton lies in (275.11015, 275.11016) and Gaussian 37 in ΔQ (3.7953, 3.7954). The sampled pairs establish straddling values. Treating them as brackets on a unique upper endpoint also assumes branch continuity and absence of better disconnected fits. The discrete scan, continuous root solve and normalized likelihood are numerical.

## 2. Independent direct quadrature

The [floating-point generator](src/model.py) integrates Chebyshev expansions of $tJ_m(t)$ on length-2 blocks, then uses a k mesh of 0.08 mm⁻¹ through 600 mm⁻¹ and quintic interpolation on 99 log gaps. A second calculation uses eight Gauss nodes per 0.2 mm⁻¹ through 720, higher radial degree and 172 gaps. At the reported reference fits the largest torque difference is below $2.2\times10^{-10}$ fN m. Refinement alone is an empirical check.

[direct.hpp](src/direct.hpp) performs an independent Arb integration for run6302 at nominal s = 53.5 µm and ε = 0.2 µm before centring and scaling. It covers **all three harmonics** for Newton, Gaussian 37, exponential 34.90 and Yukawa 33.39 µm. Each direct torque agrees with the corresponding tabulation constant within $10^{-8}$ fN m. This checks twelve entries. It does not bound interpolation error across the entire table.

**Radial error.** On each length-4 block centred at c the first two Taylor coefficients of $J_m$ are computed from $J_m(c)$ and $mJ_m(c)/c-J_{m+1}(c)$. The Bessel equation generates terms through degree 40. The real angular integral for integer m gives $|J_m^{(41)}|\le1$. For $t<21200$ the integrated error in $tJ_m(t)$ is at most $4.001\cdot21200\cdot 2.00001^{41}/41!<3\times10^{-32}$ per block. The code checks the block index and displacement. The physical inputs also give $t<800\cdot26<21200$. The bound is added to the primitive on every block. The k-dependent radial factor is the difference of primitives divided by $k^2$.

**Finite k quadrature.** Use 46-point Gauss–Legendre panels of width 1. On a radius-2 disk about any real k in [0,800], the product of the two radial integrals has modulus at most $40000e^{104}$ from the angular representation, since each radial area is below 200 mm² and $r_1+r_2\le52$ mm. Use the integral definition to remove the apparent k = 0 singularity. The checked prefactor is below 30. Newton and Gaussian thickness differences are entire, using double thickness integration and, for Gaussian, the expectation of $e^{-k|z+N|}e^{-k^2R^2}$ with $N\sim\mathcal N(0,2R^2)$. These differences have modulus below 1 on those disks. For the pole corrections $\Re(q^2)>41^2$, $|k|\le802$, $|qz|<172$ and $|\mu^2/(2q^2)|<1$. Substitution into the polynomial in [EOTWASH_FIT.md](EOTWASH_FIT.md) bounds each four-term thickness difference by $10^6$. Thus $M=10^{13}e^{104}$ bounds the integrand. Cauchy's derivative estimate and the Gauss error formula give, for n = 46,

$$\mathrm{error}\le\frac{800 M}{(2n+1){2n\choose n}^2 2^{2n}}<1.6\times10^{-22}.$$

**Tails.** For Gaussian after k = 220 use $|H|\le e^{-(kR)^2}$ on the real axis and multiply the integrated tail by the two thicknesses and $30\cdot40000$. For the other cases beyond 800 use $4\cdot100e^{-ks}/k^2$ for the vertical difference. There $x=\mu^2/(2q^2)<0.003$ and $x qz<0.44$, so 100 bounds the real pole polynomial amply. The latter tail costs less than $4\times10^{-15}$ fN m, and the Gaussian tail less than $10^{-22}$. A common $2\times10^{-12}$ fN m allowance covers these tail and panel errors including the Newton addition. Radial and rounding uncertainties are already propagated. These analytic remainder arguments are mathematical justifications external to Lean.

## 3. Radiation and tied roots

[limits.hpp](src/limits.hpp) rechecks angle counts from plot ordinates. Each Poisson inversion uses the finite CDF by backward recurrence and 88 sign-checked bisections. The count coefficient uses exact integer energy edges and marker heights. The 60 one-MeV panels each use 16-point Arb Gauss–Legendre nodes.

For the white response, on a complex radius-5 disk about a panel centre $\Re E>15$ and $|E|<86$. The logarithm in Klein–Nishina stays on its principal analytic branch. In the notation $t=E/0.51099895$, $|t|>29$, $|1+2t|>57$ and $|\log(1+2t)|<8$. The expression for the cross section, $|u|<0.62$ for the form factor, and $|\epsilon|\le1$ give the loose integrand bound 100. Taylor remainder beyond degree 31 on the half-width 0.5 is below $100\cdot10^{-32}/0.9$. Positive weights integrate through degree 31. The error over all panels is below $2\cdot60\cdot100\cdot10^{-32}/0.9<2\times10^{-28}$, added explicitly. No rounding model for the plotted efficiencies is implied.

White endpoints use Arb roots. The tied-cutoff equations use 84 sign-checked bisections with monotonicity on the nonnegative axis. The code checks the largest lower endpoint against the unused channels, bounding SK from above at its least suppressed energy. All displayed digits beyond the measured input precision describe this fixed model only.

## 4. Independent LPF cube calculation

Let a = 0.046 m and L = 0.376 m. For the indicator of one cube define

$$I_2(R)=\int\frac{d^3k}{(2\pi)^3}\frac{k_x^2}{k^4}|\widehat{\mathbf 1}_{\rm cube}|^2(1-\cos k_xL)e^{-R^2 k^2}.$$

The diffusion contribution to the differential one-sided spectrum is $4(4\pi G)^2 y I_2/a^6$. At zero smearing the inverse transform of $k_x^2/k^4$ is $\partial_{xx}|r|/(8\pi)$. The real-space cube autocorrelation is a product of triangular weights. Integrating the x derivative twice gives

$$I_2(0)=\frac{2F(a)-2F(0)-F(L+a)-F(L-a)+2F(L)}{2\pi},$$
$$F(z)=\int_0^a\!\!\int_0^a(a-y)(a-w)\sqrt{z^2+y^2+w^2}\,dy\,dw.$$

`cubeF` expands the two weights. The unweighted integral follows by taking the divergence of $(y,w)\sqrt{z^2+y^2+w^2}$. The first moments follow by substitution. A direct adaptive two-dimensional quadrature gives the same $I_2(0)=1.02786967119\times10^{-8}$ m⁵. Parseval and $1-e^{-x}\le x$ bound the loss by $2R^2a^3$. Subtract that upper bound at 100 nm for the entire lower-radius calculation. This avoids an infinite Laplace-parameter tail. The resulting y cap differs from the earlier rounded input by about 0.005%.

## 5. Formal interface and failure tests

[Lean source](proof/Squeeze.lean) and [execution log](logs/lean.txt) cover 16 declarations compiled using Lean 4.37.1 and Mathlib commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The only reported axioms are drawn from `propext`, `Classical.choice` and `Quot.sound`. No proof placeholders, user axioms, unsafe declarations or native decision procedures are used. No dependency tree is bundled.

The checker supplies inequalities by decimal enclosure. Lean proves budget monotonicity, elimination of the spectral denominator, the window criterion, LPF and scalar inequalities, six rounded-down implications, one reduced-budget witness, a conditional width bound, threshold comparison and count arithmetic. The white implications use the larger power cap 3.824×10⁻²¹ W/kg covering both counts. In order DP, ultra-local and covariant, the strict white lower cuts are 6.379 nm, 26.19 nm and 4.927 µm. The tied cuts are 0.04457 nm, 0.505 nm and 64.43 nm. For the LPF implication the cube estimate need only hold below 100 nm. The 10 µm witness satisfies the reduced white inequality. It does not construct an entire relativistic theory.

The hypotheses of `contrast` bound absolute costs. For the three 3.84 pairs the largest low cost is 278.948122 and the smallest high cost is 278.950738 to six decimals. The `width` theorem proves only a strict upper bound of 7.53 given its hypotheses. The estimated 7.52 uses the numerical endpoints. The interface between printed bounds and hypotheses is checked by inspection and numerical guards, without a verified parser or import into Lean. No formal claim is made for archival authenticity, physics, the likelihood optimizer, global coverage or priority. [Twelve live Lean failures and four data mutations](BREAKER.md) exercise these boundaries.

The separate [transverse implication](proof/Transverse.lean) and [its negative control](logs/transverse.txt) address the weaker positivity assumption. The core theorem total excludes this extension. The [independent fit](logs/balance.txt) gives 275.110150713 at Newton. The local interval proof concerns the polynomial response and gives 275.110153540. The fits agree on the 3.84 crossing to six decimal places in µm.
