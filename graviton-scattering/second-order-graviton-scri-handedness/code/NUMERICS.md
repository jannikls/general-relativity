# Numerical record

## Experimental design

Two separately built C++17 programs use FLINT Arb/Acb. The first evaluates the axial twist and electromagnetic volume integrals. The second uses the coordinate Ricci tensor for nonaxisymmetric equal-parity pairs. The output is the outgoing Green coefficient of the sourced odd equation. There is no fit of the angular weights, no effective stress tensor for vacuum GR and no input table of scattering amplitudes.

| Grid | Cases | Carriers and projections |
|---|---:|---|
| GR, $m=0$, electric × magnetic | 20 | $i=j=2$, $c=2,4$ at $M\omega=0.05,0.10,0.15,0.20,0.25,0.30,0.35,0.40,0.50,0.80$ |
| GR, $m=0$ | 3 | $i=j=3$, $c=2,4,6$ at 0.45 |
| GR, mixed | 2 | $(2,3)\to3$ at 0.30 and $(2,3)\to5$ at 0.35 |
| GR, $m=2,-2$ | 6 | $(2,2)\to3$, both EE and BB, at 0.20, 0.35, 0.50 |
| Maxwell inputs | 3 | $(1,1)\to2$ and $(1,2)\to3$ at 0.35, $(1,3)\to2$ at 0.30 |

Each case uses a fresh solution for each $MW=10^{-6},10^{-7},10^{-8}$. The 34 cases, 3 machines, 2 precisions and 2 build variants give 408 case runs and 1,224 finite-frequency integrals. Repetitions check portability and arithmetic. They share source code. The separate [finite-frequency comparison](logs/cross.log) uses a second source representation on the local machine and is excluded from those counts.

## Scattering enclosures

[radial.hpp](src/radial.hpp) works with the original RW, Zerilli or Maxwell potential. Put $D_0=(nr+3)^2$ for Zerilli, $1$ otherwise, and $U_0=r^3D_0 V/f$. The integration uses polynomial coefficient recurrences. The horizon and infinity waves have unit asymptotic amplitude in the tortoise phase. No phase formula is used to calculate the even amplitudes.

1. For the horizon envelope $g=e^{i\omega s}\psi$, $r^2(r-2)D_0g''+(2r-2i\omega r^3)D_0g'-U_0g=0$. Primes in this paragraph mean ordinary radial derivatives. Expand about $r=2$. In degree $m-1$ the leading coefficient has modulus at least $4D_0(2)m^2$. For the three polynomial coefficients $A,B,E$ in ascending Taylor order, check
$$
 \sum_{j=1}^6 \rho^j(|A_{j+1}|+|B_j|/N+|E_{j-1}|/N^2)< A_1,\qquad \rho=1/4 .
$$
   For $m>N$ the scaled coefficients $|g_m|\rho^m$ are thus bounded by the sum of the last six scaled values. At $x=r-2=1/8$ put $q=x/\rho$. If the sum is $C$, the omitted value and derivative are bounded by $Cq^{N+1}/(1-q)$ and $C(N+1)q^{N+1}/[x(1-q)^2]$. Use degrees 208 and 336.
2. On finite ordinary steps the equation for $\psi$ has coefficients $r^2(r-2)^2D_0$, $2r(r-2)D_0$, $\omega^2r^4D_0-(r-2)U_0$. Integrate each initial unit column of the real transfer matrix to degree 176 or 304. Step sizes are binary rationals with $h\le\min(0.202(r-2),2.6/\omega)$ and are shortened at the final integer radius. On the complex disk of radius $\rho=5h/2$, check $r-\rho>2$. Let $B_*,E_*$ bound the last two coefficients divided by the first in modulus. Use lower bounds on denominators and coefficientwise upper bounds on numerators. With $d=\omega+1/(r-2)$ the vector $(\psi,\psi'/d)$ has growth bounded by $\exp[\rho(d+B_*+E_*/d)]$. Cauchy's estimate for both components uses this factor times the initial 1-norm and $(h/\rho)^N/(1-h/\rho)$. Restore the derivative scale. Both errors enter the propagated balls.
3. At $R=\lceil48/\omega\rceil$ or $\lceil86/\omega\rceil$, use $u=1/r$, $g=e^{-i\epsilon\omega s}\psi$. The polynomial equation is
$$
 D_\infty[u^2(1-2u)g_{uu}+(2u-6u^2-2i\epsilon\omega)g_u]-U_\infty g=0,\qquad
 U_\infty=D_\infty r^2 V/f .
$$
   Here $D_\infty=(n+3u)^2$ or $1$. Substitute the degree $N=90$ or $164$ polynomial into the equation. For residual coefficients $c_j$ only degrees $N$ through at most $N+4$ remain. Bound the real-axis integrated physical residual by $F_*=\sum |c_j|R^{-j-1}/[(j+1)D_\infty(0)]$ using $ds=dr/f$. Bound $\int |V|ds$ by $V_* = R^{-1}\sum |U_{\infty,j}|R^{-j}/D_\infty(0)$. The free Green kernel has modulus at most $1/\omega$ and derivative at most one. Iteration of the Volterra equation bounds the wave error by $e=F_*e^{V_*/\omega}/\omega$ and the ordinary derivative of its envelope by $(F_*+V_*e+\omega e)/f(R)$. Inflate before matching.
4. Solve the two-column matching system in balls. No midpoint reset occurs. Require each unitarity defect to contain zero with radius below $10^{-22}$. Test the parity phase and transmission differences and the independently projected horizon residual for containment of zero with radii below $10^{-20}$. In the 12-point horizon Gauss rule the integrands reduce to polynomials of degree at most 12 in the tested channels, so the quadrature is exact in real arithmetic. The balls bound node and weight errors. The evidence applies to the stated equations under the hypotheses of [PROOF.md](PROOF.md).

The Arb intervals below are displayed as rounded central values. Use the `BALL` records for endpoints. $C_V$ and $C_U$ multiply the two incident polarization components in the reduced bracket.

| $M\omega$ | $t=\lvert T\rvert^2$ | $C_V$ | $C_U$ | $C_V/t$ |
|---:|---:|---:|---:|---:|
| 0.05 | 2.68741218289e−8 | 0.001249246079 | 0.04996876818 | 46485.09397 |
| 0.10 | 3.05522662307e−6 | 0.004990571161 | 0.09975031868 | 1633.453677 |
| 0.20 | 0.0008675935712 | 0.02065239370 | 0.1978480013 | 23.8042263 |
| 0.30 | 0.05479056104 | 0.09638902045 | 0.2773230628 | 1.75922675 |
| 0.35 | 0.2735209704 | 0.3166955883 | 0.2467121022 | 1.15784756 |
| 0.50 | 0.9845154513 | 0.9863371629 | 0.007286846453 | 1.00185036 |
| 0.80 | 0.9999983698 | 0.9999988195 | 1.124286603e−6 | 1.00000045 |

The [exploratory table](rounding.md) prints rounded numbers without radii. [table_check.py](src/table_check.py) tests containment in their half-last-digit rounding bins. The six rows pass. An earlier estimate at 0.05 used finite output frequency. Its factor 46,368 is superseded by **46,485.094** in the zero-output comparison. At 0.30 the recomputed value rounds to **1.759** at three decimals.

## Direct quadratic calculation

[direct.hpp](src/direct.hpp) and [odd_solver.hpp](src/odd_solver.hpp) evaluate (4) by variation of parameters. Inputs have frequencies $\omega+W/2,-\omega+W/2$. Integrate first with unit horizon amplitudes and divide the final coefficient by all three incoming amplitudes. Split the real carriers into incoming and outgoing waves by independent matching. In the compact interval use $r-2=t^6/2$ at the horizon, then ordinary Taylor panels. Split at $R_0=\lceil 30/\omega\rceil$ or $\lceil 38/\omega\rceil$. Beyond this split, factor phases analytically. Opposite directions use vertical rays with $\operatorname{Im}r$ of the decaying sign, ending after 64 or 88 phase units. Equal directions remain on the real axis to $R_1=32/W$ or $40/W$. There split the output wave, use $R_1/r$ for zero total phase, and rotate the remaining oscillatory tails through 65 or 90 phase units. This permits small $W$ without sampling every carrier oscillation at radii of order $1/W$.

| Parameter | 256 bits | 512 bits |
|---|---:|---:|
| Frobenius and ordinary polynomial degree | 106 | 144 |
| Inverse-radius degree | 56 | 72 |
| Gauss–Legendre order | 15 | 20 |
| Maximum fractional step relative to $r-2$ | 0.28 | 0.24 |

These are precision and discretization refinements together. **The direct balls cover arithmetic for the finite rule only.** The direct code omits rigorous Taylor remainder inflation, contour and asymptotic tail bounds, Gauss truncation errors and the numerical limiting error. The rigorous matching routine above is a separate calculation. A narrow `RAW` radius cannot certify a continuum integral.

For the three complex values in decreasing order of $W$, form $(D_1-20D_2+100D_3)/81$. This projects out both $W$ and $W\log W$ without prescribing either coefficient. The fitted imaginary log slope in the axial and Maxwell grids is within $10^{-4}$ of $4(-1)^c$. It is a diagnostic only. At $M\omega=0.3,c=2$ the inferred $U$ coefficient is $0.277323062776175$ from the direct extrapolation and $0.277323062776419$ from scattering. Taking $V=0,U=1$ exposes it unambiguously.

As a second source check, [compare.py](src/compare.py) generates $R_{t\phi}^{(2)},R_{s\phi}^{(2)}$ directly for axial mixed-parity data. It shares the radial integration machinery. At $M\omega=0.3$, $c=2,4$, $MW=0.01,0.0001$, both precisions, the largest absolute difference from the twist result was about $6.42\times10^{-24}$. These finite frequencies retain contributions that vanish in the strict soft limit. The comparison tests the source and extraction, with common numerical errors still possible.

## Log schema

* `logs/HOST` holds cases 00–27. `CASE` gives the index, field, carrier in hundredths and $i,j,c$. `BALL` reports $|T_j|^2$, real part and negative imaginary part of the predicted factor and the enhancement for equal input indices. A zero enhancement in a mixed row is an unused field.
* `CERT` lists real and imaginary parts of $R_i,R_j,T_i,T_j$ at the positive carrier. `RAD` gives the maximum coordinate radii for the two unitarity checks, phase, transmission, horizon and predicted factor. Zeros in inapplicable columns carry no claim. `TARGET` lists the predicted factor, the signed horizon factor and $K$ in complex pairs.
* `RAW` gives $1/W$, the complex memory, memory divided by $K$, the separately normalized inner, counterpropagating, common-direction and tail pieces, then the arithmetic radius. `LIMIT` gives the normalized extrapolation, absolute discrepancy, fitted complex log slope and unnormalized memory.
* `odd_logs/HOST` uses a second index 00–05. `ODD` lists input parity, carrier in hundredths and absorption. `TARGET` lists signed memory and twist. `RAW` and `LIMIT` use unnormalized amplitudes with the discrepancy divided by the carrier. The final column is $\operatorname{Re}\mathcal S/(\omega |T|^2)$.
* [cases.csv](cases.csv) reports these comparisons under the indicated normalizations. [polarizations.csv](polarizations.csv) tests five bilinears per carrier with both normalized harmonics divided by the same $\sqrt{4\pi}/3$. Multiplying a polarization by a common scale is harmless. `undefined` marks a vanishing denominator. The 50 rows reuse the computed complex kernels.


## Precision, convergence and falsification

[verify.py](src/verify.py) checks all combinations of host, build and precision. The widest conservation defect radius was below $7.8\times10^{-26}$ at 256 bits and $2.4\times10^{-73}$ at 512 bits. For the applicable axial GR horizon residuals the maxima were $4.8\times10^{-28}$ and $1.27\times10^{-72}$. The simplified sign and normalization controls for the odd suite use the exact coefficients from [horizon.py](src/horizon.py). The arm64 and x86_64 builds use different FLINT versions. Pairwise overlap of the printed scattering balls tests compatibility at the precision reported, with extra decimal-printing uncertainty. The largest spread of the tabulated real and imaginary raw amplitudes or limits was below $1.5\times10^{-26}$ at the printed resolution. An apparent zero spread means identical displayed values.

The C++ acceptance threshold is $10^{-7}$ in the indicated units for the direct solution. The post-run analysis additionally checks the observed tighter discrepancies. These are absolute discrepancies rather than relative errors in quantities that can vanish.

| Observable | Grid maximum, 12 executions per case |
|---|---:|
| Vacuum axial, $\mathcal S/K$ | $1.5946\times10^{-11}$ |
| Maxwell, $\mathcal S/K$ | $1.4593\times10^{-11}$ |
| Odd equal-parity, $\mathcal S/\omega$ | $1.0370\times10^{-11}$ |
| Polarization scan, absolute cross-product residual in CSV units | $3.648\times10^{-12}$ |

[refine.py](src/refine.py) performs a separate local release check at 512 bits with $MW=10^{-8},10^{-9},10^{-10}$. It requires identical displayed results at the common $10^{-8}$ point before comparing extrapolations. All 34 cases improved by factors between 5,245 and 5,696. The largest new discrepancy was below $2.8051\times10^{-15}$. [refinement.csv](refinement.csv) records the new outputs and estimates. In that file the last two columns give $\mathcal S/K$ for axial and Maxwell rows, and the unscaled $\mathcal S$ for odd rows. The errors in the latter rows still use $\mathcal S/\omega$. The improvement supports convergence as the output frequency decreases. It gives no interval bound on the extrapolation error.

See [reproduction](REPRODUCE.md) for the supplementary calculations, independent solver, mutation tests and sanitizer replays.
