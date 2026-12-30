# Finite intervals inside the inner-frequency band

[Totals](../data/totals.tsv) are the contributions of exactly the modes below. Batches and [individual signed modes](../data/modes.tsv) give finer breakdowns. All entries use the normalization of [DERIVATION §3](DERIVATION.md). They contain no estimate for frequencies outside these bands and no bound on other degrees or omitted odd modes.

| Batch | Spins | Degrees | Signed azimuths |
|---|---|---|---|
| l6 to l10 | .90, .95, .99 | 6 through 10 | $m=-\ell,-\ell+2,\ldots,\ell$ |
| adjacent | .90, .95, .99 | 6 through 10 | $m=\ell-1$ |
| sector | .90, .95 | 11 through 20 | $m=\ell$ |
| far | .90 | 21 through 30 | $m=\ell$ |

Thus through degree 10 all equatorial azimuths are covered, since odd $\ell-m$ gives a zero on the equator. At the other angles the adjacent batch adds a nontrivial subset of odd modes. The analytic tail estimates must respect these distinctions.

## Results of the finite calculation

These are outward decimal bounds in units of $10^{-6}$ taken from the table. The intermediate column uses one angle per spin.

| Spin | Equator | Other angle | Band sum at that angle |
|---:|---:|---:|---:|
| .90 | [121.3363369, 121.3384713] | 60° | [14.1255953, 14.1256725] |
| .95 | [26.4049644, 26.4051635] | 45° | [.2738698, .2739586] |
| .99 | [1.9477354, 1.9477783] | 30° | [.0003773, .0004235] |

The 180 signed labels include 47 empty intersections proved by the endpoint test. There are 2,455 nonempty base cells before doubling for precision. Across both precisions each build accepted 9,588 jobs, including the empty grid sections, 5,960 integration rows, 499,988 interpolation nodes and 11,896 leaves. All paired outputs agreed byte for byte. Separate perturbation checks rejected 5,960 deletions, 5,960 duplicate-cell tests and 17,068 individual sign flips of nonsymmetric angular intervals against the paired receipts.

## Exact support and partition

For each label set $n=\ell+1/2$, $d=\sqrt{1-a^2}$, $r_\pm=1\pm d$, $\alpha_\pm=2\pi r_\pm/d$, $w_\pm=am/(2r_\pm)$. The interval to integrate is

\[
 (.004,\infty)\ \cap\ (w_- -B_n,w_- +B_n),\qquad
 B_n=(40+6\log n)/(2\alpha_-).
\]

Endpoints of measure zero may be assigned to both neighboring cells. The C++ worker intersects every grid interval with these endpoints using Arb comparisons that prove the selected branch. Ties are errors. For empty intersections the worker emits no integral. Every job prints interval endpoints before any integral rows and verifies that the final grid edge exceeds the upper endpoint. Cut panels are interpolated on their actual clipped interval. The calculation uses neither extrapolation across a boundary nor a deleted threshold neighborhood.

bands.py reconstructs the coverage independently of the job generator. Its endpoint comparison uses the following rational enclosures.

* Enclose $d$ between adjacent multiples of $10^{-70}$ using an integer square root.
* Use $\pi=16\arctan(1/5)-4\arctan(1/239)$. Indeed the tangent double-angle formula twice gives $120/119$ at $4\arctan(1/5)$, and subtracting the second angle gives tangent one in the first quadrant. The alternating series with 52 terms and the next term bounds each arctangent.
* Write $n=2^k x$, $1\le x\le2$. For both $x$ and $2$ take $y=(x-1)/(x+1)$ and integrate the geometric series for $2/(1-y^2)$. The 65 terms through $2y^{129}/129$ have omitted sum at most $2y^{131}/[131(1-y^2)]$.

The verifier checks that both interval endpoints lie in the two exported decimal enclosures of width $10^{-40}$. It requires one complete grid for each mode and precision, including jobs with no surviving intersection. Independently generated nonempty clipped cells must have a disjoint dyadic cover from 0 to 1 after rescaling, with no extra cells. This removes any reliance on the floating estimates used for assigning workloads. Each cell has separate reductions at 384 and 512 bits. Their enclosures must intersect in all five angular columns. The final reduction intersects them per clipped base cell before summing exact integer endpoints in units of $10^{-23}$.

## Numerical argument

The base worker and mathematical proof are panel.cpp and [PANELS](PANELS.md). The workers band.cpp, sector.cpp and far.cpp implement the different ranges. The mode integrand is the same. The following explains the checks and all changes affecting the estimates.

**Angular solution.** For unit associated Legendre functions the coefficient of degree $j-1$ in $\cos\theta P_j$ is $a_j=\sqrt{(j^2-m^2)/(4j^2-1)}$. Squaring this recurrence makes the matrix of $-\Delta_{S^2}+C\sin^2\theta$ tridiagonal in the selected parity, with $C=a^2\omega^2$. The omitted block above $J$ at trial energy $e$ is at least $b=(J+2)(J+3)-e>0$. Its Schur complement subtracts between zero and $C^2/b$ from the final retained diagonal, by the inverse norm bound and the single interface. Real pivot signs and counts at the predictor plus and minus $10^{-49}$ certify the requested eigenvalue index. The double precision predictor and Newton iterations serve only to select the trials. Back substitution from coefficient one at $\ell$ and the same inverse comparison at each omitted index give ratio at most $C/b<1/4$. The discarded coefficient mass is below the last retained squared modulus. The pointwise tail is at most ten times that last modulus by $|P_j|\le\sqrt{j+1/2}$ and $J\le100$. Normalize the squared point value by the enclosed mass. Parity and axial zeros are exact.

The last retained index is 64 rounded down to the requested parity in the first two batches of the table, and 100 rounded down in the last two. In the first two the gap trials about the predictor have offsets $\pm3$, with resolvent circle radius $1.4$. For the sectoral extensions use offsets $\pm\ell$ and radius $r=\ell/3$. The index tests prove separation exceeding twice the chosen radius from any other eigenvalue in the parity subspace. On a complex disk about center $c$ with radius $\delta=17h/8$ for panel halfwidth $h$, first remove the scalar shift $[C(\omega)-C(c)]/2$. The remaining perturbation has norm at most $b_1=a^2\delta(2c+\delta)/2<r$ by the worker test. The Neumann series on the circle about the true eigenvalue thus bounds the rank-one projector by $r/(r-b_1)$. The shifted eigenvalue moves by at most $b_1$ by spectral exclusion, giving $|E-\ell(\ell+1)|\le C_*=a^2(c+\delta)^2$ after restoring the shift. Damped point evaluation has squared norm at most one since
\[
 \sum_{j\ge0}\frac{2j+1}{2[1+j(j+1)]^2}
 \le\sum_{j\ge0}\left(\frac1{1+j^2}-\frac1{1+(j+1)^2}\right)=1.
\]
Applying $1-\Delta_{S^2}$ on the projector's two sides gives the angular majorant $(1+E_*+C_*)^2 r/(r-b_1)$, where $E_*=\ell(\ell+1)+C_*+2|am|(c+\delta)$ also bounds $|\lambda|$.

**Radial columns.** With $K=\omega(r^2+a^2)-am$ and $\Phi'=K/\Delta$, stripping $e^{-i\Phi}$ gives $\Delta y''+(\Delta'-2iK)y'+(-2i\omega r-\lambda)y=0$. The root and ordinary recurrences follow by comparing coefficients of this equation. The two root solutions start with $y=(2r_\pm)^{-1/2}$ and meet at 1. Normalization uses $Z=\sqrt{r^2+a^2}R$, and the stripped column is $(y,\Delta y'-iKy)$. The current consistency check requires the balls to allow $|U|^2-|X|^2=pq$ for $p=\omega-w_-$, $q=\omega-w_+$ and $U=pA$, $X=p\bar B$ from determinants at the match. The root orders are 211 through degree 10, 350 in sector and 500 in far. These are truncations with checked remainders. After order $J$, each recurrence tests the sum of absolute lag multipliers weighted by $\rho^{-k}$ for lag $k$ against the leading coefficient, uniformly at later indices by $1/j\le1/J$. Here $\rho=3/4$ at a root and $4/5$ at an ordinary point. With $C_0$ the sum of magnitudes of the last lag window weighted by $\rho^k$ starting at zero, induction bounds the next coefficients by $C_0\rho^i$. Sum their geometric series for the error in the value, and multiply by $J+1/(1-\rho)$ to cover the scaled derivative. Real ordinary-point matrix determinants are checked against the exact Wronskian. Complex disk majorants use the same root test with the frequency variation subtracted in the diagonal.

For $\alpha_+q>24$ throughout a cell the reflected term may be enclosed using $|\rho_{\rm refl}|\le1$ by the exterior current. Both high-degree batches enforce this condition. Otherwise the outgoing approximation now uses order 62 at $R_0=(34+2\ell)/\omega_{\min}>4$. All tests of the finite residual and its mixing with the exact outgoing wave use these parameters. In particular with residual rows $v_j$ in $r^{-j}$ let $J_0=\sum_{j=63}^{65}|v_j|/(j R_0^j)$ and $T$ be the majorant for the absolute potential integral divided by $\omega$. Iterating the real outgoing sine kernel gives wave and scaled derivative errors at most $J_0 e^T/\omega_{\min}$ by ordered integration. Taking determinants against the exact pairs gives amplitude errors at most $\eta=J_0e^{2T}/\omega_{\min}$. For the finite outgoing column let $D,N$ be the phased exterior determinants, with trial reflection $N/D$. A mixing $\alpha o+\gamma\bar o$ changes the quotient back to $(\bar\alpha N+\gamma\bar D)/(\bar\alpha D+\gamma\bar N)$. Thus $|D|^2-|N|^2=4q\omega(|\alpha|^2-|\gamma|^2)$ retains the factor $q$ when subtracting the trial. For $|D|\ge d_0>0$ the quotient error divided by $|q|$ is bounded by
\[
 \frac{4\omega_{\max}\eta(1+\eta)^2}{d_0^2[1-\eta(1+R_b)]},\qquad
 R_b^2=1+4\omega_{\max}(|c-w_+|+h)(1+\eta)^2/d_0^2.
\]
Denominator tests are strict. This bound works for either sign of $q$.

**Full cells.** Interpolate the angular columns, $U,D$ and $H=(fXD+gNU)/q$ at Chebyshev roots. Use $(f,g)=(1,e^{-\alpha_+q})$ or $(e^{\alpha_+q},1)$ according to the sign at the center. At $q=0$ the event columns become proportional and give $XD+NU=0$, so $H$ extends holomorphically when that threshold belongs to the disk. The disk estimate for this quotient needs division only on the boundary. All other disk majorants and the ordinary exterior propagation proof are unchanged from PANELS. The maximum interpolation order is now below 420. The ellipse of parameter 4 fits in the disk, so the Laurent coefficient bound and cosine aliasing give uniform error $8M\,4^{-N}$ from the disk bound $M$. Coefficient radii are charged before the midpoint basis conversion. On dyadic leaves all powers above 28 are charged absolutely. Division requires a positive constant-term gap over the rest and charges the residual divided by this gap. The reflected uncertainty above is added after division by $D$. For $b(\beta,t)=t/(e^{\beta t}-1)$, the scalar row is
\[
 2\left[b(2\alpha_+,\mp q)|H/D|^2-b(2\alpha_-,p)\right].
\]
The upper sign corresponds to $f=1$. The inverse series for $(e^{\beta t}-1)/t$ removes the zero. Multiply by $S^2/(16\pi^2r_-)$ and integrate even powers exactly. The $10^{-9}$ width test controls refinement only. Every returned error enters the outward endpoints.
