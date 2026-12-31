# Group integrals and small-box certificates

This appendix supplies the estimates used in [the doubling proof](ALL_L_MONOTONICITY.md) and [the transfer proof](TRANSFER_PURITY_GEN2.md). Numbers without explicit error bars in inequalities below are rational bounds. Logs use base $e$. All representation integrals use Haar probability.

## 1. Orientation monotonicity

Let $C(b)=\int e^{bh}$, $u_\lambda(b)=\int e^{bh}\bar\chi_\lambda/(d_\lambda C)$ and $u=C'/C$ for the fundamental. The coefficients in the numerator have nonnegative Taylor coefficients, by tensor multiplicity. For SU(3) the expansion is in $(3+\bar3)/6$. For SU(2) the label $j$ is twice spin and $u_j=I_{j+1}/I_1$. Each consecutive Bessel ratio $I_{\nu+1}/I_\nu$ is the mean of $s$ under a density proportional to $e^{bs}(1-s^2)^{\nu-1/2}$ on $[-1,1]$, by integration by parts. Its derivative is a variance. These ratios decrease with order, for instance by the differential equation $r_\nu'=1-r_\nu^2-(2\nu+1)r_\nu/b$ and a first crossing starting at $b/(2\nu+2)$. In particular $u_j\le u^j$.

A nonconstant numerator starts at degree at least one, so its logarithmic derivative is at least $1/b$. Thus all multipliers increase where $bu(b)<1$, including SU(3) through 2.4 by the [endpoint check](src/three.cpp) and positivity of $u'=\operatorname{Var}(h)$. Normalize each face by its own $C$. Changing all couplings of one orientation family is an operator-order increase in the reading with one of its axes as time. The varying multipliers are diagonal on electric links, commute with gauge projection and are sandwiched by a fixed spatial weight. Eigenvalue order gives trace-power order. In particular $\widehat Z\ge1$ and on a symmetric cube the unnormalized mean plaquette is at least $u$. This also applies in three dimensions.

For SU(2), $u(b)/b$ decreases by the series for $I_2/b$ divided by that for $I_1$. The ratio of corresponding coefficients of $b^{2j+1}$ is $1/(2(j+2))$, decreasing, so cross multiplication and pairing indices proves the result. In SU(3), $C'\ge b/18+b^2/216$ and $C(b)-1\le b/12$ on the flux interval by coefficient positivity and the endpoint check. This proves the claimed $pF$ lower bounds.

## 2. The spin-law estimates for SU(3)

Throughout this part $0<\beta\le b=.507$. For the cycle in §4 of the doubling proof, each exterior field is a sum of $d\le4$ terms $\beta h(sU_i)$ after using cyclicity and inversion. Denote it by $V_0$. Write $H=e^{V_0}/c$, $c=\int e^{V_0}$. Define
$$
 v_d=C(2db)/C(db)^2-1,\qquad v=v_4.
$$

**Normalized variance.** We have $\|H-1\|_2^2\le v_d$. For any edge translates and any $j$, the absolute $j$th moment of their sum, interpreted as $|\int V_0^j|$, is bounded by $(d\beta)^j\int h^j$. Indeed each product term integrates to the trace of the invariant projector times a tensor product of unitaries divided by $6^j$ after expanding the two trace choices per factor. Bound it by the rank divided by $6^j$. Thus $1\le c\le D=C(db)$. Put $a=\int e^{2V_0}$, $E=C(2db)$. In $a-4c$ the linear term integrates to zero, the quadratic term cancels, and all later coefficients are positive. Hence $a-4c\le E-4D$. The checker proves $E<2D$ for $d=1,\ldots,4$. Since $4D^2\ge E(D+c)$, we get $a/c^2\le E/D^2$. The case $d=0$ is immediate. The $v_d$ increase by convexity of $\log C$.

For the matrix mean $M_i=\int sH_i(s)\,ds$ the two orthogonal fundamental Peter–Weyl blocks have total squared norm $6\|M_i\|_{\rm HS}^2\le v_{d_i}$. Thus the expected normalized real trace across an internal bond under product site laws is at least $-\sqrt{v_{d_i}v_{d_j}}/18$. Even if there are chords, Jensen gives the conditional denominator lower bound
$$
 \exp\left[-\frac\beta{36}\sum_i(6-d_i)v_{d_i}\right]\ge e^{-\ell\eta},\qquad \eta=bv/18.
$$
Here $(6-d)v_d\le2v$ is checked at the five possible degrees. These are inequalities for the denominator with all internal edges present.

**Active kernel.** Set $A=(e^{\beta h}-e^{\beta h_-})/\beta$. It is a nonnegative central, inversion-symmetric function. Uniform bounds used below are
$$
 .210\le m_A=\int A\le m=.21255,\qquad
 \|A\|_2^2\le V=.1145,\qquad r=.0585.
$$
Every nonconstant convolution multiplier has absolute value at most $r$. In the fundamental and its conjugate it equals $C'(\beta)/\beta\in[1/18,r]$, since the subtracted part is center invariant. All other nontrivial dimensions are at least six, so use $\sqrt V/6$. The formula $A=\int_{h_-}^h e^{\beta s}ds$ proves convexity in $\beta$ of $A$ and $A^2$. Endpoint checks suffice for the upper bounds. The mean derivative at zero is nonnegative by the second moments computed below.

Let $\mathcal B$ be the absolute value in the spectral sense of convolution by $A$, and $B$ its part orthogonal to the constants, also denoting the latter convolution kernel by $B$. The operators are compact. All translates in an edge factor are unitary left or right translations, commuting with central convolution, or their compositions with inversion. The polar sign is a contraction. Therefore
$$
 \|\sqrt{H_i}\,A_{ij}\sqrt{H_j}\|_{\rm op}\le
 \prod_{l=i,j}\|\mathcal B^{1/2} H_l\mathcal B^{1/2}\|_{\rm op}^{1/2}.
$$
Here $A_{ij}$ denotes the integral operator with the translated edge kernel, and $H_l$ on its own means multiplication.

Set $W=V-.210^2$ and $U=W-1/18$. Then $\|B\|_2^2\le W$. Write its fundamental part as $18r_1 h$, leaving a remainder of squared norm at most $U$, since $18r_1^2\ge1/18$. The fundamental multiplier of convolution by $|B|^2$ is at most
$$
 J=(18r)^2\int h^3+36r\sqrt{U\int h^4}+U<W .
$$
This follows by expanding and applying Cauchy–Schwarz. Every other multiplier has modulus at most $W$ by the integral norm. For $f=H-1$, the squared Hilbert–Schmidt norm of $B^{1/2}fB^{1/2}$ is
$$
 \iint f(x) f(y)|B(xy^{-1})|^2\,dx\,dy.
$$
This identity follows by truncating the spectral series of the positive operator $B$ and using convergence of the kernels in $L^2$, hence of their squares in $L^1$. Equivalently sum the nonnegative squared matrix elements. The part of $f$ outside constants and the two fundamental blocks has squared norm at most
$$
 E_4=C(8b)-2C(4b)+1-8b C'(4b)+(4b)^2/18.
$$
Subtract $1+V_0$ before projection and use $c\ge1$. The function $(e^x-1-x)^2$ is convex. Apply Jensen to the individual translates, padding to four by zero, and use that this function increases along each ray from zero. The same proof works with six bonds.

In constant and orthogonal blocks, the operator above with $\mathcal B$ and $H$ has diagonal norm bounds $m$ and $D=r+\sqrt{Jv+(W-J)E_4}$, and off-diagonal bound $\sqrt{mrv}$. The maximum eigenvalue of the scalar comparison matrix is
$$
 T=(m+D+\sqrt{(m-D)^2+4mrv})/2.
$$
Each edge also has squared Hilbert–Schmidt norm at most $V(1+v)$ by Young's inequality applied to the convolution by $A^2$. Bound two edges of the cycle in Hilbert–Schmidt norm and all the rest in operator norm. The resulting trace is at most $kT^\ell$ with $k=V(1+v)/T^2$. At the endpoint $v<.339517$, $\eta<.009564$, $t=bTe^\eta<.137851$ and $k<2.114762$. See [the numerical record](logs/nodeB.arb).

### Haar integral details

For $C$ and $C'$ the Pieri walk in [check.cpp](src/check.cpp) starts at $(0,0)$ and steps by $(1,0),(-1,1),(0,-1)$ or their negatives, dropping illegal labels and dividing by six. Return coefficients are Haar moments. Keep Taylor terms through 69 with error $2|x|^{70}/70!$ for $|x|<8$. For $M(x)=\int e^{x h_-}$ use the following exact Fourier integrals. Weyl density on coordinates $z,w,(zw)^{-1}$ is the squared Vandermonde divided by six relative to uniform angular measure. Expand this density times $h^j$ as a Laurent polynomial through $j=16$. The corresponding unconstrained moments are checked against the Pieri values.

In units of $2\pi/3$ the comparisons of the three rotated real traces can change only on integer lines in the two coordinates or their sum. For example equality of two rotates means the imaginary part of a rotated trace vanishes, with rotated eigenangles summing to $\pi$ modulo $2\pi$ or zero. The sine sum factors into three half-angle cosines or sines, giving those lines. The region where $h$ is the minimum consists, up to null sets, of the triangles $(0,1),(1,0),(1,1)$ translated by the unit simplex and their negatives modulo three. This can be checked at the 18 centroids. Multiply its integral by three. For frequency $(p,q)$, $a=2\pi/3$, $F(n)=(e^{ian}-1)/(ian)$ with $F(0)=1$, the simplex integral is
$$
 [e^{iaq}F(p-q)-F(p)]/(iaq).
$$
Swap coordinates if necessary, with constant integral $1/2$. Multiply by the phase of each translation, include conjugates and divide by nine.

The mean is $(C(\beta)-M(\beta))/\beta$. The three rotated traces sum to zero. Averaging the cross term over the center thus gives
$$
 \beta^2\int A^2=C(2\beta)-2C(-\beta)+[M(2\beta)+2M(-\beta)]/3 .
$$
The code cancels the removable powers before evaluation, with tail bounds $4\cdot2^{17}\beta^{16}/17!$ and $8\cdot2^{17}\beta^{15}/17!$ respectively. The signed integer Laurent coefficients fit in 64 bits, since their absolute sum before division is bounded by $64\cdot6^{17}$. 

## 3. Winding-trace second moments

For the unnormalized fundamental trace $P$ of a line wrapping length $L$, $|P|^2=1+\chi_{\rm adj}$. Condition on all other links. The line links share no plaquette, and their laws are independent tilts by six staples. In SU(2) the tilt is a translated Wilson law of strength at most $6b_2$. Each adjoint Fourier matrix has norm at most $\delta=I_3(6b_2)/I_1(6b_2)$. In SU(3) use the six-bond version of $E_4$ above. The adjoint Fourier matrix has norm at most $\delta=\sqrt{E_6/8}$ by orthogonality and dimension eight. Both $\delta<1$. Multiply the matrices and bound the trace. For $L\ge3$, $M=1+(g^2-1)\delta^3$ bounds the second moment. This uses full Wilson conditioning, with no flux projection in the conditional law.

## 4. The period-two comparison

On the slice $2^3$ use the four disjoint straight single windings in one direction, also their duals for SU(3). Their unnormalized characters form orthonormal states of nonzero charge, with electric eigenvalue $u^2$. In the matrix $\sqrt K W_{\rm sp}\sqrt K$, each diagonal is at least $u^2\int W_{\rm sp}$. Indeed $|P|^2=1+\chi_{\rm adj}$ and the adjoint insertion gives a nonnegative partition trace. Read its line as time and include the adjoint index in the Haar gauge projector. Squaring these diagonals in the time-two trace yields a charged numerator at least $4(g-1)u^4(\int W_{\rm sp})^2$.

**SU(3).** Divide by the normalized partition. Pair the six orientations into the three perfect matchings of the four axes, and apply Hölder with exponents three. Each matching has independent two-dimensional planes. On a $2^2$ torus their normalized partition is $\sum_\lambda u_\lambda^4$ by character orthogonality. There are eight planes per matching. Thus with $C$ for SU(3),
$$
 \mathrm{den}=\frac{C(3b)^{32}}{C(b)^{96}}
 \left[1+\left(\frac{C(6b)/C(3b)^2-1}{9}\right)^2\right]^{24}
$$
is an upper bound by Parseval and minimum dimension three. The bracket is raised by 24 as a conservative enlargement of the eight-plane power. Ratios of face constants increase by log convexity. Use $\int W_{\rm sp}\ge1$.

**SU(2).** Restrict first to the sector neutral under all three cuts. Its fraction is at least $1-3z_2$ by symmetry. Write $a=\int W_{\rm sp}\ge1$. In the neutral trace the vacuum basis entry contributes $a^2$. Every other neutral network has total twice-spin at least four. A fundamental pair along a period-two cycle carries charge, and a single nontrivial edge has no end singlets. By Parseval the two vacuum strips cost at most $2u^4G$ where $G\ge\int W_{\rm sp}^2$. For the remaining block use $2D_iD_j\le D_i^2+D_j^2$ on the electric multipliers and complete the squared matrix elements in one index. It costs at most $(K_*-1)G$ if $K_*$ bounds the neutral diagonal kernel with squared multipliers.

Here is the site bound, adapted from the bipartite estimate in the initial cover. For a fixed label set the evaluation diagonal summed over singlets is $(\prod_e d_e)\operatorname{Tr}(P_{\rm black}U P_{\rm white}U^*)$, with unitary link matrices and orthogonal endpoint singlet projectors. This follows by contracting the two copies of the normalized Peter–Weyl basis. Drop the white projector while requiring even label sum at each white vertex. Replace each squared multiplier by $x^j$, $x=u^2$. Each black vertex contributes the integral of the product of its six character series
$$
 P_x(s)=\sum_{j\ge0}(j+1)x^j\chi_j(s)=(1-x^2)/(1-2xs+x^2)^2.
$$
Average over four white sign bits and three cut bits. The two parallel links to a white neighbor have signs given by that neighbor's bit, with the cut bit toggling one of the two. This enforces white parity and neutrality in all directions. The resulting $K_*$ includes the constant exactly once. All surviving coefficients are nonnegative.

Put $\rho(b)=C(2b)/C(b)^2$ in SU(2). An upper bound for $G$ is
$$
 \rho(b)^{24}\rho(2b)^8\,
 \frac{(\int P_{u(2b)^2}^4)^2}{1-u(4b)^4}.
$$
Indeed square the spatial weight, read the resulting three-dimensional box in time two, and use $2D_iD_j\le D_i^2+D_j^2$ again. On the square slice the two black vertices now have degree four and no white parity is needed. The remaining two-dimensional normalized partition at $4b$ is bounded by the geometric series via $u_j\le u^j$. These operations explain both powers of $\rho$. For each local integral the checker uses 32 sine quadrature nodes $\theta_j=\pi j/33$ of weights $2\sin^2\theta_j/33$, exact for polynomials in $\cos\theta$ of degree through 63 by discrete sine orthogonality. In the product of $d$ kernels discard total degrees at least 63 for that exactness argument. The difference of integral and quadrature is bounded by $2\cdot12^d(2x)^{63}$ using $P_{1/2}(1)=12$ and character domination. 

Thus the neutral partition divided by $a^2$ is at most $A=1+G(K_*-1+2u^4)$. If $1-3z_2>0$, comparison with the charged trial gives $4u^4(1-3z_2)\le z_2 A$. The inequality is automatic otherwise. This yields $\mathrm{den}=A+12u^4$ evaluated at $b_2$. Both group denominators and all intermediate constants are computed in [check.cpp](src/check.cpp).

## 5. Purity seeds from whole cells

The 4D defect input is $D_2=2\log Z(2,4,4,4)-\log Z(4,4,4,4)$. It is independent of the per-face normalization.

* For SU(2), [the supplied layer construction cells](data/layers.csv) are used as upper bounds for every real point in their closed intervals. The old membership flag pertains to the old cap. Starting at 1.01508, the next 92 cells reach 1.016000 with maximum 0.054168334520. The following ceiling is 0.054424227371. All 1,540 ceilings were reproduced on each host at both precisions by [replaying the SU(2) recombination](src/su2.cpp). The low-layer inputs, lower trial and interpolation method remain inherited from the layer construction.
* For SU(3), [three.cpp](src/three.cpp) takes the vertex construction normalized numerator construction and $L_3$ for the denominator from the upstream derivation, §§6–8. The input is six files each at 2.370 and 2.400. They contain bounds derived with the upstream exact recoupling tables. The recombination and interpolation were rerun, leaving those node bounds as inputs.

The SU(3) change is an additional lower estimate. Use the trial vector $\sqrt{W_{\rm sp}}$ on the $4^3$ slice. In its Rayleigh quotient retain the constant, 384 oriented fundamental square characters and 768 oriented $1\times2$ characters. There are $64\cdot3$ placements for squares and twice as many for rectangles, each with a distinct dual. These unnormalized characters are orthonormal by an exposed link for different supports and Haar orthogonality for conjugates. The electric multipliers are $1,u^4,u^6$. In the spatial three-dimensional ensemble, the normalized square expectation is at least $u$ by §1. The rectangle expectation is at least its square by log convexity of the positive charged trace from length zero, valid also at period four. Hence on each cell $[x,y]$ one may take
$$
 L_4=4L_3(x,y)+4\log(1+384u(x)^4(3u(x))^2+768u(x)^6(3u(x)^2)^2).
$$
This uses the fourth power of the trial quotient. With vertex construction's upper $2\log U_4$, the new ceiling is $2\log U_4-L_4$. Steps of 100, 10 and 1 millionths, restarting at the first unaccepted left endpoint, give 31 new cells through 2.385391. The last accepted bound is 0.054299875121. The next is 0.054301649944. The [Lean cell data](lean/Extra.lean) check integer coverage for both extensions. Verification of the physical input in each cell depends on the specified inherited estimates. No monotonicity of $D_2$ is used.

The earlier closed covers through 0.951 for SU(2) and 2.3841 for SU(3), and the layer construction's continuation through 1.01508, enter the **purity** conclusion as inherited inequalities. Checking the integer joins cannot validate the older floating-point, Haar or truncation arguments. The flux contraction in §§1–6 of the doubling note uses its own period-two trial and has a separate, smaller coupling range. Strict contraction excludes zero.
