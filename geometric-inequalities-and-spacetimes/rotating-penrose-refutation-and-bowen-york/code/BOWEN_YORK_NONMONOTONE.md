# A uniform 46/55 bound and a certified finite-spin dip

Use one unboosted Bowen–York spin and no extra transverse-traceless data. Let \(j=|J|/m_0^2\), \(R^2=A/(4\pi)\), \(y=J^2/R^4\), \(m=2M/R\). With the normalization and reduction of [PROOF.md](PROOF.md),
\[
 C(j)=\frac{(M^2-R^2/4-J^2/R^2)R^6}{J^4}
 =\frac{m^2-1-4y}{4y^2}.
\]
The value at zero denotes the continuous extension. The results are
\[
 \frac{46}{55}\le\min_{0<j<\infty} C(j) <0.838927745270811
 < C(\infty)< C(0)=106/125 .
\]
There is a **strict local minimum** with
\[
 j=286.51969\pm0.00000431,\qquad C=0.83892774527081091657\pm 2.49\cdot10^{-21}.
\]
The strict inequality between the endpoints and the finite sample proves global attainment somewhere in the interior. The small box above isolates a unique minimum on a particular interval. Global uniqueness and global identification of this box remain open here.

## 1. Endpoints and cap

For small spin take \(m_0=1\) and use the compactified variable s of [PROOF.md, Section 4](PROOF.md). The regular expansion of \(U_c\) starts at one, in powers of \(J^2\). For example, the Euclidean Newton-potential map for \(\psi-\psi_0\) is an analytic contraction near zero in the bounded norm for small \(J^2\), since the coefficient with \(J^2\) removed has bounded Newton potential after weighting by \(\psi_0^{-7}\). Interior elliptic regularity gives the differentiated expansion at the throat. The \(P=P_2\) coefficient at order \(J^2\) satisfies
\[
 v''-24v/(1-s^2)^2=3(1-s^2)^2/8,\qquad
 v(\pm1)=0,\qquad v=-(1-s^2)^3/80 .
\]
Normalization removes the monopole, so \(u=1-yP/5+O(y^2)\) and \(y=J^2/16+O(J^4)\). For \(u=1-ayP+O(y^2)\), use \(\langle u^4\rangle=1\) to eliminate the second-order mean. This gives
\[
 m=1+2y+(22a^2/5-12a/5)y^2+O(y^3).
\]
At \(a=1/5\), \(C(0)=106/125\). The coefficient in \(M^2-R^2/4-J^2/R^2\) at order \(J^4\) is \(53/4000=0.01325\) when the bare mass is one. [Kopiński–Tafel, §4, equations (116)–(118)](https://arxiv.org/pdf/1912.01301) already analyze the fourth-order gap for generalized Bowen–York data, including a lower estimate of 0.013 in this specialization. The uniform estimate below treats all finite spins.

For the other end rescale to unit spin, \(b=1/(2\sqrt j)\). Let G be the positive solution of
\[
 \Delta_0 G-G/4+(9/4)(1-z^2)G^{-7}=0.
\]
Existence follows from the ordered barriers in [PROOF.md, Section 5](PROOF.md), uniqueness by the maximum principle. G and \(G+2\sqrt b\cosh(x/2)\) are lower and upper solutions for \(F_b\) on the cylinder. At the ends the lower comparison is strict and the upper difference tends to G. Thus
\[
 G<F_b\le G+2\sqrt b\cosh(x/2).
\]
This gives convergence on compact cylinders, including gradients by interior regularity. At unit spin put \(A_*=\langle G^4\rangle\), \(M_*=6\langle(1-z^2)G^{-6}\rangle\). The exact limiting expression is
\[
 C(\infty)=(M_*^2-A_*/4-1/A_*)A_*^3.
\]
The comparison also proves \(y<1/A_*^2\) and that this supremum is sharp.

| Quantity | Arb enclosure, widened |
|---|---:|
| \(A_*\) | [2.39826277962093, 2.39826277962094] |
| \(\sup y\) | [0.17386271823065, 0.17386271823066] |
| \(M_*\) | [1.03795639891365, 1.03795639891366] |
| \(1/M_*^2\) | [0.92820045876520, 0.92820045876521] |
| \(R_P(\infty)\) | [1.02948048264466, 1.02948048264467] |
| \(C(\infty)\) | [0.83894165197741089, 0.83894165197741091] |

**Short independent cap.** [subsolution.py](src/subsolution.py) uses a degree-16 even rational Legendre polynomial g. The sum of the coefficient moduli gives \(g>1\) by subtracting the nonconstant tail from the constant. Every Bernstein coefficient on \([0,1]\) of
\(g^7(\Delta_0g-g/4)+9(1-z^2)/4\)
is strictly positive. Evenness covers the full sphere. Direct cylinder comparison gives \(F_b>g\), so \(y<\langle g^4\rangle^{-2}<0.17387\). This proof of the cap is independent of the limiting-mass computation. No area-angular momentum theorem enters.

## 2. Checks on the two earlier bounds

Let \(W=1-P\), \(V=\langle W u^{-6}\rangle\), \(z_0=-\langle P u\rangle\). The [sphere interpolation inequality, equation (1)](https://arxiv.org/pdf/1210.1853#page=1) gives \(U+E\ge1\). Projection gives \(E\ge30 z_0^2\), and the tangent at one gives \(V\ge1-6 z_0\), since \(\langle u\rangle\le1\). Hence
\[
 m\ge1+2y+3E-12y\sqrt{E/30}\ge 1+2y-2y^2/5 .
\]
Squaring gives \(C\ge4/5-2y/5+y^2/25\), at least \(281/400\) for \(y\le1/4\), and at least \(0.731661231076\) with the short cap.

When \(m\ge1+2y\) we already have \(C\ge1\). Otherwise the first inequality above implies \(E<8y^2/15\). Write \(u=a_0+w\), with zero-mean w. Equatorial symmetry and axial symmetry exclude degree one, so \(\sigma=\langle w^2\rangle\le E/6\). Also \(\langle w^4\rangle^{1/2}\le7E/6\). In
\[
 (1-U)(1+U)=4a_0^2\sigma+4a_0\langle w^3\rangle+\langle w^4\rangle-\sigma^2
\]
use \(4a_0^2/(1+U)\le2\) and Cauchy–Schwarz. This proves the earlier loss bound
\[
 1-U\le E/3+28E^{3/2}/(6\sqrt6)+49E^2/36 .
\]
For \(t=\sqrt E/y\) it suffices to check \(0\le t\le1\), **because of the coarse energy cutoff**. [upstream.py](src/upstream.py) replaces y by \(0.17387\) in the negative terms and rounds the radical coefficients upward. Positivity on 128 equal Bernstein subintervals yields \(m\ge1+2y-0.3371 y^2\). The resulting bound is decreasing through the cap and gives \(C\ge3094789008958426929/4000000000000000000>0.7736972522396067\). In particular the requested \(0.7736\) holds.

## 3. Improved variational estimate

The new step is to take the tangent of the inverse-power term at a varying quadrupole and subtract a multiple of the fourth-moment constraint. The energy of the remaining angular error controls the tangent mismatch.

Continue in the low-mass case above. Since \(1-a_0^2\le7E/6\), the cap gives \(a_0>0.9\), hence \(1-a_0\le(17/50)y^2\). Put
\[
 a=\frac{3y}{11+24y},\quad v=1-aP,\quad
 \lambda=2-57y/5,\qquad k=151\lambda/100 .
\]
On \([0,87/500]\) we have \(0\le a<0.035\), \(0<\lambda\le2\), \(\|v\|_4<1.002\), and \(25-7k>0\). Let
\[
 \mathcal F(w)=\langle w^2+4|\nabla w|^2+2y W w^{-6}-(\lambda/4)(w^4-1)\rangle.
\]
Then \(m=\mathcal F(u)\). Set \(d=u-v\), \(Z^2=\mathrm{Var}(d)\), \(D=\langle|\nabla d|^2\rangle\ge6Z^2\). The exact derivative density at v is
\[
 L=2v+48(v-1)-12yWv^{-7}-\lambda v^3.
\]
Convexity of the inverse power and the exact fourth-power remainder give
\[
 m\ge\mathcal F(v)+\langle Ld\rangle+\langle d^2\rangle+4D
 -\tfrac\lambda4\langle d^2(u^2+2uv+3v^2)\rangle .
\]
By Hölder and the same sphere inequality the loss is at most \(k(\langle d^2\rangle+D)\), since \((1+2(1.002)+3(1.002)^2)/4<1.51\). The quadratic terms therefore contribute at least
\[
 (25-7k)Z^2-(k-1)_+(17/50)^2y^4.
\]
The mean term helps. Indeed \(\langle d\rangle\le0\), \(\langle v^3\rangle\ge1\), and \(\langle Wv^{-7}\rangle\ge1-7a/5\), so \(\langle L\rangle\le 2-12y(1-7a/5)-\lambda\le0\). Thus \(\langle Ld\rangle\ge-Z\sqrt{\mathrm{Var}(L)}\).

Define \(L_3\) by replacing \(v^{-7}\) with \(1+7aP+28a^2P^2+84a^3P^3\). The Taylor error in this power is at most \(210a^4/(1-0.035)^{11}<330a^4\) for positive a. Mean subtraction is an orthogonal projection. The squared triangle estimate gives
\[
 \mathrm{Var}(L)\le B:=\tfrac{21}{20}\mathrm{Var}(L_3)+21(18y\cdot330a^4)^2.
\]
The cubic Taylor polynomial of \((1-x)^{-6}\) is a global lower bound for \(x<1\). Integration gives
\[
 \mathcal F(v)\ge F_0:=1+5a^2+2y(1-6a/5+3a^2-56a^3/35)
 -\tfrac\lambda4(6a^2/5-8a^3/35+3a^4/35).
\]
Completing the square in Z now proves
\[
 m\ge b(y):=F_0-\frac B{4(25-7k)}-(k-1)_+(17/50)^2y^4 .
\]
[Exact polynomial verification](src/bounds.py) shows \(b>0\) and
\[
 \frac{b^2-1-4y-4(46/55)y^2}{y^3}>0
\]
after removing the zero at the origin. No rounding of the small-y cancellation is used. It expands the variance with \(\langle z^{2j}\rangle=1/(2j+1)\), splits at \(k=1\), i.e. \(y=1010/8607\), and checks the signs of both numerators and denominators on 16 equal pieces per branch. For monomial coefficients \(c_j\) after translation and scaling to the unit interval, the degree-n Bernstein coefficients are \(\sum_{j\le i} c_j\binom{i}{j}/\binom{n}{j}\). All are positive. [The C++ verifier](src/bern.hpp) recomputes these signs in Arb from the eight exported polynomials. This establishes
\[
 \boxed{M^2\ge R^2/4+J^2/R^2+(46/55)J^4/R^6}.
\]
The inequality is strict at nonzero spin. This lower estimate alone does not determine the sharp constant.

## 4. Finite comparison

A sample of the 27 finite PDE certificates follows. The [plot of the deficit](figures/deficit.pdf) shows the comparison at high spin. The last column is rounded. See [the full ball outputs](data/arm.log) for uncertainty.

| j | C |
|---:|---:|
| 0.01 | 0.847999378087487 |
| 1 | 0.845006249412115 |
| 10 | 0.839628561258646 |
| 100 | 0.838941544373182 |
| 256 | 0.838927829278125 |
| 286.51970 | 0.838927745270811 |
| 300 | 0.838927757905051 |
| 400 | 0.838928299741510 |
| 1000 | 0.838932240748994 |
| 10000 | 0.838939279590241 |

In particular the upper endpoint at 300 lies below the lower endpoint at infinity, which is below the zero-spin value. Continuity at every positive spin follows also from the local analytic construction below. Compactifying the parameter by \(j/(1+j)\) gives an attained minimum, necessarily interior.

## 5. A rigorous local minimum, independent of graphical fitting

We give details justifying the extra derivative information used by [local.hpp](src/local.hpp). Set \(j_0=286.51970\) and let \(\psi\) be its exact positive solution for bare mass one. Write \(V_0=B_{j_0}\psi^{-8}\) with the B of [PROOF.md](PROOF.md). For bounded continuous complex f define
\[
 Tf=\psi^{-1}(-\Delta+7V_0)^{-1}(V_0\psi f)
\]
using the bounded-at-zero, decaying solution. Exhaustion with zero Dirichlet data, the positive Newton majorant and local regularity give this inverse. Uniqueness follows by comparison. For complex f compare all real projections of the solution with the same real majorant. Since \((-\Delta+7V_0)\psi=8V_0\psi\) off the puncture,
\[
 |Tf|\le\|f\|_\infty/8,\qquad
 |\psi Tf|\le\|f\|_\infty(\psi-\psi_0),
\]
where \(\psi_0=1+1/(2r)\) here denotes the flat seed. The second bound uses \(-\Delta(\psi-\psi_0)=V_0\psi\). Standard Newton representation of the decaying solution gives a bounded linear mass-coefficient functional, also directly bounded by the second estimate.

For \(j=j_0(1+p)\), \(|p|\le1/20\), write \(\psi_j=\psi(1+w)\). The analytic fixed point equation is
\[
 w=T\left((1+p)^2(1+w)^{-7}-1+7w\right).
\]
On \(\|w\|_\infty\le1/25\) its image norm is at most \(((1.05)^2(0.96)^{-7}-1-7/25)/8<0.024\), by absolute power-series majorization after cancellation. Its Lipschitz bound is \(7((1.05)^2(0.96)^{-8}-1)/8<0.463\). Iteration converges uniformly and holomorphically inside the parameter disk and recovers the physical solution for real p. The same argument applies about any positive spin.

At the center Arb checks \(M<18\), \(R^2<700\). On \(|j-j_0|\le14\) the above estimates imply \(|M(j)|<24\), \(|R^2(j)|<840\) using the analytic fourth moment, and \(272<|j|<302\). Indeed the source in parentheses has norm below 0.32. The expression
\[
 C(j)=\frac{M(j)^2(R^2(j))^3-(R^2(j))^4/4-j^2(R^2(j))^2}{j^4}
\]
has modulus below 100 on this disk, by [exact arithmetic](src/upstream.py). No complex square-root choice is involved.

Put \(t=(j-j_0)/0.0005\), \(q=0.0005/14\). Taylor coefficients in t are bounded by \(100q^n\). On \([-1,1]\) the degree-four tail in value is bounded by \(100q^5|t|^5/(1-q)\), in first derivative by \(600q^5\), and in second derivative by \(2500q^5\), summing geometric series. The code enlarges the five sample balls at \(0,\pm1/2,\pm1\) by the value tails and solves for the **Taylor** coefficients \(b_0,\ldots,b_4\) by even and odd differences. It verifies
\[
 2b_2-6|b_3|-12|b_4|-2500q^5>|b_1|.
\]
This forces strict convexity and opposite derivative signs at the two ends. Starting with the entire interval, enclose the unique critical t by substituting the current enclosure into
\[
 t=-(b_1+3b_3t^2+4b_4t^3+\text{derivative tail})/(2b_2).
\]
Four iterations and a value enclosure yield the box stated above. The enclosure of the second derivative of C with respect to j on this interval is \((1.5\cdot10^{-10})\pm1.33\cdot10^{-12}\). The limited precision of the reported location reflects the analytic remainder bound.

## 6. Independent refinement

The calculation in Section 5 is retained as a separate test. The finer result uses [independent 220-bit values](logs/finite.log) at the same five spins. [The rational calculation](checks/local.py) uses a relative parameter disk of radius 0.08 and a correction ball of radius 0.06. The absolute series majorant gives an image norm below 0.04734 and Lipschitz bound below 0.800. On the disk of radius 22 this yields \(|M|<26,\ |R^2|<890,\ |C|<150\).

Set \(q=0.0005/22\). In each row of the inverse Vandermonde matrix apply the row once to the vector of fifth powers before taking its absolute value. Bound the terms of order six and higher by a geometric series. The second derivative tail is at most \(3000q^5/(1-2q)\). For \(k\le C_{tt}\le K\) and \(0<l\le C_t(0)\le h<k\), the critical point lies between \(-h/k\) and \(-l/K\). The drop from the center is bounded below by \(l^2/(2K)\) and above by \(h^2/(2k)\). [Results](logs/local.log) give

\[
286.5196936426<j_{\rm loc}<286.5196936578,\qquad
0.83892774527081091656835<C(j_{\rm loc})<0.83892774527081091656838.
\]

This is an isolated local minimum. Global identification and global uniqueness remain open.
