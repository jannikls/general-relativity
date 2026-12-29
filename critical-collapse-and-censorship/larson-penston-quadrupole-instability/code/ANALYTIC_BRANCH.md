# The quadrupole root and its continuation

**Theorem 2.** On the shooting family in [Theorem 1](VISIBILITY_CERT.md) the polar degree-two determinant has exactly one zero, with multiplicity one, in each of the moving disks specified below. The zero is real. These zeros define a single strictly increasing branch on \(0\le q=\kappa\le0.0106\), real analytic at every positive pressure, with a continuous first derivative up to the Newtonian endpoint. The bounds give \(s'\ge23191/6675>3.4743071161\), including the right derivative at zero. At zero use the isothermal limit with no applied tide. There
\[
 |s(0)-0.35215633033616426953531|<10^{-14}.
\]
The count is local in frequency, per spherical harmonic. It does not exclude other spectral zeros elsewhere. Analytic extension in pressure across zero remains open.

## Reading the curve

[The machine-readable table](curve.tsv) has 98 closed panels with adjoining endpoints. In units \(x=10^9 q\), a row gives a centre \(m\), ordinate \(S\), slope \(H\), counting radius \(R\) and error \(E\). Read the columns ending in `e-9` as integers or decimals in nanounits. Then
\[
  s_{\rm num}(q)=10^{-9}[S+H(x-m)],\quad
  |s-s_{\rm num}|<10^{-9}E\le 0.0000081 .
\]
There is one zero in the larger disk of radius \(10^{-9}R<10^{-4}\). Either adjacent row applies at a knot. The last two columns enclose the derivative, rounded out. The polynomial centres are predictors only. `grid.py` uses the earlier sample file to choose them. The proof tests the actual determinant.

| Pressure | Certified interval, rounded out |
|---|---|
| 0 | (0.35215633033615, 0.35215633033618) |
| 0.000140 | (0.35298062, 0.35298964) |
| \(q_{\rm NS}\) | (0.409469, 0.409481) |
| 0.010600 | (0.410053, 0.410063) |

## The matching functional

Use the frame, linearized equations, constraints and isothermal inverse of the accompanying article, Sections II, V–VIII. Write \(z=y^2,\ \xi=qz,\ D=2zL\partial_z,\ u_i=(s+i)L-s\). The metric amplitudes are
\[
 (k,\chi,\psi)=(y/r)^s(qy^2K,q^2y^4C,q^{3/2}y^3P).
\]
In \(Y=(K,B,C,M,P)\) take \(B=(D+u_2)K,\ M=(D+u_4)C\). In `wave.hpp`, `matrix` forms \(xY_x=A(x)Y\) from the acoustic, wave and transport equations. Here \(x\) locally denotes a radial chart. The first and third rows implement these definitions. The second row uses the acoustic pivot \(1-z\), the fourth the wave pivot \(1-\xi\). The fifth has neither. The chart multiplier of \(D\) is \(1/[2(1-x)L]\) for \(z=x/[2(1-x)]\), and \(x/[(1-x^2)L]\) for \(z=z_b(1+x)/(1-x)\).

The centre data are \(K_0,C_0\) with \(B_0=2K_0,\ M_0=4C_0,\ \lambda_P P_0=2n_0K_0+4C_0\). The other centre indices in \(2z\partial_z\) are \(0,0,-5,-5\). At sound the residue is supported on the second row, with nonzero eigenvalue \(\lambda_s\) in the strip \(1<\Re\lambda_s<2\). Set that row applied to the data to zero and take the other four coordinates as free. For an analytic germ the degree \(j\ge1\) equation is
\[
 (jI-A_0)Y_j=\sum_{l=1}^j A_lY_{j-l}.
\]
The recursion is analytic in the parameters since the finitely many low pivots are tested and the inverse is \(O(1/j)\) thereafter.

The spectral code uses centre and sound chart radii \(1/4\) and 72 orders. It carries the centre columns from \(z=1/6\) via \(1/4\) to \(1/3\), and the sound columns from \(3/5\) via \(9/20\) to \(1/3\). All four inward sound columns use the same basis as the outward continuation. With columns \(U_1,U_2,S_-\), solve
\[
 [-U_2,S_-](C_0,\beta)^T=U_1 .
\]
The midpoint preconditioner is a fixed numerical matrix. Verified pivots for the preconditioned system imply invertibility of both factors. A second solve encloses the residual after dropping the first solution's errors. This verifies \(K_0=1\) as a normalization throughout the parameter bidisk. Continue the matched datum via \(5/3,9/4,3\) and successive radius ratios at most \(3/2\). Short ordinary transfer matrices are multiplied in a balanced tree. Initial and ordinary patches use the series orders in `carry` and `propagate`. Each boundary equation below is the Schur complement of the full matching determinant, up to a nonvanishing analytic factor.

## Positive pressure from 0.000140 through 0.0106

For each `grid.txt` record the columns are background index, pressure endpoints, midpoint, complex pressure radius \(h\), predicted ordinate, slope in millionths, spectral radius, and terminal \(z_e\). Set \(q=10^{-9}(m+hU)\), \(s=s_{\rm num}(q)+10^{-9}R v\), \(|U|,|v|\le1\). These disks avoid \(q=0\). The pressure disk lies inside its shooting disk. All terminal radii are below the cone on the real slice.

**A dual Frobenius chart.** Continue the ordinary background from \(z_e\) to \(1/q\) with \(x\) going from zero to \(b=(1-qz_e)/(1+qz_e)\). Restart with \(z_b=1/q\), from \(x=0\) to \(-b\). The wave multiplier is now exactly \(-1/[2(1+x)L]\). The residue is \(A_0=e_M\ell^T,\ r_c=\ell_M\), and `cone` checks \(\Re r_c<0\) throughout. At the cone the four analytic germs span \(\ker\ell^T\). To transport the annihilator, solve
\[
 x p'=(r_c I-A^T)p,\qquad p(0)=\ell .
\]
The indices are zero and \(r_c\) four times. First divide the \(M\) component of the order-\(j\) right hand side by \(j\), then solve the other four with pivot \(j-r_c\). Both cone charts have 76 orders. The pairing satisfies \(x(p^TY)'=r_c p^TY\), so every analytic vector is killed, and ordinary invertibility keeps \(p\ne0\). This verifies the entire plane with a single dual series. Let \(f=p(-b)^TY(z_e)\).

**Counting and differentiating.** The bivariate model encloses \(f=\sum f_{ij}v^i U^j+\mathcal E,\ |\mathcal E|\le e\). At both \(b_0=1\) and \(b_0=E/R\), `spectrum.cpp` checks
\[
 b_0|f_{10}|>e+\sum_{(i,j)\ne(1,0)} |f_{ij}|\,b_0^{\min(1,i)}+10^{-10}.
\]
Rouché gives winding one and a simple root for every complex \(U\). Local analytic roots glue by uniqueness. For real \(U\), conjugation forces reality. On the real panel Cauchy's estimate on the pressure disk gives
\[
 |s'-H|\le E/[h-\max(m-x_-,x_+-m)].
\]
The pressure and frequency units cancel. The 84 checks appear in `spectrum.release`. Cauchy's estimate here uses the actual enclosed root over a complex pressure disk. Differencing adjacent fitted points would give no such conclusion.

## The long exterior for \(0\le q\le0.000140\)

All 14 panels use \(z_e=4096,\ s_{\rm num}=0.352156330+5.92q,\ R=90000\). For the finite part take \(10^9 q=m+10000 U\) with \(m\) the panel midpoint. Real coverage uses \(|U|\le1/2\). We next give a dual version of the complex cone estimate with sensitivity bounds. It includes every \(0\le\xi\le1\).

Write \(u=1/z,\ t=1-\xi,\ \theta=64\sqrt u\). Use \(J=M+C,\ X=(K,B+0.353K,C,P)\). Let \(\mathcal R\) be the matrix of \(t(D+u_4)\) in \((X,J)\) order, equivalently `generator` in `core.hpp` followed by the shear `gen` in `far.hpp`. Code keeps \(J\) at zero-based index 3. In particular the first coefficient of its \(J\) row simplifies to
\[
 -4qNn-4h+12hH+4(m-a)[a+s(1-a)-0.353+n].
\]
Here \(h,H,m\) denote background functions. Set \(d\lambda/d\tau=t\) for \(\lambda=\log y\), starting with \(\tau=0\) at entry. Drop the common scalar shift and put
\[
 \mathcal B=\mathcal R/L=\begin{pmatrix}A&b\\ c&d_J\end{pmatrix},
 \qquad
 \dot\beta=\beta(d_J+\beta b)-c-\beta A .
\]
A dot in this section means \(d/d\tau\). The row \((\beta,1)\) transports a boundary plane backwards. Its pairing with the shifted state satisfies the scalar equation with rate \(d_J+\beta b\).

**Geometry.** The entry bounds are \(-.052<a<-.046,\ 7.1<d<10.3\). The exterior bootstrap gives \(7<d<12,\ 0<-m<10.4u,\ L>.81,\ 0<N<2\): on the provisional box use \(m=u(2F-gd/(1-a))/(1-u)\), \(D\log d<13u\) and integrate to gain a factor at most \(\exp(13/(2\cdot.81\cdot4096))\). Since \(D(ya)=y(m-qa^2N)<0\), its decrease is at most \(11/(.81\cdot64)\). Thus \(-.056\theta<a<-.046\theta\) by continuation. Also \(\dot\theta=-t\theta,\ \dot\xi=2\xi t,\ \dot u=-2ut\). The cone or Newtonian infinity corresponds to \(\tau\to\infty\).

**Invariant complex row.** Start at any terminal time \(T\) with \(\beta(T)=0\). For \(0.351\le\Re s\le0.354,\ |\Im s|\le0.002\) use the four widths
\[
 h=(.003+.020\theta^2,\ .004+.076\theta,\ .133,\ .003+.085\theta).
\]
Set \(g_0=\Re d_J-\sum h_l|b_l|\). Each of the following expressions is strictly negative:
\[
 (\Re A_{ii}-g_0)h_i+|c_i|+\sum_{l\ne i}h_l|A_{li}|-t\theta h_i'(\theta).
\]
`far.hpp` tests after multiplication by \(L\) using Acb rectangles on \(32\times64\) closed slices of \((\theta,\xi)\). On an active face the forward derivative of \(|\beta_i|-h_i\) is strictly positive, proving backward invariance.

**Derivative control.** Work now with real \(s\) and scale pressure variations by \(4096e^{2\tau}\). At entry `small.cpp` bounds \(|a_q|<130,\ |d_q|<490\). The scaled bounds for \((a,d,u,\xi)\) are \((.032,.120,.00026,1)\). The last follows from the logistic equation and \(\xi_q(0)=4096\). For \(a\), write \(\dot a=-ta+t(m-qa^2N)/L\), keeping the negative diagonal. The three forward face bounds are the first three inequalities of `small.release`. They subtract respectively \((2+t).032,\ 2(.120),\ (2+2t).00026\). The remaining differentiated terms are evaluated by `Jet` with independent symmetric variations of the stated sizes.

For the scaled pressure derivative of \(\beta\) and its unscaled frequency derivative use respectively
\[
 p=(.880+1.5\theta,\ 1.080+2.9\theta,\ 2.3+2.7\theta,\ .440+1.3\theta),\qquad
 r=(.5,.5,.9,.5).
\]
For \(w=p,r\) take \(\eta=2,0\) respectively and let \(\delta\) denote the corresponding scaled derivative of coefficients. The verified upper face tests are
\[
 \begin{split}
 &(A_{ii}-g_0+\eta)w_i+|\delta c_i|+\sum_{l\ne i}w_l|A_{li}|
   +\sum_l h_l|\delta A_{li}|\\
 &\quad +h_i\left(|\delta d_J|+\sum_l(w_l|b_l|+h_l|\delta b_l|)\right)
       -t\theta w_i'<0 .
 \end{split}
\]
For real tests \(g_0\) uses the real coefficient intervals. These are inequalities 7–14, following the four complex tests 3–6. They follow by differentiating the displayed Riccati equation. In particular the \(+2\) compensates for possible growth of the pressure variation on the unbounded interval.

**Passage to the infinite terminal time.** Two real rows in the box satisfy the homogeneous difference equation obtained by using one row in \(d_J+\beta b\) and the other in the remaining rank-one term. The pressure face inequality with coefficient forcing removed bounds its backward propagator from \(v\) to \(\tau\) by \(C e^{-(2+\epsilon)(v-\tau)}\) in the \(p\)-weighted norm. Indeed the strict excess divided by the positive widths has a positive minimum on the finite covering, and the term \(t\theta p'\) accounts for variation of the norm. This gives uniform convergence on compact times, including \(q=0\). For derivatives, variation of constants has a source bounded by \(C e^{2v}\). The same homogeneous bound gives a uniformly integrable majorant at entry. On every bounded time interval coefficients and terminal rows converge uniformly. Passing to the limit gives continuous first derivatives also from the right at zero. Bounded holomorphic rows converge locally uniformly in complex \(s\) by normal families and uniqueness on the real segment.

For \(q>0\), the limiting pairing annihilates the four cone-analytic solutions. In the unshifted equation its real growth rate tends to a strictly positive lower bound since \(b\to0\), \(t\to0\) and the limiting \(J\) diagonal is \(-2r_c>0\) for real \(s\) (use real parts for complex \(s\)). A bounded state must have zero pairing. For \(q=0\) the unshifted \(J\) row is \(O(1/y)\), and the limiting constant system has a simple stationary direction and complementary rates \(-5,-2-s,-3-s,-3-s\). The integrable perturbation and stable convolution give \(J_\infty\) and convergence to the stationary vector times \(J_\infty\), as in Section VIII of the article. Its \(K\) component per unit \(J\) is \(6/[5(s+2)(s+3)]\), so zero tide means \(J_\infty=0\). The terminal functional at finite \(T\) is \(J(T)\) pulled back and normalized by its \(J\) coefficient. That coefficient stays bounded away from zero in the limit: for initial \(J=1,X=0\) its output is the exponential of the integrated unshifted pairing rate, whose tail is integrable since \(\beta\to0\) exponentially at \(q=0\). To see the last fact, compare the real row to zero with forcing \(c=O(1/y)\) using the preceding propagator. Holomorphic continuation gives the plane on the complex strip: the identity of the two rows up to a scalar extends from real \(s\), and the limiting tide functional cannot vanish identically on the state space at any fixed \(s\), by starting stationary data sufficiently far out. This also follows for the past cone by continuing its analytic basis.

**Finite tests.** Set \(f=J+\beta X\) at entry. The bound \(\sum h_i|X_i|\) controls the difference from \(J\). `small.cpp` subtracts \(J_{10}v\), bounds the remaining polynomial by absolute values at \(|U|=.500001\), and adds the error disks and the four weighted norms. The gap exceeds \(10^{-9}\) on both the full and reduced circles. The real slope calculation is on the reduced disk. For a model error \(e\), its \(U,v\) derivatives cost \(e/(1-|U|),e/(1-|v|)\) by Cauchy. The code subtracts the errors and \(\sum(h_i|X_{i,s}|+r_i|X_i|)\) from the leading frequency derivative. It bounds the derivative in direction \(\partial_q+5.92\partial_s\) by the corresponding absolute norms with row variation \(4096p_i+6r_i\). The last two integers on each small-panel line give a lower bound for \(10^4 f_s\) and an upper bound for \(10^4|f_q+5.92 f_s|\). The implicit derivative differs from 5.92 by at most their ratio.

`anchor.cpp` repeats the Newtonian computation with 352-bit balls at the two claimed endpoints. At \(z=55\,000\,000\,000\), the four widths are bounded by \((.004,.005,.133,.004)\). Opposite strict signs of the pairing put the unique zero in the quoted bracket.

## Arithmetic and error control

* The spherical code uses 320-bit Arb balls, degree 12 in pressure and 126 inner orders for the family. It uses the power series tape. A real interval in the last coefficient represents a complex disk about its midpoint on the unit circle. Lower-degree retained coefficients are real balls. Products in the last retained degree involve the last disks linearly with real multipliers. Discarded coefficients are charged in modulus. Division cancels the compatible low coefficients and bounds the remaining residual by a denominator gap. The square root uses a trial polynomial \(a\) and the identity \(\sqrt x-a=(x-a^2)/(\sqrt x+a)\), bounding the real part of the denominator below. The precision-only Newton predictors are rechecked with truncation errors enabled. Uniform errors may be inserted at the highest degree on the boundary. The **whole residual** is then bounded inside by the maximum principle, without assuming that those errors vanish at the disk centre. Nonvanishing divisors follow inductively from the range disks excluding zero and the argument principle.
* The faster spectral arithmetic uses real polynomial coefficients of degrees 9 in pressure and 5 in frequency, plus one absolute complex error per scalar on the closed bidisk. `wave.hpp` charges the discarded convolution by absolute sums and products of existing errors by the triangle inequality. Every trial quotient \(t\) is bounded by \(\|a-bt\|/(|b_{00}|-\|b-b_{00}\|)\). The square root similarly uses its residual and a positive real-part bound. No numerical root finder supplies a proof.
* This path requires Linux x86 extended precision with 64 significand bits, round to nearest, no contraction or reassociation. Unit roundoff is \(2^{-64}\). Addition and integer division use \(10^{-19}\) times output norm. Each retained convolution coefficient sums at most 60 rounded products, so \(61u/(1-61u)<4\cdot10^{-18}\) for unit roundoff \(u\). The rounding charge uses the product of the two input polynomial norms. Nonnegative majorants use the factor \(1+10^{-12}\) and floor \(10^{-300}\), allowing more than \(10^6\) elementary roundings between inflations. The largest uninflated sums in the tape and matrix bounds have fewer than \(10^4\) terms. The floor dominates underflow in this format. Divisor gaps are discounted or tested after subtracting inflated errors. The floating calculations use strict margins, including guard digits when decimal bounds are exported.
* For every radial patch, take the sum of coefficient norms through order \(N-1\). For a product of series with polynomial parts \(a,b\) and tail radii \(e_a,e_b\), charge the convolution of degree at least \(N\) plus \((\|a\|+e_a)e_b+e_a\|b\|\). For a quotient charge the corresponding residual tail divided by the constant gap less the positive-order norm and tail of the divisor. At sound the shifted series \(G/x\) uses exact sonic compatibility and charges the first missing term as well. The nonlinear tail map divides coefficients of degree \(j\ge N\) by \(j\). `enclose` checks strict inclusion of its component balls using \(1/N\). This suffices by compactness of the diagonal integration operator on summable tails and the Schauder fixed point theorem. The triangular recurrences fix every coefficient uniquely. For linear systems `flow` tests \(N e_i>\mathrm{loss}_i+\sum_j\|A_{ij}\|e_j\), including the matrix tails. The same inequalities imply contraction on a weighted space. All these estimates are uniform on the parameter sets. Local analyticity follows from the regular singular recursion, or for ordinary charts the analytic ODE theorem.

## Joins and the singular endpoint

At every common knot the entire smaller certified root enclosure of one test is inside the other's counting disk in at least one direction. `proof.py` checks actual centre differences with rational arithmetic, including the switch at \(0.000140\). Uniqueness identifies the roots. At fixed positive pressure the background, finite transport, moving cone chart and its annihilator are locally holomorphic in pressure and frequency. The simple-root theorem gives real analyticity also through all positive knots.

At zero the location \(z=1/q\) is singular. The uniform estimates above absorb **one** derivative of the long exterior. Higher differentiated sources can grow as \(e^{2k\tau}\). The proved decay need not absorb them. A winding in frequency and a continuous derivative in pressure do not supply a complex pressure neighborhood of zero. No analyticity at that endpoint is asserted.
