# What the intervals enclose

All radii in Arb are outward error bounds for the stated mathematical inputs. The tested implementation uses FLINT 3.6.0 on Darwin arm64 and 3.0.1 on Linux x86-64. The hosts rerun common code. This principally checks portability. The different algorithms below test the model and implementation in other ways.

## Angular spectrum

Use positive spin weight \(h\) for the angular equation. With \(c=a\omega\), its self-adjoint Jacobi-basis operator is
\[
 H=\operatorname{diag}(j(j+1)-h(h+1))+2hcX-c^2X^2 .
\]
Here \(X\) is multiplication by \(x\), \(j\) starts at \(\max(h,|m|)\), its diagonal is \(-mh/[j(j+1)]\) (zero at \(j=0\)) and its link to \(J=j+1\) is \(\sqrt{(J^2-m^2)(J^2-h^2)/(4J^2-1)}/J\). Squaring before projecting retains the last diagonal term. The eigenvalue \(E\) has index \(\ell-j_{\min}\), counted from zero.

[point.cpp](src/point.cpp) brackets the eigenvalue using the inertia of a 28-dimensional compression. Put \(V=2hc+c^2\). At trial shift \(t\) the omitted block exceeds \(g=j_{28}(j_{28}+1)-h(h+1)-V-t>0\). Its Schur complement subtracts a positive matrix bounded by \(V^2/g\) on just the last two sites. The penalized lower and unpenalized upper inertia counts certify the infinite-operator bracket. Bisection only proposes its center. The endpoint counts are tested again.

For the direct quadrature [band.cpp](src/band.cpp), additional inertia checks at distance 1/2 isolate one eigenvalue. The normalized finite vector through \(j\le16\) is a witness. Apply the full operator including the two omitted links. If the upper residual including shift uncertainty is \(r\), a choice of phase gives \(\|u-v\|_2\le4r\) by spectral separation. For \(W=1+j(j+1)\), \(\|W(u-v)\|_2\le r+(1+h(h+1)+|E|+V)4r\). The normalized fixed-\(m\) harmonics are bounded by \(\sqrt{j+1/2}\) by the addition theorem. Cauchy–Schwarz gives a pointwise bound with prefactor 3, since \(\sum(j+1/2)/W^2<9\). An elementary bound handles the first term separately and uses \(1.5/j^3\) for \(j\ge1\). A pointwise vector error \(e\) changes the squared density by at most \(e(2\|v\|_\infty+e)\).

The squared witness density is a polynomial of degree at most 32 after parity averaging. All even moments through degree 32 are computed as \(\langle v,P_n(X)v\rangle\). Matrix paths of length at most 32 returning to the support can travel at most 16 sites past it. No interpolation in angle is needed. The numerical scan uses an analogous recurrence on a finite matrix without the residual bound.

## Radial equation and orientation

Put \(\Delta=(r-p)(r-1+s)\), \(K=\omega(r^2+a^2)-am\), \(\Phi'=K/\Delta\). For radial spin weight \(b\) substitute \(R_b=\Delta^{-b}e^{-i\Phi}y_b\) in the Teukolsky equation. This yields
\[
 \Delta y_b''+[(1-b)\Delta'-2iK]y_b'
 +[(4b-2)i\omega r-\lambda_b-2b]y_b=0,
 \quad \lambda_h=E+c^2-2mc,\quad \lambda_{-h}=\lambda_h+2h .
\]
The independent integration uses \(b=-h\), \(y_b(p)=1\), and the scaled coordinate \(u=\omega(r-p)\). The integrated note and the angular note use the opposite spin. Define \(k=2p\omega-am\), \(z=k/\omega\), \(d=s/\omega\). For incident radial coefficient \(C\), the signed transmission is \(F/|C|^2\), using the standard Teukolsky flux normalization.

| \(h\) | \(F\) for \(-h\) |
|---:|---|
| 0 | \(z\) |
| 1/2 | \(z^2+d^2/4\) |
| 1 | \(z(z^2+d^2)\) |
| 2 | \(z(z^2+d^2)(z^2+4d^2)\) |

The factors follow by applying \((\partial_r-iK/\Delta)^{2h}\) to the ingoing negative-spin solution. Its horizon coefficient acquires \(\prod_{j=0}^{2h-1}[(h-j)2s-2ik]\), while the incident coefficient acquires \((-2i\omega)^{2h}\). Multiply the positive-spin flux factors \(z,1,1/z,1/[z(z^2+d^2)]\) by the squared modulus of the ratio. This also fixes the powers of two. The physical flux convention and spin identities are inputs to the numerical certificate.

### Regular steps and infinity

The analytic branch at the horizon starts with its regular recurrence. At ordinary centers transport two basis columns independently. For a scaled series \(\sum v_j t^j\) from the current center to \(t=1\), the polynomial ODE gives three preceding coefficients, two at the horizon. For all subsequent indices the code checks absolute recurrence bounds \(A_1/\rho+A_2/\rho^2+A_3/\rho^3<1\), \(\rho=7/8\). For example the ordinary bounds use \(L=N-1\), step \(h_0\), and scaled coefficients \(D,P,Q\) of the second, first and zeroth derivatives.
\[
 A_1=h_0(D'+|P|/L)/D,\quad
 A_2=h_0^2(1+|P'|/L+|Q|/L^2)/D,\quad
 A_3=h_0^3(2/L+|Q'|/L^2)/D.
\]
The regular denominator uses \(D'(0)-|P(0)|/L>0\). Induction bounds the remaining value and derivative by the geometric series and its derivative. The code keeps 146 orders and checks all denominators. Floating point chooses step sizes, which then enter as exact dyadics.

For exterior matching set \(U=\omega r\), \(U_0\in(39,41)\), and factor the **positive** spin incoming solution as \(y_h=r^{2h-1}Z(U)\). Write its transformed ODE as \(D Z''+P_Z Z'+Q_Z Z=0\). Here \(D=U^2-2\omega U+c^2\), \(P_Z/D=2(2h-1)/U+(1-h)D'/D-2i\omega K/D\). The functions named A, B and C in the source are the three remaining coefficients at inverse powers \(j,j+1,j+2\) from a monomial of order \(j\). A polynomial through order \(n=38\) cancels the equations through \(n-1\). The sum of the three uncancelled magnitudes at \(U_0\) bounds the residual by \(R(U_0/U)^n\). Likewise \(Q_*\) is the absolute sum from the constant monomial. These are residual bounds, independent of convergence of the formal infinity series.

For all retained nodes \(0<\omega<3\), hence \(D\ge0.84U^2\), \(\Re(P_Z/D)\le9/U\). The individual point runs use 0.94 for \(\omega<1\). Solve for the error derivative with its integrating factor from infinity. The kernel from \(U\) to \(v\ge U\) has modulus at most \((v/U)^9\). In the norm \(\sup (U/U_0)^n|e(U)|\), integration twice gives
\[
 \|e\|\le\frac{R+Q_*\|e\|}{d_0 n(n+1-9)}.
\]
The denominator after subtracting \(Q_*\) is checked positive. Contraction constructs the incoming branch with the prescribed asymptotics. Write \(E_* = R/[d_0 n(n+1-9)-Q_*]\). The first integration gives \(|e'(U_0)|\le (R+Q_*E_*)/[d_0(n+1-9)U_0]=nE_*/U_0\). This uses the computed majorant for the value error. For \(o=\overline{y_h}\), the opposite outgoing column is \(\Delta^{-h}e^{2i\Phi}o\). Its Wronskian with the integrated negative-spin column gives
\[
 C=\frac{y_{-h}[\Delta o'+(2iK-h\Delta')o]-\Delta y_{-h}'o}{2i\omega}.
\]
This is the normalization used for the tabulated points.

### Independent checks and discrete sum

[leaver.py](src/leaver.py) uses a continued fraction for the angular series about \(x=-1\) after stripping \(e^{cx}(1+x)^{|m-h|/2}(1-x)^{|m+h|/2}\). A two-sided recurrence matches at the target index. Its starting eigenvalue is the ball midpoint. The positive-spin horizon series uses \(z=(r-r_+)/(r-r_-)\) with negative-spin matching at \(U=30,39\). The recurrence uses midpoints and has no infinite-tail proof. Its [24 comparisons](evidence/leaver.txt) are checks. The direct calculation uses the other spin and the bounded infinity residual above.

[The band jobs](evidence/bands.txt) and [endpoint jobs](evidence/endpoints.txt) specify name, exact decimal spin, field bitmask in scalar/Weyl/photon/graviton order, integer cutoff and nodes per panel. A half-integer tower ends at cutoff + 1/2. All allowed \(m\) are retained. Split at synchronism, integrate in \(X\) over the positive side through 34 and the whole negative side. Panel endpoints include 2, 5, 9, 14, 20, 27, 34 and the additional breaks in [band_tail.in](src/band_tail.in). Each panel uses eight Arb Legendre nodes and weights. The code includes spheroidal witness density error, infinity remainder and radial series tails at each node. A row is an interval for a **finite sum**. The tabulated number of nodes is for all fields sharing the job. The columns give \(\int\sigma_A dx\), pole and equator displacements, a uniform range and the angular-witness contribution to the error. The last two columns can be conservative.

### One infinite frequency tail

On the ordinary side \(0\le S(n)-S(v)\le S(n)\le (X+1)e^{-X}/(1-e^{-X})\). For the exact angular function another weighted Cauchy–Schwarz bound gives
\[
 |S_{\ell m}|^2\le [64+\ell(\ell+1)+2V]^2/64.
\]
Indeed \(\|(64+j(j+1))u\|\le64+\ell(\ell+1)+2V\) by the eigen-equation and min-max. The sum of \((j+1/2)/(64+j(j+1))^2\) is at most \(1/64\). To see this compare each term to the integral of \(z/(64+z(z+1))^2\) over \([j,j+1]\). The endpoint denominator before squaring increases by a factor at most \(4/3\). The full integral is at most \(1/128\).

Bound \(c\) by \(a(\ell\Omega+TX)\), put \(X=34+t\), and integrate the resulting degree-five polynomial against \(e^{-t}\) by factorials. [transfer.cpp](src/transfer.cpp) includes every retained tower in the selected mixture. This bounds only the positive-frequency **thermal wing** for retained multiplets. The remaining quadrature error, in particular near synchronism, and the sum over omitted multiplets have no verified bound.

## Infinite angular solve for specified input

[response.cpp](src/response.cpp) takes even moments \(\mu_j=\int P_{2j}\sigma\,dx\) through degree 32. The RHS coefficient is \(-(4j+1)\mu_j/\pi\). In this basis multiplication by \(x^2\) is tridiagonal. Solve through degree 48. The sole unprojected residual has degree 50 and norm at most its coefficient magnitude \(r\). The sup error is at most \(r/q_{\min}\). To bound its derivative set \(t=x^2\). Differentiating gives the operator
\[
 -4t(1-t)\partial_t^2+(14t-6)\partial_t+6+q.
\]
At the endpoints the drift has the required sign at an extremum. Markov's inequality for degree 25 on the unit interval gives an error derivative bound \((2\cdot25^2r+q_t r/q_{\min})/(6+q_{\min})\). The same inequality bounds each term past degree six in \(x\). Quadratic Bernstein ranges handle the low-order derivative and both endpoint divided differences.

The input [sources.txt](evidence/sources.txt) is fixed decimal data from the independent floating computation. Each of the 12 transition tables has nine points 0.0006 apart. On a segment use the nearest four points including its endpoints, with one-sided stencils at the ends. For each entire segment enclose \(y\) and \(L^{-1}f_a\) and widen the latter by \(\|q_a\|_\infty\|y\|_\infty/q_{\min}\). Strict positivity proves increasing displacement in the oriented variable. Adjacent cubics agree at their shared knot. The slope test is one-sided there. HE uses \(-y_H\), QA uses \(D\). The code separately checks monotonicity of the area source. At each endpoint root a strict secant sign excludes an earlier interior contact or a later interior exit. This argument allows nonmonotone angular profiles away from the contact. It proves an ordering in the stated interpolation interval only. The CSV instead fits cubic splines to sampled pole and equator displacements and the integrated source. Only the local moment interpolant is enclosed here.

[An example run](evidence/darwin.response.512) lists the pole root, pole secant range, area root, equator root, equator secant range and spin-slope range. D and Q rows give pole, equator, uniform range, angular residual error and derivative range. Bracketed integers with suffix e-12 have both endpoints scaled by \(10^{-12}\). The independent scan [moments.txt](evidence/moments.txt) starts each row with run, spin, twice the field spin, multipole, cutoff and node count, followed by energy, torque, emitted entropy, both contributions to the area source, relative entropy current and two sets of 17 moments for A and T.
