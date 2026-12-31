# Magnetic response and continuous enclosure

## Axial equations

Use \(s=r_S,\ b=r_B,\ L=\ell(\ell+1)\), \(f=1-s/r,\ g=1-b/r\). With \(S_\phi=-(1-c^2)P'_\ell(c)\), use \(h_{t\phi}=-fw S_\phi,\ \delta A_t=vP_\ell(c)/(4kP)\). [tensor.py](tensor.py) varies the full 5D equations. On inserting
\[
 (f^2g w')'=(Lf w+v)/r^2,\qquad
 (r^2g v')'=Lv/f+3Lsb\,w/r^2
\]
all other equations vanish too, for symbolic \(L\). The \(y\) sector follows by exchange and the corresponding charge sign, also tested. The leading second derivative coefficients are nonzero outside the endpoint. With \(A_t=vY/(4kP)\), the two radial equations also follow by varying the quadratic radial functional with integrand
\[
 3Lsb\,[f^2g(w')^2+Lf w^2/r^2+2wv/r^2]+r^2g(v')^2+Lv^2/f .
\]
Here \(w\) is the time shift in the metric, with the indicated axial harmonic. A time-independent scalar gauge generator produces an angular gradient and cannot change its axial coefficient.

At the star, regularity means analytic fields with zero endpoint fluxes. At the string take regular \(w,\ v/(r-s)\) at the nonextremal horizon. In each case two free leading data give regular expansions. There is no source-free decaying regular solution. Multiply the first equation by \(3Lsb\,w\), the second by \(v\), and integrate by parts. The boundary terms vanish for such a solution. The kinetic weights are positive and the symmetric potential matrix has positive first diagonal and determinant \(3Lsb(L^2/r^2-3Lsb/r^4)>0\). Thus the regular data span the applied sources.

## Infinity obstruction

Let \(z=1/r\), \(\mathcal D=z\partial_z\), \(p=f^2 g\mathcal D w,\ u=v/z,\ q=g\partial_zv\). Then
\[
 \mathcal D(w,p,u,q)=(p/(f^2g), Lfw+zu-p,q/g-u,Lu/f+3Lsbzw).
\]
Use \(z^{-\ell-1}\sum_n z^n(y_n+\tilde y_n\log(r/\mu))\). The two indicial blocks at \(e=n-\ell-1\) have determinant \(n(n-2\ell-1)\). For source \((A,B)\), \(y_0=(A,-(\ell+1)A,B,-\ell B)\). At \(n=2\ell+1\), let \(a,b_1,c,d\) be the four lower-order convolution terms from the right side. Compatibility forces
\[
 \tilde w_n=-[(\ell+1)a+b_1]/(2\ell+1),\qquad
 \tilde u_n=-[\ell c+d]/(2\ell+1).
\]
The minus signs use \(\mathcal D\log r=-1\). The columns correspond to \(w\sim r^{\ell+1},v\sim r^\ell\), respectively. [running.py](running.py) performs this calculation. [Resonance.lean](Resonance.lean) checks both columns through resonance at degrees 2 and 3 by a second, two-step recurrence with \(V=v/(r-s)\). The resulting terms multiply \(r^{-\ell}\log(r/\mu)\) and \(r^{-\ell-1}\log(r/\mu)\) in \(w,v\).

\[
 \beta_2=\begin{pmatrix}
 -3b^3s^2/20&-b^2s(2b+3s)/60\\
 -3b^3s^2(2b+3s)/10&-b^2s(4b^2+24bs+9s^2)/30
 \end{pmatrix},\qquad
 \det\beta_2=3b^6s^4/50.
\]
At degree 3, set \(U=18b^2+63bs+32s^2,\ V_3=(3b+4s)(6b^2+47bs+12s^2)\),
\(W=18b^4+327b^3s+944b^2s^2+624bs^3+72s^4\). Then
\[
 \beta_3=\begin{pmatrix}-2b^3s^2U/525&-b^2sV_3/3150\\
 -2b^3s^2V_3/175&-b^2sW/1050\end{pmatrix},\quad
 \det\beta_3=8b^6s^4(3b^2+4bs+5s^2)^2/18375.
\]
For degrees 2 through 5, \(\operatorname{diag}(3Lsb,1)\beta\) is symmetric negative definite by the signs of its principal minors. See the [complete matrices](logs/running.log). Only infinity data entered. Consequently the same polynomials hold on either side of \(b=s\), irrespective of different interior finite parts.

## Rigorous finite part

Take \(b=\mu=1\), so \(s\) here means the ratio. At \(n=5\) set the source solution's two ordinary \(w,u\) coefficients to zero. Give the two pure response columns the unit basis there. The matched solution is source plus \(K_{ww}\) times the first response plus \(K_{vw}\) times the second. Here \(\mu\) is a length in the logarithm. A convention using an inverse length reverses the derivative sign. Restoring dimensions, the [six runs](logs/verify_records.log) and the analytic estimates below give
\[
 0.17 < K_{ww}(b)/(b^5(s/b)^2)<0.28,\qquad 0.01\le s/b\le0.90 .
\]
This sign depends on the subtraction. \(K_{ww}(\mu')=K_{ww}(\mu)+\beta_{ww}\log(\mu'/\mu)\).

Let \(\mu_*\) be the length at which the subtracted entry vanishes, so \(\log(\mu_*/b)=-K_{ww}(b)/\beta_{ww}\). All table entries refer to the quadrupole.

| Ratio | \(K_{ww}/b^5\), rounded | \(\log(\mu_*/b)\), rounded |
|---:|---:|---:|
| .01 | .00001835479051 | 1.223653 |
| .30 | .01923748346 | 1.424999 |
| .50 | .05857966669 | 1.562124 |
| .80 | .16933280582 | 1.763883 |
| .90 | .22229681923 | 1.829603 |

### How the interval proof works

[balls.py](balls.py) uses the infinity system above and the cap coordinate \(t=(r-1)/(r-s)\). Set \(m=1-st,\ d=1-s,\ z=(1-t)/m,\ a=-zp/d^2,\ B=-q\). In order \(w,a,v,B\), the cap derivatives \(t\partial_t\) equal
\[
 (m^3 a/(1-t)^2,\ t[6w/m^3+v/(dm^2)],\
 B/m,\ t[6mv/(1-t)^2+18sdw/m^2]).
\]
Start with the two coordinate vectors in \(w,v\). Geometric filters implement the convolutions. Match all four flux variables at \(t=.55\). With cap columns \(C_1,C_2\), far responses \(R_1,R_2\), source \(S\), use determinants
\(Q=\det[C_1,C_2,-R_1,-R_2]\) and \(P=\det[C_1,C_2,S,-R_2]\), so \(K=P/Q\). At twelve point tests a second match uses \(t=.57\).

For each first-order power series, the coefficient equation above the truncation is \(n y_n=\sum_{j=0}^n M_j y_{n-j}\). At infinity include the log block, the shift by 3 and the off-diagonal identity from the logarithm. The code checks an absolute row sum bound \(\max_i\sum_{j,k}|(M_j)_{ik}|\rho^j<N\) by geometric series, including those four extra units at infinity. If a new weighted maximum beyond \(N\) exceeded \(C=\max_{n\le N}\rho^n\|y_n\|_1\), the recurrence would bound it by strictly less than itself. The tail per entry is therefore at most \(C q^{N+1}/(1-q)\) for \(q=|z|/\rho\) or \(t/\rho\). Flux matching avoids numerical differentiation.

[cover.py](cover.py) proves the real continuum result by interpolating **the two determinants separately**. For complex \(|s|\le S_0=.88\) or \(.95\), the majorant mode replaces subtractions by addition of majorants, uses \(|1-s|\ge1-S_0,\ |1-s|\le1+S_0\), bounds \(|z|\le(1-t)/(1-S_0t)\), and bounds \(|\log z|\) by \(-\log[(1-t)(1-S_0t)]\). The same tail test proves uniform convergence and analyticity. Each determinant is bounded by 24 times the product of column 1-norm bounds. No complex invertibility is assumed.

On a tile of half-width \(a\) with upper endpoint \(h\), a Cauchy disk of radius \(S_0-h\) bounds the \(n\)-th derivative divided by \(n!\) by \(M/(S_0-h)^n\). The monic Chebyshev root polynomial gives interpolation error at most \(2M[a/(2(S_0-h))]^n\). Arb encloses all root values, cosine coefficients and Clenshaw evaluations. On each dyadic subinterval the polynomial variation is bounded by its normalized half-width times \(\sum k^2|c_k|\), since \(|T'_k|\le k^2\). Both determinants must be strictly negative and their ratio divided by \(s^2\) must pass both strict bounds. The recursion checks full length on each of eleven abutting tiles. The last three use the larger complex disk. There is no finite-part assertion outside the cover.

