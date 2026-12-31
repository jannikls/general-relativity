# Enclosing a continuous scattering problem

[Field reduction](FIELDS.md) gives the physical channels. [Thermal calculation](RADIATION.md) converts their transmissions to rates. Here we prove the estimates for [wave.hpp](cpp/wave.hpp) and [flux.hpp](cpp/flux.hpp). All constants and recurrences used here are given below.

## Normalization and Jost conditions

Set \(R=2GM,\ w=R\omega,\ r=r_{\rm physical}/R,\ x=r+\log(r-1),\ z=1/r,\ y=1-z,\ D=\partial_x\). Each integer family uses \(L=l(l+1),\ c=1-s^2,\ V=yz^2(L+cz)\), \(l\ge s\). The spinor family uses \(l=j-1/2\ge0,\ K=l+1,\ W=Kz\sqrt y,\ V=W^2+DW\). Its coefficient pair for the *component* equation below is \(L=K^2,c=0\). The statistical weight per independent polarization is \(g_l=2l+1\) for the integers and \(2l+2\) for the spinor.

In the scalar second order equation \(D^2u=(V-w^2)u\), at the left and right ends let \(u_-,u_+\) be unit \(e^{-iwx},e^{iwx}\) waves respectively, also matching the first derivative. For example setting \(u_+=e^{iwx}h\) gives
\[
 h(x)=1+\int_x^\infty {e^{2iw(t-x)}-1\over 2iw}V(t)h(t)dt,\qquad
 Dh(x)=-\int_x^\infty e^{2iw(t-x)}V(t)h(t)dt .
\]
This follows by integrating the equation twice with the final conditions. Reflection gives the other end. For real \(w>0\), the integral operator iterated \(n\) times on bounded data costs at most \((\int|V|/w)^n/n!\) by ordering the integration variables. All potentials are integrable, so this gives existence and uniqueness. At the right, expand \(u_-=A\bar u_++B u_+\). The Wronskian \(\mathcal W=u_-Du_+-u_+Du_-=2iw A\) and current \({\rm Im}(\bar uDu)\) are constant, giving
\[
 |A|^2-|B|^2=1,\quad \Gamma=1/|A|^2=4w^2/|\mathcal W|^2.
\]
Expansion at the opposite end gives the same incident coefficient. Conservation of the sesquilinear current for each pair of solutions yields a unitary scattering matrix on the two incoming amplitudes. Both facts also hold for the spinor by its sum component and current identity.

## Real-axis enclosures

Let \(a=1\) for integers and \(1/2\) for spinors. For integers strip the plane waves, \(h_\mp=e^{\pm iwx}u_\mp\). For spinors strip the dominant component on each side, \(h_-=e^{iwx}G_-,h_+=e^{-iwx}F_+\), with the other stripped component \(Dh_\mp/W\). Eliminating that component subtracts \((D\log W)Dh\) from the stripped scalar operator and replaces \(V\) by \(W^2\). Since \(D\log W=z(3z/2-1)\), both problems become
\[
 y(1-y)^2 h_-''+[a(1-y)(1-3y)-2iw]h_-'
 -(L+c-cy)h_-=0,
\quad
 z^2(1-z) h_+''+[a(2z-3z^2)-2iw]h_+'-(L+cz)h_+=0
\]
where the differentiations are in \(y,z\) respectively. At \(r_m=4/3\), the integer Wronskian is
\(h_-Dh_+-h_+Dh_-+2iw h_-h_+\). For the spinor the scalar sum \(F+G\) has Wronskian
\(2iw[h_-h_+-(Dh_-)(Dh_+)/W^2]\) by substitution in the first order system.

Write \(B_n=(n-2)(n-3+3a)+c,\ A_n=(n-1)(n-2+2a)-L\). The stored functions **last** and **prev** return twice these factors. In either series set \(b_{-1}=0,b_0=1\).

* **Horizon.** Equate powers of \(y\) and include \(y_m^n=4^{-n}\) in each term. Then
\[
 4n(n-1+a-2iw)b_n=
 [2(n-1)(n-2+2a)+L+c]b_{n-1}-B_n b_{n-2}/4 .
\]
For \(n>m\ge80,\ L\le100\), the two coefficient moduli are at most \((2+101/81^2)/(4(1-1/162))\) and \(1/[16(1-1/162)]\). Weighted by \(3/2,(3/2)^2\) their sum is less than one. Thus \(|b_{m+j}|\le e(2/3)^j\) for \(j>0\), \(e=\max(|b_m|,|b_{m-1}|)\). This proves convergence through the match, with tails \(2e,(2m+6)e\) for value and \(y\partial_y\), respectively. Multiply the latter by \(9/16\) for \(D\). The regular series has the required unit limit and vanishing stripped derivative. In the spinor case \(Dh_-/W=O(\sqrt y)\).

* **Infinity.** Take \(z_0=w/C\) and include \(z_0^n\) in each term. Equating powers gives
\[
 2inC b_n=A_n b_{n-1}-z_0 B_n b_{n-2}.
\]
Only a finite polynomial \(H=\sum_{n=0}^m b_n(z/z_0)^n\) is used. In the displayed \(z\)-operator its residual is \(P=U(z/z_0)^m+V_1(z/z_0)^{m+1}\) with
\(U=A_{m+1}b_m-z_0 B_{m+1}b_{m-1},\ V_1=-z_0 B_{m+2}b_m\).
For an integer field the physical residual after stripping is \(yz^2P\), cancelling the Jacobian of \(dx\) in its absolute integral. Thus
\[
 I=z_0(|U|/(m+1)+|V_1|/(m+2)),\quad J=\int_{x_0}^\infty V\,dx=Lz_0+cz_0^2/2.
\]
The inhomogeneous Volterra series bounds value and stripped derivative errors by \(e_*/w,e_*\), \(e_*=I\exp(J/w)\). Each term has one residual at its outer end, ordered potential integrals and in the derivative one fewer factor of \(1/w\).

* **Spinor residual.** The approximate pair is \(e^{iwx}(H,DH/W)\) in order \(F,G\). Only the \(G\) equation has a defect \(e^{iwx}E\), \(E=z\sqrt y\,P/K\). The scalar sum has residual \(e^{iwx}(DE+WE)\), since the two \(iwE\) terms cancel. Put \(\Delta=z_0(|U|+|V_1|)/K\). Each real weight multiplying a coefficient of \(P\) in \(E\) increases from zero on \(0\le z\le z_0<1/2\). Consequently \(|E(z_0)|,\int |DE|dx\le\Delta\), and \(\int W|E|dx\le K\Delta/(m+1)\le\Delta\). The scalar argument applies with \(I=2\Delta,\ J\le(K^2+2K)z_0\) by integrating \(W^2+DW\) on this wing. The unstripped sum derivative error costs \(2e_*\). Recover the difference of components from the sum derivative by subtracting \(W\) times the sum and the defect, then dividing by \(iw\). The sum of both absolute component errors is at most
\[
 e_*/w+(2e_*+W e_*/w+\Delta)/w.
\]

* **Continuation.** At center \(z\) use \(v=z_{\rm new}/z-1,\ q=z/(1-z)\). In the equation \(p h_{vv}+b h_v+d h=0\),
\[
 p=(1+v)^2(1-qv),\quad b={a[2(1+v)-3z(1+v)^2]-2iw/z\over 1-z},
 \qquad d=-{L+cz(1+v)\over 1-z}.
\]
At order \(n\ge2\) divide the negative sum of
\([(n-i)(n-i-1)p_i+(n-i)b_{i-1}+d_{i-2}]a_{n-i}\)
for \(i=1,2,3\) by \(n(n-1)\), with absent coefficients zero. Store terms scaled to the step \(h\) in \(v\), at most 0.19 apart from interval rounding. For \(n>N\) the code verifies
\[
 \sum_{i=1}^3 d_0^i(|p_i|+|b_{i-1}|/N+|d_{i-2}|/N^2)<1,\quad d_0=0.21.
\]
Induction bounds terms at offsets \(j\ge1\) by \(e\tau^j\), with \(e\) the maximum modulus of the final three scaled terms and \(\tau=h/d_0<1\). The two tails are bounded by \(e\tau/(1-\tau)\) and this times \(N+1/(1-\tau)\). Convert \(v\partial_v\) to \(z_{\rm new}\partial_{z_{\rm new}}\) by \((1+h)/h\), then to \(D\) by \(-z_{\rm new}(1-z_{\rm new})\).

* **Transport.** The ordinary step retains a center and charges each discarded ball radius plus tail separately. For integers let \(k^2=w^2+V,\ E^2=|Du|^2+k^2|u|^2\) for an unstripped homogeneous error. Differentiating along \(s=-x\) and using \(2k|Du||u|\le E^2\) gives
\[
 \partial_s\log E\le V/k+(\partial_s\log k)_+ .
\]
Since \(V\) is a product of positive affine factors in \(z\) with strictly concave log, it has a single maximum. The second term costs a factor at most \(\sqrt{w^2+A}/k_{\rm start}\) with \(A=L+\max(c,0)\). For the first use \(V/k\le\sqrt V\), whose integral is at most
\[
 \sqrt A\,p(z),\qquad p(z)=2[\operatorname{arsinh}\sqrt{(1-z)/z}-\operatorname{arsinh}\sqrt{1/3}].
\]
This is the integral of \(\sqrt A z\sqrt{1-z}\) in tortoise distance. For the scalar monopole use the sharper \(\int_0^1 dz/\sqrt{z(1-z)}=\pi\). Stripped errors \(e_h,e_d\) cost \((k+w)e_h+e_d\) initially. Sum the transported bounds by linearity, with a spare factor two. At the match add \(E/k_m,2E\) to the stripped errors. For spinors the first order matrix has skew-Hermitian diagonal and off-diagonal \(W\), giving Euclidean growth at most \(\exp(Kp(z))\). Charge \(e_h+e_d/W\) at each ordinary step and restore the derivative with \(W_m\). All formulas also cover ball rounding in the step coordinates by enclosing the exact step to the chosen next point.

The parameters (horizon order, \(C,m,N\)) are \((80,34,62,77)\) for integration and \((140,84,156,158)\) for the reported point transmissions, checked for overlap with the integration orders.

## Complex frequency bound

Take center \(w_0>0\), half-width \(h\) and \(3h<d\le\min(w_0/2,0.22)\). We need a holomorphic continuation of the Wronskian on the closed disk of radius \(d\), including the lower half plane. Set \(A=L+|c|\) for integer fields and \(A=K^2+5K\) for spinors, \(k=\sqrt A\).

* On the horizon side \(X=x_m-x\ge0\), \(r-1\le e^{1/3-X}/3\). For integers \(V\le C e^{-X}\), \(C=Ae^{1/3}/3\). The stripped kernel at separation \(t\) costs \(t e^{2dt}\). Iteration gives the \(j\)-th term at most \(C^j e^{-jX}/\prod_{i=1}^j(i-2d)^2\) by integrating \(t e^{-(j-2d)t}\). At the match the sum is at most \(H_-=\exp(2\sqrt C/(1-2d))\) by retaining diagonal terms in the square of a series. The derivative costs at most \(H_- D_-\) with \(D_-=C/(1-2d)\).
* For spinors strip \(e^{-iwx}\) from **both** components and integrate from the left with free diagonal propagator \(\operatorname{diag}(e^{2iwt},1)\) in order \(F,G\). The off-diagonal matrix has column norm \(W\le B e^{-X/2},\ B=K\sqrt{e^{1/3}/3}\). In the sum norm the \(j\)-th iterate is bounded by \((2B)^j e^{-jX/2}/\prod_{i=1}^j(i-4d)\), by integrating the same exponential majorant without the factor of \(t\). Bound the denominator below by \((1-4d)(j-1)!\) for \(j>0\). Thus the stripped scalar sum costs \(H_-=1+2B e^{2B}/(1-4d)\), and \(D_-=W_m+2(w_0+d)\) works for its derivative. Both left constructions converge normally.
* For infinity use the ray \(r=r_m+i t,\ t\ge0\), with principal log and square root. Then \(\operatorname{Im}(w\,dx/dt)=\operatorname{Re}(w[1+1/(r-1)])>0\), since \(|\operatorname{Im}w|\le\operatorname{Re}w\) and \(t^2-t+4/9>0\). For \(\rho=|r|\), \(|V dx|\le A\,dt/\rho^2\). For spinors this uses \(|1-3z/2|/|\sqrt{1-z}|\le(1+9/8)2<5\). The right scalar Volterra iterates thus converge normally. For real \(w>0\), the same vertical-ray construction defines a holomorphic function of the base point in the upper-right quadrant \(\operatorname{Re}r\ge4/3,\operatorname{Im}r\ge0\), uniformly bounded there by the integrable estimate. Rotate the Volterra integral from the real match to the horizontal ray. On the quarter circle the exponential and constructed solution are bounded and the potential measure decays quadratically. The arc vanishes. Real uniqueness identifies the function, and rotating the derivative integral identifies its derivative.
* Put \(T=2k/w_0\). Beyond \(T\) the stripped kernel costs at most \(2/w_0\), so \(|h_+|\le\exp(2A/(w_0T))\) for the scalar solution. Its derivative at \(T\) costs the same times \(A\arctan(r_m/T)/r_m\). Since \(\rho(T)\arctan(r_m/T)/r_m=\theta/\sin\theta\le\pi/2\), the maximum of \(|h_+|,\rho|Dh_+|/k\) starts below \(2k\exp(2A/(w_0T))\). Inward the weight decreases, and the stripped derivative diagonal has nonpositive real part. The off-diagonal row sums are bounded by \(k/|r-1|\) and \(k/\rho\). Differentiating the larger modulus and integrating therefore gives \(H_+=2k\exp[2A/(w_0T)+k\operatorname{arsinh}(3T)]\).

At the match the two scalar solutions give the disk bound
\[
 M=H_-H_+\big[D_-+2(w_0+d)+k/r_m\big].
\]
The continuation concerns the Wronskian itself. No zero-free disk for the transmission denominator is assumed.

## Between nodes

Interpolate \(W(w_0+h t)\) at the \(n\) Chebyshev zeros. The contour interpolation identity follows by residues at the evaluation point and the nodes, using the ratio of monic nodal polynomials. On the cell the numerator has magnitude at most \(2(h/2)^n\), on the disk circle the denominator is at least \((d-h)^n\). This gives error
\[
 {2Md\over d-h}\left({h\over 2(d-h)}\right)^n .
\]
The implementation chooses \(n\) to make this less than \(10^{-19}\), then computes coefficients by discrete cosine orthogonality. Degrees above 36 and coefficients of modulus below \(10^{-22}\) are dropped. Each discarded coefficient costs its full modulus and each replaced coefficient its complex ball radius, since \(|T_j(t)|\le1\). With the accumulated error \(E\) and sum of retained coefficient moduli \(B\), the resulting polynomial \(p\) obeys
\[
 |\,|W|^2-|p|^2\,|\le (2B+E)E=:e .
\]
Power-basis conversion and squaring use balls.

**Integration safeguard.** A uniform interpolation bound alone would not justify differentiating its remainder. Instead sandwich the two integrands using the fixed polynomials \(|p|^2\pm e\). On positive denominators both integrands decrease in the denominator, since \(s'(n)=\log(1+1/n)>0\). For fermions the derivative is instead log((1−n)/n), and the code also checks occupancy below 1/2 for the comparison functions on each subpanel. The inflated constant term in the code encloses both fixed choices. Taylor shifting checks positivity and supplies the tenth derivative divided by \(10!\) on each whole subpanel. At its center integrate terms of even degree \(j\le8\) with average weight \(r^j/(j+1)\), \(r\) the half-width in \(t\). Bound the average remainder by the absolute tenth coefficient bound times \(r^{10}/11\), then multiply by \(2rh\). The absolute average remainder tests are 10⁻²⁰ for power and 10⁻¹⁹ for entropy. A failed positivity or tolerance check triggers subdivision or an error. This bounds the integrals of the two comparison functions and hence the actual integral even if its interpolation error oscillates rapidly.

## No unbounded angular or frequency remainder

For a single barrier take a unit wave incident from the right, reflected amplitude \(B_r\), transmitted amplitude \(T\) at left. If \(w^2<\max V\) there are two turning points. In either allowed wing
\[
 (|u'|^2+(w^2-V)|u|^2)'=-V'|u|^2 .
\]
Moving in, the two expressions decrease. Thus at the turning points \(|u'_L|\le\sqrt2 w|T|\), \(|u'_R|\le2w\) since \(|B_r|\le1\). Rotate the phase to make \(u'_L\) real. The current has magnitude \(w|T|^2\), so the imaginary component at the left turn has magnitude at least \(|T|/\sqrt2\) and zero derivative. Choose its sign to be positive. In the forbidden interval it obeys \(v''=(V-w^2)v\). If the transfer's lower-left entry is \(c\), then
\[
 c|T|/\sqrt2\le2w,\qquad \Gamma\le \min(1,8w^2/c^2).
\]
For \(V-w^2\ge k^2>0\) on length \(d\), the transfer is bounded below entrywise by
\[
 \begin{pmatrix}\cosh(kd)&\sinh(kd)/k\\ k\sinh(kd)&\cosh(kd)\end{pmatrix}.
\]
This follows by iterating the first-order integral system with nonnegative matrix entries. On any remaining forbidden segment the transfer dominates the identity. The single maximum ensures that all retained panels lie between the same two turns. In particular there is no assumption excluding resonances by a WKB estimate.

For \(w\in[a,b]\) use \(b^2\) in the panel test, the minimum endpoint potential, and the exact tortoise width of a geometric radial mesh in \(r-1\). The bound on occupation is
\[
 n\le {8 b\over\alpha c^2}{\alpha a\over e^{\alpha a}-1},
\]
using decrease of \(x/(e^x-1)\) with limit one at zero. For \(a>0\) one may also use \(1/(e^{\alpha a}-1)\) even if no panels qualify. Multiply \(b n,s(n)\) at the upper bound by the interval length. For the unbounded region \(w\ge a>0\), use \(z=e^{-\alpha a},D=z/[\alpha(1-z)]\). Integrating the blackbody bounds \(n\le e^{-\alpha w}/(1-z)\) and \(s(n)\le(1+\alpha w)e^{-\alpha w}/(1-z)\) gives \(D(a+1/\alpha),D(\alpha a+2)\).

Here \(\alpha=4\pi\), and every tail may use the bosonic occupation and entropy majorants. The Fermi denominator is larger. At a fixed \(0\le n\le1/2\), the bosonic entropy exceeds the binary entropy by \((1+n)\log(1+n)+(1-n)\log(1-n)\ge0\), by convexity. The bosonic entropy increases for all \(n>0\). The high-frequency estimate uses \(-\log(1-z)\le z/(1-z)\). The mesh starts at \(r-1=2^{-20}\) and multiplies by \(9/8\) until passing \(10^6\). The omitted radial intervals do not enter the lower bound. For spinors the single maximum needed for the estimate follows from the factorization in [FIELDS.md](FIELDS.md).

* Through \(l=9\), start at the physical minimum for the family and use the barrier from zero up to the entry at index \(l\) of
\[
 (10^{-10},0.000007,0.0005,0.0075,0.043,0.12,0.26,0.46,0.68,0.90).
\]
The continuous interpolation runs from there to \(4.25\), taking the smaller of a factor 1.36 and an increment 0.14 and clipping at the endpoint. Use the high-frequency estimate thereafter.
* For \(10\le l<44\), take 320 barrier bins of width \(1/64\) and then the high-frequency estimate from 5.
* For \(l\ge m=44\), all the real barriers used here satisfy \(V\ge yz^2 l^2\). For the smallest integer coefficient use \(l(l+1)-3z\ge l^2\). In the spinor case \((1-3z/2)/\sqrt{1-z}\le1\) by differentiation, hence the factor multiplying \(yz^2\) is at least \(K(K-1)\). On \(6/5\le r\le3\), \(yz^2\ge 2/27\) and the tortoise width \(9/5+\log 10>d=4\). Take \(a=1/5,k=0.18\). For \(w\le al\) the transfer gives \(c\ge kl\sinh(kld)\ge kl e^{kld}/3\). Consequently
\[
 n\le {72a\over \alpha k^2 l} x^l\le D x^l,\quad D=2,\quad x=e^{-2kd}.
\]
Here \(Dx^m<1\). Bound the entropy by \(Dx^l(2+2kdl)\) using \((1+n)\log(1+n)\le2n\) for \(n\le1\). Above \(al\) use the thermal estimate with \(q=e^{-\alpha a}\) and \(1/(1-q^l)\le2\). Both angular weights satisfy \(g_l\le3l\). Summing the two regions before division by \(2\pi\) gives the componentwise bound
\[
 (3a^2D,3aD(2+2kd))\,G(x)+
 \left({6(a+1/\alpha)\over\alpha},{6(\alpha a+2)\over\alpha}\right)G(q),
\quad G(t)={m^3t^m\over 1-t(1+1/m)^3}.
\]
The ratio test bounds \(\sum_{l\ge m}l^3t^l\) by \(G(t)\). The Arb program checks the inequalities on the constants.

The saved P and S bound records are *upper bounds* with their arithmetic enclosures. [sum.cpp](cpp/sum.cpp) takes the hull of zero and the outward upper endpoint before adding any bound. Bands instead use both endpoints. Tiny negative endpoints for some aggregated tails reflect enclosing a hull containing zero. The bundled replay recombines the individual records and compares them with the tabulated inputs.
