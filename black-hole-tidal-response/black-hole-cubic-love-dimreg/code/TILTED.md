# The missing contraction and an evanescent vector

## A three-coordinate continuation

At integer spatial dimension \(3+h\) put \(a=X+iY,\ b=X-iY,\ c=Z\) on the unit sphere, then continue the rational contractions in \(h\). Use electric harmonics \(Y_E=a^2\) twice and magnetic one-forms \(V=b^2dc-bc\,db\) twice. The latter is tangent, co-closed and homogeneous harmonic of degree two. It changes under rotations mixing \(Z\) and a spectator coordinate. Charge conservation survives, while the two-coordinate restriction of the two-coordinate calculation does not. Complex polarization is just a linear combination of real tensor tests.

With \(A=(1,i,0)\), \(B=(1,-i,0)\), the STF representatives are \(E=2AA^t,\ {\cal B}=-(3i/2)BB^t\) by the flat curl (the overall sign of the latter is immaterial). Thus \(E:{\cal B}=-12i\). For the three operator columns of the two-coordinate calculation, the labeled contractions are
\[
 4(0,-144,288).
\]
In particular this row detects the coefficient missed by every reflection-restricted row. The three coefficients can be identified in a common **four-dimensional** operator basis after fixing the finite exchange prescription. A change of continuation of an evanescent operator can change an MS readout.

## Direct calculation in [tilted.cpp](chart/tilted.cpp)

Use \(u=\log x,\ z=x^{-s},\ s=1+h,\ k=1+1/s,\ D=1-z^2\). The electric pair has charge four. In this sector the scalar and angular trace suffice. The code solves E22 and E22_E22 with the independent generic-dimensional field equations and checks all other components vanish to the required precision. Let \(P=P_0+U\), \(g_{uu}/g_{uu,0}=e^{2A_r},\ g_{AB}/g_{AB,0}=e^C\). In the quadratic action for the magnetic vector the radial and angular weights, after removing \(x^{h-1}\), are
\[
 R=e^{2kP_0}D^{h/s},\quad S=R/D,\quad
 r=2kU-A_r+hC/2,\quad q=2kU+A_r+(h/2-1)C.
\]
Use \(Re^r,Se^q\). These follow by counting the two inverse metrics and the volume. The first-variation rows are denoted \(r_1,q_1\) and the cross rows of the exponentials \(r_{12},q_{12}\). They include the products \(r_1^2,q_1^2\). Maxwell on this electric background suffices for the cubic magnetic test with two electric and one magnetic source. No assumption of duality or of the scheme law enters the solve.

Use \(P_*=Y_EV,\ D_*=\delta(Y_EdV)\), where \(\delta\) is the sphere codifferential. For a homogeneous ambient two-form of coefficient degree \(m\), its tangential codifferential is the restriction of \(\delta_{\rm flat}+(m+1+h)\iota_x\). This follows by differentiating the tangential projector \(1-xx^t\). Hence for example \(D_*=(12+3h)P_*-12ab\,dc\). The Gram integral uses the tangential inverse metric and
\[
 \langle (ab)^j c^{2r}\rangle=
 \frac{j!\,(1/2)_r}{((3+h)/2)_{j+r}}.
\]
All odd powers of \(c\) average to zero. Project both forms by Lagrange polynomials of \(\delta d\) at \(0,\lambda_2,\lambda_4\), \(\lambda_J=(J+1)(J+h)\). The code checks the eigen-equations coefficient by coefficient, orthogonal pairing by symmetry, and reconstruction of all three Gram entries. In this order the limiting triples \((A,B,C)=(P_J^2,P_J D_J,D_J^2)\), with inner products understood, are

| space | \(A\) | \(B\) | \(C\) |
|---|---:|---:|---:|
| longitudinal | 16/35 | 0 | 0 |
| \(J=2\) | −32/735 | −128/245 | −1536/245 |
| \(J=4\) | −16/2205 | −64/735 | −256/245 |

Here \(dV\) is pulled back to the sphere. The shorthand \(|dV|^2/2\) below means \( (dV)_{AB}(dV)^{AB}/2\), with no conjugation. These are bilinear complex contractions. A negative entry is allowed.

Write \(\partial_w^* x^w z^n=(w-ns)x^w z^n\) for the Euler derivative at fixed weight, and use primes for that derivative. The free wave \(a_0\) has weight 3, leading coefficient one. With \(f=Rr_1 a_0',\ g=S q_1 a_0\), the pair wave \(U_J\) has weight 5 and solves
\[
 (\partial_u+h-1)(R U_J')-\lambda_J S U_J
   =-(\partial_u+h-1) f\,P_J+gD_J.
\]
The indicial denominator is \(j(j+h-1)-\lambda_J,\ j=5-ns\). The degree-four free tide at mass order zero is set to zero. The radial constraint sets the longitudinal field strength to \(-r_1a_0'P_{\rm long}\). The contracted weak density is
\[
 \langle (ab)^4\rangle(Rr_{12}a_0'^2-9Sq_{12}a_0^2)
 -2 A_{\rm long} f r_1 a_0'
 +2\sum_{J=2,4}(f\langle P_J,U_J'\rangle+g\langle D_J,U_J\rangle).
\]
Here \(V^2=b^4,\ |dV|^2/2=-9 b^4\). The sign corresponds to integration by parts of the negative Maxwell divergence. On the regular branch the test kills the boundary term at both ends. The overlap prescription transforms by the same primitive shift. The code keeps mass orders 0 through 14. At zero \(a_0=(x+1)^3\). All finite density entries past degree eight in this range vanish.

## Why the first contracted solve was misleading

At \(J=2\), solve separately for the multipliers \(u,v\) of \(P_2,D_2\). Their residues in units \(1/h\) at mass order two are
\[
 r_P=-72/35,\qquad r_D=6/35 .
\]
They multiply the whole homogeneous magnetic solution. The residue direction \(D_2-12P_2\) vanishes in three spatial dimensions. Indeed \(ab=1-c^2\) there, so \(ab\,dc\) is exact and has no co-closed projection. Its squared transverse norm has first coefficient \(64/5\). This is a degeneracy of the **source space of vector harmonics**, distinct from the absent transverse tensor harmonics on \(S^2\).

Let \(V_{\rm ct}\) include both crossed pairings and their residues. The full subtraction is \(I_n^{\rm sub}=I_n^{\rm raw}-[V_{\rm ct}]_{n-2}/h\). The result is

| quantity | exact value |
|---|---:|
| \(F(1), F(-1)\) | \(244736/4725,\ 37888/1575\) |
| \([h] I_9^{\rm raw}\) | \(47218688/165375\) |
| \([h^2] [V_{\rm ct}]_7\) | \(-36864/6125\) |
| \([h] I_9^{\rm sub}\) | \(48214016/165375\) |
| \(C_{\rm sym}\) | \(-16384/4725\) |
| \(C_{\rm MS}=(-F(1)+[h]I_9^{\rm raw}/8-[h^2][V_{\rm ct}]_7/6)/4\) | \(-69376/18375\) |

An independent separation inside the angular space takes the component orthogonal to \(P_2\) by replacing \(D_2\) with \(D_2-(B/A)P_2\). Only the forcing \(g\) couples to it. Its bare density is \(2(C-B^2/A)gv\), and its counterterm numerator is \(2(C-B^2/A)r_D g a_0\). The subtracted constant density vanishes in every retained slot. Its raw overlap derivative is \(-24576/6125\), and its counterterm second coefficient is \(-36864/6125\). Thus the finite exchange computed **without using the proposed ratio** is
\[
 \Delta_{\rm vector}=\tfrac14\left(\frac{-24576/6125}{8}
                              -\frac{-36864/6125}{6}\right)=768/6125.
\]
The retained direction \(u+(B/A)v\) has no pole. The projected readout is \(-2048/525=(9/8)C_{\rm sym}\).

With the other two columns calibrated to \(8/315,-76/4725\) after the the two-coordinate calculation tensor removal, the effective middle column inferred from this row is \(-1412/55125\) with the vector contribution retained and \(-8/315\) with it removed. Their difference is \(-4/18375\). The first number mixes a specified tensor convention and the retained vector exchange. The clean direct statement about MS is the **labeled row**, because the other two columns need their own prescription. This one continuation cannot prove uniqueness of a lift of the three-dimensional magnetic tide.

### Finite tail check for this row

The code also checks degrees two and four for the electric logarithmic weights and their exponential cross terms, and degree five for both finite contractions of the pair wave. Here degrees mean the largest mass slot of the candidate. At zero the free magnetic factor in mass coordinates is \((1+z)^3\). The two Maxwell weights become \((1-z)^2/(1+z)^2\) and \((1-z)/(1+z)^3\). Clearing \((1+z)^3\) from the contracted pair residual, including its Euler derivative, leaves degree at most eight. Agreement in 15 slots therefore checks the polynomial continuation of these two contractions for the given electric profiles. In the density \(a_0'\) carries \((1+z)^2\), so the remaining denominators cancel directly. The counterterm has the same free magnetic factor. This is a degree argument specific to this orientation.
