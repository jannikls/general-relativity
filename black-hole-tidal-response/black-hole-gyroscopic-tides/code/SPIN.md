# Spin, regularity and the dipole challenge

## Charges in real and code units

Use \(M=1\) initially. The homogeneous axial dipole in a static chart has \(g_{t\varphi}=H(r)\sin^2\theta\). The vacuum equation is \((r^4(H/r^2)')'=0\). Its general solution is \(H=c_1/r+c_2 r^2\). The Komar integral of the background axial field at this order is
\[
 J={r^4\over 6}(H/r^2)'=-c_1/2 .
\]
This follows either by pulling back \(*d\varphi^\flat/(16\pi)\), where the vector is \(\partial_\varphi\), or by integrating the normal derivative of the angular shift. The mean of \(\sin^2\theta\) is \(2/3\). A constant angular velocity contributes no charge.

With \(f=1-2/r\), take \(dt=dv-dr/f\) and \(d\varphi=d\tilde\varphi+H\,dr/(fr^2)\). The \(dr\,d\tilde\varphi\) terms cancel to first order, leaving \(2H\sin^2\theta\,dv\,d\tilde\varphi\) plus the regular advanced Schwarzschild metric. A log in the transformation for generic \(H(2)\) is harmless in the resulting chart. In the zero-residue combination \(H(2)=0\) even that log is absent. Thus regularity cannot select the physical charge. Changing \(c_1\) changes a Komar integral.

For the code pair \(E_{22},B_{3,-2}\), let \(q\) denote the regular horizon dipole coefficient of the transverse **shift** \(A_y\) multiplying \(s\). A change \(\Delta q\) gives \(H'(2)=i\Delta q/2\) since \(g_{t\varphi}=i f A_y\) at this order. Keeping the simple pole fixed imposes \(c_1=-8c_2,\ c_2=i\Delta q/12\), hence \(\delta J_z=i\Delta q/3\). This is \(-\Delta q/3\) in units of the code spin \(-i\).

To convert to tensors set \(u=X+iY,\ \bar u=X-iY\). The two incident scalars are \(u^2\) and \(i\bar u^2 Z\). Their second and third derivatives give \(E^{bc}B_{zbc}=16i\) because \(du\cdot d\bar u=2\). Covariance and the unique vector in \(2\otimes3\) fix the other components. Restore the mass by dimensional analysis. The result is
\[
 \delta J_a={q-q_0\over48}\,M^7 E^{bc} B_{abc}.
\]

## How the charge is held fixed

Use the background rotation fields on fixed conformal cuts. At mixed EB order require the change in each of the three rotation charges to vanish. For \(H=Xz\), with \(z\) any degree-one harmonic, this prescribes
\[
 \langle H\cdot(\Pi_{EB}+C_E\Pi_B)\rangle=0 .                     \tag{1}
\]
It is the mixed coefficient of the area-weighted normal connection charge. In particular with \(z=x\), the zeroth-order electric potential vanishing at the cut, the dipole equation is
\[
 {2\over3}q_0+\langle C_E (A_B)_y\rangle=0 .
\]
Here \(C_E=-4s\,e^{2y}\) and \((A_B)_y=(8/3)s(1-3x^2)e^{-2y}\). Using \(\langle x^{2n}\rangle=1/(2n+1)\) gives the second term \(-1024/315\). Therefore \(q_0=512/105\), and at \(q=-1024/105\)
\[
 \boxed{\delta J_a=-{32\over105}\,M^7 E^{bc}B_{abc}} .
\]
The two transverse projections in (1) matter for the last three rows of [high](metric/high). Mixed EB angular momentum influx from linear deformations vanishes because the rotation preserves electric and magnetic tensor subspaces and their spherical pairing is zero. This motivates zero additional mixed spin under adiabatic switch-on with no injected spin. For a distorted cut without a Killing vector, keeping this rotation frame fixed is a physical prescription. We do not infer uniqueness among arbitrary nonlinear definitions of spin.

One can check (1) directly in the projected adiabatic system. Write \(E=e,\ B=b\) for the two scalar harmonics, extracting their coefficients. In the rotation projection of (6) in [the proof](DERIVATION.md), the strain pairs to zero with a Killing field. The force term uses
\[
 {\langle b\,de\cdot dz\rangle\over\lambda_e}
 =-{\langle e\,db\cdot dz\rangle\over\lambda_b} .
\]
Indeed the respective numerators are \((\lambda_e+2-\lambda_b)\langle ebz\rangle/2\) and its interchange. The Gaunt integral needs adjacent ranks, for which the displayed identity follows by substitution. The pressure term in this mixed projection is zero. Combining the force with \(C_E\dot\Pi_B\) gives \((\nu_E+\nu_B)\langle H\cdot C_E\Pi_B\rangle\). Including \(\dot\Pi_{EB}\) makes the projection vanish with (1), even for non-axial rotations. At zero combined rate the initial charge supplies the missing condition.

The same identity removes the effect of an undetermined first-order Killing velocity \(H\) in the projected exchange at fixed charge. The magnetic reading of the extra strain is \(-\langle C_E H\cdot\Pi_B\rangle\), because \(S(C_E H)=(dC_E\otimes H)^{\rm STF}\). The electric force reading has the same value by the displayed identity. In each reading the direct variation of \(-w\cdot\delta\Pi\) supplies \(-\langle H\cdot\Pi_{EB}\rangle\). Their sum vanishes. The Killing part also has zero linear strain. This argument applies to the mixed sector. The equation for a torque sourced by EE or BB can require spin evolution and is not solved by setting that torque to zero.

## Deriving the exterior pole independently

The complementary pair \(J\otimes E_{20}\) is axisymmetric. Write \(h=r-2\). Its shift dipole is \(A_y/s=2/h+a(r)\) in projection, keeping the \(E_{20}\) amplitude implicit on \(a\). Let \(p=\lim h a\). The growing electric scalar has amplitude \(-1\) on \(Y=x^2-1/3\), giving \(P=-r(r-2)Y,\ c=4(r-1)Y\). The dipole projection of a scalar multiplying \(s\) uses \(\langle s Y\rangle/\langle s\rangle=-2/15\). Thus the projected perturbations of the angular shift factor and the Komar weight are
\[
 D=[4P-c]_1={8\over15}(r^2-r-1),\qquad
 H_1=[2c-4P]_1=-{8\over15}(r^2-2).
\]
In the stationary metric \(g_{t\varphi}/g_{\varphi\varphi}=i f e^{4P-c} A_y/(r^2s)\). The Komar density is proportional to \(r^4s e^{2c-4P}\partial_r(g_{t\varphi}/g_{\varphi\varphi})\), since the product of lapse and radial proper scale is one at electric linear order. The unperturbed code shift divided by \(i\) is \(2/r^3\). No extra spin means
\[
 \beta_1=(h a+2D)/r^3,\qquad
 r^4\beta_1'-6H_1=0 .
\]
Fix the constant of integration by removing rigid rotation in this exterior convention. Then
\[
 \beta_1={16\over5}(r^{-1}-2r^{-3}/3),\qquad
 p=8\beta_1(2)-2D(2)=48/5 .
\]
Here \(p\) denotes a pole, unrelated to the transfer factors \(p_\ell\).

## The two-parameter test

The first row has two complementary free coefficients. The current is at most affine in each separately since each labelled pair may occur once. Four evaluations therefore determine the bilinear interpolation, and five more test it. The [bulk records](results/bulk.txt) and [interval checks](results/flow.txt) give
\[
 F_{12}=4096/1575+(q-512/105)(8/45+p/6).
\]

| \(q\) | \(p=0\) | \(p=1\) | \(p=48/5\) |
|---|---:|---:|---:|
| \(512/105\) | \(4096/1575\) | \(4096/1575\) | \(4096/1575\) |
| \(-1024/105\) | \(0\) | \(-256/105\) | \(-4096/175\) |
| \(256/75\) | \(2048/875\) | \(5504/2625\) | \(0\) |

The slope at the exterior pole is \(16/9\). The cancellation at the alternative \(q\) uses \(p=0\). A second cancellation at \(256/75\) leaves the following rows intact.

## Dipole-free determinations

A candidate static spin pair needs opposite types, adjacent ranks and \(|m_i+m_j|\le1\). The following nonzero rows of the original set have no such pair. The code tests all pairs before classifying a row, including transverse components. It compares all three current components and the original matched readings, then checks the torque. Each row has at least one usable quotient \(-F_{jk}/(12m_i T)\).

| Slots | Weights | \(\tau\) |
|---|---|---:|
| E2 E2 B3 | (2,−2,0) | −16/4725 |
| E2 E3 B2 | (2,−1,−1), (2,−3,1) | 16/2835 |
| B2 B2 B3 | (1,−1,0) | 16/2025 |
| E2 E3 B4 | (2,−1,−1), (2,−3,1), (2,1,−3) | −16/496125 |
| E2 E4 B3 | (2,−2,0), (2,−4,2) | 176/4465125 |

In particular the first listed row gives \((-4096/1575,4096/1575,0)\) for any dipole choice. These nine rows settle the five coefficients against the specific mixed-spin ambiguity independently of the first row's cancellation.
