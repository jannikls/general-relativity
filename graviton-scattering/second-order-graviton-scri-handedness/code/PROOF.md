# Two boundary calculations for a Schwarzschild scattering experiment

## 1. Statement and conventions

Use four-dimensional vacuum GR, a Schwarzschild background and a retarded perturbation expansion through the coefficient of order two. Write $M=1$, $f=1-2/r$, $s=r_*=r+2\log(r/2-1)$, $D=\partial_s$, $x=\cos\theta$, $p=1-x^2$, $\lambda_j=j(j+1)$, $\mu_j=\lambda_j-2$, $L_j=\lambda_j\mu_j$. Frequencies in the calculation are $M\omega$. Time dependence is $e^{-i\omega t}$. We extract a mixed coefficient, without a factorial. Restoring real wave packets requires conjugate frequencies and the chosen Fourier normalization on **both** boundaries.

Consider an electric in-mode $i$ and magnetic in-mode $j$ at positive carrier $\omega$. Use the conjugate of the second mode. For axial inputs let $P_j$ be ordinary Legendre polynomials, $F_j=p^2P_j''$, and set

$$
 G_{ijc}=\frac{\int_{-1}^1 p^3 P_i''P_j''P_c''\,dx}
                    {\int_{-1}^1 p^2(P_c'')^2\,dx},
 \qquad K_c=i\omega G_{ijc}/\lambda_c.
$$

In the orientation below the predicted complex response **per amplitude product** is

$$
 \mathcal S_c=K_c[(-1)^c-R_i^Z\overline{R_j^B}],\qquad
 B_c=\frac{i\omega G_{ijc}}{2}T_i^Z\overline{T_j^B}.                 \tag{1}
$$

The superscript $B$ on a wave denotes the odd RW channel. $B_c$ alone denotes the horizon map. The physical response takes the real part after multiplying by $a_e\bar a_o$. A monochromatic coefficient is a kernel for the time integral, not a finite memory accumulated from an eternal sinusoid.

**Conditions.** Take no incident independent second-order spin memory, no wave emitted from the past horizon, regular generators, and stationary endpoints with zero change of the coexact normal connection for $c\ge2$ in the transported frame. Eliminate independent endpoint magnetic charges and ordinary recoil terms. Use smooth decaying packets or the corresponding retarded frequency limit. For uniform estimates restrict carriers to compact positive frequency intervals. The output is $c\ge2$. The monopole and the angular momentum dipole are excluded. [Scope](SCOPE.md) explains the dependence on these choices.

## 2. First-order geometry and phase

Let $n=\mu_\ell/2$. In each input channel $(D^2+\omega^2-V)y=0$, with

$$
 V_B=f(\lambda_\ell/r^2-6/r^3),\quad
 V_Z=\frac{2f[n^2(n+1)r^3+3n^2r^2+9nr+9]}{r^3(nr+3)^2}.
$$

Define $k=n(n+1)/3=L_\ell/12$ and $F=k+3f/[r(nr+3)]$. Direct differentiation gives $V_{B,Z}=F^2\mp DF-k^2$. Multiplication of the first-order operators therefore intertwines the radial equations. Transform the incoming-normalized solution by $(D+F)/(k-i\omega)$. At both ends $F\to k$. The ingoing amplitudes are unchanged and only the outgoing amplitude acquires the complex multiplier

$$
 q=(k+i\omega)/(k-i\omega)=e^{2i\delta},\qquad
 \tan\delta=12M\omega/L_\ell .
$$

Thus $R^Z=q R^B$, $T^Z=T^B$. This form includes zeros of reflection. The conserved flux $(\bar y D y-y D\bar y)/(2i)$ gives $|T|^2+|R|^2=1$. Both parities are integrated separately in the code. See [the Darboux construction](https://arxiv.org/abs/1702.06459) and [Braga and Jimenez §9.2](https://arxiv.org/abs/2612.01409) for prior scattering results.

For the electric metric put $a=-i\alpha$, $z=Z$, $y=Dz$, $d=3/(nr+3)$. In RW gauge $h_{tt}=h_{ss}=[r(a^2+V_Z/2)z+J_0y]P_i$, $h_{ts}=a(ry+J_0z)P_i$, and $h_{AB}=r^2 q_{AB}(A_0z+y)P_i$ with $q_{AB}$ the round metric and

$$
 J_0=\frac{nr^2-3nr-3}{r(nr+3)},\qquad
 A_0=\frac{6+3nr+n(n+1)r^2}{r^2(nr+3)} .
$$

Add the Lie derivative along $(ra z/(2f)+y/(2a),-ry/(2f),z\nabla^A/(2r))P_i$, where the angular derivative acts on the harmonic. Its advanced component is regular since $y-az=O(f)$ at the future horizon. In the new gauge, suppressing the common harmonic in scalar entries,

$$
 \begin{split}
 h_{tt}&=rV_Z z/2-fdy,\quad h_{ss}=-rV_Z z/2-fdy,\\
 h_{ts}&=-f(ad+V_Z/(2a))z,\quad
 (h_{tA},h_{sA})=(-fy/(2a),-fz/2)\nabla_A P_i,\\
 h_{AB}/r^2&=k_1 q_{AB}P_i+(z/r)\nabla_{\langle A}\nabla_{B\rangle}P_i,\quad k_1=-dfz/r .
 \end{split}                                                     \tag{2}
$$

For odd $v=\Psi$ at $b=-i\beta$, use $X^\phi=-P_j'$ in the axial case. RW gauge gives $h_{tA}=D(rv)X_A/2$, $h_{sA}=brv X_A/2$. A covariant angular gauge displacement $-D(rv)X_A/(2b)$ eliminates $h_{tA}$ and gives $h_{sA}=-\mu_j fv X_A/(2br)$. Thus the leading outgoing odd shear along the opposite basis $Y^\phi=+P_j'$ is $-v/2$. The incoming sign reverses. [geometry.py](src/geometry.py) verifies the gauge map and the ten linearized Ricci entries for every angular input used.

## 3. Fully sourced axial equation

There is a useful independent route to the mixed Ricci source. For the axial Killing direction write the four-metric as

$$g_{ab}dx^a dx^b+\Phi^2(d\phi+A_a dx^a)^2,\quad a,b\in\{t,s,x\}.$$

The mixed vacuum equation is $\partial_a(\sqrt{|g|}\Phi^3(dA)^{ab})=0$. It follows, for example, by varying the $-\sqrt{|g|}\Phi^3(dA)^2/4$ term of the reduced Einstein action at fixed base metric and norm. Locally $d\chi=\Phi^3 *_3 dA$. The Bianchi identity is exactly

$$\partial_a(\sqrt{|g|}\Phi^{-3}g^{ab}\partial_b\chi)=0.$$

The background twist vanishes. At mixed order only the electric variation of the coefficient density and the odd first-order twist enter. All other second-order base fields multiply zero. This uses the complete axial equation at this order. A scalar change of variables can change the interior master field. At infinity (2) makes products of first-order corrections subleading to the $O(r)$ radiative twist. For example $A_x$ from the odd strain is $O(1/r)$, and the relative variation of the angular metric is $O(1/r)$. Hence the leading magnetic shear of the mixed wave is read in the same normalization as at first order.

The unperturbed density is $(r^2p^2)^{-1}\operatorname{diag}(-1,1,fp/r^2)$. Direct substitution gives $2\chi_1=rv F_j$, with $F_j'=-\mu_jpP_j'$ and $p^2(F'_j/p)'=-\mu_j F_j$. Expand $2\chi_2=\sum_c r u_c F_c$. Let $\Pi_c$ denote projection onto $F_c$ with weight $p^{-2}$. The radial equation is

$$
 (D^2+W^2-V_{B,c})u_c=\mathcal J_c,\qquad W=\alpha+\beta .
$$

For reproducibility the following are all the source terms. In the angular projections primes mean $d/dx$. Write

$$
\begin{split}
 A&=\Pi_c(P_i F_j),\quad D_1=\Pi_c(pP_i'F_j'),\quad G=\Pi_c(pP_i''F_j),\\
 Q&=\Pi_c[p^2(P_i''F_j')'],\qquad J=\Pi_c[p^2(P_i' F_j/p)'].
\end{split}
$$

Put $u=rv$, $H=-(ad+V_Z/(2a))z$, $T_x=-fy/(2a)$, $R_x=fz/2$. Varying the inverse density including its trace yields

$$
\begin{split}
 j_t&=[A(k_1+dy)-Gz/r]bu+AH\,Du+D_1 T_x u/r^2,\\
 j_s&=AHbu+[A(-k_1+dy)+Gz/r]Du+D_1R_xu/r^2,\\
 j_x&=\frac{J}{r^2}(T_xbu+R_xDu)
 +\frac{f}{r^2}\left[\left(-\frac{rV_Zz}{2f}-2k_1\right)(D_1-\mu_j A)
                   +\frac{zQ}{2r}\right]u,\\
 \mathcal J_c&=-[(a+b)j_t+Dj_s-2f j_s/r+j_x]/r .
\end{split}                                                     \tag{3}
$$

Here $dy$ denotes $d$ times $y$. $j_x$ already includes the angular divergence. The CAS in [angular.py](src/angular.py) computes every coefficient by polynomial integration. There is also an arbitrary-degree reduction. Write $a_0=\lambda_i,b_0=\lambda_j$, $\mathcal L=-\partial_x(p\partial_x)$ and
$$
 N(a_0,b_0,z)=a_0b_0(a_0+b_0-2)-\tfrac14(a_0+b_0-z)^2(a_0+b_0+z-2).
$$
Applying the Legendre equations at each differentiation, [all_degrees.py](src/all_degrees.py) obtains the two polynomial identities
$$
 (p^3P_i''P_j'')''=N(a_0,b_0,\mathcal L)(P_iP_j),\qquad
 (p^2P_c'')''=L_c P_c.
$$
Both functions inside the double derivatives and their first derivatives vanish at the endpoints. Integrate twice by parts and move the self-adjoint $\mathcal L$ to $P_c$. This proves $G=N(a_0,b_0,\lambda_c)g_c/L_c$ where $g_c$ is the coefficient of $P_c$ in $P_iP_j$. No stationary law, phase relation or absorption probability occurs in (3).

For the nonaxisymmetric tests [odd.py](src/odd.py) instead expands the four-dimensional coordinate Ricci tensor. For inputs $h,k$ the mixed connection is $-g_0^{-1}(h\Gamma_1[k]+k\Gamma_1[h])$. Both orders of the connection products and both background–mixed terms are included. Project $R^{(2)}_{a\phi}$ against $-(2c+1)P'_c/(2\lambda_c)$, calling the result $R_a$. The odd master source is $4r(DR_t+iW R_s)/\mu_c$. The mixed trace derivative in $\phi$ vanishes because $m_1+m_2=0$. This route retains third derivatives after the master curl. The scalar projection of the second-order Zerilli sector cannot feed the magnetic output in either calculation. In particular axial electric times magnetic input is odd under $\phi\mapsto-\phi$ and the mixed polar equation has zero source. The calculations do not solve the separate second-order electric memory problem.

## 4. Retarded extraction

Put $\alpha=\omega+W/2,\ \beta=-\omega+W/2$. Let $P_W$ be the homogeneous odd output regular at the future horizon, normalized to unit incoming amplitude at infinity. Its Wronskian with the outgoing Jost wave is $2iW$. Variation of parameters with no extra incident wave gives, for unit incident carriers,

$$\mathcal S_c(W)=-\frac1{4iW}\int_{-\infty}^{\infty} P_W(s)\mathcal J_c(s)\,ds . \tag{4}$$

This is the outgoing coefficient of the inhomogeneous equation. It requires the complete radial source even though the limit simplifies. For a common direction $\epsilon=\pm1$ the inputs carry phases $e^{i\epsilon\alpha s}$ and $e^{i\epsilon\beta s}$. Factor these out. Then $y=-\epsilon az+O(r^{-2})$, $Du=-\epsilon b u+fv+O(r^{-1})$. At leading order the $d$ terms in both currents cancel, $j_s=-\epsilon bGzv+O(r^{-1})$, $j_t=-bGzv+O(r^{-1})$. The leading angular cross term cancels as well. After the derivative in (3) the common-direction source is

$$ e^{i\epsilon W s}\left[\frac{-2\epsilon i\omega G+O(W)}{r^2}+O(r^{-3})\right] $$

per product of asymptotic amplitudes. The $O(1/r)$ terms in the currents contribute only $O(W/r^2+r^{-3})$ to the source. Opposite directions have rapid phases $e^{\pm 2i\omega s}$. [The soft-limit argument](LIMIT.md) describes the estimates needed to use these expansions inside (4). In particular a compact part of the integral is suppressed, whereas dropping that part at finite $W$ would change the direct calculation.

At fixed $X=Wr>0$ the incident-normalized wave tends to $-2i\,i^{-c}X j_c(X)$. The needed integral is
$$
 \int_0^\infty j_c(X)e^{i\epsilon X}\frac{dX}{X}
 =\frac{(i\epsilon)^c}{\lambda_c}.
$$
Indeed use $2i^cj_c(X)=\int_{-1}^1P_c(t)e^{itX}dt$, subtract a constant-frequency reference under the $t$ integral and insert an Abel regulator. The constant and imaginary logarithm integrate to zero. Integration by parts with Legendre's equation gives $\int P_c(t)\log(1+\epsilon t)\,dt=-2(-\epsilon)^c/\lambda_c$. The original integral is absolutely convergent for $c\ge1$. Consequently a coefficient $C_\epsilon/r^2$ contributes $\epsilon^c C_\epsilon/(2\lambda_c)$. Inserting the incoming product $1$ and outgoing product $R_i^Z\bar R_j^B$ proves the first expression in (1) at the level of the stated perturbative problem.

## 5. Horizon calculation from the metric

Use generator coordinates near the future horizon, $g_{v\rho}=1$, $g_{vv}=-2\kappa\rho+O(\rho^2)$, $g_{vA}=-2\rho\Omega_A+O(\rho^2)$ and $g_{\rho A}=g_{\rho\rho}=0$. The metric on a cut is $\gamma$. For the axial problem parameterize it by
$$
 \gamma=\mathcal A\left[\frac{e^H}{p}dx^2+p e^{-H}(d\phi+\beta_H dx)^2\right].
$$
Set $K^A{}_B=\gamma^{AC}\dot\gamma_{CB}/2$, $\theta=\dot{\mathcal A}/\mathcal A$. Directly contracting the spacetime Ricci tensor on $\rho=0$ gives

$$
 R_{v\phi}=(\partial_v+\theta)\Omega_\phi+
 \mathcal A^{-1}\partial_x(\mathcal A K^x{}_\phi),\qquad
 K^x{}_\phi=\tfrac12 p^2 e^{-2H}\dot\beta_H.
$$

[null_constraint.py](src/null_constraint.py) does this contraction with arbitrary cut data and transverse derivatives, including the derivative of the inverse metric. Terms of order $\rho^2$ cannot contribute since the potentially twice-transverse derivative carries $g^{\rho\rho}=0$ at the cut. In vacuum the linearized Raychaudhuri equation and final regularity give $\theta_1=0$. Fix the initial area density to $4$. Integrate the exact constraint between stationary cuts. The endpoint connection term vanishes in the channels considered, and regularity removes the constant of integration at the poles. The mixed equation is then

$$\Delta\beta_{H,2}=2\int H_1\dot\beta_{H,1}\,dv .                 \tag{5}$$

This term comes from raising a cut index with the perturbed metric. Keeping only the linear shear would lose the effect.

To evaluate (5), use the ingoing RW metric on the perturbed null surface $r=2+\rho_1P_i$. At the horizon $Dz=az$, $Dv=bv$ where $v$ here denotes the odd radial amplitude. Then $h_{vv}/P_i=(2a^2-a/2)z$ and the odd vector coefficient of $h_{vA}$ is $b\Psi$. The null condition $(1/2-2a)\rho_1=(2a^2-a/2)z$ gives $\rho_1=-az$. Generator angular velocities are $-\rho_1\nabla^A P_i/4$ and $-b\Psi X^A/4$. Taking the trace-free part of the pulled-back cut metric gives
$$H_1=pP_i''Z_H/4,\qquad \dot\beta_{H,1}=P_j'' b\Psi_H/4.$$

Define the twist by the stationary azimuthal displacement $\Delta\phi=\partial_x B/4$ up to a rigid rotation, so $\Delta\beta_{H,2}=B''/4$. Equivalently the displacement vector is the coexact gradient of $B$ with the inverse physical cut metric. This fixes both the sign and the factor of horizon area radius squared. For the zero-output convolution $b=i\omega$. Projection of (5) now gives the second expression of (1). [main.cpp](src/main.cpp) evaluates this integral by an independent degree-exact Gauss rule from the null-surface data. It does not import the weights of (3) for that calculation. This agrees with the generator potential in Jannik Schilling, *Black Holes Remember the Handedness of Gravitational Waves*, §I.A and §III.A, where $\alpha=\Psi'$ and $B=\mu\Psi$ with $\mu=4$ on this background. Here $\Psi$ in that dictionary denotes the displacement potential of the companion preprint. Its half-metric magnetic scalar has the opposite sign at this order (§II.D). The initial calculation consulted the companion manifest alone. The subsequent independent comparison used both the manuscript and its source. See [the comparison](PRIORITY.md).

### Nonaxisymmetric horizon check and odd multipoles

For a divergence-free round test field $Y$, pair the full Damour equation with $Y$ and integrate by parts on the cuts. Gradient terms drop to the order in question because the linear expansion vanishes and the background inaffinity is uniform. In units of the squared horizon radius write $\gamma/4=q+h_1+h_2$. With the same endpoint assumptions the integrated order-two projection becomes

$$
 \int_{S^2} \Delta h_2:\mathcal L_Y q
 =-\int dv\int_{S^2}\dot h_1:\mathcal L_Y h_1 .                    \tag{6}
$$

The correction from the two inverse metrics multiplying $\dot h_1$ is the anticommutator of two trace-free symmetric two-dimensional matrices. It is pure trace and pairs to zero. Purely electric changes of the final cut do not project onto $\mathcal L_Y q$. For $Y^\phi=P_c'$ the norm squared of $\mathcal L_Yq$, suppressing $2\pi$, is $2L_c n_c$ with $n_c=2/(2c+1)$. The magnetic endpoint is $B_c\mathcal L_Y q/4$. For $P_2^2(x)e^{\pm 2i\phi}=3p e^{\pm2i\phi}$, [horizon.py](src/horizon.py) obtains $B_3/(\omega |T|^2)=108/25$ for both equal parity pairs. Thus the antipodal prediction in this ordering is $\mathcal S_3/(\omega |T|^2)=-18/25$. Swapping the azimuthal signs reverses it. Both signs of the orientation must be treated consistently. The magnitude is $18/25$ in either ordering.

For general angular data the standard magnetic flux projection uses $\mathcal F[C]=\int \dot C:\mathcal L_Y C$ with the same sphere contraction. The zero-mode angular-momentum balance at infinity with the endpoint terms removed gives
$$
 \mathcal S_c=-\frac{\mathcal F[C_{\rm out}]+(-1)^c\mathcal F[C_{\rm in}]}
                         {\lambda_c L_c n_c}.
$$
Here and in (6) either suppress $2\pi$ on both sides or include it in $n_c$. This is the flux form of the [spin-memory constraint](https://arxiv.org/abs/1502.06120), with the incoming matching sign fixed by the retarded kernel in §4. The angular derivative term in the integrated aspect equation has eigenvalue $\lambda_c L_c/4$ on the magnetic potential, the quadratic flux is $-\mathcal F/4$ after angular integration by parts and removal of time endpoint terms. This step for unrestricted angular data uses the flux constraint and incoming matching as hypotheses. It is tested independently in the channels above. It is not a derivation of general spatial-infinity matching.

For one $\ell$, parity requires even $c$ from electric–magnetic and odd $c$ from electric–electric or magnetic–magnetic. In the latter two cases the odd shear sign, if present, occurs twice. Outgoing flux equals $|R|^2$ times the incident flux, and $h_1=T C_{\rm in}/2$ mode by mode. Equations (6) and the flux projection then give $(\lambda_c/2)\mathcal S_c=-B_c$ for odd $c$. Equal transmission and equal reflection **probability** suffice here. The parity phase matters only in the cross term. In general the Stokes bilinear must be formed for each coupled angular pair before summing.

## 6. Interference and the ratio

Set $t=|T|^2$, $r_0=|R|^2$, $V+iU=i\,a_e\bar a_o$. These definitions fix the sign of $U$. For even $c$ take the real part of $(V+iU)(1-r_0q)$ to obtain

$$
 \frac{\lambda_c}{2}\mathcal S_c=
 \frac{\omega G}{2}\left[tV+r_0(2\sin^2\delta\,V+\sin(2\delta)U)\right],\qquad
 B_c=\frac{\omega G}{2}tV .                                       \tag{7}
$$

In a helicity basis the reversing reflection amplitude is half the parity difference up to a basis phase. Its probability is $r_0|q-1|^2/4=r_0\sin^2\delta$. Reversal changes the signed flux by two units. The factor $1+2r_0\sin^2\delta/t$ compares **circular memories**. It is not a flip probability. Taking $a_e=a_o=1$ makes $V=0,U=1$. At positive finite $M\omega$ with reflection the even twist then vanishes while the projected scri memory is nonzero whenever $G\ne0$. At small $M\omega$ for $\ell=2$, the two reflection coefficients start as $(M\omega)^2/2$ and $M\omega$, respectively.

For $\ell=2,m=0$, the polynomial identity
$$ p(P_2'')^2=\frac{18}{7}P_2''-\frac{6}{35}P_4'' $$
gives $G/\lambda=3/7,-3/350$. The ratio in the $P_c$ basis is $-50$ wherever defined. Orthonormal scalar harmonics multiply this by $\sqrt{9/5}$. The unrestricted theorem is
$$\boxed{\mathcal S_{20}+30\sqrt5\,\mathcal S_{40}=0.}$$
This survives integration over the carrier spectrum by linearity in the common response. Division requires $\mathcal S_{40}\ne0$. Pure electric input or exact spectral cancellations give $0/0$. There is no polarization-independent numerical quotient on that locus.

## 7. Mixed waves and the Maxwell control

For two incoming-normalized modes at the same positive frequency,
$$
 D(\psi_iD\bar\psi_j-D\psi_i\,\bar\psi_j)=(V_j-V_i)\psi_i\bar\psi_j .
$$
The potential difference is exponentially small at the horizon and $O(r^{-2})$ at infinity. Real-frequency Jost solutions and their first derivatives are bounded, with errors tending to zero in the plane-wave limits. Equal-direction oscillatory terms cancel in the Wronskian. Its endpoint values are $2i\omega(1-R_i\bar R_j)$ and $2i\omega T_i\bar T_j$. The integral divided by $2i\omega$ therefore gives the mismatch before the antipodal sign. [Radial.lean](lean/Radial.lean) checks the Wronskian derivative, finite-interval fundamental theorem and symmetric limit given both asymptotic Wronskians. It also checks the differential Darboux map given the factorized potentials. This is the antipodal defect for even $c$ in (1). For odd $c$ the signed difference must instead be used. The identities
$$
 2\operatorname{Re}(1-R_i\bar R_j-T_i\bar T_j)
     =|R_i-R_j|^2+|T_i-T_j|^2
$$
and its version with $R_j\mapsto-R_j$ also explain why unitarity alone is insufficient. Mixed modes can violate the law. This statement does not require every superposition to do so.

For the electromagnetic controls use $V=f\lambda/r^2$ for both parities. The axial Maxwell stress from contracting electric and magnetic field strengths gives the radial pair, up to a common angular factor,
$$\sigma_t=-(A zDv-B vDz)/r^2,\quad f\sigma_r=-(A b-Ba)zv/r^2,$$
where $A=\lambda_i(\lambda_j+\lambda_c-\lambda_i)/2$, $B=\lambda_j(\lambda_i+\lambda_c-\lambda_j)/2$. The angular derivative products follow from $2\nabla P_i\cdot\nabla P_j=\Delta(P_iP_j)+(\lambda_i+\lambda_j)P_iP_j$. The output source is $-4r(D\sigma_t+iW f\sigma_r)/\mu_c$. For common directions the incoming normalization is $K=-4i\omega(A+B)/(\lambda_c\mu_c)$ in these units. The control compares $\mathcal S/K$ and therefore eliminates the suppressed common factor. The mixed $(1,2)\to3$ and $(1,3)\to2$ cases test both matching signs. They use Einstein–Maxwell theory, separately from the vacuum result.
