# Technical notes on one-loop logarithms in four-dimensional Kerr–Newman–AdS thermodynamics

Jannik Schilling · 1 January 2027

## Scope

**These results describe first-order displacements of the smooth, local leading-log saddle potential.** They require the specified choice of ensemble, pressure, charge, volume and couplings. A critical point of this potential need not be a singularity of the finite-entropy partition function. The finite one-loop determinant, zero-mode normalization and the existence of stable saddles in the full gravitational path integral remain separate questions.

| Claim | Result | Decisive evidence |
|---|---|---|
| Pure gravity on neutral Hawking–Page (HP) | $C=212/45$ independent of spin, temperature decreases | Operator traces, Euler integral and action zero |
| Coupled photon and graviton, then three additional neutral Weyl fields | $c=137/60,\ 283/120$ | Symbolic 14-component trace with ghosts, Weyl half of a Dirac field |
| RN criticality | Relative $T_c L$ change $-cG\mathcal L/(54\pi Q^2)$. Absolute measured-$G$ ratio change $-cG\mathcal L/(24\pi Q^2)$ | Three independent stationarity conditions and pressure derivative |
| Charged rotating critical curve | $P_c,T_c$ increase and $v_c,P_cv_c/T_c,T_cL$ decrease at measured $G$. At Planck input $P_cv_c/T_c$ increases for both spectra while $T_cL$ still decreases | Two continuous covers of 4,096 intervals each. Separate metric differentiation at 64 interior spins |
| Neutral rotating endpoint | All five measured-$G$ shifts vanish. Classical ratio $0.41380489307502620846\ldots$ | Exact charge factor, isolated cubic root |
| Small/large coexistence | Higher temperature at fixed $P,J,Q\ne0$ and measured $G$ for $c>0$ | Global kernel inequality, including spins outside the series disk |
| Grand canonical HP | Lower temperature on the physical interior for the stated field contents at measured couplings | Closed expression with positive integral and 4,489 stress points per content and precision |
| Critical exponents | No shift in the analytic mean-field cusp | Nonzero unfolding determinant, quartic term and analytic perturbation |
| Literature | See the version-specific qualifications below. A factor is missing in (B.17) of 2210.16230 | Direct equation comparisons in §4 |
| Euler–Heisenberg (EH) | Correct linear coefficient $-1/384$. The magnitude ratio to the displayed decimal is $15625/1812=8.62\ldots$ | Equations (32), (33), (36), (38), (39) of 2009.05904v3, exact derivatives and two-sided Arb checks |

The metric, field equations, gauge-fixed fluctuation operators, heat-kernel normalization and thermodynamic prescriptions are physical inputs. The certificates test their consequences. The accompanying paper explains the sources and further equation checks.

## 1. Variables and ensembles

Write $\ell_P^2=G$, $\mathcal L=\log(L/\ell_P)$, $p=L^{-2}$, $\Xi=1-a^2p$, $H=r_+^2+a^2$. The coefficient $C$ multiplies $\mathcal L$ in $\log Z$. Uniform length scaling gives $C/2$ for a logarithm of area in Planck units. Replacing the scale logarithm by $\log A$ while changing shape can introduce a spurious singularity. Throughout, $T>0,\ |a|<L$ unless a limit is specified.

Use geometric units for the derivatives, with $M=m/\Xi^2,\ J=aM,\ Q=q/\Xi,\ S_g=\pi H/\Xi$. The physical entropy is $S_g/G$. Geometric $J$ includes a factor $G$, and $Q^2=GQ_{\rm phys}^2/(4\pi)$ in the electric normalization used here. In formulas for the critical ratio set $G=1$, or equivalently use geometric pressure $P=3p/(8\pi)$. With physical pressure $P_{\rm phys}=P/G$, the same dimensionless ratio uses $G P_{\rm phys} v/T$. Here $v=2(3V/4\pi)^{1/3}$, $V=\partial_P F$ with geometric free energy and fixed canonical charges. Other prescriptions for specific volume give different coefficients.

The classical mass parameter, temperature, horizon angular velocity relative to a nonrotating frame at infinity and electric potential obey

$$
2mr_+=H(1+pr_+^2)+q^2,\qquad
4\pi r_+H T=3p r_+^4+(1+pa^2)r_+^2-a^2-q^2,\quad
\Omega=\frac{a(1+pr_+^2)}H,\quad \Phi=\frac{qr_+}H.
$$

The exact first law, including the pressure term, and Smarr identity are checked in **thermo.py**. HP compares Gibbs energies at fixed $(T,\Phi,\Omega,L)$ with thermal AdS. The small/large transition compares canonical branches at fixed $P,J,Q$. Evaluating a first-order action correction on the unperturbed stationary family gives the first-order on-shell free-energy change, since the variations of the classical potential vanish there. This uses the smooth continuation in the entropy coordinate. A term proportional to the classical stationarity condition corresponds locally to a change of that coordinate. The coordinate displacement alone is convention dependent.

## 2. Curvature and integrated invariants

### 2.1 Direct tensor calculation

Use $z=a\cos\theta,\ D=r^2+z^2,\ \Delta=(r^2+a^2)(1+pr^2)-2mr+q^2,\ Z=(a^2-z^2)(1-pz^2)$. In the coframe
$(dr,dz,d\tau+z^2d\psi,d\tau-r^2d\psi)$ the metric is diagonal with entries
$(D/\Delta,D/Z,-\Delta/D,Z/D)$. The gauge potential is $-qr(d\tau+z^2d\psi)/D$.
**geometry.py** builds commutators and the Levi-Civita connection by the Koszul formula. It evaluates all bivector pair components, contracts them and checks Maxwell, Einstein, torsion, pair symmetry and Bianchi identities over $\mathbb Q(r,z,m,q,a^2,p)$. Removable coordinate degeneracies such as $a=0$ are taken after contraction.

For $\zeta=r-iz$, the resulting scalar identities are

$$
 R=-12p,\quad R^2=144p^2,\quad F^2=-2q^2\Re(\zeta^{-4}),\quad
 S_2=R_{\mu\nu}R^{\mu\nu}-R^2/4=4q^4/D^4,
$$
$$
 W^2=C_{\mu\nu\rho\sigma}C^{\mu\nu\rho\sigma}
 =48\Re\!\left[\left(\frac{-m+q^2/\bar\zeta}{\zeta^3}\right)^2\right],
 \qquad E_4=W^2-2S_2+R^2/6 .
$$

Here the complex square is taken **inside** the real part. In particular $D^6 W^2/48=m^2\Re(r+iz)^6-2mq^2\Re(r+iz)^5+q^4\Re(r+iz)^4$, where each real part applies to the indicated power. Kerr follows by setting $q=0$.

### 2.2 Boundary and radial integrals

For the induced metric at a large radius, the Gauss equation gives
$\sqrt{|h|}(1-\mathcal R_h/(4p))/(\sqrt p\,r^3)=1+3z^2/r^2-m/(pr^3)+O(r^{-4})$
in these coordinates. Subtract $L/3$ times this boundary density, including the independent angular Jacobian. The radial bulk primitive is $r^3/3+rz^2$. Thus
$$
 V_{\rm ren}=\frac{4\pi\beta}{3\Xi}(mL^2-r_+H).
$$
Dropping the common $2\pi\beta/\Xi$ and writing $r=r_+$, the other primitives give
$$
 \int (W^2-2S_2)=\frac{16(q^2-2mr)(q^2r-mr^2+ma^2)}{H^3},
 \qquad \int F^2=-\frac{4q^2r}{H}.
$$
The integrals here include the reduced volume measure. **integrals.py** solves for the odd rational angular primitive by matching coefficients, checks both derivatives, and uses the vanishing upper endpoint. Adding back the volume term gives $\int E_4=64\pi^2$ for a smooth nonextremal spherical horizon. The corresponding rescaled bulk result is zero on the punctured solution.

Define
$$
 K=\int_r^\infty dR\int_{-1}^{1}\frac{dx}{(R^2+a^2x^2)^3}
   =r^{-5}\kappa(u),\qquad u=a^2/r^2,
\quad
 \kappa(u)=\frac{3+2u+3u^2}{16u^2(1+u)}
 -\frac{3(1-u^2)}{16u^{5/2}}\arctan\sqrt u.
$$
It is positive, with $\kappa(0)=2/5,\ \kappa(1)=1/4$. Differentiating the closed form against the angular primitive verifies the radial integration. **stress.py** uses a second route. With $t=r_+/R,\ w=t|x|$, an even integrand $R^{-n}f(w)$ contributes $2r_+^{1-n}(1-w^{n-2})f(w)/(n-2)$ under the remaining integral for $n>2$. This removes the infinite endpoint. Arb complex quadrature checks $W^2,K,F^2$ at six parameter choices, including RN, neutral rotation, $a/r_+>1$, a rescaled $a=L$ limit and near-ultraspinning rotation.

## 3. Heat-kernel calculation and the neutral limit

The input operators are those of [David, Godet, Liu and Pando Zayas, §§5.1 and B](https://arxiv.org/pdf/2112.09444v2#page=26). The local basis is
$(4\pi)^2a_4=-a_E E_4+cW^2+b_1R^2+b_2RF^2$.
For a Laplace-type operator the traced numerator, omitting total derivatives in the adopted prescription, is
$$
 360(4\pi)^2 a_4=n(5R^2-2{\rm Ric}^2+2{\rm Riem}^2)
      +60R\,{\rm tr}E+180\,{\rm tr}E^2+30\,{\rm tr}\Omega^2.
$$

**operators.py** evaluates these matrix traces symbolically. In an orthonormal Euclidean frame the two skew blocks of $F$ have arbitrary strengths. On bivectors the general Weyl operator has two symmetric trace-free $3\times3$ blocks in the self-dual splitting. All ten Weyl parameters and both field strengths are free. Closure and co-closure leave 16 independent components of $\nabla F$. The symmetric metric sector has ten components, with trace reversal implementing the inverse field metric. A similarity transformation removes the square roots from the mixed photon blocks. Ghost mixing is triangular in the original ghost system. Its diagonal gives the signed double copy of vector and scalar traces. The computation compares polynomial coefficients, without a numerical fit. The local polynomial identity continues to Lorentzian signature. It assumes the published gauge fixing and measure.

| Field contribution | $a_E$ | $c$ | $b_1$ | $C_{\rm top}=4(c-a_E)$ | $k=4(c-6b_1)$ |
|---|---:|---:|---:|---:|---:|
| Coupled bosonic operator | 277/180 | 38/15 | 7/18 | 179/45 | 4/5 |
| Signed ghosts | −13/36 | −1/4 | −3/4 | 4/9 | 17 |
| Coupled total | 53/45 | 137/60 | −13/36 | 199/45 | 89/5 |
| One neutral Weyl field | 11/720 | 1/40 | 0 | 7/180 | 1/10 |
| Total plus three Weyl fields | 881/720 | 283/120 | −13/36 | 817/180 | 181/10 |

For the coupled Einstein–Maxwell calculation there is no residual $RF^2$, independent $F^4$, Weyl–Maxwell or derivative term outside this basis. In the vacuum calculation the photon fluctuation and its scalar ghost are removed before tracing. With $X={\rm Riem}^2$ and $\Lambda=-3p$ the two contributions to $180(4\pi)^2a_4$ are $190X-120\Lambda^2$ and $22X-1968\Lambda^2$. Their sum gives $C_{\rm top}=212/45,\ k=87/5$. On an Einstein background $X=E_4$.

Combining the integrated densities gives, for the listed fields,
$$
 C=C_{\rm top}-\frac{k\beta}{2\pi\Xi L^4}(mL^2-rH)
     +\frac{c\beta q^4}{\pi\Xi}K .
$$
This is a rearrangement of known heat-kernel results, also developed in [Karan and Punia](https://arxiv.org/pdf/2210.16230v2), [Karan, Punia and Biswas](https://arxiv.org/pdf/2403.11823v2) and [Bobev et al.](https://arxiv.org/pdf/2312.08909v2). The neutral shape term is $-kGI/(\pi L^2)$ for classical Euclidean action $I$. It vanishes on $r=L$ at every spin. Away from this surface it runs with the Einstein normalization. Keeping the measured couplings fixed absorbs that term. For charged comparisons one must specify the gauge normalization and physical charge as well.

At fixed $(T,\Omega)$ differentiation gives a shape entropy shift divided by the classical entropy of $kG\mathcal L/(\pi L^2)$. At fixed energy and angular momentum the corresponding shape factor is multiplied by $-I/S$, bounded between $-1$ and $1/3$ for $r^2\ge |a|L$. The two polynomial gaps are in KNAdS4OneLoop.lean. At fixed radius with $3r^2>L^2$, multiplying the neutral shape function by $\Xi$ gives the finite limit $(r^2+L^2)(r^2-L^2)/[L^2(3r^2-L^2)]$. This controls the log term only. Thermal gas poles make the fast-rotation HP limit nonuniform.

For ordinary Kerr–AdS the isoperimetric excess is $\mathcal R^6-1=z_*^2/[4(1+z_*)]$ with $z_*=a^2(1+pr^2)/(r^2\Xi)$. The separate rescaled, recompactified geometry has $\mathcal R^6=r^2/(r^2+L^2)<1$. Its bulk Euler contribution vanishes. Possible cusp terms and the constrained thermodynamic volume remain open. For the proposed bare bulk correction with $\eta=kG\mathcal L/(\pi L^2)$, $-\log(1+x)+\eta(x-2)$, $x=L^2/r^2\in(0,3]$, convexity bounds it by the endpoint chord and it stays negative for $0\le\eta<\log4$. Interpret this linearization perturbatively. Entropy versions of refined area inequalities depend on additive topological constants and on ensemble. This calculation gives no general quantum isoperimetric theorem.

## 4. Direct tests of the printed equations

These comparisons apply to the cited arXiv versions. They do not establish author intent, whether an erratum already exists, or identity with every journal edition. **sources.py** records TeX member digests, equation labels and line numbers. For the EH cubic and expansions it also asserts literal formula matches after whitespace removal. The mathematical tests use independent, human-checked transcriptions. See **certificates/integrals.json** for the residuals with the convention printed minus corrected.

Let $r=r_0,\ A=a^2,\ R=r^2,\ D=L^2,\ H=R+A,\ B=D+A+6R,\ d=\ell_2^2=DH/B$.
Define $Y=A(R-D)+R(D+3R)=Dq^2$ at extremality. For the finite part at fixed $a,q,L$, $r_+=r+2\pi d T+O(T^2)$ and $m'(r)=0$. After removing the term linear in $\beta$, integrating a density at the lower endpoint gives $-d/(4\Xi)$ times its angular integral weighted by $r^2+a^2x^2$, in units $16\pi^2$. Thus the normalized $R^2$ integral is
$$
 I_{R^2}=-24d(3R+A)/(\Xi D^2),\qquad
 I_{W^2}=4-I_{R^2}/6-(2d q^4/\Xi)\int_{-1}^1(R+Ax^2)^{-3}dx .
$$
This use of $R^2$ as a curvature invariant is distinct from the shorthand $R=r^2$ inside the formulas. The finite part prescription does not determine the near-extremal soft-mode logarithms.

1. **[2112.09444v2, (3.47)](https://arxiv.org/pdf/2112.09444v2#page=18).** Inside the numerator the arctangent contribution has $-3c H Y^2\arctan(a/r)$. The finite-part integral requires $H^2$ in place of $H$. The printed term is two powers of length short. With this repair the entire numerator, including the $b_2$ magnetic-charge dependence, agrees identically. The dyonic extension uses the electric/magnetic duality replacement $q^2\mapsto q_e^2-q_m^2$ for the even part of $F^2$, with total $q^2=q_e^2+q_m^2$ in the metric. The independent electric expression in (4.45) of the next paper passes without repair.
2. **[2403.11823v2, (4.45)–(4.46)](https://arxiv.org/pdf/2403.11823v2#page=44).** The Kerr specialization has $A(D-R)=R(D+3R)$. The bracket in (4.46) must be $1-A/R-(A+3R)/D=-2(A+3R)/D$. The omitted term is $-A/R$. The resulting coefficient equals (4.45) at zero charge and equals $C_{\rm top}+k\sigma^2(2+3\sigma)/(1+6\sigma+6\sigma^2)$ with $\sigma=H/(D-A)$.
3. **[2210.16230v2, (B.16)](https://arxiv.org/pdf/2210.16230v2#page=55) and [the Kerr line of (4.22)](https://arxiv.org/pdf/2210.16230v2#page=32).** Subtract $12d A/[R(D-A)]$ from the printed $R^2$ integral and $b_A$ times that amount from the displayed coefficient. The earlier general expression for this invariant in (4.21) agrees with the finite part. The corrected Kerr coefficient passes separately for the $b_A$ and $c_A$ terms.
4. **[2312.08909v2, (4.32)–(4.35)](https://arxiv.org/pdf/2312.08909v2#page=31).** Per signed species the shape dependence is $C(s)-C(0)=2(c-6b_1)s^2/(1+s)^2$. Interpret $C$ as the coefficient in $\log Z$ per [(3.2)](https://arxiv.org/pdf/2312.08909v2#page=11). For $F=-\log Z$ and $C_T=-48F''(0)/\pi^2$ see [Bobev, Bueno and Vreys, §2 and (3.8)](https://arxiv.org/pdf/1705.00292v2). The [M2 dictionary (3.3)](https://arxiv.org/pdf/2312.08909v2#page=12) gives $L^2/G\sim N^{3/2}$. The $\log N$ coefficient is $144(c-6b_1)/\pi^2$, compared with $192(6b_1-c)/\pi^2$ in (4.34). This is a convention-dependent consistency check with a squashing-independent nonlocal contribution. For $L^2/G\sim N^\nu$ the multiplier is $96\nu$. The cancellation condition (4.35) survives.

**Additional discrepancy in [2210.16230v2, (B.17)](https://arxiv.org/pdf/2210.16230v2#page=56).** Independently of the $R^2$ issue, the printed Kerr Weyl integral equals $\Xi I_{W^2}$. Divide it by $\Xi$. A physical extremal witness is $R=1,A=2,D=5$, with $\Xi=3/5$. Equation (B.16) gives 0 instead of $-120/13$. Equation (B.17) gives $216/65$ instead of $72/13$. With both repairs $72/13-120/(6\cdot13)=4$, the required normalized Euler integral. The $c_A$ term of (4.22) already uses the correct normalization. Applying a second Weyl repair there would introduce an error.

### 4.1 Euler–Heisenberg check against the printed decimal

[Magos and Bretón, 2009.05904v3, (31)–(32)](https://arxiv.org/pdf/2009.05904v3#page=9) give
$$
 \pi P=\pi T/v-1/(2v^2)+2Q^2/v^4-8a_{\rm EH}Q^4/v^8 .
$$
Here $a_{\rm EH}$ is unrelated to spin. Put $X=v_c^2/Q^2,\ e=a_{\rm EH}/Q^2$. The two pressure derivatives recover $X^3-24X^2+448e=0$ and the [exact expressions (33), (36)](https://arxiv.org/pdf/2009.05904v3#page=10). On the Maxwell-connected root, $X(0)=24$ and the cubic derivative is 576. Hence
$$
 X=24-\frac79 e-\frac{49}{972}e^2+O(e^3),\qquad
 \rho_c=\frac{X^3/2-6X^2+56e}{X^3-8X^2+64e}
 =\frac{21(X-8)}{16(3X-16)}
 =\frac38-\frac{e}{384}-\frac{23e^2}{82944}+O(e^3).
$$
The exact rational ratio also follows from [Li, Guo and Liang, 2111.10812v5, (10)](https://arxiv.org/pdf/2111.10812v5#page=2) with their $c=1-8/X$. The relative slopes for $P_c,v_c,T_c$ are $7/432,-7/432,1/144$, respectively. On [page 12, (38)–(39)](https://arxiv.org/pdf/2009.05904v3#page=12), the authors retain only the zeroth order for $v_c$, give $a_{\rm EH}/(432\pi Q^3)$ in $T_c$ where $a_{\rm EH}/(432\sqrt6\pi Q^3)$ is required, and display the ratio coefficients $-3.02\times10^{-4}$ and $+2.22\times10^{-4}$. The pressure slope is correct.

The magnitude ratio is exactly $(1/384)/(302/10^6)=15625/1812$ **relative to the rounded printed decimal**. “8.6” is an approximation. The quadratic coefficient even has the opposite sign in the expansion of their displayed model. A microscopic calculation at that order would also need any omitted higher EH operators. The first-order map follows by equating $-a_{\rm EH}Q^4/(40r^5)$ with $-2cG\mathcal L Q^4/(5\pi r^5)$. Thus $a_{\rm EH}=16cG\mathcal L/\pi$. This match concerns static electric RN thermodynamics. **stress.py** brackets the cubic on $[23,25]$ for small positive and negative $e$. Two-sided finite differences check the exact derivatives numerically, with negative $e$ used only for analytic continuation.

## 5. Critical response

### 5.1 Static charged case

For $Q>0$, $r_c=\sqrt6Q,\ L_c=6Q,\ T_0=1/(3\sqrt6\pi Q),\ P_0=1/(96\pi Q^2)$. The classical ratio is $3/8$, as in [Kubizňák and Mann](https://arxiv.org/abs/1205.0559v2). Set $R=r/r_c,\ D=P/P_0,\ \theta=T/T_0,\ \epsilon=G\mathcal L/(\pi Q^2)$. The dimensionless reduced potential $F/r_c=F_0+\epsilon F_1$ is
$$
 F_0=R/2+1/(12R)+DR^3/12-\theta R^2/3,\quad
 F_1=\frac{kD}{72}\left(R/2+\frac1{12R}-\frac{DR^3}{12}\right)
 -\frac{c}{540R^5}-\frac{C_{\rm top}\theta}{18}.
$$
Pressure derivatives of $\mathcal L$ itself lack the log enhancement and are excluded consistently. Linearizing the first three $R$-derivatives at $(1,1,1)$ gives the matrix and source
$$
 \begin{pmatrix}1/4&-2/3&0\\1/2&-2/3&0\\1/2&0&2\end{pmatrix}
 \begin{pmatrix}p_1\\t_1\\r_1\end{pmatrix}
 =-\begin{pmatrix}k/432+c/108\\-k/216-c/18\\-k/72+7c/18\end{pmatrix}.
$$
For $v$, the explicit pressure derivative adds $5k/216$ to $r_1$. Omitting it changes the Planck-input answer.

| Observable | Relative change divided by $\epsilon$ |
|---|---:|
| $P_c$ | $(28c+3k)/108$ |
| $T_c$ | $(8c+k)/72$ |
| radial coordinate | $-7c/27$ |
| $v_c$ | $(-56c+5k)/216$ |
| $\rho_c=P_cv_c/T_c$ | $(k-3c)/27$ |
| $T_cL_c$ | $-c/54$ |

Measured $G$ sets $k=0$ in this comparison. Multiplying the relative ratio change by $3/8$ gives the absolute prediction $3/8-c\epsilon/24$. The two Planck-input relative slopes are $73/180$ and $49/120$, both positive. $T_cL_c$ loses the $k$ term identically since $\delta L/L=-\delta P/(2P)$. Scheme independence here refers to this Newton normalization at leading log and fixed charge convention. It makes no claim about arbitrary finite effective couplings or redefinitions of thermodynamic volume.

### 5.2 Rotating locus and unfolding

Write $A=S_g/\pi$. The exact enthalpy reads
$$
 4M^2=(A+Q^2+p A^2)^2/A+4J^2(1/A+p).
$$
Choose length units with $A_c=1$. Use $t=A/A_c,\ s=p_c A_c,\ x=Q^2/A_c,\ y=4J^2/A_c^2$. At the classical cusp $g=4M^2$ has $g'''=0,\ 2gg''-g'^2=0$ with derivatives in $t$ at fixed $p,J,Q$. These give
$$
 y=s^2-x^2,\qquad
 D_0+B x-A_0 x^2=0,
$$
$$
 D_0=(1+2s+2s^2)(8s^3+10s^2+2s-1),\
 B=4s(6s^2+8s+3),\quad A_0=4s^2(4s+3).
$$
The stable evaluation is $x=-2D_0/(B+\sqrt{B^2+4A_0D_0})$. At $x=s$ the polynomial is $(1+2s)^3(6s-1)$. On the physical interval the polynomial increases in $x$ for $0\le x\le s$. Its endpoints select $1/6\le s\le s_K$, where $s_K=0.21878244854069470649\ldots$ is the unique positive zero of the cubic in $D_0$. For completeness, on $s<1/6$ the upper value is negative. Above $s_K$ both endpoint values are positive and concavity precludes a root. Arb verifies $dx/ds<0$, so $\sqrt y/(2x)=|J|/Q^2$ covers the entire half-line once, with Kerr as the endpoint. Classical uniqueness, positivity and coexistence are credited to [Lee, Lee and Thakur, 2610.24978](https://arxiv.org/pdf/2610.24978v1#page=10).

The exact classical Kerr scales with this volume prescription were already obtained by [Wei, Cheng and Liu, 1510.00085v2, (36)–(38)](https://arxiv.org/pdf/1510.00085v2#page=6). In (39) their equality $V_c=\pi v_c^3/6$ implies $|J|^{3/2}$ scaling, correcting the printed approximate expression.

For $h=t-1$, $M=M_0+M_1h+M_4 h^4+\cdots$ with $M_1=(1+4s+2sx+2s^2)/(8M_0)$, $M_4=s^2/(8M_0)$. Hence $b=M_4/M_1$ ranges from $1/64$ at RN to $0.02428672\ldots$ at Kerr. Indeed $1/b=1/s^2+(4+2x)/s+2$ decreases since $x\ge0$ and $dx/ds<0$. To see the quartic coefficient directly, the $h^4$ term of $g$ comes from $(x^2+y)/t$, and $M_2=M_3=0$.

For relative pressure change $d$, use $p=s(1+d)$ in these units. The measured perturbation is $c x^2 G\mathcal L/S_{g,c}$ times
$$
 H(t,d)=-\frac{(1+u)^3\kappa(u)}{t^{5/2}\sqrt{1+(1+pt)u}},
 \qquad u=\frac{y}{(t+x+pt^2)^2}.
$$
The dependence on $t$ matters when differentiating the free energy. The correction has no explicit bath-temperature dependence. Let $D_j=[h^j]\partial_d M,\ H_j=[h^j]H$ at $d=0$, and evaluate constant derivatives at $h=d=0$. In the same units, after removing $cx^2$, the shifts are
$$
 d_P=-H_2/D_2,\qquad d_T=(H_1+D_1 d_P)/M_1,\qquad
 d_S=-(H_3+D_3d_P)/(4M_4),\qquad
 d_v=(H_d+M_{dd}d_P+D_1d_S)/(3D_0^{(M)}).
$$
Here $D_0^{(M)}=\partial_d M(1,0)$, distinct from the critical polynomial constant. The remaining combinations are $d_\rho=d_P+d_v-d_T,\ d_{TL}=d_T-d_P/2$. Example at $s=0.195$, restoring $x^2$ per unit $cG\mathcal L/S_{g,c}$, gives $0.24192950694,\ 0.10928669533,\ -0.41816284183,\ -0.20866508156,\ -0.07602226995,\ -0.01167805814$ in order $P,T,S_{\rm coordinate},v,\rho,TL$.

The running term is $k G\mathcal L\,p(M-2p M_p)/(2\pi)$, as checked against the metric. It is the first variation of an overall mass rescaling and a change of pressure argument. Per $k G\mathcal L/S_{g,c}$ it adds $s,s/2,0$ to $P,T,S_{\rm coordinate}$ and $sM_0/(6D_0^{(M)})$ to $\rho$. This proves the $T_c L_c$ cancellation at every spin. At $Q=0$, $x^2=0$ and the measured perturbation has only the constant entropy offset. The charge-dependent response vanishes identically.


### 5.3 Why the boxes certify a continuum

**curve.py** bisects the Kerr cubic in exact rationals, starting with $[218782,218783]/10^6$. The 4,096 equal closed cells start at $1/6$ and end at the upper rational bracket endpoint. Each ball contains the exact cell, including both boundaries. The very small excess beyond Kerr is harmless because only the analytic charge-divided response is used there. The exact sign of $x$ on the physical part follows from the quadratic. A separate endpoint evaluation sets $x=0$. The two precisions repeat the same proof with different rational endpoint brackets.

The binomial expansion under the integral gives
$$
 \kappa(u)=\sum_{n\ge0}(-1)^n\frac{(n+1)(n+2)}{(2n+1)(2n+5)}u^n .
$$
The two denominator factors come respectively from angular and radial integration. To bound omitted **derivatives**, take the complex polydisk $|h|,|d|\le1/8$. The program checks $0<s<0.22,\ |y|<0.05,\ x>-0.001$. Then $\Re(t+x+s(1+d)t^2)>0.874$, since $\Re[(1+d)t^2]\ge 2-(9/8)^3>0$. Thus $|u|<1/12$, the two square roots are analytic on the chosen branches, and the magnitude of the prefactor of $\kappa$ is below 3. The absolute series coefficients are below one. The omitted potential is bounded by $4\cdot8^{-N}$, so Cauchy's inequality bounds a coefficient of total degree $j$ by $4\cdot8^{j-N}$. This is added as an Arb radius, including for the pressure derivative. $N=96,181$ at 256 and 512 bits.

Critical identities for $M_1,M_2,M_3,M_4$ tighten the square-root series after checking overlap. A direct, untightened interval evaluation lost the ratio sign to dependency overestimation near RN. The final proof uses the exact critical reduction. It checks $M_4,D_2,M_1,\partial_d M>0$, the five signs, the Planck-input sums and the slopes along the critical locus. The arctangent expression in metric variables supplies a second check of all six shifts, including the entropy coordinate, at 64 separated points per precision. All 384 comparisons per run overlap with radii less than $2^{65-\mathrm{bits}}$.

| Quantity | Conservative lower bound from both covers |
|---|---:|
| $d_P,\ d_T$ | 50.26, 23.57 |
| $-d_v,\ -d_\rho,\ -d_{TL}$ | 38.85, 12.03, 1.48 |
| Planck-input relative ratio response including $c x^2$ and $k$, EM and EM + 3 Weyl | 2.418, 2.434 |
| $M_{hhhh}, M_{hhd}$ | 0.1249, 0.0624 |
| $d(\rho_0^3)/ds,\ -dx/ds$ | 0.335, 2.616 |

The first two rows have the common $c x^2$ removed. They must be multiplied by that factor before inferring a physical magnitude. The classical ratio is $\rho_0=3s(2\partial_d M/s)^{1/3}/(4M_1)$. The positive derivative of its cube proves monotonicity on the full locus. The endpoint enclosures therefore bound its range sharply.

## 6. Two different temperature shifts

### 6.1 Coexistence at fixed canonical data

Write the charge-dependent energy correction as $-cG\mathcal L Q^4\mathcal K/\pi$, with $\mathcal K=\Xi^3 K>0$. In entropy variables this kernel is
$A^{-5/2}(1+u)^3\kappa(u)/\sqrt{1+(1+s)u}$, now with $s=pA,\ x=Q^2/A,\ u=4J^2/(A+Q^2+pA^2)^2$.
Set $e=-d\log\kappa/d\log u$, continued to zero, and $h=(1+2s)/(1+x+s)$. The integral makes $e$ a weighted average of $3u w/(1+u w)$ for $0\le w\le1$, so $0\le e\le 3u/(1+u)$. Exact differentiation gives
$$
 \frac{d\log\mathcal K}{d\log A}=
 -\frac52-2h\left(\frac{3u}{1+u}-e\right)
 +\left(h(1+s)-\frac{s}{2}\right)\frac{u}{1+(1+s)u}<-1 .
$$
Indeed $h(1+s)\le1+2s$, and the last term is bounded above by $(1+3s/2)/(1+s)<3/2$. This argument uses the integral even where the critical-curve series would diverge. At $S_l>S_s$, equality of perturbed free energies requires
$$
 \delta T=\frac{\delta F_l-\delta F_s}{S_l-S_s}>0
$$
for $Q\ne0,\ c>0,\ \mathcal L>0$, in consistent geometric units. The constant entropy offset cancels. For neutral holes the shift is zero at measured $G$. This statement assumes the two canonical saddles exist and can coexist. It does not exclude superradiant or discharge instabilities.

An independent RN check sets $L=1,\ z=|Q|/L$. The two radii have product $z$ and sum $\sqrt{1-2z}$ in these units. Polynomial remainder reduction checks stationarity, equality of classical potentials and the corrected slope. Restoring dimensions gives
$$
 \frac{\delta T}{T}=\frac{G\mathcal L}{\pi L^2}
 \left[\frac{2c(1-7z+11z^2)}{5z(1-2z)}+\frac{kz}{2(1-2z)}\right].
$$
The first numerator polynomial is at least $5/36$ for $0<z\le1/6$. The endpoint denotes a limit of distinct saddles. This fixed-pressure slope need not equal the temperature change of the moving critical endpoint.

### 6.2 Hawking–Page at fixed potentials

Thermal AdS is assigned zero local coefficient in the [same subtraction prescription](https://arxiv.org/pdf/2112.09444v2#page=14). The black-hole Gibbs zero implies
$$
 q^2=\frac{(1-r^2/L^2)H^2}{r^2-a^2},\qquad f=\Phi^2=\frac{1-R}{1-u},\qquad R=r^2/L^2,\quad u=a^2/r^2.
$$
Use the subluminal physical branch $0\le f<1,\ 0\le u<R\le1$. There $1-\Omega^2L^2=(R-u)(1-Ru)/[R(1+u)^2]$ and $T_{\rm HP}=r(1-f)/(\pi H)$. For fixed $f$, $R=1-f+fu$ and $|\Omega|L=\sqrt{u/R}(1+R)/(1+u)$ increases continuously from 0 to 1. Indeed twice its logarithmic derivative with respect to $u$ is $(1-f)[1/(uR)-4/((1+R)(1+u))]>0$ in the interior. This parametrizes the whole open potential domain, including the axes by continuity.

Substitution into the full action yields
$$
 C_{\rm HP}=C_{\rm top}
 +\frac{-k(1-R)/2+c(1-R)^2(1+u)^3\kappa(u)/[R(1-u)]}{1-\Omega^2 L^2},
 \qquad
 \frac{\delta T_{\rm HP}}{T_{\rm HP}}=-\frac{G\Xi\mathcal L}{\pi H} C_{\rm HP}.
$$
The slope follows from $\partial_T F=-S$. Measured couplings remove the $k$ term, leaving a strictly positive coefficient for both field contents. Neutral Kerr has $r=L,\ w=\sqrt{1-\Omega^2L^2}=(L^2-a^2)/(L^2+a^2)$, $T_{\rm HP}=(1+w)/(2\pi L)$. Pure gravity gives $\delta T/T=-(212/45)G w\mathcal L/(\pi L^2)$.

For Planck input the EM coefficient at rest is $(4416f^2-5995f+1990)/[450(1-f)]$, negative for example at $f=2/3$. At fixed $0<f<1$ the fast-spin bracket has sign $-k+4cf<0$ for both contents, using $\kappa(1)=1/4$. This is an asymptotic sign of the log coefficient. Near the limiting velocity a uniform one-loop expansion of all phases has not been established. The stress grid in $(u,f)$ uses $i/64$ for $0\le i<64$ and $1-2^{-j}$ for $j=12,24,32$ on each axis. Both runs give 3,695 and 3,683 negative Planck-input values, respectively, out of 4,489 per content. These counts depend on the grid and carry no area interpretation.

## 7. Critical exponents, rounding and the electron

The Jacobian of the three stationarity conditions with respect to the temperature field, pressure and entropy coordinate has nonzero determinant proportional to $-M_{hhd}M_{hhhh}$. The log kernel is analytic locally for positive entropy, including the regular $u=0$ limit. The implicit function theorem preserves a nearby ordinary cusp for sufficiently small perturbations. After analytic field mixing the leading terms are $b h^4+\tau h^2-H_{\rm field}h$ with $b>0$. The two minima split as $(-\tau)^{1/2}$, the susceptibility grows as $|\tau|^{-1}$, the critical isotherm is cubic and the minimized singular free energy is quadratic in $\tau$. Thus $(\alpha,\beta,\gamma,\delta)=(0,1/2,1,3)$ in mean field. No claim follows about new critical phenomena from additional gapless modes.

[Anand and Cheng, 2609.24344](https://arxiv.org/pdf/2609.24344v1#page=7) treat quartic soft modes and crossover in reduced ensembles. In the action of size $S=S_g/G$, rescaling $h$ by $S^{-1/4}$ gives thermal and field widths $S^{-1/2}$ and $S^{-3/4}$. Smooth log displacements are of order $\mathcal L/S$ on fixed-shape semiclassical rays. Even relative to the narrower width the shift scales as $\mathcal L S^{-1/4}\to0$. It is hidden by the rounding. For separated first-order saddles with extensive entropy contrast the width is instead of order $1/S$. Resolving a line displacement also requires metastability and control of the other contributions.

A single quartic integral with a regular, common measure contributes $S^{-1/4}$ versus the Gaussian $S^{-1/2}$. The relative enhancement $\tfrac14\log S$ would give $+\tfrac12\mathcal L$ under uniform scaling. The absolute gravitational measure, constraints, other zero modes and determinant normalization are not fixed by this power count. No absolute coefficient for the full critical $\log Z$ follows. A positive convergent finite-size canonical sum is continuous on its domain of convergence. The Gaussian approximation at a vanishing quadratic eigenvalue cannot establish a discontinuity of that free energy.

For the static electric estimate use [the weak-field EH Lagrangian, (2.1)](https://arxiv.org/pdf/hep-th/0701185v1#page=6), whose electric quartic term is $\lambda E^4$, $\lambda=2\alpha^2/(45m_e^4)$. At fixed displacement $\mathcal D$ the energy density changes by $-\lambda\mathcal D^4$. Integrating outside the horizon with $\mathcal D=Q/(\sqrt{4\pi G}\,r^2)$ gives $a_{\rm EH}=2\lambda/(\pi G)$. Thus at the RN point
$$
 \chi=\frac{eE_h}{m_e^2}=\frac{\sqrt\alpha\,\bar\lambda_e^2}{6\ell_P |Q|},
 \qquad \frac{\delta T_c}{T_c}=\frac{\alpha\chi^2}{45\pi},\quad
 \delta\rho_c=-\frac38\frac{\alpha\chi^2}{45\pi}.
$$
Using [nominal CODATA constants](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) gives the following scale check. The Arb radii describe arithmetic only.

| $\chi$ | $\lvert Q\rvert$ in m | EH relative temperature shift | gravitational EM log | $S^{-3/4}$ | EH/log |
|---:|---:|---:|---:|---:|---:|
| 1 | $1.314\,10^8$ | $5.16\,10^{-5}$ | $1.23\,10^{-85}$ | $4.77\,10^{-66}$ | $4.20\,10^{80}$ |
| 0.1 | $1.314\,10^9$ | $5.16\,10^{-7}$ | $1.26\,10^{-87}$ | $1.51\,10^{-67}$ | $4.10\,10^{80}$ |
| 0.01 | $1.314\,10^{10}$ | $5.16\,10^{-9}$ | $1.29\,10^{-89}$ | $4.77\,10^{-69}$ | $4.01\,10^{80}$ |

The first row extrapolates to the Schwinger scale. Controlled use requires $\chi\ll1$, long wavelengths and a sufficiently long-lived charged saddle. At $\chi=0.1$, $\delta\rho_c\simeq-1.94\,10^{-7}$. Treating three neutrinos as massless at these lengths is a formal matter-content example. This comparison does not fix a rotating electron correction, which involves different tensor contractions.

## 8. Certification boundary

- **Exact arithmetic.** Four symbolic verifiers run on two machines gave byte-identical JSON. The 163 zero-residual checks are supplemented by branch, endpoint, rank and inequality assertions. The two Arb precisions share implementation, so agreement alone would not exclude a common error. Independent differentiation, quadrature and the analytic tail bound address different failure modes.
- **Lean.** 203 named theorems under Lean 4.37.1, with all dependencies inspected. The 117 statement mutations produced proof failures at their own locations with the same proof text. This tests sensitivity. Rejection by a particular proof does not constitute a formal disproof of every mutated statement. Lean covers the rational reductions and sign implications, including the EH ratio, the extra Weyl factor, charge kernel bound, local normal form and HP sign. It does not construct the differential geometry, integrate the functional determinant, formalize the complex Cauchy estimate or certify Arb's implementation. The continuum rotating sign bounds rely on the interval programs.
- **Physics.** Only the local leading logarithm in the declared effective theory is calculated. Finite Wilson coefficients, Gauss–Bonnet constants, nonlocal and zero-mode terms, near-extremal logarithms, field thresholds, discharge, additional saddles and changes of ensemble can affect physical comparisons. Varying $P$ compares different AdS theories. Coupling cancellations in other spectra may remove the shifts. The thermodynamic limit and finite-size partition function must be distinguished.
- **Coverage.** The distributed algebraic checks also reproduce twelve additional negative tests on previously unaltered statements. Four use a shorter proof ending. The independent adaptive interval subdivision described in the paper is a supplementary check outside the distributed programs.
