# Local quantum theory and the trace test

Use signature $-+++$, $R(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$ and $P=\Box-\xi R$. The unindexed scalar $R$ denotes scalar curvature. We consider $N\ge1$ independent real, massless Klein–Gordon fields, all minimal ($\xi=0$) in [the energy inequality](QEI.md), all conformal ($\xi=1/6$) in the trace and homogeneous tests below. Entanglement between species is allowed. The classical source is separately conserved. A solution must obey the whole tensor equation $G_{ab}=8\pi G(T^{cl}_{ab}+T^Q_{ab})$. We specify the effective source including the finite local terms below. No use is made of a sufficiency theorem for the null or trace components.

## State and renormalization conventions

We use the local Hadamard expansion as the **definition** of the short distance state class. Each two-point distribution $W$ is of positive type, Hermitian, a bisolution and has the canonical antisymmetric part fixed by the field commutator (the causal propagator with the canonical equal time normalization). In a sufficiently small convex causal neighborhood take
\[
 8\pi^2 W = U/\sigma_+ + V^{(j)}\log(\sigma_+/\ell^2)+w_j,\qquad
 V^{(j)}=\sum_{i=0}^j v_i(x,y)\sigma^i .
 \tag{1}
\]
Here $\sigma$ is half signed squared geodesic distance, future time difference has prescription $t-t'-i0$, and $\ell$ is a fixed length, e.g. $H_f^{-1}$. In local inertial coordinates the leading two-point function is $1/(4\pi^2(|\Delta{\bf x}|^2-(\Delta t-i0)^2))$, obtained by angular integration of $e^{-ip\Delta t+i{\bf p}\cdot\Delta{\bf x}}/(2p(2\pi)^3)$ with damping $e^{-\epsilon p}$. The expansion is taken to arbitrarily high finite differentiability by increasing $j$. For definiteness take $w_j$ at least $C^6$ when used below. The imaginary part of $w_j$ is state independent. We need neither convergence of the series nor a construction of states on every spacetime. The state axioms and the choice of finite couplings are inputs. Below we derive the geometric coefficients, Ward identity and inequalities we use.

### Transport

Let $D=\sigma^{;a}\nabla_a$ in $x$ and $d=\Box\sigma-4$. In normal coordinates $z$ based at $y$, $D=z\cdot\partial_z$ and $2\sigma=|\nabla\sigma|^2=z^2$ by the endpoint variation of the geodesic energy. Thus $d=D\log J$ for the volume density $J$ divided by its value at the origin. Put $U=J^{-1/2}$. The coefficients used in (1) satisfy
\[
 (2D+d)U=0,\quad (2D+2+d)v_0=-PU,\qquad
 i(2D+2i+2+d)v_i=-Pv_{i-1}\quad(i\ge1).
\]
Indeed applying $P$ to the first term gives $PU/\sigma$ after cancellation of the double pole. Applying it to the logarithm gives $PV^{(j)}\log(\sigma/\ell^2)+(2D+2+d)V^{(j)}/\sigma$. Cancelling the pole and successively cancelling each power times the logarithm gives the displayed equations. For $(D+n+d/2)b=f$ with $n>0$ the unique regular solution is $b(z)=U(z)\int_0^1 t^{n-1}(f/U)(tz)dt$.

Here are details justifying exchange of the two arguments. Along the joining geodesic the Jacobi matrix solves $M''+\mathcal R M=0$ in parallel frames with $\mathcal R X=R(X,\dot\gamma)\dot\gamma$, by commuting geodesic and variation derivatives. With $M(0)=0,M'(0)=I$, the volume density ratio is $\det M(1)$ by differentiating the exponential map. The reversed matrix with data $0,-I$ at 1 has value $M(1)^*$ at 0 by constancy of the Wronskian, since $\mathcal R$ is self-adjoint. Thus $U$ is symmetric. For the other coefficients use a purely formal series
\[
 K=t^{-2} e^{-\sigma/(2t)}\sum_{n\ge0} t^n a_n,\qquad
 a_0=U,\quad (D+n+d/2)a_n=P_x a_{n-1}.
\]
Substitution gives $(\partial_t-P_x)K=0$. The series $(P_x-P_y)K$ solves the same equation. Its $t^{-2}$ and $t^{-1}$ coefficients **inside** the common prefactor vanish by the two distance and transport identities. Its constant coefficient vanishes at coincidence, since $[P_x U]=[P_y U]$ and both $D$ and $d$ vanish there. The transport recursion forces the whole difference to vanish. Interchanging $x,y$ and using uniqueness proves symmetry of $a_n$, hence of $v_i=(-1)^{i+1}a_{i+1}/(2^{i+1}i!)$. Brackets denote coincidence. No heat-flow assumption on a Lorentzian space enters.

### Conserved tensor

Use the real symmetric remainder $w=\Re w_j$ and write $v=[v_1]$. At spacelike separation, taking the field equation through first order gives
\[
 P_x w=-(6+d)v_1-2D v_1+O(|z|^2),\qquad
 [P_x w]=-6v,\quad [\nabla_{b'}P_x w]=-2\nabla_b v .
\]
For the last equality $[\nabla_{b'}v_1]=[\nabla_b v_1]=\nabla_b v/2$ by symmetry, and $[\nabla_{b'}D v_1]=-[\nabla_b v_1]$. Smooth jets are determined on the open spacelike cone. Terms from the last truncated logarithm vanish to the required order. Polarize the classical expression
\[
 T_{ab}[\phi]=\phi_a\phi_b-\tfrac12g_{ab}|\nabla\phi|^2+
 \xi(G_{ab}+g_{ab}\Box-\nabla_a\nabla_b)\phi^2
\]
by replacing $\phi_a\phi_b$ by $[\nabla_a\nabla_{b'}w]$ and $\phi^2$ by $[w]$. Denote this by $T[w]$. Define per species
\[
 T^{\rm ren}_{ab}=(T_{ab}[w]+2v g_{ab})/(8\pi^2).
 \tag{2}
\]
Indeed the classical divergence is $(P\phi)\nabla_b\phi$ by commuting the derivatives on $\nabla_b\phi^2$ and using $\nabla^aG_{ab}=0$ (twice contracting the cyclic identity from the Jacobi identity for derivative commutators). Thus the polarized divergence is $[\nabla_{b'} P_x w]$. These polarization rules for local jets follow by Taylor expanding a symmetric smooth kernel in products of coordinate monomials and writing each symmetric product as a difference of squares. This proves conservation. At $\xi=1/6$ the classical trace is $\phi P\phi$, so (2) has trace $(-6+8)v/(8\pi^2)$.

## The coefficient that cannot be chosen by the state

For clarity the entire contraction giving $v$ follows. With $f=U^{-1}PU$ the transport integral gives $v_0/U=-\int_0^1 f(tz)dt/2$, and $4v=-[Pv_0]$. Consequently
\[
 v=[f]^2/8+[\Box f]/24,\quad [f]=(1/6-\xi)R,\quad
 [\Box f]=[\Box^2 U]-R^2/36-\xi\Box R .
\]
In parallel frames put $\mathcal R_j=(\nabla_z^j R)(\,\cdot\,,z)z$, $r_j=\operatorname{tr}\mathcal R_j$. Integration of the Jacobi equation above, successively matching powers of the affine variable through degree five, gives
\[
 M(1)=I-\mathcal R_0/6-\mathcal R_1/12-\mathcal R_2/40+
 \mathcal R_0^2/120+O(|z|^5).
\]
Expanding $\exp(-\operatorname{tr}\log M/2)$ gives
\[
 U=1+r_0/12+r_1/24+r_2/80+r_0^2/288+
 \operatorname{tr}(\mathcal R_0^2)/360+O(|z|^5).
\]
In $\Box=J^{-1}\partial_i(Jg^{ij}\partial_j)$, the inverse metric is the inverse of $M^{\mathsf T}\eta M$ in the usual coordinate matrix notation, i.e. $g^{ij}=\eta^{ij}+R^i{}_a{}^j{}_b z^a z^b/3+O(|z|^3)$. The first derivative coefficient is $-2R^j{}_a z^a/3+O(|z|^2)$, where $R_{ab}$ is Ricci. The following table lists contributions to $[\Box^2 U]$ with $S=R_{ab}R^{ab}$ and $K=R_{abcd}R^{abcd}$.

| Term acted on | Contribution |
|---|---:|
| $r_2/80$ | $\Box R/5$ |
| $r_0^2/288$ | $(R^2+2S)/36$ |
| $\operatorname{tr}\mathcal R_0^2/360$ | $(S+3K/2)/45$ |
| Inverse metric correction on $r_0/12$ | $S/9$ |
| First derivative correction on $r_0/12$ | $-2S/9$ |

In the first three rows the flat double wave operator on four $z$ factors gives eight times the three pairwise contractions. For $r_2$ they give $\Box R,\Box R/2,\Box R/2$ by the contracted Bianchi identity. For the last quartic they give $S,K,K/2$, since $R_{iajb}-R_{ibja}=R_{ijab}$ by cyclicity, and squaring gives the cross term. In the last two rows take one flat wave operator after the indicated correction. This yields
\[
 [\Box^2 U]=R^2/36+\Box R/5+(K-S)/30,\qquad
 v=\tfrac18(1/6-\xi)^2R^2+(1/5-\xi)\Box R/24+(K-S)/720 .
 \tag{3}
\]

### Finite prescription

Fix the measured Einstein coefficient and zero vacuum energy in the true flat vacuum. A possible curvature counterterm uses
\[
 I_{ab}=2RR_{ab}-g_{ab}R^2/2+2(g_{ab}\Box-\nabla_a\nabla_b)R .
\]
Its divergence vanishes by the same commutator as in (2), and its trace is $6\Box R$. For conformal fields choose $C_{ab}/(8\pi G)=N I_{ab}/(17280\pi^2)$ and set other finite quadratic couplings to zero. Then $T^Q=\sum T^{\rm ren}-C/(8\pi G)$ satisfies exactly
\[
 \boxed{\quad T^{Q\,a}{}_a=N(K-S)/(2880\pi^2).\quad} \tag{4}
\]
For minimal fields in QEI.md take $C=0$ or the explicitly budgeted variant there. Changing the finite prescription can change a null integral. Scheme-dependent terms cannot be removed by retaining only the state part of (2).

## Two direct tests on spherical target spacetimes

* **Exact vacuum exterior.** On an open Schwarzschild region of mass $M\ne0$, $S=0$, $K=48(GM)^2/R_{\rm area}^6$. For example, with $F=1-2GM/R_{\rm area}$ the orthonormal sectional curvature magnitudes are $|F''|/2,|F'|/(2R_{\rm area})$ four times, and $|1-F|/R_{\rm area}^2$, from the radial Hessian and sphere connection. Four times the sum of their squares gives $K$. With zero classical source there, (4) contradicts the trace of the Einstein equation even for one field. This excludes keeping that open vacuum region exactly. Asymptotic flatness alone does not impose this.
* **Unshifted classical limit.** Suppose a sequence in the band tends in orthonormal curvature to de Sitter with $H_\infty>0$ and $T^{cl\,a}{}_a\to-12H_f^2/(8\pi G)$, as for freezing scalar gradients on the prescribed plateau. Then $R\to12H_\infty^2$, $K\to24H_\infty^4$, $S\to36H_\infty^4$. Trace reversal is unnecessary. The trace equation $-R=8\pi G(T^{cl\,a}{}_a+T^{Q\,a}{}_a)$ forces
\[
 H_\infty^2-\frac{NG}{360\pi}H_\infty^4=H_f^2 .
 \tag{5}
\]
In particular $H_\infty=H_f$ is impossible for every $N>0$. With $g=GH_f^2$, a positive real limiting root exists precisely for $Ng\le90\pi$ by the discriminant. The smaller root has $H_\infty^2/H_f^2=2/(1+\sqrt{1-Ng/(90\pi)})$. These are exact scalar compatibility tests. A root does not give a spacetime. A retuned plateau or a shifted limit evades the unshifted contradiction. The cut and one future integral bound alone do not require the limit.

## Sharp sign scale in a homogeneous portion

Take a connected spatially flat FLRW **region** $-dt^2+a^2(t)d{\bf x}^2$, $\mathcal H=\dot a/a$. Require homogeneous isotropic classical matter there, and hence by the tensor equation homogeneous isotropic total quantum stress even if the state itself breaks some symmetries. From $\Gamma^0_{ij}=\mathcal H g_{ij}$ and $\Gamma^i_{0j}=\mathcal H\delta^i_j$ the three mixed time sectional curvatures are $\dot{\mathcal H}+\mathcal H^2$ and the three spatial ones $\mathcal H^2$. Thus $K-S=-12\mathcal H^2(\dot{\mathcal H}+\mathcal H^2)$. Conservation and (4) imply
\[
 \dot\rho_Q+4\mathcal H\rho_Q=-\mathcal H T^{Q\,a}{}_a,\qquad
 \rho_Q=\frac{N\mathcal H^4}{960\pi^2}+\frac{D}{a^4},\quad
 \rho_Q+p_Q=-\frac{N\mathcal H^2\dot{\mathcal H}}{720\pi^2}+\frac{4D}{3a^4}.
\]
Multiply the first ODE by $a^4$ to verify the integration constant. Exact empty flat past within the same region fixes $D=0$ by the $00$ equation. More generally **assume** $D\ge0$ for the sign test. A local Hadamard condition on a finite subregion alone does not imply it. Null projection with comoving energy one now gives
\[
 -2\left(1-\frac{NG\mathcal H^2}{180\pi}\right)\dot{\mathcal H}
 =8\pi G\left(\rho_{cl}+p_{cl}+\frac{4D}{3a^4}\right).
 \tag{6}
\]
With classical NEC, $\dot{\mathcal H}>0$ requires $NG\mathcal H^2\ge180\pi$ and strict inequality for a strictly positive right side. This coefficient is the exact sign switch of (6). In particular one cannot even leave $\mathcal H=0$ toward positive expansion from an initially flat empty region while these assumptions persist, by integrating $\dot{\mathcal H}\le0$ near zero. For an inward line with a flat past segment and all subsequent potential negative Ricci support in such patches below the switch, $R_{kk}\ge0$ there for every normalization. If the rest of the past ray has null convergence this contradicts [the past bound](DEFICIT.md). A transition in a genuinely inhomogeneous wall is outside (6).

Equations (4)–(6) follow for any admissible state in the respective classes. Neither the $90\pi$ discriminant nor the $180\pi$ sign switch is an existence threshold for a seeded asymptotically flat interpolation.
