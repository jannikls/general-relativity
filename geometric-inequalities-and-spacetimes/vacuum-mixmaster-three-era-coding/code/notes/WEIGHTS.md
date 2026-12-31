# The analytic weight test

The following is a stagewise certificate on the unit-speed model box. It uses a triangular calculation frame, a first-jet auxiliary and the **first-order** lapse equations. The changes of variables are important. There is also a negative result below on the additional Neumann-series proposal. The coefficient test alone does not produce an inhomogeneous analytic Einstein existence theorem.

## Precise version

Freeze a finite sequence of analytic single-wall profiles and their analytic gap extrapolations on a compact smaller box. Assume bounded analytic row matrices and inverses, and nonzero reduced seeds bounded away from zero. These hypotheses concern the model. Work on a sufficiently thin complex neighborhood so all inverses and clock branches continue there. Constants below can depend on that neighborhood and the fixed profiles. Use a smaller analytic radius $\rho$ and the coefficient norm $\sum_{\beta}\rho^{|\beta|}\|\partial^\beta u\|_\infty/\beta!$. This is an algebra by Leibniz. Holomorphic sup bounds on a strictly larger polydisk give these bounds by Cauchy. The $T$-uniformity follows by using the two regular analytic tail charts in the implicit profile of [EXIT](EXIT.md) and compactness on a middle segment. In particular dependence of the time shift on position is bounded, and the row factors divided by their piecewise exponential extrapolations and the reciprocals are bounded.

Use the piecewise affine costs starting at one and cores of half-width $T/50$. Write
\[
 \beta=\min\{.01,\min_{\rm walls}(-6p_b^-)/100\}>0 .
\]
For both histories in the table $\beta=.01$. For other fixed histories use this word-dependent exponent throughout, and require simple spectra wherever the simple projector reset is used.

Take the first-order differential-algebraic linearization of the CMC frame equations in the accompanying paper with $\chi=1,H_i=0$. Linearize about its gap or core comparison fields, leaving the discrepancy as a source. The algebraic propagator means the evolution after deleting derivatives **of the variations** and solving the pointwise lapse rows. For the weighted variables below it is bounded by $C(1+T)^C$ on every subinterval of each stage. The first-derivative matrices, including in the lapse rows, are bounded by
\[
 \kappa(s)\le C\alpha^\beta\quad\text{in gaps},\qquad
 \kappa(s)\le C\sup_x |N_b(s,x)|^2\quad\text{in cores}.            \tag{9}
\]
Here $T=\log(1/\alpha)$ and the powers refer to the nominal clock. A radius debit at each change of stage is allowed for re-forming derivatives of rows. This formulation distinguishes the coefficient problem from bounding the inverse of the elliptic spatial operator in the analytic scale.

## Frame equations

Here $t'=-3t$, $P=-tk$, $m=|P|^2$, $D_i=t e_i$, $C_{ij}{}^k=[D_i,D_j]^k_D$ and $T_j=C_{aj}{}^a$. Use the spatial Koszul coefficients in these scaled rows. In the nonrotating frame
\[
 D'=3(LP-I)D,\quad P'/3=(L-1)P+L\,{\rm Ric}_{D}-{\rm Hess}_{D} L,
 \qquad mL=1+D_i d_i+T_i d_i,\quad d_i=D_iL.
\]
The curvature is computed on each constant-time slice in the frame orthonormal for the scaled spatial metric. Nominal factors satisfy $(\log f_i)'=3(l\bar p_i-1)$, and each incident cost $d_i^{\rm cost}$ has slope $6p_i$ in time divided by $T$. Model factors and the clock are described in [EXIT](EXIT.md).

## Weights and reduction

Let $D_i=f_i U_i$, $N_i=f_j f_k/f_i$ with model factors, including the bounded analytic multipliers. Order the indices by increasing nominal $f_i$ (equivalently decreasing nominal $N_i$). The order is spatially constant and need only change at a finite number of line intersections. Write $i\prec j$ in this order. Ratios in the selected direction are bounded by a fixed constant even in an overlap. Take
\[
 p_i=P_{ii},\qquad W_{ij}=(f_j/f_i)P_{ij}\ (i\prec j),\qquad
 \Omega_{ij}=-3L P_{ij}\ (i\prec j),\quad \Omega^t=-\Omega .
\]
Here $P$ denotes the evolving normalized shape tensor. Add $[\Omega,P]$ to its evolution and $\Omega D$ to the frame evolution. In particular
\[
 U_i'=3(Lp_i-l\bar p_i)U_i+
             6L\sum_{j\prec i}(f_j/f_i)^2 W_{ji}U_j.               \tag{10}
\]
Use $l=|\bar p|^{-2}$, and $l=1$ on a gap. The off-diagonal diagonal-rate contribution to $W_{ij}'$ is
\[
 3\{L-1+ l(\bar p_j-\bar p_i)-L(p_j-p_i)\}W_{ij}.
\]
All remaining products of two shear entries from $[\Omega,P]$ have bounded ratios. A third index between $i,j$ cancels. An index $k\prec i$ carries $(f_k/f_i)^2$ and $j\prec k$ carries $(f_j/f_k)^2$. This cancellation avoids an exponentially growing homogeneous shear equation. At an order switch the conversion of the two weights is bounded, and the underlying physical rows are continuous.

Along with $U,p,W$ retain
\[
 J=\theta\partial U,\quad \theta=\alpha^\beta\ \text{in gaps},
 \qquad \theta=\alpha^{.30}\ \text{in cores}.
\]
Use $J'=\theta\partial(10)$ in the sense of differentiating the right hand side of (10). In a core also retain $z=C_{ik}{}^b/N_b=[U_i,U_k]^b$, where the bracket component uses the current inverse row matrix. At other slots use $[U_j,U_k]^i$ reconstructed by $\partial U=J/\theta$. Use $L,d_i$ as unscaled lapse variables. All log weights here are affine on each model half-flight up to uniformly bounded analytic factors. Equivalently use the pure affine powers and conjugate by the bounded multipliers, including their inverse at the initial time. A bounded time-dependent change does not change a propagator bound. It contributes spatial derivatives of its multipliers to the lower matrix with the same small factor as the differentiated term.

The gap model has $W=0$. In a core $b$ comes first, the reference passive pair shear is zero, and the two $W_{ba}$ are uniformly bounded. For example the zero-shear reference has a bounded integrable off-diagonal source. The reference need not solve the full system for a test of the linear coefficients.

## Exponent check

The exact arithmetic in [identities.py](../identities.py) advances $d_b$ to zero at each center by $\Delta=-d_b/(6p_b)$, then uses the outgoing slopes. For the two five-wall histories the minimum passive costs at the centers are as follows.

| history | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $21/13$ | $55/21$ | $55/8$ | $157/8$ | $259/5$ | $259/2$ |
| $7/5$ | $19/7$ | $36/5$ | $12$ | $36$ | $91$ |

For these two histories, at $\pm T/50$ and the center the row costs $(d_j+d_k)/2$ are at least one, the core active cost at most $.12$, each passive cost at least $.88$, and at either gap endpoint every cost is at least $.02$. The initial costs are one. Linearity fills the intervals. Consequently in the cores $(f_b/f_i)^2=N_i/N_b=O(\alpha^{.76})$ and $N_b^2\gtrsim\alpha^{.24}$. These are sufficient inequalities, with no numerical optimization. For $7/5$ the table checks powers only. The simple-exit reinitialization below applies to $21/13$.

For a general finite history each passive cost at a center is at least one by the delay induction. A passive positive exponent dominates or equals the absolute incoming negative one, so even a previously zero slot gains at least the previous incoming active cost. All slopes have magnitude at most six. Nominal row powers start at one and have nonnegative slopes $3(1-p_i)$. At the gap ends next to a core the active costs are $\lambda/50$ and $R\lambda/50$, with $\lambda=-6p_b^-$ and $R>1$. Thus every gap cost is at least $2\beta$ by interpolation. The core bounds above are unchanged.

The qualification matters. Linearize at a point with $U_i=\partial_i$ there, on the incoming gap with active row 1. In the $W_{12}$ equation the term $(3L/2)(f_2/f_1)D_3 C_{32}{}^1$ contains $(3L/2)N_1^2\partial_3\delta J_{3,2}{}^1/\theta$. Here $J_{3,2}{}^1=\theta\partial_3 U_2^1$. No other Ricci term cancels this pure second derivative. At $u=100$ the incident cost is only $4/3367$ at the gap end. Fixing $\theta=\alpha^{.01}$ there would give a growing coefficient.

Here is the derivative inventory. In this list a repeated bracket with unpaired index $k$ equals $f_k$ times a bounded model expression linear in first row derivatives and log derivatives, plus terms from differentiating inverse rows in the linearization. A distinct bracket with output $a$ has factor $N_a$. **Use an undifferentiated auxiliary only when another derivative falls on the bracket** or when the smallness left after paying $1/\theta$ is recorded below. A lone differentiated row in a quadratic term can always be left as $\partial U$.

* In (10) no derivatives occur. The $J$ equation costs $\theta$ on derivatives. In a core differentiate $[U_i,U_k]^b$ by (10), including the derivative of the inverse matrix. The three diagonal row rescalings give $(a_i+a_k-a_b)z$ with $a_j=3(Lp_j-l\bar p_j)$. Derivatives of diagonal multipliers stay in the passive plane. So do derivatives of the passive-to-passive mixing. That mixing has zero trace on the plane. Only admixtures of $U_b$ into the passive rows contribute other terms and they cost $\alpha^{.76}$, including derivatives of $W$. Their bracket terms may pay $1/\theta$ or use $\partial U$ directly.
* In the diagonal Ricci row quadratic bracket terms are distinct times distinct or repeated times repeated. This follows by sign changes of the three rows, under which a distinct slot has all three parities and a repeated slot just one. In a core keep the active square as $V_i N_b^2 z^2/2$. Every other such product has coefficient $O(\alpha^{.88})$ or smaller. On gaps all are $O(\alpha^{4\beta})$. Differentiated diagonal terms are $D_j$ on repeated slots with factor $f_j^2$ before payment for $J$. Terms involving log derivatives of the factors obey the same bounds.
* In the off-diagonal row $ij$ with remaining index $k$ and $i\prec j$, the prefactor is $f_j/f_i$. Quadratic Ricci terms are distinct times repeated $k$, or repeated $i$ times repeated $j$. Their resulting coefficients are $N_i N_a$ or $f_j^2=N_i N_k$. Differentiated terms are $D_k$ on a distinct slot or $D_i,D_j$ on the opposite repeated slots, with exactly the same coefficients. This enumerates the possibilities since the Ricci differentiation is a single frame derivative of a bracket. In a core retain every $N_b^2$ contribution in terms of $z,\partial z,U,\partial U$ directly. In particular **do not** replace an isolated $\partial U$ in such a product by $J/\theta$. All other contributions have exponent at least $.88$ in a core or $4\beta$ in a gap before one payment for $J$. For the passive pair in a core, even the active distinct term carries $N_iN_b$, hence is small.
* The Hessian is symmetric. In the $ij$ row always put $D_i$ on $d_j$, which costs $f_j$ after scaling. This choice uses $d_j=D_j L$ and zero clock gradient. For a connection term $\Gamma_{ij k}d_k$ use $d_k=f_k U_k L$, obtaining the same $N_i N_a$ count as for a distinct bracket. Repeated connection terms either vanish or give $f_j^2$ after substitution. In the diagonal equation the direct derivative costs $f_i$ and repeated connections times lapse derivatives cost $f_j^2$. Finally the lapse rows are $d_i=f_i U_iL$ and $mL=1+D_i d_i+T_i d_i$, with $m=|P|^2$. Their derivatives cost $O(\alpha)$, with $T_i$ variations written via $J/\theta$ and thus algebraic of size $O(\alpha/\theta)$. There is no inverse small mass since $m\ge1/3$ at the model.

In these expressions $U_i L$ denotes directional differentiation. The largest paid derivative in gaps has exponent bounded below by $\min(\beta,4\beta-\beta,1-\beta)=\beta$. In cores, apart from $N_b^2$ itself, the floor is at least $\min(.30,.76-.30,.88-.30,1-.30)>.24$. This proves (9). The list also bounds terms with a derivative hitting only analytic model factors. These bounds are in the coefficient algebra, since the finite set of analytic model factors has a common smaller radius.

## Algebraic evolution and radius accounting

After dropping derivatives of variations the lapse eliminates to the differential of $1/m$ plus power-small terms. Indeed the derivative of the first lapse equation in $U$ is $O(f_i)$ and $T_i$ is small. In gaps the leading system is triangular. The diagonal block is $-6p\otimes p$, the shear block is zero, and $U$ receives bounded inputs from these blocks. The auxiliary differentiated equation has only power-small inputs when derivatives of variations are dropped. Thus each homogeneous propagator costs at most $C(1+T)$ up to power-small errors.

In a core $\delta m=2\bar p\cdot\delta p$ up to $O(\alpha^{.76})$ because the scaled passive reference shear vanishes. The $p,z$ block therefore has the form
\[
 e'=(-6p^\pm\otimes p^\pm+O(B))e+O(B)v,\qquad
 v'=O(1)e,qquad B=C e^{-\gamma|\xi|},
\]
modulo power-small coefficients, with $\gamma=\min(1,-6p_b^-)>0$. Here $v=\delta z$ and $p^\pm$ are the incoming and outgoing limits. This follows directly by differentiating $3((l-1)p+l V N_b^2 z^2/2)$ and the diagonal rate of $z$ above. The $O(B)$ estimates follow from the regular model tails. For an explicit polynomial bound split at fixed $\pm A$. On the incoming half variation of constants in the first equation gives $|e|\le C(E_0+e^{\gamma\xi}\sup|v|)$, where $E_0$ includes the input and integrated forcing. Integrating the second absorbs $C e^{-\gamma A}\sup|v|/\gamma$ after increasing $A$. On the middle compact interval use the bounded matrix exponential estimate. On the outgoing half bound $|v|$ first by $C(E_A+(\xi-A)\sup|e|)$ and absorb $C\int_A^\infty(1+s-A)e^{-\gamma s}ds$ in the first equation. These estimates work on any subinterval. They use the algebra norm with the real constant end projectors.

The passive shear gets no unsuppressed curvature input. Its products involving two active shears carry the square of a small active-to-passive ratio. Its diagonal coefficient $3(l-1)$ is integrable. The $U$ equation receives $p$ and possibly the passive shear. The active shears can receive $p,z,U$ and the passive shear, and their own coefficient $3(l-1)$ is integrable. There is no leading feedback from them since the passive reference shear vanishes. All $J$ terms in leading blocks were avoided as specified above. This is a finite triangular extension, hence polynomial. If a leading propagator is bounded by $P(T)$ and the discarded matrix by $C\alpha^\epsilon$, variation of constants costs at most $P(T)\exp(CP(T)T\alpha^\epsilon)$, still polynomial. Order switches inside stages are finite bounded changes of variables.

At a simple stage boundary one may rediagonalize and reset the auxiliary jets. The scaled projector maps are bounded at the comparison point. For example, an entry $P_{ij}$ contains $\min(f_i/f_j,f_j/f_i)$ up to constants. The product of such factors along any index path is bounded by the direct factor by the triangle inequality for absolute log differences. Expand isolated projectors by the resolvent series around the diagonal, which converges there because actual off-diagonal entries at the comparison point are power small. Scaling the resulting rows by $f_j/f_i$ loses at most the direct factor. This proves bounded first variations as well, including at a gap with zero reference shear. Re-form $J$ and the next active relative bracket by differentiating these rows on a smaller analytic radius. The inequality $\|\partial u\|_{\rho-\delta}\le C\delta^{-1}\|u\|_\rho$ follows by summing the differentiated series. Thus reinitialization costs a fixed analytic radius per switch, with no negative power of $\alpha$. This avoids treating $J$ as a freely growing independent physical field. A tied plane must instead be carried as in [EXIT](EXIT.md).

For the coefficient ledger each core costs a bounded integral since $N_b^2$ has two exponential tails. More precisely $n_w^2=2(l-1)/l$ and $(\log\rho_{\rm wall})'=3(l-1)$ give $\int n_w^2\le (2/3)\log R$ along each label. A bounded shift and the common tails control the spatial supremum. The total integral is $O(CN+CT\alpha^\beta)$ for the fixed profiles. A radius account $\rho_0-K\int\kappa$ must also pay the finite switch debits.

## Frozen linear analytic comparison

There is a useful stronger test of (9) including the lapse and the long triangular propagators. At any real label freeze all spatial coefficients of the linearization, **retaining their time dependence**. Use $J/\theta$ for the repeated brackets in the lapse trace, as above. Write $y$ for the variation of the evolution variables and $\ell,e_i$ for the lapse and gradient variations in this paragraph. At Fourier frequency $\xi$ (now a spatial covector) put $\zeta_i=f_i U_i\cdot\xi$. The frozen lapse equations have the form
\[
 e=\mathrm i\zeta\ell+b y,\qquad
 m\ell=(\mathrm i\zeta+T)\cdot e+c y,
\]
where $T$ in this display denotes the real trace vector of brackets, $|b|\lesssim\alpha$, $|T|\lesssim\alpha$, and $|c|\lesssim1$. Indeed the variation of $D_i$ on a model field costs $f_i$ and that of the repeated trace costs at most $f_i/\theta$. The denominator is $m+|\zeta|^2-\mathrm i T\cdot\zeta$ with real part at least $1/3+|\zeta|^2$ for the real model. Direct substitution bounds $|\ell|+|e|\lesssim |y|$ and their difference from the zero-frequency solve by $C\min(1,|\zeta|)|y|$. The latter follows also by subtracting the equations at zero frequency using the uniform bound. Since $|\zeta|\lesssim\alpha |\xi|$, after elimination the matrix is $A(s)+B(s,\xi)$, where $A$ is the algebraic matrix above and $|B|\le C\kappa(s)|\xi|$. No derivative of the Fourier unknown was estimated twice. Keeping $J$ as a separate variable in the lapse row avoids a spurious factor $|\xi|$ in $c$.

On each uninterrupted stage the algebraic estimate above can be taken as $C(1+t-s)^d$ from $s$ to $t$. Indeed the integrations of bounded triangular blocks give powers of the actual elapsed time, the tail absorptions are uniform, and the power-small perturbation argument uses only a bounded exponential on the full stage. Let $G(t,s)$ denote the full evolution matrix. On an incoming half-core ending at $t_*$, Duhamel with the algebraic propagator on the left gives, by Grönwall for fixed $s$ and variable upper endpoint at most $t_*$,
\[
 |G(t_*,s)|\le C(1+t_*-s)^d
 \exp\left(C|\xi|\int_s^{t_*}(1+t_*-u)^d\kappa(u)\,du\right).
\]
For an outgoing half use the other Duhamel identity, with the algebraic propagator on the right, and integrate backwards in the lower endpoint. This puts $(1+u-s)^d$ inside the integral. The resulting moments cost at most a constant times the unweighted integral on either half. In fact $\sup_x N_b^2$ is comparable on the incoming half to $e^{2\lambda(s-s_c)}$ and on the outgoing half to $e^{-2R\lambda(s-s_c)}$, with $s_c$ the nominal center. For intervals of length below one the moment is bounded directly and on longer intervals integrate the exponential against the polynomial from the larger end of the weight. On gaps absorb $(1+CT)^d\alpha^\beta$ into $C'\alpha^{\beta/2}$. Thus the frozen system has polynomial prefactor and frequency exponent at most
\[
 C|\xi|\left(\int_{\rm cores}\sup_x N_b^2\,ds+
                  \alpha^{\beta/2}|\mathrm{gaps}|\right)
\]
on the interval of propagation, apart from the fixed interface debits. Multiplication by the analytic Fourier weight and summation prove the corresponding radius estimate. An inhomogeneous source in the evolution equations is integrated against this same bound. The switch factors $1+|\xi|$ cost at most $C_\delta$ after spending $\delta$ of radius. The estimate applies uniformly to every frozen label. Fourier diagonalization is used here only for the spatially frozen problem.

## Failure of a formal lapse expansion

Consider a Neumann series in the small second derivatives of the lapse equation. Even for $1-f^2\partial_x^2$ on the circle, the formal inverse series on $e^{ikx}$ has ratio $-f^2 k^2$. Taking $k>1/f$ defeats convergence **even from a larger to a smaller fixed analytic radius**, since the single mode has finite nonzero norm in both. This does not disprove estimates for the actual elliptic inverse. It rules out that proposed proof. A polynomial algebraic propagator also cannot simply be ignored when coupling it to a derivative matrix in a Duhamel estimate. No claim is made that (9) alone bounds the full analytic evolution, or that a given analytic profile has the required initial radius. These issues are independent of the compact harmonic-gauge theorem.
