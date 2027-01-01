# Exact characteristic certificate

## What the numbers mean

Use $\eta=\mathrm{diag}(-1,1,\dots,1)$, all curvature indices down, derivative convention $\partial\mapsto\xi$. Use a spatial symmetric basis with both entries of an off-diagonal pair set to one. Delete $h_{0a}$ and the corresponding equations, $n=D(D-1)/2$. For the matrix pencil $A+tB$ store
$$p(t)=\det(A+tB)/\det A.$$
On a ray $\xi\mapsto x\xi$ the determinant is $x^{2n}\det A\,p(x^k)$, with $k=2$ for the fourth symbol and $k=1$ for the gradient. Thus the reported number is
$$2n-2D+k\deg p.$$
It counts scalar initial functions in the stated convention. Polarization counts require separate interpretation. A ray can underestimate the generic degree. The upper bounds below are needed to turn a witness into an exact maximum.

| Frozen operator or leading limit | D = 4 | D = 5 | D = 6 | D = 7 |
|---|---:|---:|---:|---:|
| Einstein baseline | 4 | 10 | 18 | 28 |
| EGB, regular branch | — | 10 | 18 | 28 |
| Einstein plus cubic Lovelock | — | 10 | 18 | 28 |
| Einstein plus $Z_D$, one plane wave | — | **28** | **46** | **68** |
| Tuned, full-rank single profile | 8 | **16** | **26** | **38** |
| Tuned, two selected gradients, tilted ray | — | **20** | **32** | **48** |
| Tuned, rank-two single profile | 8 | 14 | 22 | 32 |
| Einstein plus $(v^av^bG_{ab})^2$ | — | **10** | — | — |
| Control $(U^{ab}G_{ab})^2$ | — | 12 | — | — |

Bareiss interpolation and FLINT produce the following determinant degrees of $p$ for the one-wave QTG test, one-wave gradient and two-gradient test respectively. They are $(9,6,10)$, $(14,8,14)$ and $(20,10,20)$ in D = 5,6,7. Complete coefficients, matrices and scales are in [pencils.json](evidence/pencils.json). The JSON field named ratio lists ascending coefficients as reduced rational strings. See [the full run](evidence/alpha/run.log) for the leading terms and [FLINT](evidence/alpha/flint.log) for the second determinant calculation.

## Construction and independent checks

Let $D_R(h)=\delta\mathrm{Riem}(\xi,h)$ at principal order. The sparse code constructs
$$2D_R=-\sum h_{ij}(\xi\wedge e_i)\otimes(\xi\wedge e_j),\qquad A_{ij}=-h_i:2\delta G(h_j).$$
For each cubic monomial it joins sparse components on common contracted indices with one metric sign per repeated index, and sums **all six** assignments of background and perturbations. Repeated scalar slots still have multiplicity. For the gradient replace the left $2D_R$ by $\partial_{\xi_c}(2D_R)$ and the background by $\partial_c W$, summing over $c$ with no extra metric factor. The integer Hessian is four times the unscaled curvature Hessian. For $V$ it is divided by two after applying physical cubic coefficients, matching the scale of $A$.

The independent dense C++ calculation evaluates each complete scalar at $W\pm X\pm Y$, multiplies by the product of the two signs and divides the sum by four. This is exact for cubics. It reconstructs the Ricci traces and full Riemann components directly by differentiation of the metric, without a sparse contraction parser. It agrees entry by entry on the 14 pencils containing the one-wave QTG, single-gradient rest and tilt, and two-gradient tilt witnesses. The dense implementation traps signed overflow. In these tests the checked input bound is 128, each six-index sum has at most $7^6$ terms, and the same bound after expanding all traces gives less than $10^{17}$ for the four signed evaluations of any one displayed combination. For this bound, each cubic index contraction before coefficients costs at most $7^6\cdot128^3$ in absolute value. The sum of the absolute cleared coefficients is below 1300. The primary implementation uses unbounded integers.

Determinants use integer Bareiss elimination, exact division assertions and forward differences at $0,\ldots,n$ with two further evaluations. The secondary calculation forms $A^{-1}B$ over $\mathbb Q$ and compares every coefficient of its characteristic polynomial after reversal and alternating signs, including all trailing zeros. No finite-field inference, floating tolerance or estimated numerical rank enters. The two independent runs produced the same SHA256 digest
`60708b800d28610f9a786289705a20383566e3853e3da0e24863e3e787f405ed`.

## Cubic QTG and Lovelock

Use the ordered basis
$$I_1,\ I_2,\ K=\mathrm{Ric}^{ac}\mathrm{Ric}^{bd}R_{abcd},\
L=R\,\mathrm{Riem}^2,\ M=\mathrm{Ric}^{ab}R_{acde}R_b{}^{cde},\
\mathrm{tr}(\mathrm{Ric}^3),\ R\,\mathrm{Ric}^2,\ R^3.$$
Here $I_1=R_{ab}{}^{cd}R_{cd}{}^{ef}R_{ef}{}^{ab}$ and $I_2=R_a{}^c{}_b{}^dR_c{}^e{}_d{}^fR_e{}^a{}_f{}^b$. With $b=(2D-3)(D-4)$ the coefficient rows used for QTG and Lovelock are

$$8b Z_D=(0,8b,24D,3(3D-8),-24(D-2),48(D-2),-12(3D-4),3D),$$
$$X_6=(4,-8,24,3,-24,16,-12,1).$$

These agree with [Myers and Robinson, equations (3.7) and (3.10)](https://arxiv.org/pdf/1003.5357). $Z_6$ denotes the polynomial in that equation. No black-hole coupling divided by $D-6$ is used. Frozen $Z$ matrices use the full cleared row and the integer Hessian. Rescaling a nonzero coupling preserves polynomial degree.

For the first wave choose $d=D-2$, $z=D-1$, $\ell=(-1,0,\ldots,1)$ and
$$W=-\sum_{ij}M_{ij}(\ell\wedge e_i)\otimes(\ell\wedge e_j),\quad M=\mathrm{diag}(1,2,\ldots,d-1,-d(d-1)/2).$$
The rest ray is $(1,0,\ldots,0)$ and the tilted ray $(3,1,0,1,0,\ldots)$ has square $-7$. A constant amplitude type-N plane wave is a Ricci-flat locally symmetric vacuum example for the flat-branch cubic correction. Its curvature-square rank-two source vanishes by null contractions and its curvature derivatives vanish.

The trace direction lies in the fourth-symbol kernel for **all** curvatures for this $Z_D$. [span.py](code/span.py) uses elementary momenta and symmetric variations to build a full independent basis of algebraic curvatures. The sizes are 20, 50, 105, 196. For each basis member it checks the Lovelock fourth cancellation and, for $D>4$, the QTG spatial trace kernel. The Weyl projection of that same spanning set checks both tuned cancellations. Linearity and Lorentz covariance promote the rest-frame tests to identities, first for timelike momenta, then polynomially. Consequently $\deg p\le n-1$ for QTG. The one-wave matrix attains the bound. Lean separately proves nonsingularity of the diagonal-sector minor with the last diagonal omitted and nonvanishing of the product of the off-diagonal entries. The discarded direction is the non-null spatial trace for the Einstein form.

For a full-row-rank system in the formal count of PROOF.md the same QTG upper bound follows by assigning weight two to each spatial trace-free mode and one to the trace, on each side. The diagonal trace equation has order at most two. In background Gaussian coordinates the spatial trace is the reduced conformal polarization only for pure time momentum. For the temporal order bound it suffices to check a possible $\partial_0^3$ coefficient of the scalar block, including spatial operators. In the full fourth symbol the conformal polarization $g$ is in the kernel for every momentum by the trace identity and gauge invariance. At the pure time covector the spatial trace differs from it by gauge. Its quadratic pairing with itself thus vanishes to **second** order in spatial momentum, by choosing a smoothly varying gauge representative of $g$. This removes fourth terms with three time derivatives. Formal self-adjointness of the remaining scalar block excludes the pure third time term. Mixed blocks have temporal order at most three. The initial scaling supplies the matching lower bound on the regular generic formal branch. This does not assign particle masses or prove a well-posed evolution system.

For GB and $X_6$ one can work directly with the Lovelock equation. Antisymmetry and differential Bianchi remove higher derivatives. With diagonal sectional curvatures $K_{ab}$, the weight of the Einstein pair $i\ne j$ for the order-$k$ term is
$$2^{k-1}k!\sum_{\text{disjoint }k-1\text{ pairs outside }\{0,i,j\}}\prod K_{ab}.$$
This is expansion of the alternating delta, with a choice of differentiated slot, ordering of remaining pairs and two orientations per pair. For constant unit curvature it gives $k(D-3)!/(D-2k-1)!$ when $D\ge2k+1$, zero below. The cubic factor is 72 at D = 7. A second anisotropic witness in check.py has cubic rank 21 there. The logged controls use $10^6$ times Einstein, optional $10^3$ times GB and optional unit $X_6$. The cubic density vanishes in D = 5 and has identically zero variation in D = 6. Pure cubic Lovelock on flat space has no Einstein kinetic term. The 28-data statement is for nondegenerate symbols, in particular Einstein plus cubic Lovelock.

## The full gradient formula

In dimensions five through seven on a Weyl background the eight-slot fourth-symbol map has rank at least three by the witnesses, and at most three because the three pure Ricci cubics and
$$T_1=I_1-6M+\tfrac32L,\qquad T_2=I_2-3K+\tfrac38L$$
are independent kernel rows in coefficient space. In D = 5 this counts coefficient lists before the dimension identity. The unrestricted rank is seven with kernel $X_6$. The identity $4T_1-8T_2=X_6$ modulo pure Ricci cubes gives the effective coefficient $g=g_1+g_2/2$.

Let $\partial W$ be the plane-wave derivative jet with symmetric trace-free $T_{ijk}$ and curvature sign as for $W$ above. Set $Q_{ij}=\sum_{kl}T_{ikl}T_{jkl}$. With a unit Einstein coefficient the result is
$$\boxed{\quad\frac{\Delta}{\Delta_{\rm GR}}=\det\left(I_d-288\,g^2\frac{(\ell\cdot\xi)^4}{\xi^2}Q\right).\quad}$$
A different Einstein coefficient divides the effective coupling. This is a rational identity off the cone, extended after clearing denominators.

**Why this holds for every profile in the tested dimensions.** Rotate a timelike momentum to rest, write $\xi=w\,dt$, and put $\ell=a(-dt+dz)$ by a spatial rotation. The screen representatives may have acquired multiples of $\ell$. These multiples disappear from the curvature wedges. In the derivative slot they add a longitudinal jet with derivative covector proportional to $\ell$ and some trace-free symmetric profile $B$. Ignoring scale for a moment, write a spatial perturbation as $(S,b,c)$ with transverse symmetric matrix $S$, mixed vector $b=h_{iz}$ and $c=h_{zz}$. Define $r=\mathrm{tr}S$ and $U(S)_k=T_{ijk}S_{ij}$. Primes below denote the other perturbation. At $w=a=1$ the **complete** bilinear matrices are

$$A=-S:S'-2b\cdot b'+rr'+rc'+cr',$$
$$V_T=-24[U(S)\cdot b'-U(S')\cdot b],\qquad
V_B=-12[r(B:S')-(B:S)r'].$$

These identities with the stated signs are compared entrywise on bases of dimensions $2,7,16,30$ for $T$ and $2,5,9,14$ for $B$. The cubic basis sets each non-pure component in turn, including its permutations, and solves the traces using the pure cubes. The quadratic basis uses off-diagonals and diagonal differences. The calculation checks differential Bianchi, $V(T_2)=V(T_1)/2$, skewness and $V(X_6)=0$. These are exhaustive linear tests. The extra longitudinal term is essential when changing the screen.

Expand along the $c$ row and column. Only the $r$ column and row can pair with them, deleting all of $V_B$. On trace-free $S$ and $b$ the Einstein forms are $-I,-2I$ in Frobenius coordinates. Dividing by these and taking the Schur complement gives $\det(I+288g^2U U^t)$, since $24^2/2=288$. The trace-free condition gives $U U^t=Q$. Restoring scale multiplies the gradient relative to Einstein by $wa^2$ and $-w^2a^4=(\ell\cdot\xi)^4/\xi^2$. Polynomial continuation proves the box. In D = 4 the unit real harmonic cubic gives $Q=2I$, hence 576. For $T_2$ alone the coefficient is 72.

A nonzero real $T$ has $\mathrm{tr}Q>0$. For nonzero effective coupling the jump along a generic ray is twice $\mathrm{rank}Q$. Full-rank witnesses have Gram determinants $25600,30108016,20250636560,260049469013784$. For two jets use the last axis and the first spatial axis, with distinct profiles in check.py. An antisymmetric correction makes the pencil even by transposition, so $\deg p\le2\lfloor n/2\rfloor$. The tilted examples attain it. A sum of gradients specifies a compatible point jet, not a global metric obtained by superposing two nonlinear waves.

## Exceptional D = 5 theory

Take $v^a=\epsilon^{abcde}W_{bc}{}^{fg}W_{defg}$. The many-wave witness gives the primitive vector $(-62,-40,-13,75,-13)$. Put $B=vv$ and let $L$ be the linearized Einstein operator. The highest-order correction to the quadratic action is a square of $B:Lh$. On the quotient its determinant multiplier is $1+\mathrm{const}\,B:L(\xi)B=1$. Indeed the symbol on $h=vv$ contracted into $vv$ vanishes by direct cancellation, also for null $v$. The computed correction is nonzero of rank one. On both rays the ratio is one. Replacing $B$ by $U^{ab}=W^a{}_{cde}W^{bcde}$ gives ratios $1+435864t$ and $1+3536408t$ in the stored normalization.

There is an operator check beyond the frozen test. On a Ricci-flat metric $L$ is formally self-adjoint in the volume pairing. Let $Jf=B f$ and $J^*h=B:h$. Then $J^*LJ$ is a real self-adjoint scalar operator with vanishing second symbol, hence also vanishing first symbol. It is multiplication by a function $q$. The linear equation is $Lh+\gamma LJ J^*Lh=0$ up to coupling convention. Applying $J^*$ gives $(1+\gamma q)J^*Lh=0$. On a weak regular branch this scalar is a unit, giving precisely $Lh=0$. Derivatives of $v$ have thus been accounted for. The conclusion excludes the possible singular locus of this scalar.
