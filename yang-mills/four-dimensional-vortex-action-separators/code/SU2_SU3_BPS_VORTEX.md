# Explicit twisted configurations in two geometries

Throughout, $|B|^2=\operatorname{tr}(B^\dagger B)/n$ and $\|B\|_{\rm op}$ is the spectral norm. Lattice plaquettes cost $|wU_p-I|^2/2$. In continuum units the small torus has sides 1 and the functional is $\frac12\int\sum_{\mu<\nu}|F_{\mu\nu}|^2$. The numerical comparisons are with $4\pi^2/n^2$ in Wilson units $\beta=2n/g^2$. This is the continuum self-dual value at absolute fractional charge $1/n$. It is not a Wilson lower bound at positive lattice spacing.

## 1. Periodic boxes with an exact answer for a trial field

Put $r=n-1$, $H=\mathrm{diag}(r,-1,\ldots,-1)/n$, $D(t)=\exp(2\pi i tH)$, $\omega=\exp(2\pi i/n)$. On a plane of size $L\times M$ use the links
$$
 U_1(x,y)=\begin{cases}I&x<L-1\\D(-ty/M)P&x=L-1,\end{cases}
 \quad U_2(x,y)=D(tx/(LM))\,Q^{[y=M-1]} .
$$
Use these prescriptions independently in the following planes, constant in the other coordinates.

| plane | $L,M$ | $t$ | $P,Q$ |
|---|---|---:|---|
| 12 | $N,rN$ | 1 | $I,I$ |
| 34 | $N,N$ | $-1/r$ | $I,I$ for two colors. For three use $\mathrm{diag}(1,i\sigma_1),\mathrm{diag}(1,i\sigma_3)$ |

Every link has determinant 1. All mixed plaquettes equal 1. Within each plane ordinary plaquettes are $D(t/(LM))$ except at the upper corner, where the additional factor is $D(-t)PQP^{-1}Q^{-1}=\omega I$. In particular the SU(3) 34 commutator is $\mathrm{diag}(1,-1,-1)$. Multiplying both marked stacks by $\omega^{-1}$ cancels the factors. Thus, with $x=2\pi/(rnN^2)$,
$$
 S={2rN^4\over n}\left(1-\cos(rx)+r(1-\cos x)\right)<4\pi^2/n^2 .
$$
Use $1-\cos u<u^2/2$ for nonzero $u$. The gap tends to zero as $N^{-4}$. `Wall.toron` in [Toron.lean](lean/Toron.lean) proves this strict inequality for all positive real $r,N$. On $N^4$ the same links with changed 12 area give $2\pi^2(r+1/r)/n^2$ as the strict upper bound. The continuum antecedents are [’t Hooft (1981)](https://doi.org/10.1007/BF01208900) and [González-Arroyo, section 3](https://arxiv.org/abs/1910.12565). The table gives rounded evaluations of a specific Wilson trial. These periodic fields have no flat wall for insertion into a generic field.

`code/toron.py` builds the matrices and checks all distinct 12 and 34 plaquettes, unitarity, determinants and actions at both precisions on the three machines. The interval tests check small residuals. The identities follow from the link formula.

| $N$ | periodic SU(2) | periodic SU(3) |
|---:|---:|---:|
| 2 | 9.37258300 | 4.31195613 |
| 4 | 9.83793643 | 4.38179572 |
| 6 | 9.86334255 | 4.38556302 |
| 8 | 9.86762277 | 4.38619726 |

## 2. A localized field with flat exterior

For insertion use polar plane coordinates $\rho,\phi$ and torus coordinates $y=(y_3,y_4)$. On the punctured cover take the anti-Hermitian connection
$$
 A=iH(\rho,y)\,d\phi+A_3(\rho,y)\,dy_3+A_4(\rho,y)\,dy_4 .
$$
Here $H$ is a new, varying Hermitian matrix. For $a=(k,l)\in\mathbb Z^2$ define the matrix mode
$$
 W_a(y)_{m,m-l}=\exp[(2\pi i/n)(ky_3+ly_4+k(m-l/2))],\quad m=0,\ldots,n-1
$$
with column indices modulo $n$ and all other entries zero. The rows use the full integer $l$ in the phase. Then $W_a^\dagger=W_{-a}$ and $W_aW_b=e^{i\pi(a\wedge b)/n}W_{a+b}$. For the normalized trace integrated over the unit torus these modes are orthonormal. The trace kills noncentral residues and the torus integral kills nonzero integer frequencies. Unit shifts act by conjugation by the backward cyclic shift and the clock $\mathrm{diag}(\omega^m)$ respectively. Adjust their determinants by scalar phases. Their commutation phase is $\omega$.

Write $H=\sum h_aW_a$, $A_3=-\sum x_a W_a$, $A_4=-\sum y_a W_a$ with real even $h$ and real odd $x,y$. All modes with both indices divisible by $n$ vanish. The name $y_a$ here denotes a coefficient. These conditions enforce the Lie algebra exactly. This uses all eight color directions for SU(3). A single embedded SU(2) would have the wrong center.

The supplied JSON files **define** the trial, with the correction in section 3. They are sufficient without reproducing the optimization.

* For each tag `su` or `short` and $n$, `data/{tag}{n}.json` gives the radial endpoints `r` and the three coefficient arrays `p` in order $h,x,y$. Each consecutive triple at indices $2j,2j+1,2j+2$ gives the left, midpoint and right nodal data. Index $(k,l)$ is stored at $(k+K)(2K+1)+l+K$. Read the finite decimals exactly.
* Replace node zero by `data/{tag}core{n}.json`, fields `a` divided by $10^{15}$ on the analogous grid with cutoff `B`. Use the spectral correction below at that node. With $v=(\rho-\rho_j)/(\rho_{j+1}-\rho_j)$ the weights are $1-3v+2v^2,4v-4v^2,2v^2-v$. For the first $H$ piece use $1-v^2,0,v^2$ instead. Continue by zero beyond the last radius.
* The proposal used Gaussian theta series, a twisted convolution and preconditioned quadratic radial finite elements. `code/opt.py` and `code/grad.cpp` optimize a floating approximation. `code/core.py` proposes an improved small-radius Fourier expansion. Neither its theta formula nor convergence of the optimizer is an assumption of the certificate.

## 3. Exact core and a rigorous error budget

Let $P=H(0)+I/n$ before correction and $D_i=\partial_i+[A_i(0),\,\cdot\,]$. The integer and Arb calculation bounds sums of absolute Fourier coefficients, hence pointwise operator norms,
$$
 \|P^2-P\|<10^{-12},\quad\|D_iP\|<10^{-11},\quad
 \|H(0)\|<2,\quad\|A_i(0)\|<5.
$$
The tests of both derivatives matter. Integrating a small positive constant against $d\rho/\rho$ would still give infinity.

Use $E=\mathbf 1_{(1/2,\infty)}(P)$ and replace $H(0)$ by $E-I/n$, $A_i(0)$ by $A_i(0)+B_i$ with $B_i=[E,D_iE]$. The spectrum lies within $2\cdot10^{-12}$ of 0 or 1. Since $\operatorname{tr}P=1$, the smooth equivariant projector has rank one. The corrections are traceless and preserve Hermiticity for $H$ and anti-Hermiticity for $A_i$. The spectral projection need not be a finite Fourier polynomial. Differentiating $E^2=E$ gives $D_iE+[B_i,E]=0$, also checked by `Wall.projected`. Thus an infinitesimal circle has holonomy $\exp(2\pi i(E-I/n))=\omega^{-1}I$, independent of $y$. Take the compensating 12 multiplier $\omega$ and the 34 multiplier $\omega^{-1}$.

Here are explicit bounds for passing from the finite polynomial calculation to these exact fields. In this paragraph norms are pointwise operator norms. Write $e=E-P$, $\alpha=1-v^2$, $\gamma=1-3v+2v^2$. On piece zero the changes are $\alpha e,\gamma B_i$.
 
1. In a diagonal basis of $P$, $D_iE$ has only cross-gap entries, given by the corresponding entries of $D_iP$ divided by an eigenvalue difference, up to sign. This follows by differentiating $[P,E]=0$. The gap exceeds $.99$. Passing through the unnormalized Frobenius norm gives $\|D_iE\|<2\cdot10^{-11}$, $\|B_i\|<4\cdot10^{-11}$, $\|\partial_i e\|<6\cdot10^{-11}$.
2. The residual $D_iP$ has frequencies at most $56$ in each variable and its coefficient sum obeys the stated bound. Thus $\|[F_{34}(0),P]\|\le2(56\pi+10)10^{-11}$. Also $\|F_{34}(0)\|\le 2\cdot28\pi\cdot5+50<1000$. Consequently $\|[F_{34}(0),E]\|<8\cdot10^{-9}$. The covariant curl of $B$ equals $2[D_3E,D_4E]+[E,[F_{34}(0),E]]$. On the entire piece the change in $F_{34}$ is bounded by $3\cdot10^{-8}$, using $|\gamma|\le1$, the two additional commutators with $A_i(v)-A_i(0)$ and $[B_3,B_4]$. Each uncorrected field has sum of coefficient norms in powers of $v$ below 12, checked in the script.
3. For $D_iH$ the finite calculation deletes its constant in $v$ on this piece. The corrected constant is exactly zero. The remaining discrepancy has norm at most $10^{-7}v$. Indeed bound the positive powers in $\alpha\partial_i e+\alpha[A_i,e]+\gamma[B_i,H]+\alpha\gamma[B_i,e]$ by the sum of coefficient norms times $v$, using coefficient sums 2 and 6 for $\alpha,\gamma$.
4. For $d=\rho_1\in(.03,.1)$, the radial derivative errors are bounded by $4\cdot10^{-12}v/d$ for $H$ and $1.2\cdot10^{-10}/d$ for each $A_i$. In the square-root action norm below these estimates give a change below $10^{-5}$. For instance the squared change of the curvature vector is at most
$$
 \pi\left[\tfrac12(4\cdot10^{-12}/d)^2+
 (1.2\cdot10^{-10})^2+(10^{-7})^2+
 \tfrac12d^2(3\cdot10^{-8})^2\right].
$$
The normalized Frobenius norm is bounded by the operator norm. For the later angular squared-norm cap add $10^{-6}$ to the tested cap, and for each integrated torus cap add $.001$. The pointwise corrections above easily fit those increments.

## 4. Action calculation

The radial functional is
$$
 S=\pi\int d\rho\,d^2y\left[
 \frac{|\partial_\rho H|^2+\sum_i |D_iH|^2}{\rho}
 +\rho\left(\sum_i|\partial_\rho A_i|^2+|F_{34}|^2\right)\right].
$$
Here $D_i$ uses the field at the indicated radius. Let $q=2\pi/n$, and $b(u,v)_{a+b}$ denote the sum of $2\sin(\pi(a\wedge b)/n)u_a v_b$ at each output frequency. Then $D_3H/i$ has coefficients $qkh-b(x,h)$, $D_4H/i$ has $qlh-b(y,h)$ and $F_{34}/i$ has $q(lx-ky)+b(x,y)$. For the two ranks the sine weights are integers times $2$ or $\sqrt3$ respectively. For $P^2$ use the symmetric cosine product with integer doubled cosine. No untested Fourier tail or trapezoidal error occurs.

`code/certify.py` convolves sparse integers before contracting squared norms. The radial polynomials have degree at most eight after squaring. For an interval $[a,a+d]$, the moments for $\rho d\rho$ are $d(a/(j+1)+d/(j+2))$. For $d\rho/\rho$ they are $W_0=\log((a+d)/a)$ and $W_j=1/j-aW_{j-1}/d$. At $a=0$ the constant is absent, so use $W_j=1/j$ for $j>0$. Arb encloses all noninteger operations. A degree-four Bernstein coefficient maximum bounds the torus mean of $|H|^2$ uniformly in radius.

| group | radius | finite model, rounded | corrected strict upper | cap for $\int_{T^2}|H|^2$ | cap per $\int_{\mathbb R^2\times T^2}|A_i|^2$ |
|---|---:|---:|---:|---:|---:|
| SU(2) | 2.4 | 9.876097183357 | 9.87617 | .250002 | .291 |
| SU(3) | 3.6 | 4.387487930294 | 4.38754 | .222224 | .260 |
| SU(2) | 1 | 10.043795093827 | 10.044 | .250002 | .264 |
| SU(3) | 1.5 | 4.444622659474 | 4.445 | .222224 | .241 |

These are upper bounds for explicit trials, with no minimization or self-duality claim. The long-profile decimal caps exceed the respective benchmarks by less than 0.067% and 0.024%. Rounded finite-model values are for display. Before rounding to the caps, $(\sqrt{S_{\rm model}}+10^{-5})^2$ is below $9.876161$, $4.387530$, $10.043859$ and $4.444665$ in table order. The long SU(2) certificate improves on the reported Note B value 9.9135.

## 5. From a profile to lattice links at every spacing

At spacing $h=1/N$ take path-ordered exponentials along positive coordinate segments, composing left to right with the seam matrix on the right when the edge crosses a torus period. Equivariance identifies the translated transports. The central 34 multiplier cancels the projective commutator. Put the 12 multiplier on the square containing the polar center, independently of $y$. Avoid centers on grid lines, a null set. The connection is continuous piecewise smooth away from the core. For a face enclosing the puncture, excise a disc of radius tending to zero. The inner circle tends to the central phase above. Sweeping the remaining face by parallel transports bounds the corrected distance from identity by $\int_p |F_{\mu\nu}|$ by unitary invariance. This follows by differentiating the swept holonomy, which inserts the curvature conjugated by the partial transports. A cut to the small circle contributes conjugation, immaterial for its central limit. Mixed faces almost surely avoid the puncture.

By Cauchy–Schwarz each face costs at most $\tfrac12 h^2\int_p|F_{\mu\nu}|^2$. Averaging offsets over one grid step in each direction integrates the two transverse sums with factor $h^{-2}$, giving exactly the continuum **upper bound**. This cancellation uses four dimensions. Translating by an integer number of spacings preserves this average whenever the support fits. On a periodic plane with both sides at least the support diameter, sum over disjoint translated disc interiors, matching the zero connection at their boundaries. For a fixed wall add one spacing in each direction so the center can sample a full grid step. A center substitution moves the marked plaquette to any prescribed position. For any strict cap in the table there is a positive-measure set of offsets below the cap. This is a constructive prescription if a single choice is needed. Enumerate rational offsets away from grid lines and refine validated transport quadrature in parallel until one upper bound passes. Continuity off grid lines and the strict slack guarantee termination. No particular offset is claimed to minimize the action. The Arb files certify the continuum bound, while `toron.py` directly builds the separate periodic lattice trial.
