# The exact reference solutions and their interval proof

Use a positively oriented left invariant unit frame $Y_i$ on the unit three-sphere, with $[Y_j,Y_k]=2Y_i$ cyclically. The future normal is $n_f$ and $k=-\tfrac12\mathcal L_{n_f}\gamma$. Write $H=-\mathrm{tr}\,k$ (the **full** expansion), $e_0=-n_f$, $\partial_\tau=H^{-1}e_0$ and $e_i=a_i^{-1}Y_i$. Set
\[
 p_i=-k_{ii}/H,\quad n_i=2a_i/(Ha_ja_k),\quad
 r_i(n)=\tfrac12(n_i^2-(n_j-n_k)^2),\quad r=\sum r_i.
\]
Spatial tensor components here use the orthonormal frame. Koszul gives $\mathrm{Ric}_{ii}/H^2=r_i$, with off-diagonal entries zero. The diagonal invariant tensor has zero divergence since $\nabla^{(3)}_{e_i}e_i=0$. Thus the remaining constraint is $1+r=\sum p_i^2=M$. The mixed-index normal variation of $k$ gives, toward contraction,
\[
 (\log a_i)'=-p_i,\qquad (Hp_i)'=H(p_i+r_i).
\]
Taking the trace and substituting gives
\[
 (\log H)'=M,\quad p_i'=r_i-rp_i,\quad n_i'=(-2p_i-r)n_i.                 \tag{1}
\]
Here $\sum p=1$ and $\tau=-\log(V/V_0)$ for volume $V$. These equations with the constraint reconstruct the spatial and normal Einstein equations. In particular $g=-H^{-2}d\tau^2+\sum a_i^2(\omega^i)^2$, where $\omega$ is dual to $Y$. Every reference has $H(0)=1$, $a_i(0)=256$.

## Polynomial chart

Use $q_i=Qp_i,m_i=Qn_i$, $Q=\sum q_i>0$, $d\tau/ds=Q$, $dQ/ds=r(m)$. Substitution gives
\[
 \dot q_i=r_i(m),\qquad \dot m_i=-2q_im_i,
 \qquad \mathcal H=Q^2-\sum q_i^2+r(m).                         \tag{2}
\]
Direct differentiation gives $\dot{\mathcal H}=0$ identically, even off shell. See [Lean](../lean/Mixmaster.lean) and [the symbolic calculation](../identities.py). Dividing all six variables by the same positive point rescales local $s$ and preserves the physical state, the clock and the zero constraint. The code does this at each step. The use of $q,m$ avoids integrating a tiny spatial scale as a difference of two large numbers.

For digits $w\in\{1,2\}^3$, form $u$ by prepending the digits in reverse order via $u\gets d+1/u$, starting at $3/2$. Set
\[
 P=(-u,1+u,u(1+u))/(1+u+u^2),\qquad \nu=1/128,
 \quad q_i(0)=1/3+\sqrt{1+9\nu^2/4}\,(P_i-1/3),\quad m_i(0)=\nu .
\]
Since $|P|^2=1$ the norm squared of the corrected triple is $1+3\nu^2/2$. This gives exact vacuum data. The rational triple alone would fail the Hamiltonian test.

## Why the Taylor enclosures prove existence

[cert/ix.cpp](../cert/ix.cpp) uses Arb intervals at both precisions, with coefficients stored in ascending powers of local $s$. In a step of length $h$, compute coefficients through degree $k$ from (2) by convolution and division by $j+1$. The sum of the three squares divided by two is subtracted from each square and the complementary product added, exactly $r_i$. The following variant of the [v5 disk method](../cert/include/grproof/v5/validated_kernel.hpp) proves the tail **after** computing the polynomial.

Take $R=4h$ and the maximum over six components of the absolute coefficient sum with weights $R^j$. This is a Banach norm with submultiplicative scalar product. Write $A$ for the computed polynomial norm, increased to at least one. On tails supported above degree $k$, use the projected integral of (2) on polynomial plus tail. The integral followed by the projection has norm $\le R/(k+1)$. The quadratic coefficient sum in any equation is at most $5/2$. Thus on the unit tail ball the image norm is at most
\[
 \frac{5R(1+A)^2}{2(k+1)}<1,
\]
and the Lipschitz bound is at most $5R(1+A)/(k+1)<1$. The first inequality is checked for each component. The extra case $A=1$ follows from $10R<k+1$ for every listed step size, including $R=16,k=160$. The lower coefficients remain fixed under iteration. This proves an analytic solution for each possible exact input in the box. On $[0,h]$ each error is at most $4^{-(k+1)}$, also for the averaged series with coefficients divided by $j+1$. Horner evaluation uses $h$ at endpoints and the hull of $0,h$ in the tube. For $m_i$ the exact exponential of $-2\int q_i$ times the incoming value gives relative accuracy. Summing the integrals advances $\tau$.

If $\sum m_i<2^{-260}$ the code takes $h=16$. While $|q_i|<2$ one has $m_i\le 2^{-260}e^{64}<2^{-160}$, hence $|\Delta q_i|\le 40\cdot2^{-320}<2^{-310}$. The inflated $q$ box is strictly inside the bootstrap. The signed hull for $m$ in this tube suffices for all upper bounds. Exact positivity follows from the exponential. Positivity of $Q$ is checked on every tube, including these steps. Each run extends past 1088 and is restricted back to the common closed interval.

Every endpoint, including the initial slice, must enclose zero in $1+r(n)-|p|^2$ with absolute upper bound $2^{-102}<2\cdot10^{-31}$. There is no constraint projection. The all-time assertion uses (2), since evaluating a dependency-losing box of an entire step in the quadratic polynomial need not give 30 places.

## Readout and margins

The code checks throughout all tubes
\[
 \sum |n_i|<1.32,\qquad M<1.12,\qquad
 |E/H^2|^2+|B/H^2|^2<2.5 .
\]
The diagonal entries of the last tensors are
\[
 r_i+p_i(1-p_i),\qquad
 [n_i(3p_i-1)+(n_j-n_k)(p_k-p_j)]/2.
\]
Use $B=\mathrm{curl}\,k$ with the spatial orientation above. The magnetic identity and spatial curvature sums are independently expanded by symbolic expansion. The Euclidean four-index curvature norm divided by $H^2$ is at most $\sqrt{20}$ by the electric/magnetic decomposition (the two purely electric groups contribute $8|E|^2$, the mixed components $8|B|^2$).

The **guide** starts at $P$ and replaces $P$ by $(P+V)/(1+2P_b)-V$ with $V_b=1$, $V_i=-1$ otherwise, where $b$ is its negative index. In the ordered incoming axes the outgoing numerators are $u,1-u,u(u-1)$ over $1+(u-1)+(u-1)^2$. Reordering subtracts one when $u>2$ and inverts the remainder when $1<u<2$. The numerical solution is never advanced by this rule.

For each of the prescribed legs the passive slots are below $.02$ throughout. On every step where $|p_b|\le .01$ is possible the code proves
\[
 n_b>.51,\qquad r<-.11,\qquad p_b'>.11 .
\]
The endpoints of the leg have opposite strict signs. Hence there is exactly one upward zero. The ledger records a **post-zero witness** and its wall amplitude, then an exit with $\sum n_i<.004$. It records neither the exact zero time nor a maximum. At initial and exit readings the minimum spectral gap exceeds $.12$, the component errors relative to the successive guide triples are less than $.007$, the positive-eigenvalue ratio error is below $.03$ and at all three era starts it is below $.014$. This certifies the changes of dominant positive axis and the inversion branches, with the largest deviation at the final plateau. After the prescribed prefix there may be further bounces.

The exact partition times can be fixed independently of the perturbed solution. For instance take the 256-bit run and apply its step choices with the point rescalings in that run to the exact solution. For entirely decimal sampling use the lower edges of the exit time bins. They differ by at most $10^{-8}$, and (1) gives $|p_i'|,|n_i'|<10$ on the slab. The plateau margins allow this displacement. The sign and transversality proof extends through either displaced endpoint since the marked plateau components have magnitude above $.2$ and the passive slots there are below $.0041$ (initially $1/128$).

## Deleting a wall

For each slot set its initial $m_i$ to zero and keep the other two equal. This boundary class A experiment has $r=0$ and uses the uncorrected guide $P$. It no longer describes an invariant frame on $S^3$. The altered data are constrained and a validated step keeps the deleted coefficient exactly zero. Throughout its existence $m_i=0$ by uniqueness and $\dot q_i=-(m_j-m_k)^2/2\le0$. Even the upward sign event in that slot is impossible. This is a dynamical obstruction that does not depend on the ordering algorithm.
