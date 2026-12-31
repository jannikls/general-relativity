# Exact constrained centers with no Killing fields

The shadowing ball in [STABILITY](STABILITY.md) contains its homogeneous center. Here we specify a different center inside it and a radius for which the whole relative ball has zero spacetime Killing algebra. This section uses the same eight initial triples, spatial orientation, norm and round radius. A ten-row test at the identity of $SU(2)$ excludes global spacetime Killing fields. Three more rows give a uniform test for germs at every initial point.

## A right invariant transverse traceless direction

Write $g_0$ for the round initial metric, $P=\mathrm{diag}(p_i)$ for the **corrected** initial triple, $S=P-I/3$. Identify endomorphisms and forms using $g_0$. Let $T$ be right invariant with diagonal $(1,0,-1)$ at the identity in the initial orthonormal frame. Both $S$ and $T$ are trace free and divergence free. Indeed left and right translations preserve the round metric and the diagonalizing invariant frames have geodesic rows. Put
\[
 \gamma=\psi^4g_0,\qquad -k=\gamma/3+\psi^{-2}(S+zT).
\]
The conformal divergence rule gives zero divergence for the trace-free part (the divergence covector is multiplied by $\psi^{-6}$). Thus the momentum equation and trace $-1$ hold identically. The scalar equation is
\[
 -8\Delta_0\psi+R_0\psi+\tfrac23\psi^5-|S+zT|_0^2\psi^{-7}=0,
 \qquad R_0=3\nu^2/2.                                      \tag{4}
\]
Here contractions are bilinear even when using a complex parameter. The conformal scalar curvature formula proves Hamiltonian equivalence. At $(\psi,z)=(1,0)$ the linearization in $\psi$ is $L=-8\Delta_0+8+12\nu^2$.

For explicit analyticity bounds use $\|u\|_*=10^6|u|_{10}$ on scalar functions, submultiplicative by STABILITY, and sum over entries. The inverse of $L$ costs at most $1/8$ by the Casimir. The entries of $T$ in the left frame are components of an adjoint conjugation, and each unit right derivative of a component applies a rotation generator of operator norm at most 4 on the conjugated matrix. Hence $\|T\|_*<10^{19}$ by the ordered-word sum. Likewise $\|S\|_*<10^8$. In (4) put $\psi=1+b$, remove $Lb$ and apply $-L^{-1}$ to the rest. On $\|b\|_*\le10^{-30}, |z|\le10^{-100}$ this is a strict contraction into the ball. In detail the pure $b$ terms start at order two with scalar coefficients bounded by $100\cdot 2^j$ for $j\ge2$ (or use $10^4\cdot 2^j$). Their derivative norm is below $10^{-24}$. The change of the square has norm below $10^{28}|z|$. Multiplication by $(1+b)^{-7}$ costs less than 2 as an operator by the series including its identity term, with derivative cost below 10. Consequently the holomorphic solution obeys $\|b\|_*\le10^{30}|z|$. The resulting pair differs from the original in data distance by at most $10^{50}|z|$ by the same products. For real parameters $\psi>0$, and elliptic bootstrapping gives smooth data. For clarity $|k|^2_\gamma=1/3+\psi^{-12}|S+zT|_0^2$ and $R_\gamma=\psi^{-5}(-8\Delta_0\psi+R_0\psi)$. Multiplying the Hamiltonian by $\psi^5$ gives (4). A bare change in the trace-free part with $\psi=1$ generally violates it. The fixed point specifies the exact center without truncating the nonlinear constraint.

## A Weyl test with ten columns

Use $E=\mathrm{Ric}_{\gamma}+(\mathrm{tr}\,k)k-k^2$ and $B=\mathrm{curl}\,k$. Then $W=E:E-B:B$ and $Z=E:B$ are spacetime scalars, the latter oriented. These are the Weyl square and dual contraction up to constant factors. Define the spacetime tensors
\[
 A_{ab}=C_{acbd}\nabla^c W\nabla^d W,\qquad F=dW\wedge dZ
\]
with $C$ the Weyl tensor. At the identity take a Gaussian frame with index zero **past** normal, spatial indices the fixed initial left frame, which need not stay orthonormal under perturbation. For an infinitesimal isometry $X$ the independent jet variables are its value and the six skew entries of $\nabla_a X_b$. Use the following ten rows, in the order shown,
\[
 XW,\quad (\mathcal L_X dW)_i,\quad
 (\mathcal L_X A)_{ij}\ (i<j),\quad
 (\mathcal L_X F)_{0i}.
                                                               \tag{5}
\]
These rows are linear by the tensor Lie derivative formula. Vanishing of a Killing jet at one point implies vanishing throughout the connected domain by the Jacobi equation on geodesics.

At $z=0$, put $w=\partial_0 W$, $v=\partial_0 Z$. Both scalars are homogeneous on slices and $F=0$ on a spacetime neighborhood. As columns use the pure normal value, the boosts, the spatial rotations, then the three jets of generators of left translations with unit values at the identity. These last columns have only a bounded skew adjustment to a spatial value column. They are in the kernel of the first seven rows by symmetry. The first seven columns on those rows are triangular by groups, with absolute pivots
\[
 |w|,\quad |w|\ (3\text{ times}),\quad |w|^2|E_i-E_j|\ (i<j).
\]
Indeed $A$ has spatial diagonal $w^2 E$ and zero time entries. Keep the numerical jets in this basis fixed for subsequent matrices, using covariant skew entries for the derivative.

The derivative of the last three rows in the last three columns only needs $\mathcal L_{X_0}\delta F$ since $F_0$ vanishes identically. Here $X_0$ is an actual translation generator, extended without time dependence in background Gaussian coordinates. On the slice
\[
 (\delta F)_{0i}= e_i(w\delta Z-v\delta W).
\]
At the identity the function in parentheses is critical as shown below. Thus the desired block is its spatial Hessian. This detects motion in **all three** translation directions, while the first seven pivots also exclude boosts, rotations and normal displacement.

## Explicit first variation

Write $f=S:T$ as a function in the initial left frame. Along $e_i$, the components of $T$ are conjugated by a rotation with speed $\nu$. Thus
\[
 e_i^2 f=-2\nu^2(S_j-S_k)(T_{jj}-T_{kk}),\quad
 \Delta_0 f=-6\nu^2 f,\quad h=\delta\psi=2f/(8+60\nu^2).
\]
Use the moving conformal orthonormal frame. Only diagonal variations enter the two scalar contractions. They are
\[
 \begin{split}
 \delta P_i&=T_{ii}-6h S_i,\\
 \delta E_i&=-2 e_i^2h+10\nu^2 h+(1-2p_i)\delta P_i,\\
 \delta B_i&=-3\nu T_{ii}/2-8h B_i .
 \end{split}                                                    \tag{6}
\]
Indeed the spatial Ricci variation contributes $-2\nabla^2h-2\Delta h\,g_0-4h\mathrm{Ric}_0$. For the curl, left and right invariant trace-free forms have opposite curl eigenvalues $-3\nu/2,+3\nu/2$ by the round connection. The minus in $k$ reverses them. The conformal powers on differentiation give $-8hB$, and the derivative of the conformal factor and connection correction have zero diagonal curl on diagonal $S$. This uses the diagonal of the full curl of $T$, including derivatives of its off-diagonal entries.

Thus $w\delta Z-v\delta W=\sum L_i T_{ii}$ for constants $L_i$ defined modulo a common shift. At the identity, $T$ is diagonal. Its first derivative is off diagonal and the Hessian of this contraction is diagonal with entries
$-2\nu^2(L_j-L_k)(T_{jj}-T_{kk})$. Mixed entries vanish by the half-turns about coordinate axes. The numbers $w,v$ are computed by (1), differentiating the normalized electric and magnetic entries in ORBITS and adding $4M$ times the scalar for the physical scale. Here $H(0)=1$. [symmetry.py](../symmetry.py) computes $L_j-L_k$ by inserting each trace-free diagonal difference in (6). All comparisons are in $\mathbb Q(\sqrt{1+9\nu^2/4})$, with outward rational bounds for the one square root. [identities.py](../identities.py) requires on all eight triples
\[
 |w|>.59,\quad \min_{i\ne j}|E_i-E_j|>.068,\quad
 \min_{i\ne j}|L_i-L_j|>.0024 .
\]
The first seven pivots therefore exceed $.02$ and the three Hessian pivots exceed $10^{-7}$ in absolute value.

## Uniform control of the finite jet and an explicit open ball

For reproducibility here are coarse upper bounds for the dependence of (5) on arbitrary nearby data. They are intentionally much larger than the first variations. Row entries in the fixed column basis extend holomorphically to complex data distance $10^{-4}$ about the homogeneous data with absolute values below $10^{900}$. Only a finite Gaussian jet is used in this assertion.

1. In Gaussian time $t$ increasing to the past use $\partial_t\gamma=2k$, $\partial_t k=-\mathrm{Ric}_\gamma-(\mathrm{tr}\,k)k+2k^2$ in fixed components. These determine the jets recursively, also off the constraint surface. Use the actual spacetime curvature of this jet to form the Weyl tensor, and the square and dual contractions for $W,Z$. No off-shell Gauss identity is needed.
2. Sum the absolute values over words of the fixed rows $Y_i/256$ with weight $10^{-6j}/j!$ at spatial length $j$ and over time orders $l$ with weight $10^{-40l}/l!$. Retain $j+l\le5$ for the metric and $j+l\le4$ for $k$. These are submultiplicative norms by the shuffle rule, whether or not spatial rows commute. A derivative, dropping the available order by one, costs at most $5\cdot10^6$ spatially or $5\cdot10^{40}$ temporally. The initial spatial jets of $\gamma-I$ have norm below $.001$ per entry by STABILITY and commutation of left rows with right derivatives, and those of $k$ below 2. At every truncated time degree the corresponding bounds are $.01$ and 3. Indeed inverse entries cost below 2 by the geometric series. Spatial connection entries are below $10^{10}$ by Koszul with structure constants $\nu$, and spatial Ricci entries below $10^{24}$ by one derivative and two connection factors. Integrating a time coefficient costs $10^{-40}$. To compute degree $l+1$ of $k$ use degree $l$ of the metric with two extra spatial derivatives, available since $j+(l+1)\le4$ implies $j+2+l\le5$. To compute degree $l+1$ of the metric use degree $l$ of $k$ with unchanged spatial order. This proves the bounds by induction.
3. For the resulting metric five-jet, full connection entries are below $10^{45}$, curvature and Weyl below $10^{102}$, and their first through third covariant derivatives below $10^{151},10^{200},10^{249}$. These follow by the derivative bounds on truncated jets and sums over at most four indices per contraction. The volume form uses the square-root series at determinant one. Hence $W,Z$ and their derivatives through third order are bounded respectively by $10^{220},10^{270},10^{320},10^{370}$, and $A,\nabla A,F,\nabla F,\nabla^2 F$ by $10^{740}$. The Lie derivative adds at most three slot actions with one raised jet index and the value term. Background translation derivatives are below 10 by Koszul and the shape operator. This gives the claimed $10^{900}$ with room to spare.

Holomorphic here refers to power series on the finite jet variables composed with their bounded linear initial evaluations.

Take
\[
 z_* = 10^{-4800},\qquad \delta_{\rm free}=10^{-7000}.
\]
At the exact conformal center Cauchy's inequality on $|z|=10^{-100}$ bounds the change of any entry by $10^{1001}|z_*|$ and the error after linearization by $10^{1101}|z_*|^2$. Inside the stated ball around this center, Cauchy's inequality in a unit data direction on radius $10^{-5}$ adds at most $10^{906}\delta_{\rm free}$ per entry. Divide the last three rows by $z_*$. Their last three columns then differ from the Hessian block by less than $10^{-1200}$, their first seven entries are below $10^{1002}$, and the top right block is below $10^{-3700}$.

For the inverse estimate on the leading seven rows one can avoid any large cofactor bound. The first column below the first pivot is at most $10^{900}$, and the spatial $A$ rows on pure boosts vanish because $A_{0i}=0$. All remaining off-diagonal entries of the seven-column block vanish at the background. Thus its inverse has norm below $10^{910}$ by one forward substitution. Its perturbation stays invertible with inverse below $10^{911}$. The correction in the last Schur complement is below $10^{-1700}$, so (5) is injective everywhere in this ball at the identity. This proves exclusion without an unspecified smallness threshold. The entire ball lies in the shadowing region since $10^{50}z_*+\delta_{\rm free}<e^{-10000}$.

## Uniform test on the initial slice

At an arbitrary initial point include the three extra rows
$(\mathcal L_X\nabla F)_{i0i}$, with no sum. They obey exactly the same jet bounds, and the same top seven pivots apply. Use the background translations as the last columns, normalized at the point. Since the background $F$ vanishes and these translations preserve the background connection, the variation in these columns is $\nabla\mathcal L_{X_0}\delta F$. In $(i,0,i)$ the two slot connection terms vanish by skewness since $\bar\nabla_i e_0$ is along $e_i$ and $\bar\nabla_i e_i$ along $e_0$. The translations commute with the left rows and Gaussian time. Consequently the six bottom rows on a translation $X_0$ in the first variation are exactly
\[
 e_i (L:B_*),\qquad e_i^2(L:B_*),\qquad B_*=X_0(T)
\]
where $X_0$ acts on left-frame components. In those components $T(x)=\mathrm{Ad}_{x^{-1}} T(1)\mathrm{Ad}_{x^{-1}}^t$ and $B_*$ is a conjugate of the commutator of $T(1)$ with a constant skew generator. The generator is a cross product matrix of speed $\nu |X_0|$ by the bracket normalization. Hence $|B_*|_F\ge\sqrt2\nu |X_0|$ by the eigenvalue gaps of $T(1)$, and $B_*$ is trace free.

The first three rows have absolute values $2\nu |L_j-L_k||B_{*jk}|$, and the extra rows have absolute values $2\nu^2 |L_j-L_k||B_{*jj}-B_{*kk}|$. For a trace-free symmetric matrix the largest of the off-diagonal entries and diagonal differences in absolute value is at least one third of its Frobenius norm. Thus the six-by-three derivative block has lower bound $10^{-10}|X_0|$ in maximum row norm. The same row scaling and Schur estimate above preserve injectivity on the whole indicated ball, uniformly at all points. There is no Killing germ through any point of the initial slice. All derivative evaluations here require only the finite jet orders already bounded. Smooth data can be used throughout, or one can use the Sobolev regularity in STABILITY.

In particular no pair in these balls is spatially homogeneous. A homogeneous pair would have local symmetry germs extending by local uniqueness of the Cauchy problem. This argument makes no assertion about every possible germ disjoint from the initial slice.
