# A uniform wave-map gauge estimate

The numerical input is just the tube bounds in [ORBITS](ORBITS.md). This is a written quasilinear energy argument. I give the norm and deliberately generous local constants so that the size of the data neighborhood does not depend on a hidden equivalence of norms on a very anisotropic late slice.

## Norm and claim

On $SU(2)$ use probability Haar measure. Let $Z_i$ be the right invariant frame of the **unit** round sphere, equal to $Y_i$ at the identity. Write
\[
 |u|_s^2=\sum_{j=0}^s\sum_{|I|=j}\int |Z_Iu|^2
\]
with all ordered words and Euclidean sums over tensor components. On the initial slice take components in $e_i=Y_i/256$. Use the same norm for all eight backgrounds. The data distance is
\[
 d=|\gamma-\bar\gamma|_{10}+|k-\bar k|_9 .
\]
Bars refer to one exact orbit. **For constrained data with $d<\exp(-10000)$ the vacuum development in the gauge below covers $0\le\tau\le1088$.** In background orthonormal components $h=g-\bar g$, the norm of $(4h,\partial_\tau h,D_i h)$ at order nine stays below $10^{-130}$. This assertion permits non-CMC data. Symmetry exclusion uses a smaller ball in [SYMMETRY](SYMMETRY.md).

Here are useful elementary constants. The round Casimir $-\sum Z_i^2$ commutes with the rows. Order $j$ in the squared norm equals the quadratic form of its $j$-th power, by integration by parts. The spherical harmonics of degree $l$ have eigenvalue $l(l+2)$ and the sum of squares in a probability-orthonormal basis is $(l+1)^2$ by invariance and dimension. Cauchy–Schwarz gives
$\|u\|_\infty\le 3|u|_2$ since $1+\lambda+\lambda^2\ge(1+\lambda)^2/2$. This works for vector lists too. A single unit left row maps order $s+1$ to $s$ with norm at most one by commutation and the equality of the two Casimirs.

For $4\le s\le10$ a scalar product costs at most $10^6$ in this norm. For each of at most $2^j$ Leibniz subsets at order $j$ put the shorter list in vector $L^\infty$ and the longer in $L^2$, then sum over orders. In $[Z_I,F]D_i v$ with $|I|\le9$, all terms have a positive derivative on $F$. When its order is $\le 5$ put that factor in $L^\infty$. Otherwise the differentiated $D_i v$ has order at most four including $D_i$. This gives the same $10^6 |F-F_0|_9 |v|_9$ bound for a spatial constant $F_0$ when $D_i$ has coefficient at most one on a unit left row.

## Reduction and frame

Use the identity wave map into $\bar g$, with $C^a{}_{bc}=\Gamma(g)^a{}_{bc}-\bar\Gamma^a{}_{bc}$ and $F^a=g^{bc}C^a{}_{bc}$. Solve
$\mathrm{Ric}(g)_{ab}-\nabla^g_{(a}F_{b)}=0$.
Set the initial metric time components to the background ones. In the background frame let $v=\partial_\tau h$, $d_i=D_i h$, $D_i=H^{-1}e_i=\sqrt{n_j n_k}\,Y_i/2$. At time zero
\[
 v_{ij}=2(k_{ij}-\bar k_{ij})+(p_i+p_j)h_{ij}.
\]
This follows by differentiating the spatial components on the moving frame with initial lapse one and shift zero. Determine the remaining four velocities from
$g^{ab}(\bar\nabla_a h_{bc}-\bar\nabla_c h_{ab}/2)=0$.
For spatial $c$ the missing term is $-v_{0c}$, and for $c=0$ it is $-v_{00}/2$. Thus the initialization is triangular. The Bianchi identity gives the linear homogeneous gauge wave equation with Ricci potential for $F$. Its tangential first derivatives vanish initially and the normal Einstein constraints give the four zero normal derivatives (in an orthonormal frame the normal Einstein components reduce to half these derivatives). Uniqueness gives $F=0$.

For clarity, the local theory used here is the ordinary compact Cauchy theorem for quasilinear symmetric hyperbolic systems. A positive time matrix, smooth coefficients, spatial $H^s$ data with $s>3/2+1$ and values inside the hyperbolic region give a local solution, continued while the norm stays bounded and hyperbolicity stays uniform. See [Friedrich and Rendall on hyperbolic reductions and the Einstein Cauchy problem](https://arxiv.org/abs/gr-qc/0002074). The explicit estimate below replaces the need for any quantitative lifespan in that input. Equivalently one obtains the local step by freezing coefficients, the differentiated $L^2$ estimate below with bounded coefficients, and contraction of successive differences one order lower on a sufficiently short interval. The gradient variables satisfy their defining equations by differentiation of $\partial_\tau h=v$.

The $e_a$ frame is parallel along $e_0$. Write $A_i$ for the matrix acting on the two covariant slots in $H^{-1}\bar\nabla_i=D_i+A_i$. The vector connection has one boost of magnitude $|p_i|$ in the $0i$ plane and a rotation of magnitude $|n_j+n_k-n_i|/2$ on the complement, by Koszul. Therefore
\[
 a=\left(\sum_i\|A_i\|_{op}^2\right)^{1/2}
 \le 2\sqrt{1.12+3(.66)^2}<3.12 .
\]
Also $[\partial_\tau,D_i]=(p_i-M)D_i$. The divergence of $D_i$ in Haar measure is zero. Crucially $Z_I$ commutes exactly with all four scaled rows.

## Principal and lower terms

Write $G^{ab}$ for $(\eta+h)^{-1}$ in this frame, $\eta=\mathrm{diag}(-1,1,1,1)$. Put $U=(4h,v,d_1,d_2,d_3)$. The differentiated quantities in the first order equations are
\[
 \begin{split}
 (4h)'&=4v,\\
 -G^{00} v'&=2G^{0i}D_i v+G^{ij}D_i d_j+L(U)+N(U),\\
 d_i'&=D_i v+(p_i-M)d_i ,
 \end{split}                                                     \tag{3}
\]
where
\[
 L=(1-M)v+2\sum A_i d_i+\sum A_i^2 h+\mathcal R h,
 \qquad \|\mathcal R\|\le 2|\overline{\mathrm{Rm}}|/H^2 <9 .
\]
Here $\mathcal R$ is twice the background curvature contraction up to curvature sign convention. $N$ vanishes through degree one. To verify the separation, substitute
\[
 2C^a{}_{bc}=G^{ad}(\bar\nabla_b h_{cd}+\bar\nabla_c h_{bd}-\bar\nabla_d h_{bc}),
\quad
 \mathrm{Ric}_{ab}=\bar\nabla_c C^c{}_{ab}-\bar\nabla_b C^c{}_{ac}
 +C^c{}_{cd}C^d{}_{ab}-C^c{}_{bd}C^d{}_{ac}.
\]
Lower $F$ before differentiating. Derivatives on inverse metrics use $\bar\nabla G=-G(\bar\nabla h)G$. The mixed Hessians cancel after commuting the background derivatives, leaving $-G^{cd}\bar\nabla_c\bar\nabla_d h_{ab}/2$, curvature times $h$ contracted with $G$, and products of first derivatives. At $G=\eta^{-1}$ the Ricci contractions vanish and the remaining two Riemann contractions agree. Divide by $H^2$ after multiplying by $-2$. In the trace of the background Hessian the time term is $-v'-Mv$, and subtracting the spatial connection trace adds $v$. Spatial connection matrices are spatially constant. Mixed Hessians use $D_i v$ and the displayed commutator, so their lower terms carry $G^{0i}$. This yields (3).

To quantify the small nonlinear remainder, the following bounds refer to the unweighted norm $B=|U|_9\le10^{-130}$.
* On the complex component polydisk $|U_\ell|\le10^{-3}$, $G$ has entries below 2 by the geometric series. All normalized background vector connections have entries below 2 and their time derivatives below 30 by (1). Normalized first derivatives of $h$ and the lower part of normalized second derivatives have entries below $10^5$. For the latter apply $\partial_\tau$ or $D_i$ to $v,d_j,A_jh$, add the log derivative of $H$, subtract the connection on the derivative index, and remove derivatives of $v,d$. Each connection acts on at most three slots.
* The undifferentiated source in (3) on this polydisk is bounded componentwise by $10^{30}$. For example $C/H$ is below $10^7$, the inverse derivative divided by $H$ below $10^8$, and each differentiated $C/H^2$ after omission of principal derivatives below $10^{16}$. The formula for lowered $F$ is $G^{ab}(\bar\nabla_a h_{bc}-\bar\nabla_c h_{ab}/2)$. Even multiplying the displayed Ricci and gauge sums by $2\cdot4^4$ leaves the stated bound. This also bounds the Taylor coefficients of degree $j$ by $10^{30+3j}$ via Cauchy. The coefficients depend only on time. For a full component polydisk one may project the tensor slots onto symmetric matrices by averaging before applying these bounds.
* There are at most $80^j$ monomials of positive degree $j$ per entry. Using the product bound at order nine and summing from $j=2$ gives $|N|_9\le10^{65}B^2$. Indeed the degree-two majorant including component summation is at most $80\cdot10^{30}(80\cdot10^3)^2 10^6 B^2$, and the subsequent ratio is at most $80\cdot10^9 B$. The same calculation from degree one with bound 2 gives $|G-\eta^{-1}|_9\le10^{10}B$ (a linear monomial costs no product constant). The initialization formulas give $|U(0)|_9\le10^{35}d$ by these same inverse bounds and at most two products with $G$.
* Divide the middle equation by $-G^{00}$ before commuting. The principal coefficients so obtained are also analytic and bounded by 10 on the polydisk. The order-nine commutators are below $10^{30}B^2$ by the commutator bound, including the finite component sums. The divided source differs from $L$ by at most $10^{66}B^2$ by the same Cauchy estimate. Derivatives of the symmetrizer and flux coefficients in $\tau,D_i$ are bounded in sup norm by $10^{25}B$ using $h'=v,D_i h=d_i$ and the inverse rule. All these estimates are uniform even when one $D_i$ is extremely small.

## Energy and continuation

Use the squares of all ordered jets of $U$ with block matrix
$S=\mathrm{diag}(1,-G^{00},(G^{ij}))$ on the three groups, tensored with identity on tensor components. Call the square root of their summed integrals $\mathcal E$. The fluxes after multiplication by $S$ are symmetric, so integration by parts leaves only flux derivatives. $\|S-I\|_\infty\le10^{12}B$. With identity weights the production from the displayed linear lower terms, divided by $B^2$, in **half** the squared energy derivative is at most
\[
 \max(1-M,\max_i(p_i-M),0)
 +a+\frac{16+a^2+9}{8}
 \le 2/3+3.12+\frac{25+3.12^2}{8}<8.2 .
\]
Indeed $p_i\le\sqrt M$, $M\ge1/3$. The mixed gradient term costs $2a|v||d|$ and the $h,v$ pair costs $(16+a^2+9)|h||v|$. The change of weights, coefficient derivatives, commutators and nonlinear production together cost at most $10^{100}B^3$ by the preceding bounds. Hence $\mathcal E'\le8.5\mathcal E$ in the bootstrap. At a putative first contact
\[
 B\le 4\cdot10^{35}\exp(8.5\cdot1088-10000)<10^{-130}.
\]
The strict inequality closes the estimate. The background on this closed slab is smooth with positive $a_i,H$ by (1). The symmetric hyperbolic continuation criterion now applies. The slice clock remains timelike and the compact slices are Cauchy on the slab. Smooth data persist by the higher differentiated equations. The same estimate at the stated Sobolev orders follows by the local theory or smooth approximation for the reduced equations.

## Reading the perturbed walls

Fix the spatial marking by the positive inverse square root of the induced metric matrix in the background spatial frame. Take the normal with the same time orientation. Read the diagonal components of $-k/H_{\rm act}$ and the cyclic brackets divided by $H_{\rm act}=-\mathrm{tr}\,k$. At plateaux use the spectrum as well. This marking, and the time and spatial labels, are part of the convention. The initial principal-frame test below uses eigenvectors instead.

Here are details on the size of the conversion. The order-nine estimate bounds every component of $h,v,d$ with up to two $D$ derivatives by $10^{-125}$, by the Casimir inequalities. Equation (3) bounds $v'$ by $10^{-100}$ in sup norm directly (the quadratic estimate and first spatial derivatives suffice), and similarly $d_i'$. In the background frame write $N=\pm G^{a0}e_a/\sqrt{-G^{00}}$ for the unit normal, $J=(I+h_{sp})^{-1/2}$. The normalized shape tensor comes from $g(\bar\nabla_{Je_i}N+C(Je_i,N),Je_j)/H$ with the appropriate sign. The normalized bracket coefficients come from
$J_i^a J_j^b [e_a,e_b]/H+ (J_i^aD_aJ_j^b-J_j^aD_aJ_i^b)e_b$ followed by $J^{-1}$. These expressions and one time derivative differ from the background by less than $10^{-60}$. For example the inverse and square-root series and their first two differentials have norm below 100 on a matrix ball of radius $.01$, the background coefficients and derivatives are below 30, and each product above contains at most six matrix or vector factors before a single differentiation. The conversion by $H_{\rm act}/H$ divides by a trace within $10^{-59}$ of one. In particular errors below $10^{-40}$ suffice in all marked components and their first time derivatives. Fixed labels are timelike curves. The zero and derivative margins in ORBITS imply exactly one marked zero in each specified leg uniformly on $S^3$. The bracket there exceeds $.50$ with passive slots below $.021$. At the initial slice all three cyclic coefficients in the **principal** frame exceed $.007$ in magnitude. Indeed the eigenvalue gap exceeds $.12$ and one can differentiate the eigenvector equation with denominators $>.1$ to bound the change of frame and its first spatial derivatives by $10^{-35}$, up to permutation and signs. At every plateau the symmetric eigenvalue inequality and division by a positive eigenvalue $>.3$ give ratio errors below $10^{-5}$ even with decimal timing. Thus every digit has the same reading on the whole data ball.

No general CMC estimates, elliptic comparison, torus embedding or limiting Mixmaster law enter this stability calculation.
