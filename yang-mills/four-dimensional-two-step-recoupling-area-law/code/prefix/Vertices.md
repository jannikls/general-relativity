# From the SU(3) vertex integral to the periodic defect

## Statement and dependency order

Use positive oriented links with normalized Haar law, one Wilson factor $w=\exp(\beta\,\mathrm{ReTr}(U_p)/3)$ per positive face, and periodic boundary conditions. Period two has distinct parallel links. Let $\widehat Z$ divide the partition by $c_0$ per face. The input to the whole-box argument is exactly
$$
 D_d=2\log\widehat Z(2,4,\ldots,4)-\log\widehat Z(4,\ldots,4).
$$
The normalization cancels. Sections below prove the inequalities evaluated by cover.cpp. The output is an upper bound on this **full** log defect including all winding sectors. The cell maxima and defect budgets are in README. TRANSFER proves the propagation and thermodynamic statements and AREA supplies the stronger initialization, center estimate and charged-rectangle argument. This is a computer-assisted proof with the implementation assumptions in SCOPE.

## 1. Character weights and the positive transfer

For $\rho=(p,q)$ use $d_\rho=(p+1)(q+1)(p+q+2)/2$, $\bar\rho=(q,p)$ and $t(\rho)=p-q\bmod 3$. Set $w=\sum c_\rho\chi_\rho$, $u_\rho=c_\rho/(d_\rho c_0)$, $u=u_{(1,0)}$. The Pieri steps for multiplication by $3+\bar3$ are $(1,0),(-1,1),(0,-1)$ and their negatives, omitting negative labels. With path counts $a_{k\rho}$ this gives
$$
 c_\rho=\sum_{k\ge0}a_{k\rho}(\beta/6)^k/k!,\qquad \sum_\rho d_\rho a_{k\rho}=6^k.
$$
Thus the coefficients are nonnegative, $0\le u_\rho\le1$ by the character bound, and $\sum d_\rho^2u_\rho=e^\beta/c_0$. Absolute convergence follows, also for finite products with fixed polynomial dimension factors by factorial decay. In the actual range, a tail after degree $K=100$ or $120$ costs at most $2\beta^{K+1}/(K+1)!$ before division by $c_0$. The ratio of successive terms is below $1/2$. For the stronger $\sum d^3u$ tail, at step $k$ use the largest dimension at balanced labels of total degree $k$. Its ratio at successive steps is bounded by $(1+2/(k+1))^3$ for $k\ge21$ by the dimension formula. The same geometric bound works above 100. In input.py the first omitted dimension is bounded by $102^3$. For labels beyond degree 20 the dimension is at least 253, so the residual $\sum d^2u$ divided by $253^3$ bounds the missing $\sum u/d$.

We have $u=(\log c_0)'$ and $u'=\mathrm{Var}_w(\mathrm{ReTr}/3)\ge0$. Every other nonconstant series begins at degree at least two. Hence $\beta(\log u_\rho)'\ge2-\beta u$ for these. At 4.8, the largest argument needed for monotonicity, the enclosed $u$ is below $0.34$ (inputs, independent checks). This proves monotonicity on the entire range needed, including doubled couplings for the 4D estimate. Also $c=c_0(2\beta)/c_0(\beta)^2$ increases by convexity. The larger arguments used only to compute $c$ need no multiplier monotonicity.

On the gauge invariant slice let $K$ be link convolution by $w/c_0$ with site gauge projection and $W$ multiplication by the spatial normalized weights. Schur orthogonality gives multipliers $\prod_\ell u_{\rho_\ell}$ on each invariant link sector. Thus $M=\sqrt K W\sqrt K$ is positive trace class. Its nonzero spectrum agrees with $\sqrt W K\sqrt W$ and gluing gives $\mathrm{Tr}\,M^T=\widehat Z$. This holds with a fixed **spatial** center twist in every layer since $W_m>0$. Electric twists act instead by unitary gluing. TRANSFER gives details.

## 2. Splitting a link and then a face

Expand a character network in matrix entries. For each integrated link the tensor product of its incident representations, dualizing reversed occurrences, averages to the orthogonal Haar projector on its invariants. Write the projector as the sum of all orthonormal rank-one projectors, including multiplicity. Put the ket and bra at opposite ends. The integral is now $\sum_{(i_\ell)}\prod_v A_v$, each index entering exactly two distinct factors. Take absolute values and eliminate a single index by Cauchy–Schwarz, holding all other indices fixed. Each affected factor becomes its partial $\ell^2$ norm. Iteration gives the product of the full norms. Recombining each squared norm into independent projectors gives
$$
 S_v=\sum |A_v|^2
 =\int\prod_{(i,j)\ {\rm corner}}\chi_{\rho_p}(h_i h_j^{-1})\,dh\ \ge0,\qquad
 |I|\le\prod_v S_v^{1/2}.
$$
The graph nodes here are half-links at one site. Every face has four distinct corners. Split its nonnegative coefficient $f_p$ into four fourth roots and eliminate that face label by four-factor Hölder. The same partial-norm argument yields
$$
 \sum_{(\rho_p)}\prod_p f_p\prod_v S_v^{1/2}\le\prod_v\Psi_v^{1/4},
 \qquad \Psi_v=\sum_{\rho\ {\rm at}\ v}\prod_{p\ni v}f_p S_v^2 .
$$
First take finite supports, then use monotone convergence. This proves the needed version for distinct endpoints and distinct face corners. Self-loops in a period-one cell would require another argument.

Let $P_t$ fix the link trialities. Multiplication by a spatial pattern $W_q$ shifts them by $\partial q$. For each allowed $q$, the squared norm of $P_t\sqrt K W_q1$ is a slab with two conjugate slices and one temporal layer. The squared Hilbert–Schmidt norm of the corresponding block is $\mathrm{Tr}(P_tK W_q P_{t'} K W_q^*)$, with two temporal layers. Temporal plaquette coefficients are $d_\rho u_\rho$ restricted to the specified link classes. Gauge integration gives the same spatial face weights on the two slices up to conjugation. Thus the product of vertex bounds occurs twice, canceling the square root. Triangle inequality gives
$$
 \|P_tM1\|\le\sum_{\partial q=t}\prod_v\Psi_v^{1/4},\qquad
 \|P_tMP_{t'}\|_2\le\sum_{\partial q=t-t'}\prod_v\Psi_v^{1/4}.
$$
Here $\|\cdot\|_2$ is the Hilbert–Schmidt norm for a map. The graphs have pairs of opposite spatial half-links, plus a part of size one or two for time, and all edges between parts. The same proof allows disjoint refinements of the link classes. Twists of modulus one disappear from these absolute bounds. The row reduction of the oriented boundary over $\mathbb F_3$ gives image/kernel dimensions $3/1$ on $2^2$ and $14/10$ on $2^3$. For each boundary use a particular preimage plus every kernel element. Winding cycles supply the remaining flux sectors. audit.py checks the ranks independently.

## 3. Exact recoupling

The two vertex integrals needed beyond elementary reductions are on the tetrahedron and the octahedron. For each spin assignment, integrate the group element at each graph node. This produces the squared absolute value of a full contraction summed over an orthonormal basis at **each** node. Selecting one intertwiner in a multiplicity space would generally change the answer.

inv.py uses the polynomial representation with highest monomial $z_1^p w_3^q$ and operators $E_{ij}=z_i\partial_{z_j}-w_j\partial_{w_i}$. It is harmonic under $\sum\partial_{z_i}\partial_{w_i}$, which commutes with the action. The kernel has dimension $\binom{p+2}2\binom{q+2}2-\binom{p+1}2\binom{q+1}2=d_\rho$ since the adjoint, multiplication by $\sum z_iw_i$, is injective. The factorial monomial metric makes $E_{ij}^*=E_{ji}$. Lowering and exact orthogonalization in each weight produce the expected dimension and close under all four simple generators. In the conjugate realization use $-E_{ji}$ and reverse the weights. This is the dual via the real diagonal metric.

For a node, remove the last leg and solve both raising equations at its dual highest weight by an integer nullspace. The multiplicity is checked against tensor products. Invariance under the lowering operators reconstructs the other columns by rational elimination. The program orthogonalizes, clears denominators, checks nonzero length and checks all four infinitesimal equations on every resulting tensor. These tests plus dimension establish completeness since SU(3) is connected. Store the integer metric on one end of every leg, together with the squared norms $n_{v,i}$ before lowering the indices. The tensor with label zero has metric one.

network.cpp contracts the sparse tensors across two pairs or two triangles. Cutting one additional edge leaves an equivariant endomorphism of an irreducible, hence a scalar. Pinning one diagonal component and multiplying by its dimension recovers the trace even in the orthogonal, unnormalized basis. With this factor restored the exact number is
$$
 S(\rho)=\sum_{(i_v)}\frac{C(\rho,i)^2}{\prod_v n_{v,i_v}} .
$$
The signed contractions are integral, with overflow traps and sanitizer replays. The final squares and quotients use GMP. The real tensor convention removes the need for complex conjugation in this formula. Equal legs can be permuted because the sum uses the entire invariant space.

config.py enumerates admissible labels, quotienting by graph symmetries with edge dualization and global conjugation. The tetrahedral list is $p+q\le5$ in every triality, giving **9,916** representatives. The charged octahedron uses $(1,0),(0,2),(2,1),(4,0),(1,3)$ or their duals, with at most one of the last three or exactly two $(2,1)$ types. This gives **45,560** representatives. See s6.rat and s12.rat. Both tables are rebuilt from the stored bases in every exact replay. The order of the legs is in `exact/c6` and `exact/c12`. The independent identities check both the multiplicity normalization and edge orientation.

## 4. Bounds for the other labels

On $H=G\times G$ the integral for $\Psi$ has edge functions $\sum_\rho d_\rho u_\rho\chi_\rho(h)\chi_\rho(h')$ with the specified restrictions. More generally use nonnegative character coefficients $f_\alpha$ on $H$. This is coefficient positivity, even for complex-valued functions. In the remaining graph integrate everything except the two ends of the chosen edge. Common left and right invariance give a central function of their quotient. Its character coefficient $\phi_\alpha$ is a closed character network with one extra dual edge and is nonnegative by the projector identity. Deletion gives $D=\phi_0$, contraction gives $C=\sum d_\alpha\phi_\alpha\ge D$. Thus if $X\ge\max_{\alpha\ne0} f_\alpha/d_\alpha$,
$$
 \Psi\le f_0D+X(C-D)\le(f_0-X)_+ D+XC .
$$
Use the actual $C,D$ in the first step, then upper endpoints for both nonnegative terms. This explains why rounding $X$ upward is safe. Any omitted set contributes at most its maximum coefficient-to-dimension ratio times $C$, also bounded by its sum of ratios. Use a union bound over omitted edges.

Integrating a leaf selects the trivial term. Consistently oriented series edges give $f_\alpha g_\alpha/d_\alpha$, and parallel edges use the nonnegative tensor multiplicities in both copies. At cutoff $P=5,7,9$ the two implementations handle the missing parallel outputs as follows.

* first.hpp adds upper bounds for the first output missing and for the second output missing, permitting double counting. With the sum tables this bounds the sum of omitted ratios. With the maximum tables it bounds each individual omitted ratio, as detailed in SCOPE.
* vfk3.hpp uses $h_{ij}=\max_{a\ {\rm missing}} N_{ij}^a/d_a$ and $U_{kl}=\sum_{ij}h_{ij}F_{ik}G_{jl}$. An output with first component missing and second $b$ retained costs at most $\sum U_{kl}N_{kl}^b/d_b$. If both are missing use $\sum U_{kl}h_{kl}$. Take the maximum. The exact coefficient arrays are symmetric in the two copies throughout, so this covers a missing second component too. This argument applies to the exact arrays below their rounded entrywise envelopes.

After a contraction the pending edges form a star at the merged vertex. At three vertices or fewer, an unlisted parallel output vanishes only once there is no further parallel edge on that pair. The other endpoint then has at most one remaining incident edge and that label is listed. An earlier merge with a repeated pair must still pay for missing outputs. Both versions test this condition. Pending edges turning into loops are evaluated at identity or included in the forest bound.

For an unexpanded remainder restore the original edges of the affected subgraphs using their masks. Undoing a series integration is exact, restoring discarded positive coefficients enlarges the integral, and loops cost their identity value. For each nonloop edge use the same $p\ge2$ with $p\ge |E(A)|/(|A|-1)$ on every vertex subset $|A|\ge2$. The constant vector $1/p$ belongs to the forest polytope. Indeed the subset inequalities imply every edge-set rank inequality by summing over connected components. For nonnegative edge costs the greedy forest maximizes the linear objective, by summation over sorted prefixes and their ranks. This proves membership by separation, allowing negative costs by discarding them. Decompose into forests with these marginals, use Hölder on the product of forest integrands with edge powers $p$, then integrate leaves. The result is $\prod\|F_e\|_p$.

The lower even norms come from character orthogonality and the squared product coefficients. For the larger list norm.py evaluates even moments through ten on the Weyl grid of order 96 in each independent torus angle on each group copy. The character frequencies in each coordinate are at most $p_\rho+q_\rho$ by the weights of the generating fundamentals. Squared Vandermonde adds at most four, so $10\cdot9+4<96$. Discrete averaging therefore keeps exactly the constant term. Permutations and center shifts preserve the modulus in a fixed triality. The omitted sup norm is bounded by $\sum d^3u$. A subclass is bounded by the full triality norm at even powers by expansion and positivity of the trivial multiplicity. Interpolate consecutive even norms in $1/p$, then use the identity bound for infinity. MPFR forms the requisite integer powers and roots upwards.

For a tetrahedral core, contract the two exact $S$ arrays against the edge coefficients on the chosen first four or five labels per class, charging the rest edge by edge. For a charged octahedron charge any edge outside the five, then any heavy pair other than two ordinary 15s. Configurations with at least three ordinary 15s have at least three such pairs, so one third of the ordinary-pair sum suffices. Overlap only increases these nonnegative bounds. A contraction order, a cutoff for recursion or a minimum between valid estimates can change efficiency without deleting any remainder.

## 5. The vacuum column and twisted fourth moment

Fix $\omega=e^{2\pi i/3}$. Link-triality cycles modulo boundaries give the electric flux sectors. In the zero sector write $M=\left(\begin{smallmatrix}t&v^*\\v&G\end{smallmatrix}\right)$ relative to the constant and its orthogonal complement. Multiplying twice and taking the squared Hilbert–Schmidt norm gives
$$
 \mathrm{Tr}\,M^4=t^4+4t^2\|v\|^2+2\|v\|^4+4t\langle v,Gv\rangle+
 4\langle v,G^2v\rangle+\mathrm{Tr}\,G^4 .
$$
Add the other sectors' fourth traces. A matrix of nonnegative block Hilbert–Schmidt upper bounds dominates every cyclic product by Schatten Hölder. Its fourth trace and corresponding two quadratic forms therefore suffice. For positive $G=A^*A$, splitting into sets of blocks also gives $\|G\|_4=\|AA^*\|_4\le\sum_b\|AP_bA^*\|_4=\sum_b\|P_bGP_b\|_4$ where the subscript four denotes Schatten norm.

### Planar entries

On a plaquette boundary with all fundamental or dual charges and trivial spectators the gauge invariant space is one dimensional. The normalized loop character spans it by Schur orthogonality. Two oppositely winding disjoint length-two lines give the product character. The multiplier from $\sqrt K$ is $u^2$. To compute the projection, merge adjacent two-dimensional faces using
$$
 \int\chi_A(Xg)\chi_B(g^{-1}Y)\,dg=\delta_{AB}\chi_A(XY)/d_A .
$$
A connected orientable genus $g$ region with $b$ boundary cycles and $f$ faces of fixed label $S$ gives $d_S^{2-2g-b}u_S^f\prod_i\chi_S(H_i)$ with induced orientations. This follows by merging a spanning tree of faces, then using $\int D_S(h)XD_S(h)^{-1}dh=\mathrm{Tr}(X)I/d_S$ to split boundary words and eliminate handles. A central twist adds the phase of the region label. Separate coincident boundary vertices along the boundary walk when faces meet only at a vertex. There is no vertex integration variable in this gluing rule.

For a marked face, its weight contributes $d_Ru_R$ and the remaining punctured torus $u_S^3/d_S$. Integrating the three characters gives $N_{RS}^{3}$. For the pair of lines two cylinders contribute $u_R^2u_S^2$ and the two boundary integrals give $(N_{R\bar S}^{3})^2$. Thus the two amplitudes are
$$
 u^2\left|\sum_{R,S}N_{RS}^{3}(d_R/d_S)u_Ru_S^3\omega^{jt(S)}\right|,
\quad
 u^2\left|\sum_{R,S}(N_{R\bar S}^{3})^2 u_R^2u_S^2\omega^{jt(S)}\right|.
$$
An overall phase or simultaneous conjugation is immaterial. The pair sum uses the conjugate dummy variable in the code. Each retained product is Pieri, multiplicity one, with at most three partners per label. With $\delta=\sum_{p+q>12}d_\rho^2u_\rho$, the omitted amount inside either modulus is at most $6\delta e^\beta$. For the first sum each term is at most $(d_R^2u_R)(d_S^2u_S)$ and the same holds for the second. A union over the two omitted indices already gives $2\delta e^\beta$. For three nonnegative class sums $A,B,C$, the twisted square is $A^2+B^2+C^2-AB-BC-CA$. Use upper endpoints for the positive terms and lower for the subtractions.

### Three dimensions

Split each of eight links into trivial, class one, class two and nontrivial neutral. s2.cpp constructs the matrices of sizes 334, 254, 193 for flux representatives $(0,0),(1,0),(1,1)$, with multiplicities $1,4,4$. Conservation and the absence of a singlet at a vertex with just one nontrivial leg remove impossible supports. For the zero sector use the exact vacuum $t_j=\sum_\rho u_\rho^4\omega^{jt(\rho)}$, by the closed torus formula. Conjugate labels pair to a real sum. Its tail is at most $\delta^4$.

c2.cpp further distinguishes fundamental from other charged links and adjoint from other nontrivial neutral links. The 26,416 nonvacuum fine column states are mutually orthogonal. For each of eight plaquette rows and four opposite-pair rows replace the unique main entry by the planar formula and add the other squared entries. blocks.hpp uses the maximum remaining squared sum within each type. It keeps three disjoint vectors, the ordinary column norms and the two indicator vectors for special rows. Their coefficients are $1,\sqrt{B_1+a_j^2},\sqrt{B_2+(a'_j)^2}$. The six symmetric quadratic coefficients for $G$ and $G^2$ include both orders off diagonal. This bounds all terms in the fourth-moment identity and gives $S_j$ for $j=0,1$.

### Four dimensions

The following explains sums.cpp, c4.cpp, o4.cpp and cover.cpp.

1. The constant term is 1. Bound the other neutral supports by $Z_n$ and the nonzero closed triality patterns by $T_{\rm cl}$. In each twisted orientation there are two parallel wrapped planes of area four, each with two conjugate fundamental assignments. Each contributes exactly $u^4$ before twisting. Their real parts lose $1-\cos(2\pi/3)=3/2$ apiece. The absolute bound prior to Hölder already contains their absolute contributions. Consequently $t\le1+Z_n+T_{\rm cl}-6ku^4$ for $k$ twisted orientations.
2. The nonzero zero-flux boundaries of weight four have orbits of size 12, 48 and 24. For spatial patterns of weight at most eight, split each column by the first nonfundamental charged link, or, if all are fundamental, by the first nontrivial neutral link, including the case that none occurs. Add the squares across orthogonal groups. The larger spatial patterns are bounded by triangle inequality outside that square root. In the 48 plaquette cases a marked main column has one-dimensional range. For fixed spatial charge pattern the absolute expansion of its **squared** norm factors as the square of the sum of absolute projected amplitudes, since the range is one dimensional and the temporal link representations are fixed. Equivalently, insert that rank-one projection before expanding the two copies. This justifies removing the untwisted planar part from the combined absolute majorant. All planar assignments have spatial weight at most four. The program subtracts only a lower bound for the retained planar sum from `np+pl`, adds the twisted planar upper bound and caps by the original absolute majorant. Neutral dressings of the single charged face need not be classified as planar. There are 16 plaquette columns per orientation. Write $V_4$ for the resulting squared bound and $V_r$ for the other boundaries plus nonempty all-neutral support. The latter is summed by support, discarding only supports with a degree-one vertex.
3. For the four flux types with zero through three charged components the multiplicities are $1,6,12,8$. The near groups consist of nonzero cycles up to weights $4,2,4,0$ respectively, with sizes 84, 4, 20, 0. Use the fourth root of their dominating fourth traces. The neutral nonempty supports in the zero sector have a separate sum of diagonal Hilbert–Schmidt bounds. Up to a chosen larger shell use the corresponding sum over individual diagonal blocks. All these estimates add by the positive-operator inequality above.
4. For the rest $F$, put $K_F=P_F K$. Hilbert–Schmidt Cauchy–Schwarz gives
$$
 \|P_FMP_F\|_2^2=\mathrm{Tr}(K_FW_mK_FW_m)
 \le\mathrm{Tr}(K_F^2W_m^2)
 \le c^{24}\widehat Z_3(2^3;2\beta)\sum_{t\in F}k_t .
$$
Indeed at fixed representation assignment the diagonal kernel is a constant multiplier times the sum of squared matrix coefficients between invariant basis vectors. Unitarity bounds that sum by the invariant rank, attained at identity. This avoids any positivity assumption on Fourier coefficients in an arbitrary external field. The identity kernel for a cycle is a group integral on the site graph with link functions $\sum_{\rho\in t_\ell}d_\rho u_\rho^2\chi_\rho$. Use deletion–contraction there to obtain $k_t$. Nontrivial links cost $\max u_\rho^2$ on contraction or $\sum d_\rho^2u_\rho^2$ on a loop. A neutral link also has the trivial coefficient one. inputs.cpp checks these bounds including tails. Squaring the spatial weights gives $c^{24}$ and the twisted doubled-coupling partition. Removing twists by electric readings bounds it by the untwisted one, estimated by the same closed-pattern sum. Minimize over shell cutoffs only after adding both costs.

Write $g_i$ for the four resulting Schatten bounds and $\lambda_4$ for the maximum row sum restricted to weight four, which bounds the operator norm there by symmetry and block domination. Positivity gives
$$
 Q=(\sqrt{V_4\lambda_4}+\sqrt{V_rg_0})^2\ge\langle v,Gv\rangle,\qquad
 \langle v,G^2v\rangle\le g_0 Q .
$$
Substitute $V=V_4+V_r$, $Q$, $g_0Q$, and $g_0^4+6g_1^4+12g_2^4+8g_3^4$ into the fourth-moment identity. This defines the four upper bounds $S_k$.

## 6. Doubling to the numerator of the defect

In any time reading, twists containing that direction are electric phases on the conserved flux. Other twists remain spatial. Positivity bounds the absolute partition by removing all electric phases. If $a_e$ is the trace at time two in sector $e$, the trace at time four is at most $a_e^2$ by positivity. Parseval expresses $\sum_e a_e^2$ as the average of squared moduli over electric twists. The twisted integrals are positive real numbers. These operations apply to entire periodic boxes.

For the first 4D doubling along $x$, remove the $xt$ twist by reading the original length-four axis $t$, retaining $xy,xz,yz$. For the next doubling along $y$ first remove $yt$ in that same way and then $xy$ by reading $x$. Average over $yz$. In 3D there is just one doubling. Counting zero and nonzero twists gives
$$
 U_3=\frac{S_0^2+2S_1^2}{3},\qquad
 U_4=\frac13\sum_{k=0}^1(1+k)\left(\frac{S_k^2+4S_{k+1}^2+4S_{k+2}^2}{9}\right)^2 .
$$
Hence $2\log\widehat Z(2,4,\ldots,4)\le2\log U_d$. In particular the 3D bound also gives $\log\widehat Z_3(4^3)\le2\log U_3$ by the trace-square inequality in the remaining short side.

## 7. Lower estimates on a whole coupling cell

On $4^2$ use trial vector $\sqrt W$ for $\sqrt W K\sqrt W$. The quotient is $\langle W,KW\rangle/\int W$. The denominator is $\sum u_\rho^{16}$. Expand $W$ by the set of nontrivial faces. Retain the empty set and each set of at most three faces with at most one adjacent pair. Distinct retained sets have a face in their symmetric difference with a neighbor outside both, giving an exposed link and orthogonality even after $K$. Their complements are connected. audit.py checks all 179,700 pairs of nonempty sets. An exposed edge also separates different labels on the same set. A singleton has four external edges. On a domino, three edges per label are external and the common link carries $r\otimes\bar s$. Its normalized isotypic weight in the product of the two loop characters is $N_{r\bar s}^a d_a/(d_r d_s)$ by Haar orthogonality on the outside links. Thus define
$$
 X=\sum_{r\ne0}d_r^2u_r^6,\qquad
 Y=\sum_{r,s\ne0}d_rd_s(u_ru_s)^5\sum_a N_{r\bar s}^a d_a u_a .
$$
Isolated components use independent link sets. The retained contribution is bounded below by
$$
 B=1+16X+88X^2+32Y+208X^3+256XY
$$
using just $p+q\le5$ for the outer positive sums. The inner product decomposition is complete.

For the cross term fix a retained nonempty set $A$. The function $K W_A$ depends only on links incident to $A$. On the other links Haar integration forces a common representation $S$ throughout its connected complement. The trivial complement contributes no cross term by exposed edges, since every proper subset of $A$ is retained. For $S\ne0$ the punctured torus formula gives $u_S^{16-|A|}$ times a product of normalized characters, of modulus at most one. Every assignment on $A$ with that complement belongs to the remainder. For the empty retained set the remainder has nonnegative integral by the closed torus formula. The squared remainder is nonnegative by positivity of $K$.

The $L^2$ norms of the local product of weights and of the product with the constant coefficient removed on each selected face are at most $c^{|A|/2}$ by independent exposed links. In $K W_A$ at least four or six external links respectively carry nontrivial representations. The right endpoint check in weights.hpp bounds all such multipliers by $u(y)$, testing labels through degree 12 and using $\delta(y)<u(y)$ for the others. Therefore, for $\beta\in[x,y]$,
$$
 \epsilon(y)=2\sum_{k=1}^3 n_k c(y)^k u(y)^{b_k}\sum_{S\ne0}u_S(y)^{16-k},
 \quad n=(16,120,464),\quad b=(4,6,6)
$$
bounds the adverse cross terms. Missing power sums are at most the corresponding power of $\delta$. With these upper completions,
$$
 L_3(x,y)=4\log\frac{B(x)-\epsilon(y)}{\sum_\rho u_\rho(y)^{16}}\le\log\widehat Z_3(4^3;\beta).
$$
This uses separate endpoints for gains and costs.

For the $4^3$ spatial slice the same trial vector gives the constant projection plus 192 orthogonal elementary loops and their duals. Each has expectation $3P$ in the normalized 3D measure and multiplier $u^4$. The unnormalized 3D pressure has derivative $192P$ and is convex. For any recorded chord node $a<x$, a lower bound on $P(\beta)$ is
$$
 \frac{192\log(c_0(x)/c_0(a))+L_3(x,x)-2\log U_3(a)}{192(x-a)} .
$$
Take the largest of the available lower bounds and zero, using the zero derivative at the origin. Denote it by $P_*$. Consequently
$$
 L_4(x,y)=4L_3(x,y)+4\log(1+384u(x)^4(3P_*)^2)\le\log\widehat Z_4(4^4;\beta).
$$

## 8. Why this is a continuous cover

Let $a<b$ be two tabulation nodes and $a\le x<y\le b$. For $a>0$ put
$$
 \tau=\frac{\log(y/a)}{\log(b/a)},\quad
 h=(1-\tau)\log c_0(a)+\tau\log c_0(b)-\log c_0(y),\quad
 g=\min\{\log(u(b)/u(a)),\,2\log(b/a)-\log(c_0(b)/c_0(a))\}.
$$
Positive series make $\log c_\rho$ convex in $\log\beta$ by Hölder. Thus $h\ge0$. Every nontrivial multiplier grows by at least the factor $e^g$ by the degree bound and the separate fundamental calculation. The checker requires $g>0$. With $\theta=\min(1,\tau+h/g)$ we have
$$
 u_\rho(\beta)\le u_\rho(y)\le u_\rho(a)^{1-\theta}u_\rho(b)^\theta .
$$
For the clipped case use monotonicity directly. At the origin use the first right node alone.

The functions interpolated are the *unreduced* nonnegative vertex sums, column and matrix bounds built from them, including sums of squares, cyclic sums, maxima and positive powers. Each is nondecreasing and log convex in the log multipliers by Hölder, with infinite sums obtained as monotone limits. This proves geometric interpolation of **upper bounds at the nodes**, even if minimization orders, tail estimates or cutoffs change. If the right upper bound is smaller, it suffices by monotonicity. A zero endpoint can use the larger bound. The shell kernel and closed partition terms tagged `K` or `Z` use the right tabulation node directly. For the former, the exact diagonal sum is a nonnegative series. For the latter use the underlying absolute character majorants and the wrapped-plane subtraction at $x$. Signed expressions, planar contributions, cross terms and denominator bounds are evaluated separately as above. No sign hypothesis on a general character integral or monotonicity of $\widehat Z$ enters this interpolation.

The resulting bound on $2\log U_d-L_d(x,y)$ is rounded up to an integer in units $10^{-12}$. The plan uses tabulation nodes in thousandths and cell coordinates in millionths. A negative step registers just a pressure node. The remaining lines concatenate to the two intervals in the grid. A failing node outside the covered interval is still usable as the far endpoint of an interpolation chord.

## 9. From this number to the area law

The transfer used here has the full spectrum required in TRANSFER. In particular there has been no projection onto just the zero-flux sector in either partition. Propagation gives a bound on the **sum** of the excited ratios to the power $n$ on every slice with sides in $[4,2n]$. The window grows with $n$. This controls both a single excited eigenvalue and the multiplicities needed in trimming, twisting and changing the direction of time.

AREA derives the height change by convexity of the twisted partition read in a transverse direction, then squares sector weights twice by doubling both widths. The bounds on long sides follow from two transfer readings of one periodic box. After seven explicit updates lift.cpp checks the invariant for all subsequent doublings. For each fixed charged rectangle the resulting flux estimate on that sequence of boxes and the two charged-transfer inequalities give the exponential area bound in the common periodic limit. The limit is taken before varying the rectangle. This explains the extra input beyond an ordinary periodic spectral gap. At $\beta=0$ independent links give zero for nontrivial simple loops and the normalized transfer has rank one.
