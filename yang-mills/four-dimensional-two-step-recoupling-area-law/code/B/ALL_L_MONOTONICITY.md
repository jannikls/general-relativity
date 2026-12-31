# Winding in each layer gives a uniform doubling bound

## Statement

Let $g=2,3$ denote the number of colors. Use the isotropic pure Wilson weight $e^{\beta h(U)}$, $h=\operatorname{ReTr}/g$, with one plaquette of each positive orientation at every site and independent Haar probability on the positive links of a periodic four-dimensional lattice. At period two the parallel links are distinct. On a side-$L$ cube let $z_L$ be the sum of all nonzero electric sector fractions for one direction. For a generator twist on a coclosed stack of 01 faces with the two base coordinates zero,
$$
z_L=\frac{g-1}{g}(1-Z_*/Z).
$$
This follows by the center Fourier transform and charge conjugation. In SU(3) either single charged fraction is $z_L/2$.

**Result of the paper proof and interval calculations below.** Put $b_2=0.610,\ b_3=0.507$. For every real $0<\beta\le b_g$ and every integer $L\ge2$,
$$
0<z_{2L}<0.80\,z_L.
$$
The endpoints are sufficient. At zero all charged fractions vanish. For $u=-1/\log(Z_*/Z)$ convexity of $-\log(1-x)$ gives $u_{2L}>u_L/0.80$. The area estimate in §7 is stronger than iteration of this geometric inequality.

The [group integral calculations](PROOF.md) are part of the proof. [Arb code](src/check.cpp) checks the finite comparisons and the constants in the tail bound. [Lean](lean/Gen.lean) checks conditional inequalities including the transport from endpoint envelopes to all sizes. The nonabelian integral arguments require human review.

## 1. Keep the whole time projection

For fixed spatial links $U,V$ on successive slices, integrate the time links $s_x$. Apart from constants the kernel is the partition function of spins on the **three-dimensional** spatial graph with a factor
$$
 \exp\{\beta h(s_x U_e s_y^{-1} V_e^{-1})\}
$$
per edge $e=xy$. Write $K_j$ for this integral with a center phase $\omega^j$ on a transverse cut, and $K^{(a)}=g^{-1}\sum_j\omega^{-aj}K_j$. Changing cut position is a center change of variables. Translating one spatial boundary by that cut commutes with the transfer. Hence $K^{(a)}$ is the kernel after the charge projector. The spatial half weights are common and positive. See [the transfer construction](TRANSFER_PURITY_GEN2.md).

On the spatial $N^3$ torus, $N=2L$, we will bound
$$
 |K^{(a)}(U,V)|\le B_N K^{(0)}(U,V),\qquad a\ne0,
$$
uniformly in both boundaries. This makes the layer condition useful. Since the projector can be inserted at **every** step, multiplying kernels in an $N$-step trace gives $Z_a\le B_N^N Z_0$ with $Z_0$ the neutral trace. The traces are nonnegative, so $z_N\le q=(g-1)B_N^N$. We allow the weaker $q/(1-q)$ when $q<1$. A bound on the twist of just one time layer without the repeated projection would lose a factor $N$ in the exponent.

## 2. Two counts on the three-torus

Count rooted directed walks by positive and negative bonds. A closed cyclically nonbacktracking walk also forbids reversal across its seam. Include the factor $1/\ell$ for length $\ell$. Put
$$
 a_{ij}=\operatorname{arcosh}\!\left(\frac{1+5t^2}{2t}
          -\cos(2\pi i/N)-\cos(2\pi j/N)\right),\quad y_{ij}=e^{-Na_{ij}},
 \qquad 0<t<1/5 .
$$
Use the functions
$$
 B_2(N,t)=4\sum_{i,j=0}^{N-1}\operatorname{atanh}y_{ij},\qquad
 B_3(N,t,k)=k\sum_{i,j=0}^{N-1}-\log(1-y_{ij}).
$$
The first equals twice the weighted directed count of odd first-coordinate winding. The second equals $k/2$ times the directed count of nonzero first-coordinate winding, overcounting multiples of three.

Here are derivation details. Give an edge weight $e^{i\alpha}$ across the cut and its inverse in reverse. For the directed edge transition $H_\alpha$ with reversals excluded, the trace of $H_\alpha^\ell$ sums the phases of cyclically reduced walks. The determinant is
$$
 \det(1-tH_\alpha)=(1-t^2)^{|E|-|V|}\det((1+5t^2)I-tA_\alpha)
$$
with $A_\alpha$ the phased adjacency. Indeed write $H=ST-J$ with $S_{ex}=1_{\mathrm{head}(e)=x}$, $T_{xf}=1_{\mathrm{tail}(f)=x}w_f$, $J_{ef}=1_{f=\bar e}w_f$. Then $J^2=1$, $TS=A$, $TJS=6I$. Factor $I+tJ$ and use the rectangular determinant identity. The logarithm has its absolutely convergent trace series. In transverse Fourier mode $(i,j)$ the product over longitudinal momenta is proportional to $\cosh(Na_{ij})-\cos\alpha$, by factoring the polynomial over the $N$ roots of $e^{i\alpha}$. In the negative log the phase-dependent terms are $2\sum_{m\ge1}y_{ij}^m\cos(m\alpha)/m$. Subtract the phase average or take half the difference between zero and $\pi$ to obtain the two counts.

## 3. SU(2) with arbitrary background rotations

Unit quaternions give uniform spins on $S^3$. Each interaction is $\beta s_x\cdot O_e s_y$ with a fixed orthogonal rotation, possibly with an extra sign. Expand the exponential in labeled bond occurrences and integrate the spins. Odd moments vanish. At a vertex of degree $2d$ sum all pairings of indices with weight
$$
 w(d)=\prod_{j=0}^{d-1}(4+2j)^{-1}
$$
per pairing, as follows by dividing Gaussian moments by the radial moment. The pairings give unoriented loops with a trace of a product of rotations per loop. These traces can have either sign.

For precision about counting, sum an ordered list of $m$ rooted oriented closed walks, allowing immediate reversals. Divide by $m!\prod_i 2\ell_i$ and include $\beta^{\sum\ell_i}$, the rotation traces and the vertex factors on **total** visits. To see the coefficient, label all occurrences on each bond distinctly, choose the order, roots and orientations of the paired loops, and read the walks. Assigning the labels back gives exactly the bond factorials canceled by the exponential. Distinct labels also distinguish the two directions of a two-step loop. The series is absolutely convergent by bounding rotations by dimension four, with $6\beta/4<1$ here.

To compare signs, mark a nonempty subcollection of odd-winding loops by expanding $\prod_{\rm odd}(1-2)$ about the untwisted weights. For prescribed marked visits $v_x$ the unmarked sum has vertex weights $w(d_x+v_x)$. Factor out $w(v_x)$ at each vertex. The correction to $w(d_x)$ is
$$
 \frac{w(d_x+v_x)}{w(v_x)w(d_x)}
 =\prod_{j=0}^{v_x-1}\frac{2+j}{2+j+d_x}.
$$
Each factor is a moment of a variable on $[0,1]$ with density $(2+j)t^{1+j}$. Scale the bonds at $x$ by the square root of the product of those independent variables. The unmarked series is exactly the original positive partition function with these site scalings, averaged over the variables. It is at most the unscaled partition. With neighbors fixed, integration at one site gives the spherical average of $e^{c s\cdot h}$, increasing for $c\ge0$ by spin reversal. Apply one site at a time. This step avoids an extensive ratio between the absolute loop sum and the frustrated partition function.

For a marked loop of length $\ell$ cyclic reduction deletes $k$ immediate reversal pairs. Each deletion removes at most one distinct site, since the nonempty reduced part winds. Thus $\ell-\#\{\text{distinct sites}\}\ge k$. Globally the number of extra visits is at least the sum of those $k$'s. Pay $1/4$ per visit and $2/3$ per extra visit. Taking absolute values only on the marked loops yields
$$
 |K_1-K_0|/K_0\le e^{2B}-1,\qquad
 B=2\sum_{\rm rooted,\ directed,\ odd}
       (\beta/4)^\ell(2/3)^k/\ell .
$$
Here 2 outside the sum is $4/2$ from the trace and direction, and the 2 in the exponent is from marking. The binomial choice of marked loops leaves the separate factorials. Start instead with the twisted background to obtain the same relative estimate with $K_1$ below. Hence $|K_1-K_0|/(K_1+K_0)\le\tanh B\le B$.

For clarity, let $x=\beta/4,\ c=2/3$. Without the $c^k$ factor, an arbitrary walk sum at weight $X$ reduces to a cyclically nonbacktracking sum at $t'$ satisfying $X=t'/(1+5t'^2)$. This follows from the determinant above applied to $I-XA_\alpha$ after dropping twist-independent terms. The length of the reduced core must be tracked for the $c^k$ factor. One justification uses formal series of loops grouped by cyclic reduction. The following coefficient argument avoids any choice of a canonical surviving occurrence.

Lift to the covering tree and consider a fixed primitive oriented reduced circuit of length $p$ repeated $r/p$ times. Its deck translation has an axis with $p$ root sites modulo the primitive translation. At distance $j\ge1$ there are $4p\,5^{j-1}$ root sites. A root is displaced by $r+2j$. These exhaust based walks of this conjugacy class modulo the centralizer, since a commuting deck transformation preserves the oriented axis and acts by a translation, hence by a power of its primitive generator. The tree resolvent at distance $s$ is $(t')^s/(1-6Xt')$ by the nearest-neighbor recursion. Summing roots gives
$$
 p(t')^r\frac{1+4(t')^2/(1-5(t')^2)}{1-6Xt'}
 =p(t')^r\frac{X}{t'}\frac{dt'}{dX}.
$$
Integrating against $dX/X$ inserts $1/\ell$ and gives $p(t')^r/r$. Now set $X=x\sqrt c$ and multiply by $c^{-r/2}$ in each class. This proves $B=B_2(N,t)$ with
$$
 t=\frac{2x}{1+\sqrt{1-20cx^2}} .
$$
The covering argument counts all reducible tails, including cancellations across the seam. The bound scales at most as $(\beta/b_2)^N$ relative to the endpoint because each original term has length at least $N$.

## 4. SU(3) and shortest active cycles

Let $h_-=\min_{j=0,1,2}h(\omega^j U)$ and split a bond into the inactive $e^{\beta h_-}$ and the active $\beta A=e^{\beta h}-e^{\beta h_-}$. All terms are nonnegative. For any active graph on which every cycle has winding zero modulo three, propagating center phases on a spanning forest removes the cut on the active edges. Inactive weights are unchanged. Only the bad graphs contribute to the charged Fourier sum. Here $K^{(0)}=(K_0+K_1+K_2)/3$ includes all active graphs. A bound relative to a single untwisted graph sum would require an additional comparison. By the triangle inequality $|K^{(a)}|/K^{(0)}$ is at most the bad probability in the mixture with weights given by the three partition functions.

In each twist, choose a shortest simple active cycle of nonzero winding modulo three. Every chord must be inactive, since it would split the cycle into two shorter ones with winding numbers adding to the original. Condition on spins outside a proposed cycle of length $\ell$. Sum all other statuses. In the numerator drop inactive chord factors using $h_-\le0$. The remaining external field at vertex $i$ has $d_i\le4$ external bonds. Normalize $H_i=e^{V_i}/\int e^{V_i}$, where $V_i$ is the sum of their Wilson exponents. In the denominator keep all internal bonds under this product of independent laws. The external normalizations cancel. [The SU(3) estimates](PROOF.md) show that the denominator is at least $e^{-\eta\ell}$ and that the numerator without $\beta^\ell$ is at most $kT^\ell$.

Thus a given shortest cycle costs at most $k(\beta T e^\eta)^\ell$. Every unoriented simple cycle has $2\ell$ rooted directed representatives. Overcount by all cyclically nonbacktracking walks of nonzero winding, with the factor $1/(2\ell)$. We obtain $B_N=B_3(N,t,k)$ with $t=b_3 T e^\eta$ at the endpoint. Use the same constants at smaller couplings, gaining $(\beta/b_3)^N$.

## 5. Lower bounds on the smaller cube

Write $p=\beta/b_g$ and $F=I_2(b_2)/I_1(b_2)$ for SU(2), $F=b_3/18$ for SU(3). The fundamental multiplier $u$ and the mean plaquette satisfy $W(1,1)\ge u\ge pF$. See [the coefficient and trial proofs](PROOF.md). For $L=2$ those proofs give $z_2\ge p^4 y_2$ with $y_2=4(g-1)F^4/\mathrm{den}$.

For $L\ge3$ use the charged transfer argument in [the transfer proof](TRANSFER_PURITY_GEN2.md) at $R=T=1$. With **unnormalized** winding trace $P$, it gives $W(1,1)^L\le\langle\bar P(0)P(1)\rangle$. In the other reading insert the sector projectors. For $a=1/L$ apply scalar Hölder to squared matrix elements of the multiplication operator $P$ between sectors $j,j+1$, weighted by the two spectral powers. The resulting term is at most
$$
 m_j^{1-a}m_{j+1}^a,\qquad m_j=Z^{-1}\operatorname{Tr}(P_j T^L |P|^2).
$$
This uses normality of multiplication and the exact sector shift. The sum of the $m_j$ is at most $M$ by [the conditional adjoint bound](PROOF.md). Each charged $m_j\le q_0=g^2z_L/(g-1)$ by charge conjugation. We claim
$$
 z_L\ge p^{L^2} y_L,\qquad
 y_L=\frac{(g-1) F^{L^2}}{g^2 (2.01)^L M^{L-1}} .
$$
If the claim fails, $q_0<F^{L^2}$, so $q_0<M$ and $q_0^{1-a}<0.01$ since $F<0.2$. The two terms touching the neutral sector cost at most $2M^{1-a} q_0^a$ in total. The possible third term costs at most $q_0$. This gives $(pF)^L\le2.01 M^{1-a}q_0^a$, a contradiction. This refinement of the charged-loop comparison is useful at $L=3$.

## 6. Interval checks and transport

Put $Q_L=(g-1) B_{2L}^{2L}$ at the endpoint. For $A=L^2$, §1 gives
$$
 z_{2L}\le\frac{p^{4A}Q_L}{1-p^{4A}Q_L}.
$$
[The receipts](logs/nodeA.arb) give the following upper bounds on $Q_L/((1-Q_L)y_L)$, rounded out here.

| Group | $L=2$ | $L=3$ | $L=4$ | $L=5$ |
|---|---:|---:|---:|---:|
| SU(2) | .452965 | .793110 | .001707 | $2.589\,10^{-7}$ |
| SU(3) | .581157 | .725331 | .001745 | $2.931\,10^{-7}$ |

For every integer $2\le L\le24$ the checker separately asserts $Q_L<.005$ and $Q_L<.795 y_L$. For larger $L$ put $a=a_{00}$, $c_g=4$ or $1$, $k=1$ for SU(2). Then
$$
 B_N\le 2kc_g N^2 e^{-aN}\le e^{-\gamma N},\quad
 \gamma=a-\log(2kc_g48^2)/48,\qquad N\ge48 .
$$
Indeed $e^{-48a}<1/2$, and the logarithmic correction divided by $N$ decreases. The two $\gamma$ exceed .680 and 1.109. Hence $Q_L<.005$ and
$$
 Q_L/y_L\le 2J^{L^2},\qquad
 J=\frac{e^{-4\gamma}}F(2.01 M g^2)^{1/24}<1/2 .
$$
For all $L\ge2$ we now have $z_{2L}/z_L\le(.795/.995)p^{3A}<.80$. The inverse comparison at small $\beta$ is essential. Checking just the endpoint ratios would not imply a continuous interval.

## 7. Consequence for area

On even cubes $N\ge48$ the flux has an explicit area exponent at least $\gamma+\log(1/p)$, up to a bounded prefactor. The charged trace bound for fixed rectangles and the common periodic limit therefore give
$$
 0<W(R,T)\le\exp[-(\gamma+\log(1/p))RT]
$$
for the fundamental. The common limit here uses the separate purity result with inherited seed data. The finite-cube flux proof itself needs no upstream numerical seed.
