# Weak inverse mean curvature flow, including singular time

## Limit passage

The limit passage in the earlier weak-flow note can be repaired on the [stated exterior](SCOPE.md). In Lemma P one must truncate the **difference** of the pairings on the varying good sets. At a fixed time one needs convergence only along the indices that are good at that time. The second repair is to keep an actual positive measure for the two graph energies. Its concentration, even at a jump, is paid for by the distributional derivative of Hawking mass. Taking separate limsups on arbitrarily chosen closed windows loses that bookkeeping.

The proof below supplies the extensions used here, taking the published weak-flow results of [Huisken and Ilmanen, JDG 59 (2001), 353–437](https://math.jhu.edu/~js/Math646/huisken-ilmanen.pdf) as inputs. References to HI use the journal numbering. No assertion about a classical normal velocity at a jump enters the proof.

## 1. Geometry and normalizations

Rescale by the initial area radius so $R=1$. Use $r=e^{t/2}$ and $N_t=\partial\{u<t\}$. A fill inside the horizon provides a precompact starting set. The arguments use only its exterior. HI Lemmas 4.1–4.2, Theorems 2.2 and 3.1 and Lemma 1.6 give an outward minimizing initial region, topology of the exterior of a ball, proper unique weak flow, connected leaves and $|N_t|=4\pi r^2$. The AF logarithmic barrier supplies the needed subsolution at infinity. Uniqueness implies invariance. The elliptic domains may likewise be chosen invariant by taking large levels of the radial barrier in adapted coordinates. The regularized Dirichlet comparison principle gives invariant graphs.

Here is why a torus cannot occur. The boundary sphere has precisely two fixed points. The action there is effective since fixing the entire boundary fixes a frame. Each zero has rotation index one, and the linear weight has absolute value one by effectiveness. The fixed locus in the exterior is a smooth one-manifold meeting the boundary orthogonally at the poles. A compact fixed arc joining them would close to a circle through the filling ball. Small orbits near that arc have linking number one in absolute value with this circle. Moving the orbit base point through the complement of the fixed locus to the far end gives a homotopy disjoint from the circle. The complement is path connected by codimension two, and distant orbits stay outside a large ball by compactness of the action. Their linking number is zero, a contradiction. Thus an axis ray goes from the boundary to infinity. An enclosing leaf meets it. An invariant $C^1$ tangent plane at a fixed point is the rotation plane, so the same index argument gives two poles and genus zero on a connected orientable leaf. Off the poles an isotropy element fixes the oriented normal and orbit tangent, hence a frame. This gives a free action there.

For a.e. time write $s$ for meridional arc length on the quotient interval. Lift horizontally, which removes an angular connection along the interval. Use
\[
 \lambda=|\eta|,\quad x=\lambda/r,\quad w=\log x,\quad
 d\zeta=ds/\lambda,\quad w'=\lambda_s,\quad
 \ell(f)=\frac{1}{4\pi}\int_{N_t} f\,dA,\qquad
 \langle f\rangle=\ell(f)/r^2=\tfrac12\int f x^2\,d\zeta .
\]
Primes on leaf functions mean $d/d\zeta$. Let $B$ be the leaf second fundamental form for the outward normal, $H=\operatorname{tr} B$, $v=D\log H$, $l=(\log H)'$, $\mathcal K$ intrinsic Gauss curvature and $B^0=B-Hg_{N_t}/2$. Write
\[
 W=\ell(H^2),\quad S=\ell(R_g),\quad a=\ell(|B^0|^2),\quad
 V=\ell(|v|^2)=\tfrac12\int l^2d\zeta,\qquad
 m_H=\tfrac r2(1-W/4).
\]
In the orthonormal meridian and orbit frame put $\sigma=B_{\phi\phi}-B_{ss}$. The mixed entry need not vanish. In particular $|B^0|^2=\sigma^2/2+2B_{s\phi}^2$. HI Geroch Monotonicity Formula 5.8 and Lemma 7.4 give $1/2\le m_H\le m$, monotonicity and $W\le4(1-1/r)$. HI (7.5) gives $C^1$ blowdown to the unit sphere, whence $\langle x^2\rangle\to2/3$ by the rotation normalization. No rate of blowdown is used.

**Weighted Gauss identity.** At a.e. time HI (5.17)–(5.19) and Lemmas 5.4–5.5 give $C^1\cap W^{2,2}$ graphs with $\mathcal K\in L^1(dA)$. On a compact subinterval of free orbits use an ambient quotient chart. In graph coordinates the invariant graph function is independent of longitude. Fubini gives one-variable $W^{2,2}$ regularity and arc length is an admissible regular change of parameter. Smooth the curve there in $C^1\cap W^{2,2}$ and lift. For the smooth metric $ds^2+\lambda^2 d\phi^2$ one has $\mathcal K\lambda=-\lambda_{ss}$. The fundamental forms converge strongly in $L^2$, hence determinants in $L^1$, so this formula holds in distributions. At a pole invariant normal coordinates give a $C^1$ graph tangent to the rotation plane and slopes $+1,-1$ at entry and exit. Integration on truncated intervals and passage to the poles gives
\[
 \ell(\Psi\mathcal K)=\frac{\Psi_-+\Psi_+}{2}+
             \frac12\int\Psi' w'\,d\zeta .                         \tag{W1}
\]
It suffices that $\Psi$ be bounded, locally absolutely continuous in $\zeta$, with the indicated limits and integrable product on the right. All tests below meet this criterion. In particular factors $O(x^2)$ tame the poles, $w'$ is bounded for fixed data on finite time slabs, $\int x^2d\zeta=2$, and $l\in L^2(d\zeta)$. We make no assertion for arbitrary bounded Sobolev tests without checking the end terms.

## 2. Fixed-time compactness and Lemma P

Use the downward-oriented translating hypersurfaces $P_i(t)=\{z=(u_i-t)/\epsilon_i\}$ in $\mathcal M\times\mathbb R$ of HI §5. Their speed in the normal direction is $1/H_i$, $H_i>0$. Use a smooth nonnegative cutoff $\phi(z)$ supported inside $(2,4)$ of integral one. Write $\ell_i$ for graph integration divided by $4\pi$, without the cutoff. Work first on $0<t<T$ for fixed data. The graph boundary misses the support. HI (5.3)–(5.8) give a fixed compact set in the slab, uniform area and $H_i$ bounds, and
\[
 \int_0^T b_i^*(t)\,dt\le C_T,\qquad
 b_i^*=\ell_i({\bf1}_{[2,4]}(|B_i|^2+|D\log H_i|^2)).
\]
Here $B_i$ is the three-dimensional graph second fundamental form. After the HI diagonal selection (5.10)–(5.14), the surfaces converge locally in $C^1$ to $N_t\times\mathbb R$ at a.e. $t$. At such times $H_i$ converges weakly by first variation, and (5.13) supplies convergence of its squared norm with weight $\phi$. Transferring square roots of densities and a square partition of unity to common graph charts yields strong $L^2(\phi)$ convergence along that selected sequence. The subsequence in (5.12) **alone** would not give this conclusion. For a fixed compact subslab inside $(2,4)$ include an auxiliary cutoff strictly positive there in the diagonal selection. One countable exhaustion suffices. The resulting local strong convergence also covers coefficients supported where the original cutoff vanishes. HI Lemma 5.1 gives $H>0$ surface-a.e. at these times.

**Precise passage lemma.** Let $U_i$ be $B_i$ or $D\log H_i$ and $U$ its horizontal cylindrical counterpart. Suppose that tensor coefficients $c_i$ supported in a compact subslab are uniformly bounded, measurable, and on a.e. converging slice tend strongly in chart $L^2$ to $c$. Then
\[
   I_i(t)=\ell_i(c_i:U_i)\longrightarrow
   I(t)=(4\pi)^{-1}\int_{N_t\times\mathbb R} c:U
   \quad\text{in }L^1(0,T).                                          \tag{P}
\]
In the applications the coefficients are continuous functions of the locations, normals and bounded $H_i$, possibly multiplied by smooth compact cutoffs.

Fix $\Lambda$. At a good time in the HI full-measure set consider just indices with $b_i^*(t)\le\Lambda$. Every subsequence of those indices has a further weakly convergent subsequence. First variation of the normal identifies the weak limit of $B_i$ as in (5.17)–(5.18). For $\log H_i$, subtract medians on common connected charts, use Poincaré and Rellich, and then restore the medians. A median cannot escape to $+\infty$ by the curvature bound on $H_i$, or to $-\infty$ since the bounded $H_i$ would then tend to zero a.e. on the chart, contrary to HI Lemma 5.1 and weak convergence. The limit is $\log H$ by exponentiation and identification of the weak mean curvature. This is the proof of HI Lemma 5.2 applied to **any** energy-bounded subsequence. Cylindrical limits have no vertical entries. Strong convergence of the coefficients identifies every cluster value of the pairings.

It follows that $\mathbf1_{b_i^*\le\Lambda}(I_i-I)\to0$ a.e., also when only finitely many indices are good. The absolute value is bounded by $C_T\sqrt\Lambda+|I|$. The limiting energy is time-integrable by lower semicontinuity and Fatou, so $I\in L^2_t$. For measurability take the least positive integer $k(t)$ with infinitely many $b_i^*(t)\le k(t)$, finite a.e. by (5.9). These events are countable intersections of countable unions. The first such index past each integer is a measurable selection, and the corresponding scalar pairings converge to $I(t)$. Equivalently, for the squared limit norms use the supremum of the dual tests below over a countable dense family on a compact ambient slab. On $\{b_i^*>\Lambda\}$ the measure is at most $C_T/\Lambda$ and **both** pairings have uniformly bounded $L^2_t$ norms. Their integrated difference there is $O_T(\Lambda^{-1/2})$. Dominated convergence first, then $\Lambda\to\infty$, proves (P). This does not imply pointwise convergence of the unrestricted sequence.

For nonnegative quadratic energies one can use slice liminf and Fatou, or integrated duality. In the latter method test $|U_i|^2\ge2U_i:C-|C|^2$ against nonnegative continuous weights and bounded smooth ambient test tensors in space and time, project tangentially and apply (P). Take the supremum using density for the finite limiting space-time measure on compact slabs. This also handles a sum of squares. In particular neither an $L^2$ strong limit of $B_i$ nor almost-every-time boundedness of the whole graph sequence is required.

## 3. The measure that pays for graph shear

Let $Z$ be the tangential projection of the vertical unit vector, $P=g_{P_i}-Z^\flat\otimes Z^\flat$, and
\[
 E_i=|B_i-H_iP/2|^2
 =|B_i|^2-H_i^2/2+H_i B_i(Z,Z)+H_i^2(|P|^2-2)/4 .
\]
Here $P$ need not be a projection before the limit. The last two terms vanish after integration against $\phi$ and time tests, by (P) with strong $H_i$ and by $C^1$ convergence respectively. This also holds with the bounded scalar multipliers in (P) since their products with $H_i$ still converge strongly on the support. The limit of the tensor in the square is horizontally $B^0$. Moreover $|B_i(e_\phi,e_\phi)-H_i/2|\le\sqrt{E_i}$ since $Z\perp e_\phi$.

Take a local weak-* measure limit
\[
 db=\lim_i \ell_i\!\left(\phi(|D\log H_i|^2+E_i)\right)dt .
\]
The bounds above give local compactness. Duality gives $db\ge(V+a)\,dt$. HI (5.1) is an **equality** on the graphs. The term $H_i\partial_{\nu_i}\phi$ vanishes by horizontal normal convergence and boundedness. The term $D\phi\cdot D\log H_i$ vanishes by (P), since its limiting factors are vertical and horizontal. Keeping all quadratic energy on the graph side gives
\[
 dW=-2\,db-2\ell(\operatorname{Ric}(\nu,\nu))\,dt .
\]
The two-dimensional Gauss equation gives
$2\operatorname{Ric}(\nu,\nu)=R_g-2\mathcal K+H^2/2-|B^0|^2$.
Thus $dW=-2\,db+(2-S-W/2+a)\,dt$. Differentiating $m_H$ as a BV function yields
\[
 \boxed{dD:=8r^{-1}dm_H=2\,db+(S-a)\,dt,\qquad
          dD\ge db+S\,dt\ge(V+a+S)\,dt.}                              \tag{W2}
\]
This determines $db$ uniquely in the interior. On its singular part $dD_s=2\,db_s$. At an atom the mass increase used here is the difference of the one-sided BV traces. The sign of $-a$ is important. It can be paid because $db\ge a\,dt$. Exhausting the open time axis gives $\int r\,dD\le8(m-1/2)$. No mass at zero is needed. This is the desired bound for the approximating shear, including possible concentrations. A usual lower semicontinuity inequality in the other direction would not suffice.
For Theorem A we use the stronger direct consequence of the **equality** in (W2),
\[
 dD\ge (2V+a+S)\,dt.                                                   \tag{W2a}
\]

## 4. The weighted upper inequality

Let $h=h(x)$ be nonnegative and smooth in $x^2$ for the moment, $h_w=xh_x$, $Q=\ell(hH^2)$. On the translating graphs take $x=\lambda/r$ and extend $h$ independently of $z$. Normal variation of $H_i$ gives $\dot H_i=-\Delta(1/H_i)-(|B_i|^2+\operatorname{Ric}_i)/H_i$ and area variation is the area element itself. Integration by parts gives, suppressing graph subscripts on the fields,
\[
\begin{aligned}
 \frac d{dt}\ell_i(\phi hH^2)
 ={}&\ell_i\{\phi[h(H^2-2|B|^2-2\operatorname{Ric}_i)
      -2h|v|^2-2Dh\cdot v+H\partial_\nu h+H^2\partial_t h]\}\\
   &+\ell_i\{h(H\partial_\nu\phi-2D\phi\cdot v)\}.
\end{aligned}
\]
The time partial holds the ambient point fixed. Both cutoff terms go to zero as above. The linear derivative term passes by (P), and negative quadratic terms by lower semicontinuity with reversed sign. The other terms use strong curvature convergence for $H$ and $C^1$ convergence of the graphs. On the cylinder $\partial_\nu\log\lambda=B_{\phi\phi}$ by the Killing equation, and $\partial_t h=-h_w/2$. Consequently in distributions
\[
 dQ\le\ell\!\left(2h\mathcal K-h(R_g+|B|^2)
       -2h|v|^2-2Dh\cdot v+\tfrac12 h_w H\sigma\right)dt.             \tag{W3}
\]
Use the Gauss equation only **after** passage to the cylinder. Since $0\le Q\le\|h\|_\infty W$, its initial right trace is zero. The inequality gives a locally BV representative with nonpositive singular derivative, including possible singular continuous change. It implies the integrated inequalities at generic endpoints. HI (1.15) supplies a useful smooth-obstacle check, but its classical coincidence-set rule is not needed for arbitrary weak obstacles.

Bounded piecewise smooth profiles used here have finitely many knots away from zero, are constant near zero or smooth in $x^2$ there, and have bounded one-sided logarithmic slopes. Smooth near each knot in $\log x$ and pass in (W3) on finite slabs by dominated convergence. At a knot value of positive surface measure $Dx=0$ a.e. on that level. For the normal term take the symmetric mollifier limit, the average slope. It obeys any pointwise convex slope constraint shared by both traces. This avoids inferring a global uniform margin from finitely many mesh tests after smoothing.

## 5. Joint distribution and the lower inequality

Use $y=r^2H^2/4$, $G=\langle F(x,y,t)\rangle$. The following suffices for the two tests in Theorem B. Assume $F_y\ge0$, $F=O(y)$ and $F_w=xF_x=O(y)$ near zero, with bounded derivatives on compact ranges as used below. The functions are smooth in $x^2$ near the axis. Write $M_F(t)$ for a continuous upper bound for $|F_y|+2|yF_{yy}|$ on all $x,y\ge0$. Allow local bounds in time. Then
\[
\begin{aligned}
 dG \ \ge{}& \left[\tfrac12\ell(F_y\mathcal K)
  -\tfrac12\langle yF_y\rangle
  -\tfrac12\ell(F_{xy}Dx\cdot v)+\langle F_t\rangle
  -\tfrac12\sqrt{a\langle F_w^2/y\rangle}\right]dt
  -\tfrac12 M_F\,dD .                                                  \tag{W4}
\end{aligned}
\]
The quotient is defined by continuity at $y=0$. No unweighted $1/H$ estimate is assumed.

Indeed on $P_i$ the factor $r^{-2}$ in $r^{-2}\ell_i(\phi F)$ cancels area variation. In material coordinates,
\[
 \dot x=x(B_{\phi\phi}/H-1/2),\qquad
 \dot y=y-\tfrac12r^2H\Delta(1/H)-\tfrac12r^2(|B|^2+\operatorname{Ric}_i).
\]
In the first term use $F_w/H$ as a bounded strongly converging coefficient on each slab and apply (P) to $B_i-H_iP/2$. At the axis its vanishing factor permits continuous extension of the contracted expression. Cauchy on the limit gives the transport cost in (W4), since $H^{-1}=r/(2\sqrt y)$. This term has no concentrated remainder.

For the other terms, replace $|B_i|^2-H_i^2/2$ by $E_i$ as in §3. Integration of the Laplacian gives
\[
 -\tfrac12\ell_i\big(\phi[(F_y+2yF_{yy})|v_i|^2+
                F_{xy}Dx\cdot v_i]+ F_y D\phi\cdot v_i\big).
\]
The vertical derivative disappears by (P), as does the normal cutoff term $r^{-2}\ell_i(F\partial_\nu\phi/H)$ by horizontal convergence. Bound the two potentially concentrating quadratic terms below by $-M_F\,db/2$. The limiting Ricci term is
\[
 -\tfrac14\ell(F_yR_g)+\tfrac12\ell(F_y\mathcal K)
 -\tfrac12\langle yF_y\rangle+\tfrac14\ell(F_y|B^0|^2).
\]
Discard the last nonnegative term and use (W2) to pay the scalar and graph costs together. This proves (W4). The lower bound by a locally finite signed measure makes $G$ locally BV. To see the cancellation, $\langle yF_y\rangle$ in the material derivative offsets the $-\ell(F_yH^2)/4$ in the graph-square expansion. In the transport term $|B_{\phi\phi}-H/2|\le |B^0|$ and $r^2\langle |B^0|^2\rangle=a$. The residual scalar cost is bounded by $M_F S\,dt/4$, so (W2) covers it together with $M_F\,db/2$. All coefficients involving a small cutoff in Theorem B are fixed before taking the graph limit.

For the Lipschitz cutoffs in $x$ below, smooth locally at the finitely many corners and pass **in the limit-leaf formula**. Derivative bounds can be taken uniformly locally and at the corners the symmetric limits lie between the one-sided slopes. Terms multiplied by $x'$ vanish a.e. on a constant level. The transport bound passes by dominated convergence on finite slabs, including for $F=f(x)y$ since $\langle y\rangle\le1$. The cubic truncation in $y$ is $C^2$ and the displayed calculation uses only these derivatives. These arguments justify the two time inequalities without taking a data-uniform elliptic regularization limit.
