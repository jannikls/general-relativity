# A species-length obstruction in a bounded-curvature tube

Write $\epsilon=Ng$, $b=8/3$, $f(s)=1-s/b$ and $H_f=1$. The regularity length $\lambda$ below is **not** an affine parameter. In this section $g$ in $\epsilon$ denotes $GH_f^2$, and the metric is denoted by $G_{ab}$.

**Theorem.** For the minimal theory of [SAMPLING.md](SAMPLING.md), suppose the prescribed cut has a positive-radius past segment satisfying the tube hypotheses below at $0<\lambda\le1$. Then there is a uniform finite positive $C_*$ depending only on those controls such that
\[
 \boxed{\qquad \epsilon>\frac{27}{256\pi C_*}\lambda^2 .\qquad} \tag{1}
\]
In particular a sequence with $\epsilon\to0$ and $\lambda/\sqrt\epsilon\to\infty$ is impossible in this class. In physical units the scale forced to fail is at most a constant times $\sqrt{NG}$. This concerns the *derivative length of bounded-amplitude curvature*, with room to sample over a longer interval. An isolated normal box of size $\lambda$ with curvature growing like $\lambda^{-2}$ has [different bounds](LOCAL.md).

## What must be controlled

Here is one sufficient coordinate version. Constants are uniform over the family. Write $T=\kappa\sqrt\lambda$, where $\kappa$ is a sufficiently small fixed number depending on the controls.

* In a radial chart $(s,t)$ the central past ray is $(s,0)$ with $s$ affine as normalized at the cut. The lines of fixed $s$ are future timelike in increasing $t$, with $-G_{tt}$ bounded below. In an ordinary angular chart around the chosen direction the spherical metric, inverse, radius and inverse radius are bounded. The radial block is uniformly nondegenerate. In this chart, for fixed orders (through 100 suffices), assume
\[
 |\partial G|\le C,\qquad
 |\partial^j G|\le C_j\lambda^{2-j},\quad 2\le j\le100. \tag{2}
\]
The metric is smooth. The optional [source criterion](SOURCE.md) derives these metric bounds using the coupled equations. Thus curvature components are bounded and their $j$th derivatives through the needed orders are $O(\lambda^{-j})$. All estimates below allow variation at that rate in **both** radial coordinates.
* The chart has room of order $\sqrt\lambda$ about the whole segment including its endpoints. More explicitly take a fixed positive multiple of $\sqrt\lambda$ in each coordinate, with causal isolation for the small boxes used inside it. Around a point of the sampler one can center a bounded linear frame preserving the sampler line, with spacelike slices and metric Minkowski at the point. In this frame require the causal responses up to a separating slice in [COMMUTATOR.md](COMMUTATOR.md) to stay within the chart, with no returning exterior contributions. A causally convex enclosing patch suffices with the stated room, since in each small box the coordinate speeds in that frame are bounded by two by (2). Take $\kappa$ sufficiently small to fit all the boxes, including the bounded enlargement from null flow below. Require the local Hadamard expansion in causally convex normal neighborhoods on scale $c\lambda$ for some fixed small $c>0$, and smoothness for the remaining pairs of each timelike sampler as specified there.

These are extra regularity, boost and causal hypotheses. Neither the ADM coefficient nor the coupled field equations alone have been shown to imply them. They concern the actual solution. The proof places no independent magnitude bound on any state-dependent smooth jet. It uses the spherical null Einstein constraint on the whole bundle. No perturbation expansion of the state is used.

## Transfer affine optics to straight timelike samplers

Using fixed affine time on neighboring rays can give expensive accelerated samplers. Instead transfer the weighted null integral by a change of variables. Let $K=\partial_s+w\partial_t$ be the null root continuous from $w(s,0)=0$. The root is smooth with the metric bounds (2) since $G_{st}(s,0)$ is separated from zero. Let $t=t(s,y)$ solve $t_s=w$, $t(0,y)=y$ for $|y|\le T$. Since $|w|\le C|t|$, $|t|\le e^{Cb}T$. Differentiation gives $t_y=\exp(\int w_t ds)$ bounded above and below, $t_{yy}=O(1)$, $t_{yyy}=O(\lambda^{-1})$ and $t_{yyyy}=O(\lambda^{-2})$. Indeed each differentiated equation has leading coefficient $w_t$ times the unknown, and all products of lower variations have the indicated size by (2). The inverse $y(s,t)$ has the same transverse bounds by implicit differentiation.

The null acceleration is proportional to $K$ by orthogonality in two dimensions, with coefficient $a=\Gamma^s_{ij} K^i K^j$, zero on the central ray. Put
\[
 H(s,y)=\exp\left(\int_0^s a(\xi,t(\xi,y))\,d\xi\right),\quad
 h(s,y)=\frac{bH(s,y)}{\int_0^b H(\xi,y)\,d\xi},\quad
 \sigma(s,y)=\int_0^s h(\xi,y)d\xi .
\]
In this paragraph $\sigma$ is affine time. Indeed $h_s=ah$, so $K/h$ is affine and $\sigma$ runs from 0 to $b$ on every ray. We have $h=1+O(T)$ since $|a|\le C|t|$. Its first three transverse derivatives are bounded by $C,C/\lambda,C/\lambda^2$ from the differentiated exponent. Its derivative in $s$ is bounded as well. The same bounds hold for $f(\sigma)/f(s)$ by the average of $h$ over $[s,b]$ with the continuous limit at $b$. The initial expansion $2KR/(hR)$, now with $R$ radius, differs from $-\sqrt3$ by $O(T)$, so is strictly below $-3/2$. All constants used here can be fixed before decreasing $\kappa$.

At fixed $s$ use
\[
 q_s(t)=T^{-1/2}p(y/T)
     \sqrt{\frac{y_t}{h(s,y)}}\,\frac{f(\sigma(s,y))}{f(s)} ,
\]
where $p$ is the normalized quintic of the sampler proof. For any stress tensor $U$,
\[
 \int\frac{p(y/T)^2}T\,dy\int_0^b f(\sigma)^2 U_{K/h,K/h}\,d\sigma
 =\int_0^b f(s)^2 ds\int q_s(t)^2 U_{KK}\,dt. \tag{3}
\]
This change of measure is exact. The family at fixed $\sigma$ need not be timelike. The timelike inequality is applied only on the right, where the curves are straight in the chart. The estimates just proved give
\[
 \|q_s\|_2\le C,\quad
 |\partial_t^j q_s|\le CT^{-1/2-j}\ (0\le j\le2),\quad
 |\partial_t^3 q_s|\le CT^{-1/2}\lambda^{-2},\qquad
 |\partial_s q_s|\le CT^{-1/2}(1+1/T).
 \tag{4}
\]
For the last bound use $y_s=-w y_t$ and differentiate this relation in $t$. All supports have length $O(T)$. Each $q_s$ is $C^4$ without a uniform fourth derivative bound.

Apply [the optical square identity](OPTICS.md) on the left of (3) and [the absolute inequality](SAMPLING.md) to the right, using $\mathrm{Ric}_{KK}=8\pi g(T^{cl}_{KK}+T^Q_{KK})$ pointwise and $T^{cl}_{KK}\ge0$. With $\mathcal Q_s=\mathcal Q[q_s,K]$ the result is
\[
 3/4 <8\pi\epsilon\int_0^b f^2\mathcal Q_s\,ds . \tag{5}
\]
This is the same averaged optical obstruction with a new geometric upper cost. It does not assert $\mathcal Q_s=Q_b(s)$ or control the infimum of the old absolute envelopes.

## Coincidence terms and the short commutator

In (1) of the sampler proof, in the unscaled $t$ coordinate, we have
\[
 \|a_4\|_{C^2}+|\alpha|\le C,\quad
 |\beta|+|L_0(m,0)|+|\zeta I_{KK}|\le C\lambda^{-2}. \tag{6}
\]
Here and below $C$ may change from line to line. To check the jet count, scale coordinates about a midpoint by a formal factor $\delta$ and metric by $\delta^{-2}$ after pullback. The distance function scales with degree two, $U$ is unchanged and $(v_i)_{\rm old}=\delta^{-2i-2}\tilde v_i$ by their transport integrals. In the scaled expansion of the differentiated pole the leading coefficient uses undifferentiated metric and $K$. Its relative order $j$ is a sum of products of metric and $K$ derivatives of total order $j$, with smooth coefficients in the zero jets. Indeed solving the geodesic ODE in powers of the displacement inserts one connection at first relative order and each further Taylor derivative adds one derivative order. The inverse endpoint map is obtained recursively from its identity linear part. Determinants, inverse matrices and divisions by the leading timelike distance preserve this count. The transport integrals for $U$ preserve it and each wave operator in the recursion for $v_i$ adds two, so $v_i$ starts at weight $2i+2$. Equivalently differentiate the rescaled coefficient equations in $\delta$ at zero, using $\partial_\delta^j G(x_0+\delta z)|_0=(z\cdot\partial)^j G(x_0)$. Thus $\alpha$ has weight two and the diagonal log coefficient and regular finite part have weight four. The finite part contains the log of the bounded positive leading distance factor in $t$, with fixed subtraction length. No $\log\lambda$ is present in this unscaled diagonal. This proves (6), including the explicit finite term by its formula. More generally the same estimate holds for fixed finite local tensors polynomial in curvature of degree two or linear in its second derivatives with bounded metric contractions.

In particular $\beta$ is a sum of fourth derivatives of metric components multiplied by smooth zero-jet functions, plus $O(\lambda^{-1})$. This follows from the count and $K$ being algebraic in the metric. In a spherical chart all fourth derivatives containing angular differentiation reduce to lower radial orders by the fixed angular factor. For the other terms integrate one derivative by parts in $s$ or $t$. From (4), the integral of the absolute first derivatives of $f^2 q_s^2$ is $O(1+1/T)$ and the endpoint masses in $s$ are bounded. The coefficients have bounded first derivatives. Since third metric derivatives cost $C/\lambda$,
\[
 \left|\int_0^b f^2 ds\int q_s^2\beta\,dt\right|
 \le C\lambda^{-1}(1+1/T). \tag{7}
\]

In fact the right side of (7) can be replaced by $C/\lambda$. Integrate **two** derivatives off each fourth derivative term, retaining the first boundary contribution $O(1/\lambda)$. All second derivatives of the test factors apart from $T^{-1/2}$ are $O(1/\lambda)$. For clarity, in $(s,y)$ coordinates $h_{ss},h_{sy}$ are bounded by differentiating $h_s=ah$, and $h_{yy}=O(1/\lambda)$. Write the terminal average as $\int_0^1 h(s+v(b-s),y)dv$ to differentiate at $b$. Second derivatives of the inverse label are bounded and its third derivatives are $O(1/\lambda)$ by the flow equation. Thus the interior integral of second derivatives of the weight is $O(\lambda^{-1})$ and its first derivative at an $s$ boundary costs $O(1+1/T)$ after time integration. This proves the claimed improvement, including mixed radial derivatives.

For $|x|\le 2c\lambda$ we need
\[
 |Y(m,x)|\le C\lambda^{-2}|x|/\lambda . \tag{8}
\]
Here is the quantitative use of the local wave equation. Scale by $\lambda$ as above. The scaled metric has first derivatives $O(\lambda)$ and all derivatives of orders 2 through 100 bounded by $C_j\lambda^2$. Curvature and its needed scaled derivatives are $O(\lambda^2)$. On a sufficiently small fixed box all finite derivatives of the joining geodesics and their inverse endpoint maps used below are bounded. Indeed for initial speed at most $r$ the integral geodesic equation keeps speed below $2r$ on unit parameter for small $r$. The endpoint derivative in initial velocity is $I+O(r)$ from the integrated variational equation, hence invertible by the geometric series and locally solved by subtracting the identity in the fixed point equation. Higher variations solve the same bounded linear equation with lower-order sources, bounded by iteration of the integral inequality. In parallel frames the Jacobi matrix solves $M''=-\mathcal R M$ with $M(0)=0,M'(0)=I$, where $\mathcal R=R(\,\cdot\,,\dot\gamma)\dot\gamma$. Integrating twice and differentiating in endpoints shows $M(1)-I=O(\lambda^2)$ including all needed derivatives, since each source contains a curvature factor. Thus $\tilde U-1$ and every $\tilde v_i$ through $i=12$ are $O(\lambda^2)$ with the needed derivatives by determinant and transport. For a finite derivative budget, starting with 60 metric derivatives gives at least 50 endpoint derivatives of the volume factor by these equations. Each transport after that uses at most two additional derivatives, leaving more than ten for $\tilde\Box\tilde v_{12}$.

The imaginary part $w$ of the scaled remainder through order 12 is unaffected by the real log scale shift. It is $C^9$ by taking a higher expansion first. It vanishes on spacelike pairs by causal support and therefore has zero jets up to order nine on the local cone. In the timelike interior applying the field equation and transport cancels all imaginary terms except
\[
 \tilde\Box_X w=-\pi\,\mathrm{sgn}(X^0-Y^0)
  {\bf1}_{\tilde\sigma<0}\,\tilde\sigma^{12}\tilde\Box_X\tilde v_{12}.
\]
This holds across the cone by continuity. The first seven source derivatives are $O(\lambda^2)$ even there by the remaining powers and the vanishing at the vertex. Cauchy data at $X^0=Y^0$ vanish for $w$ and its first two derivatives in the second point. Use a constant linear frame with spacelike slices as in the separated estimate. The local cone lies strictly inside the spatial faces throughout the reduced time slab by the speed bound, shrinking $c$ as needed.

For $u=\partial_Y^\beta w$, $|\beta|\le2$, write $p=u_t,b_i=u_i$. The equations in the scaled frame have principal part
$p_t=c^{ij}\partial_i b_j+c^i\partial_i p$, $(b_i)_t=\partial_i p$, with $c^{ij}=-\tilde G^{ij}/\tilde G^{00}$ uniformly positive, $c^i=-2\tilde G^{0i}/\tilde G^{00}$, plus bounded linear first-derivative terms and the source. Commute spatial derivatives through order five and sum the integrals of the corresponding $p^2+c^{ij}b_i b_j$. In the derivative of this energy the top terms combine into spatial divergences of $2c^{ij}p b_j+c^i p^2$ up to derivatives of coefficients. Every commutator differentiates a coefficient and uses at most five derivatives of $p,b$. Cauchy–Schwarz thus gives $|\mathcal E'|\le C(\mathcal E+\lambda^4)$. Zero data and exponential integration give $\mathcal E\le C\lambda^4$. Integrating the threefold mixed spatial derivative from the lower faces and applying Cauchy–Schwarz controls $p,b$ through two spatial derivatives pointwise by $C\lambda^2$, and the system gives one time derivative as well. This supplies uniform Lipschitz bounds $C\lambda^2$ for the scaled mixed field derivative of $w$, which vanishes at coincidence. The residual imaginary log term after subtracting the diagonal coefficient has the same bound times scaled separation by the transport estimates. Restoring $\lambda^{-4}$ for the differentiated kernel proves (8). This refines the [single-box proof](foundations/LOCAL_SCALE.md) by retaining the small curvature amplitude in scaled coordinates.

## Sum the actual cost

Use (2) of [SAMPLING.md](SAMPLING.md), writing $h_q=q_s(m+x/2)q_s(m-x/2)$ and $h_0=q_s(m)^2$ to distinguish this product from the affine density. For the leading pole
\[
 8\partial_x^4 h_q(m,0)=q_s q_s''''-4q_s' q_s'''+3(q_s'')^2.
\]
Integrate the first term by parts twice and the second once against $a_4$. By (4) and (6) the integral is $O(T^{-4})=O(\lambda^{-2})$. There are no boundary terms for the extended quintic. Similarly $2\partial_x^2h_q(m,0)=q_s q_s''-(q_s')^2$ costs $O(T^{-2})$ after multiplication by $\alpha$. The diagonal term including the finite tensor costs $O(\lambda^{-2})$.

Set $\chi_0(x)=\chi(x/(c\lambda))$ with the even cutoff of the [separated-time proof](COMMUTATOR.md). In the imaginary remainder use $\chi_0 Y$ and $(1-\chi_0)(\Im F-\pi\beta\,\mathrm{sgn}(x)/2)$. The first pairing with $h_q/x$ costs $O(\lambda^{-2})$ by (8) and $\int |h_q|dm\le C$. The far $\Im F$ pairing costs $O(\lambda^{-2})$ by that proof with (4). The remaining far subtraction combines exactly with the finite part to give
\[
 \int\beta(m)\left[\int_0^\infty\chi_0(x)\frac{h_q-h_0}{x}\,dx+
  h_0(\log(c\lambda)+c_\chi)\right]dm,\qquad
 c_\chi=\int_1^2\chi(z)\frac{dz}{z}.
\]
Indeed the two signs of $x$ give the full negative far cutoff on the positive half-axis. The first inner difference has $L^1(dm)$ norm before division at most $C x^2/T^2$, by two differentiations using (4) and the symmetric product. It costs at most $C\lambda^{-2}(\lambda/T)^2$. Bounding the last term absolutely per sampler would give $C\lambda^{-2}(1+|\log\lambda|)$. Keeping its sign through the $s$ integral and using the second integration by parts following (7) reduces this to $C\lambda^{-1}(1+|\log\lambda|)$.

In all, absorbing fixed constants including $c,\kappa$ and the weight normalization in $A,B,D$,
\[
 \int_0^b f^2\mathcal Q_s\,ds\ \le\ \frac89
 \left(\frac{A}{\lambda^2}
 + B\sum_{j=0}^{n-1}\frac{1}{\lambda\,2^j\lambda}
 +D\frac{1+\log(1/\lambda)}{\lambda}\right)
 \le\frac{8C_*}{9\lambda^2},\qquad C_*=A+2B+D .
\]
The finite sum stops when the largest cutoff covers the time support. Use $\sum 2^{-j}\le2$ and $\log z\le z-1$ for $z\ge1$. With (5) this proves (1). The log-loss version and the weaker $\lambda^4$ comparison follow as well. The [Lean reductions](../README.md) and [Arb comparisons](cert/README.md) concern these last scalar estimates. No particular numerical $C_*$ is assigned to all geometries.

## Meaning of the two lengths

If the only derivative length is $\lambda\asymp\epsilon^{1/4}$, bounded-amplitude curvature oscillations on that scale cannot support the cut under these controls. Indeed $\epsilon/\lambda^2=O(\sqrt\epsilon)$. At this derivative length the proof uses transverse room of order $\epsilon^{1/8}$ and small normal neighborhoods of order $\epsilon^{1/4}$. It does not infer a uniform transverse duration from the mere existence of a smooth tube for each solution.

One useful alternative parametrization uses a controlled half-width $W\le1$ and a derivative length $L\le1$ in (2), with short Hadamard neighborhoods on the smaller of those scales. If the remaining chart and causal bounds hold, take $\lambda=\min(L,W^2)$, reducing constants if necessary. Then
\[
 \min(L^2,W^4) < (256\pi C_*/27)\epsilon .
\]
Thus a candidate with much longer derivative length than the species length must lose usable width at or below order $\epsilon^{1/4}$, or violate another control. Conversely a width bounded below forces $L=O(\sqrt\epsilon)$. This is a necessary disjunction. It gives no state in either case. In particular the original $\lambda^8$ result for one shrinking box at one dip has different hypotheses and remains relevant if the extended tube is unavailable.

