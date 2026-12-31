# Averaged optical cost and the sharp constant for a fixed interval

Write $g=GH_f^2$, $\epsilon=Ng$, $N\ge1$. Use $H_f=1$ units except where physical units are restored. Take the semiclassical null equation in the form
\[
 {\cal R}=\mathrm{Ric}_{kk}=8\pi g\,(T^{cl}_{kk}+T^Q_{kk}),\qquad T^{cl}_{kk}\ge0 .
\]
Here $T^Q$ is the total renormalized contribution of the fields, including any geometric correction transferred to this side of the equation. For example, a tensor $C$ on the geometric side contributes $-C/(8\pi g)$ to $T^Q$. The dimensionless stress unit is $H_f^4$ and the Ricci unit is $H_f^2$. For a canonical classical scalar the null stress is the square of its directional derivative, since terms proportional to the metric vanish in a null projection.

For the specified cut and finite positive-radius past segment, every admissible tube obeys
\[
 8\pi\epsilon\int_0^{8/3}(1-3s/8)^2Q_b(s)\,ds>3/4 .
 \tag{1}
\]
The original cost infimum satisfies the stronger necessary bound
\[
 \epsilon q_*\ \ge\ \frac{\mu^2}{4\pi}>0.04103872678484903347
 \quad\text{where}\quad \mu\coth(8\mu/3)=3/4,\quad\mu>0 .
 \tag{2}
\]
The optimum concerns the choice of longitudinal weight on this fixed interval with a launch margin of $3/2$. It makes no claim of saturation by a state. [The sampler proof](SAMPLING.md) and [the scale estimates](SCALE.md) also use a less expensive way to bound the weighted integral. The same optics applies directly to that integral.

## Geometry

Use the spherical metric $b_{ab}dx^a dx^b+R^2\gamma_{AB}dy^A dy^B$ on a positive-radius region, with Lorentzian two-dimensional base and unit round sphere. For the connection, the only mixed coefficients are
\[
 \Gamma^a_{AB}=-R\,b^{ac}R_c\,\gamma_{AB},\qquad
 \Gamma^A_{aB}=R_a\,\delta^A_B/R,
\]
by differentiation of the block metric. In the base Ricci tensor the extra terms are
$-2\partial_b(R_a/R)+2\Gamma^c_{ab} R_c/R-2R_aR_b/R^2$, giving
$\mathrm{Ric}_{ab}=\mathrm{Ric}^b_{ab}-2(\operatorname{Hess}_{b} R)_{ab}/R$.
Here $\operatorname{Hess}_{b}$ denotes the base Hessian. The symmetries of curvature in dimension two leave one independent component, so
$\mathrm{Riem}^b(X,Y)Z=K_b(\langle Y,Z\rangle X-\langle X,Z\rangle Y)$ and $\mathrm{Ric}^b=K_b b$. We use the convention $\mathrm{Riem}(X,Y)=[\nabla_X,\nabla_Y]-\nabla_{[X,Y]}$.

Radial null geodesics are base geodesics with angles constant. With any affine parameter and prime along its tangent $k$,
\[
 2R''=-R\,{\cal R},\qquad
 \theta=2R'/R,\qquad
 \theta'=-\tfrac12\theta^2-{\cal R}.
 \tag{3}
\]
At the cut $R=2$, let $n$ be the future unit normal to the areal slice and normalize the past radial null tangent by $\langle k,n\rangle=1$. The hypothesis $nR=\sqrt3$ gives $kR=-\sqrt3$ because $k+n$ is tangent to the slice. Thus $\theta(0)=-\sqrt3<-3/2$. Retain the past segment $0\le s\le b_0=8/3$ with $R>0$ and assume smoothness on a neighborhood of it. Neither a tail integral nor an ADM mass bound enters this proof.

## A timelike variation exists for each metric

Launch from a short radial timelike geodesic $Y(\tau)$ with initial velocity $n$. Transport the initial $k$ parallel along it and multiply by $e^{\beta\tau}$. Let $X(s,\tau)$ be the resulting past null geodesic variation, with $s$ affine on each ray. The construction is smooth on a small open strip around the central segment. To see the required ODE facts, the coordinate geodesic and parallel transport systems have smooth first-order right sides on compact coordinate boxes. For a time step $h$ with $h\sup |F|$ less than the available margin and $h\sup |DF|<1/2$, the integral map $z(t)\mapsto z(0)+\int_0^tF(z)\,dt$ preserves a closed uniform ball and halves distances. Its iterates converge by the geometric series. The same inequality bounds differences of solutions by twice the initial difference. Difference quotients converge to the differentiated integral equation by the integral mean-value formula and this contraction bound. Inductively each higher variation has the same linear operator and continuous terms from lower variations, giving smoothness. Finitely many such steps cover the compact central segment, after decreasing the initial width as needed.

Along that segment let $J=X_\tau$. The parameter derivatives commute, so $\nabla_kJ=\nabla_J k$ and $\nabla_k^2J=-\mathrm{Riem}^b(J,k)k$. Also $\langle k,J\rangle$ is constant because $\langle k,\nabla_J k\rangle=0$. At launch $J=n$ and $\nabla_kJ=\beta k$. Write $J=l+c(s)k$ with $l$ the parallel future null field initially $n+k/2$, so $\langle l,k\rangle=1$. The curvature formula gives
\[
 c''=K_b,\qquad c(0)=-1/2,\qquad c'(0)=\beta .
\]
For $\beta=-1-b_0\sup|K_b|$ one has $c'\le-1$ and $J^2=2c<0$ throughout. Time orientation is future by continuity. The negative launch expansion, positive radius and timelike variation are strict on compact sets and persist after shrinking to $|\tau|\le T$. At each $s$, a local causal normal neighborhood carrying the assumed Hadamard expansion contains an open neighborhood of $X(s,0)$. Continuity gives a product neighborhood of $(s,0)$ contained in its preimage. A finite subcover in $s$ permits a common smaller $T>0$. Put $\tau=Tu$ for $-1\le u\le1$.

This yields a tube for the timelike sampling inequality. The argument gives no lower bound for $T$ uniform across metrics. In particular it cannot by itself justify a family whose width scales as a specified power of $Ng$.

## The exact integrated comparison

Take *any* smooth family $X(s,u)$ with the interval, orientation, affineness, launch strictness, radius and sampler hypotheses above. Set $k=X_s$, $V=X_u$ and let $\langle Z\rangle_p(s)=\int_{-1}^1 p(u)^2Z(s,u)\,du$, where $p$ is the $L^2$-normalized quintic $(1-u^2)_+^5$. Use the following original coefficient convention in the [timelike calculation](SAMPLING.md). The bound $A_4$ is on $2(k\cdot V)^2/[\pi^2(-V^2)^3]$, $A,B$ bound respectively the absolute second-pole and logarithmic coefficients, $L$ bounds the real finite diagonal including the geometric correction per field, and $D$ bounds the absolute imaginary remainder divided by $|u-u'|$. These are nonnegative upper envelopes. They may depend on $s$. For minimally coupled massless fields the timelike inequality gives
\[
 -\langle T^Q_{kk}\rangle_p\le N Q_b(s),\qquad
 Q_b(s)=\frac{95A_4}{24}+\frac{35A}{12}
 +\left(\frac{11913079}{7759752}-\log 2\right) B
 +L+\frac{4199D}{4158\pi}.
 \tag{4}
\]
The [arithmetic check](cert/README.md) derives the exact log weight. For the original infimum use the same expression with actual tube-wide suprema, including the positive part in $L$, calling the resulting number $q(X)$. Then $q_*=\inf_X q(X)$ over the prescribed class. All coefficient weights are positive. Applying the null Einstein equation pointwise and integrating over $u$ gives
$-\langle {\cal R}\rangle_p\le 8\pi\epsilon Q_b(s)-8\pi g\langle T^{cl}_{kk}\rangle_p$.

Let $f$ be real and continuously differentiable on the interval with $f(0)=1,f(b_0)=0$. Write $M=\int_0^{b_0} f^2ds$, $E=\int_0^{b_0}(f')^2ds$. Multiplying (3) by $f^2$ and integrating $f^2\theta'$ by parts gives on every ray
\[
 -\int_0^{b_0} f^2{\cal R}\,ds
 =-\theta(0,u)-2E+\tfrac12\int_0^{b_0}(f\theta-2f')^2ds .
\]
All geometric terms are continuous on a compact rectangle, so the two integrations commute, for example by uniform convergence of the rectangle Riemann sums. In particular
\[
 8\pi\epsilon\!\int_0^{b_0} f^2 Q_b(s)\,ds
 \ \ge\ -\langle\theta(0,\cdot)\rangle_p-2E
   +\tfrac12\!\int_0^{b_0}\!\langle(f\theta-2f')^2\rangle_p ds
   +8\pi g\!\int_0^{b_0}\!f^2\langle T^{cl}_{kk}\rangle_p ds
 \ >\ 3/2-2E .
 \tag{5}
\]
The strict inequality follows from the launch condition and $\int p^2=1$. The last two terms are nonnegative. It suffices that the cost integral exist, and infinite upper bounds give no exclusion.

**Change of samplers.** The integrated optical identity needs only affine rays, positive radius, the launch condition and a probability average of their labels. Timelikeness at fixed affine parameter enters only when applying (4). In (5) one may instead use any direct upper bound $\mathcal B_f$ on $-N^{-1}\int f^2\langle T^Q_{kk}\rangle_p ds$ in place of $\int f^2 Q_b ds$. Indeed, substitute the null Einstein equation under the double integral of the identity and apply that upper bound. This version permits an independent choice of timelike curves after a change of integration variables. The [scale theorem](SCALE.md) uses this freedom and estimates a signed kernel after integration. A bound on such a weighted cost gives no automatic upper bound on the tube-wide supremum of the absolute slope in $D$ or on $q_*$.

For $f=1-3s/8$ one has $E=1/b_0=3/8$ and $M=b_0/3=8/9$, proving (1). For a uniform bound this gives $\epsilon q(X)>27/(256\pi)$ on every tube, hence $\epsilon q_*\ge27/(256\pi)$. The infimum need not be attained.

## Optimizing the uniform test

For the uniform cost the lower bound is $k(f)=(3/2-2E)/(8\pi M)$. Here $M>0$ by continuity at zero. The polynomial $f=(1-s/b_0)(1-cs/b_0)$ gives by expansion
\[
 M=b_0(1/3-c/6+c^2/30),\qquad E=(1+c^2/3)/b_0 .
\]
The derivative of the quotient has sign $5c^2-26c+15$, so the smaller root $c=(13-\sqrt{94})/5$ maximizes it on $[0,1]$ in $c$, giving $k\simeq0.040216858315$.

Set $F(s)=\sinh(\mu(b_0-s))/\sinh(\mu b_0)$ with $\mu$ as in (2). The map $x\mapsto x\coth(b_0x)$ increases from $1/b_0$ to infinity for $x>0$. Its derivative has sign $\sinh(b_0x)\cosh(b_0x)-b_0x$, positive since the derivative of $\sinh z\cosh z-z$ is $2\sinh^2 z$. Thus the root exists uniquely. We have $F''=\mu^2F$, $F'(0)=-3/4$. For $h=f-F$ both endpoints vanish. Integration by parts cancels the cross term and gives
\[
 E+\mu^2M=\tfrac34+\int_0^{b_0}\big((h')^2+\mu^2h^2\big)\,ds .
\]
Consequently $k(f)\le\mu^2/(4\pi)$ with equality just for $F$. This proves (2) by applying (5) with $F$ to each tube and taking the infimum. The [certified bracket](cert/README.md) uses strict residual signs. For a cost depending on $s$, the denominator in the comparison can depend on the weight, so this optimizer need not be best.

## Exact future reversal and its classical obstruction

Use physical $R$, affine $\lambda_{\rm aff}$ increasing to the future, and $v=dR/d\lambda_{\rm aff}$. Consider the inward ray between an initial untrapped sphere and a point off the axis, with radius positive on the whole segment. On a connected strictly untrapped initial slice the inward derivative starts negative near the regular center. Indeed $R$ agrees to first order with outward proper distance there and its normal derivative vanishes at the axis. The product of outward and inward derivatives is strictly negative, so continuity keeps the inward sign negative on the entire slice. In a regular ordered radial Cauchy development the inward family followed backward from a positive-radius point meets this slice without meeting the center. In signed conformal coordinates with initial time zero and axis at spatial coordinate zero, the backward inward ray from $(t,x)$ has spatial coordinate $x+t-t'$ at time $0\le t'\le t$, which stays positive. Equivalently this follows from order of the radial characteristic flows as detailed in [the Cauchy construction](foundations/CENTER.md).

Integrating the first equation of (3) in physical units gives the identity and equivalences
\[
 \begin{aligned}
 -\int_i^f R\,\mathrm{Ric}_{kk}\,d\lambda_{\rm aff}
    &=2(v_f-v_i),\\
 v_f>0\quad&\Longleftrightarrow\quad
 -\int_i^f R\,\mathrm{Ric}_{kk}\,d\lambda_{\rm aff}>2|v_i|\\
 &\Longleftrightarrow\quad
 -G\int_i^f R\,T^Q_{kk}\,d\lambda_{\rm aff}>
 \frac{|v_i|}{4\pi}
 +G\int_i^f R\,T^{cl}_{kk}\,d\lambda_{\rm aff}.
 \end{aligned}
 \tag{6}
\]
Equality gives only $v_f=0$. Replacing $k$ by $a k$ with $a>0$ scales both velocities and both integrals by $a$. The stress equivalence uses the full coupled null equation on this same segment. Classical null convergence alone implies $v_f\le v_i<0$, excluding an expanding anti-trapped sphere irrespective of the presence of a trapped exterior. In the quantum case the condition is exact for the sign of one velocity on an existing ray. An expanding core requires control of the other null derivative and a region of evolution as well. A signed unweighted complete-line integral cannot be substituted in (6).

### Launch bounds for the specified centered family

For this calculation scale lengths again by $H_f^{-1}$. On an initial areal slice with radial metric $dr^2/A$, unit future normal $n$ and $R=r$, take unit normal energy at launch. Then $k=n-\sqrt A\,\partial_r$. Writing $v_n=nR$ and $\mu_{\rm mass}=r(1+v_n^2-A)$ gives
\[
 v_i=v_n-\sqrt{1+v_n^2-\mu_{\rm mass}/r}.
\]
In the original core $y=r/\ell\le B$ the initial geometry has $v_n=-2y$, $A=1$, hence $|v_i|=1+2y$. On its rim $|v_i|\ge7/5$.

For an estimate on the whole initial slice take $\ell=1/2048$, $1/5\le B<J_\ell$, with the potential, profiles and pulse of [the exact constraint construction](foundations/CENTER.md). Denote $M_0(y)=\mu_{\rm mass}(\ell y)/\ell$. Before the remote pulse,
\[
 M_0(0)=0,\qquad
 (M_0)_y+y\psi_y^2 M_0
 =y^2\big[(12-3\ell^2)T_0^2+\ell^2 V+\psi_y^2\big].
\]
Here $0\le V\le3$, $0\le T_0\le1$, $v_n=-2yT_0\le0$. The smooth step defining the scalar has density at most $e^{-4}$ before normalization and at least $e^{-16/3}$ over the middle half, since $y(1-y)\in[3/16,1/4]$ there in the step variable. Thus its normalized derivative is at most $2e^{4/3}$. The scalar changes by $1/512$ over scaled width $1/40$ and $|\psi_y|\le40\cdot2e^{4/3}/512<5/8$. The positive integrating factor $\exp\int_0^y z\psi_z^2dz$ shows $M_0\ge0$. Then $(M_0)_y\le13y^2$ and $M_0\le13y^3/3$. The full collar ends by $Y=J_\ell+1/20$, so through the collar
\[
 \mu_{\rm mass}/r\le U=13Y^2/3<1,\qquad
 \mu_{\rm mass}\le\ell YU<2^{-12}.
\]
The mass stays constant until the compensating pulse on $1<r<2$, where it increases monotonically to $2^{-12}$. Hence $\mu_{\rm mass}/r\le U$ everywhere since $2^{-12}<U$. We get $|v_i|\ge\sqrt{1-U}>0.78$. The [interval checks](cert/README.md) give the following bounds, dropping only the nonnegative classical cost in the stress column of (6).

| Launch region | Strict lower bound for $-\int R\,\mathrm{Ric}_{kk}\,d\lambda_{\rm aff}$ | Strict lower bound for $-G\int R\,T^Q_{kk}\,d\lambda_{\rm aff}$ |
|---|---:|---:|
| Entire specified slice | $2\sqrt{1-U}\simeq1.56205$ | $\sqrt{1-U}/(4\pi)\simeq0.062152$ |
| Core | $2$ | $1/(4\pi)$ |
| Core rim | $14/5$ | $7/(20\pi)$ |

These numerical costs apply to any proposed evolution preserving the indicated initial geometry and normalization. A different semiclassical initial slice requires its own $v_i$. The classical constraints by themselves give no compatible quantum state.

## A check requiring only one longitudinal derivative

The signed logarithmic estimate after the [change of variables in the scale proof](SCALE.md) also follows with only one derivative of the longitudinal weight. In that section's notation $K=\partial_s+w\partial_t$ with $w(s,0)=0$, $y$ is the launch label, $h=\sigma_s$ at fixed $y$ and $q_s(t)$ is the transformed sampler of width $T=\kappa\sqrt\lambda$. For the linear $f$ let $P=f(s)^2q_s(t)^2$. Equivalently
\[
 P=T^{-1} p(y/T)^2\frac{y_t}{h(s,y)}\,f(\sigma(s,y))^2,\qquad y=y(s,t).
\]
Using this product directly avoids a quotient at $s=b$. On the support $|t|\le CT$, so $y_s=-w y_t=O(T)$, $(y_t)_s=-w_t y_t-w y_{tt}=O(1)$. At fixed $t$, both $h(s,y)$ and $\sigma(s,y)$ have bounded first $s$ derivatives by the flow estimates. Thus
\[
 \sup_s\int (|P|+|\partial_sP|)\,dt\le C .
\]
In fact the derivative of $p(y/T)^2$ is bounded since $y_s/T$ is bounded. All remaining factors after $T^{-1}$ and their $s$ derivatives are bounded, and the support length is $O(T)$. The transverse estimates likewise give $\sup_s\int|\partial_t^jP|dt\le CT^{-j}$ for $j=1,2$.

Now use the form of $\beta$ established in [SCALE.md](SCALE.md). For a fourth derivative of a metric component carrying any $s$ derivative, integrate **that** derivative by parts once, including the boundary term. The third derivative is $O(\lambda^{-1})$. The coefficient multiplying the fourth derivative has bounded first derivatives, so the resulting integral is $O(\lambda^{-1})$. For a pure fourth $t$ derivative integrate twice in $t$, with no boundary term by compact support. The second derivative of the metric and derivatives of the coefficient through order two are bounded, giving $O(1+T^{-2})=O(\lambda^{-1})$. Terms with angular derivatives have already reduced to at most third radial order by spherical symmetry. Therefore
\[
 \left|\int_0^b ds\int P\beta\,dt\right|\le C/\lambda .
\]
Even after multiplication by $1+|\log\lambda|$ this is at most $C/\lambda^2$ since $1+\log x\le x$ for $x\ge1$. This argument controls the signed integral. It supplies no uniform pointwise improvement of the logarithmic coefficient.
