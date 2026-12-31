# A sufficient bound from collapse data in a regular chart

Here is a quantitative way to close the early optical test **conditionally on initial covariance and metric estimates**. It involves no assumed value of the later null stress. The hypotheses are extra. We have no verification of them for a particular global rotating collapse.

Use the mass, spin $.90$, parallel normalization, matched $L$ and $\beta$ of [OPTICS](OPTICS.md). Assume the mean Einstein equation with classical null energy, minimal free massless real scalars, and the finite subtraction in [REACTING §5](REACTING.md). A cosmological constant is harmless. Assume no other null counterterms. In charts with lengths measured in units of $M$, write $g=M^2\hat g$, $\hat\ell=M\ell$. Put
\[
 w=M^2\operatorname{Re}\left(N^{-1}\sum_{i=1}^N W_i-H_m\right).
\]
Here $H_m$ uses the physical metric, units and scale. On the patch of pairs used below require a single regular distance branch, the Hadamard form with this branch and no additional singularities, with $m\ge16$ and $w$ at least $C^{10}$. For the construction of the parametrix and its wave defects see [REACTING §3](REACTING.md).

For either argument $x$, put
\[
 P_x=\Box_{\hat g,x},\qquad S_x=M^2\operatorname{Re}P_x H_m,\qquad P_x w=-S_x .
\]
The two sources $S_x,S_y$ depend only on the geometry and the subtraction. Sufficient differentiability follows from the transport cancellation in §3, which leaves smooth terms and $\sigma^m\log\sigma_+$ times smooth coefficients. The same geometry must be used for both wave operators and both slots of $w$.

## The test

For each event of the early ray consider a synchronous box
$\hat g=-ds^2+\gamma_{ij}(s,z)dz^i dz^j$ with initial slice $s=0$, event $(s_*,z_*)$. This coordinate $s$ is independent of the affine $t$. Allow a different box for each event provided its data are controlled. Use concentric spatial cubes $C_s$ centered at $z_*$ shrinking to side $b>0$ at $s_*$. Require inward speed of each face at least $\sqrt{\gamma^{ii}}$ there, where $i$ is its coordinate normal. The patch of pairs must contain the product of these truncated cones. Set $\nu=-\hat g(\hat\ell,\partial_s)$ at the event.

We give an explicit recipe for three costs $U_0,U_x,U_y$ and growth $G$. No evolution of the unknown covariance after the initial slice enters those costs. A sufficient condition for the early bound is
\[
 \mathcal B=\sup_{\rm early}\ \epsilon(1-t)^2\nu^2 b^{-3}
 \big[G(s_*,0)^2 U_0+G(s_*,0)U_x+U_y\big]\le1200 .                 \tag{1}
\]
Then one can take $A\epsilon\le250.98$. With $560$ in (1) one can take $A\epsilon\le117.2502$. If the factors $\epsilon$ are dropped **from the data test**, the same bounds hold for $A$ itself. Early means through the comparison time in OPTICS for the chosen constant product, or the end of validity if sooner. The pointwise curvature cap on the full valid prefix is a separate requirement. As an example of sufficient inequalities, $G(s_*,0)\le e^{1/2}$ and bounds $400,20,20$ on the three costs after multiplying each by the common prefactor in (1) suffice. Reducing $400$ to $180$ suffices for the smaller threshold.

## Computing the costs

For a scalar $v$ form $Jv=R(\partial_s v,\partial_1 v,\partial_2 v,\partial_3 v)^t$, where $R=\operatorname{diag}(1,\gamma^{-1/2})$ uses the positive symmetric matrix square root. With $e_i$ the coordinate columns in three dimensions, define
\[
 A_i^0=\begin{pmatrix}0&e_i^t\gamma^{-1}\\ e_i&0\end{pmatrix},
 \qquad
 B^0=\begin{pmatrix}-\partial_s\log\sqrt{\det\gamma}& c^t\\0&0\end{pmatrix},
 \qquad c^j=\frac{\partial_i(\sqrt{\det\gamma}\,\gamma^{ij})}{\sqrt{\det\gamma}} .
\]
Expansion of the divergence wave operator and equality of mixed derivatives give
\[
 \partial_s Jv=\sum_i A_i\partial_i Jv+B Jv-e_0 Pv,\quad
 A_i=RA_i^0R^{-1},\quad
 B=(R_s+RB^0-\sum_i A_i R_i)R^{-1}.
\]
Here $e_0$ is the temporal column in four dimensions. Each $A_i$ is symmetric with off-diagonal column $\gamma^{-1/2}e_i$.

Stack **all** spatial derivatives $D^\alpha=b^{|\alpha|}\partial_z^\alpha$, $|\alpha|\le3$ of $Jv$, including multi-indices such as $(2,1,0)$. Denote this stack by $\mathcal Jv$ and a generic stack by $Z$. Its system keeps diagonal copies of $A_i$ as principal matrices. Compute the zeroth order matrix $\mathcal M$ by
\[
 (\mathcal M Z)_\alpha =
 \sum_{\eta\le\alpha}{\alpha\choose\eta}(D^\eta B) Z_{\alpha-\eta}
 +b^{-1}\sum_i\sum_{0<|\eta|,\ \eta\le\alpha}
 {\alpha\choose\eta}(D^\eta A_i)Z_{\alpha-\eta+e_i}.
\]
With $\mathcal A_i$ the block copies of $A_i$, take any nonnegative upper bound $c_*(s)$ on the largest eigenvalue over $C_s$ of
\[
 \tfrac12\big(\mathcal M+\mathcal M^t-\sum_i\partial_i\mathcal A_i\big).
\]
Use $G(s,r)=\exp\int_r^s c_*(u)du$. These constants involve only derivatives of the metric and its values.

Use coordinate $L^2$ norms on $C_s\times C_r$, Euclidean on all component slots, denoted $\|\cdot\|_{s,r}$. For a scalar define $\mathcal D v=(D^\alpha(e_0 v))_{|\alpha|\le3}$. Now set
\[
 \begin{split}
 U_0&=\|\mathcal J_x\mathcal J_y w\|_{0,0},\\
 U_x&=\int_0^{s_*}G(s_*,r)\|\mathcal D_x\mathcal J_y S_x\|_{r,0}\,dr,\\
 U_y&=\int_0^{s_*}G(s_*,r)\|\mathcal J_x\mathcal D_y S_y\|_{s_*,r}\,dr .
 \end{split}
\]
The first term takes at most one time derivative in each argument, so the four ordinary covariance Cauchy kernels after subtraction suffice.

## Proof of the estimate

For the stacked system with forcing $F_0$, integrate the time derivative of $\|Z\|^2/2$ by parts in space. At each face with outward normal $n$ and inward speed $v_f$ the flux is $Z^t(\sum n_i\mathcal A_i-v_f I)Z/2\le0$, since the nonzero speeds are $\pm\sqrt{\gamma^{ii}}$. The bulk is bounded by $c_*\|Z\|^2+\|Z\|\|F_0\|$. Divide by the norm, using $\sqrt{\|Z\|^2+\delta^2}$ first and then $\delta\downarrow0$, and multiply by the integrating factor. The same calculation includes any fixed second-variable integration and components. Apply first in $x$ with $y$ on its initial slice. Then apply in $y$ with $x$ on its final slice. The systems commute in opposite slots. This gives
\[
 \|\mathcal J_x\mathcal J_y w\|_{s_*,s_*}
 \le G(s_*,0)^2 U_0+G(s_*,0)U_x+U_y .
\]

On the unit interval centered at zero express $v(0)$ as the mean minus the integral of $v'$ against $\operatorname{sgn}(z)(1/2-|z|)$. This follows by integrating $v(z)-v(0)$ first along the segment and then over $z$. The squared kernel norm is $1/12$. Tensoring in six spatial coordinates and applying Cauchy–Schwarz bounds central evaluation by $(13/12)^3 b^{-3}$ times the stacked norm, after rescaling. All required mixed derivatives occur since each group of three uses at most one derivative in each coordinate. This applies to every component of $J_x J_y w$ together. Contracting with $\hat\ell$ costs $\sqrt2\nu$ in each variable by nullness and the definition of $R$.

Finally the metric terms in the stress vanish in the null projection. The physical mixed derivative costs $M^{-4}$ including the two changes of tangent. Classical null energy and the shear square have favorable signs. Hence
\[
 \sup_{\rm early}\frac{\epsilon(1-t)^2 f}{N\beta}
 \le \frac{8\pi(L/M)^2}{-F(.90)}(13/12)^3\mathcal B
 \le .208323\,\mathcal B .
\]
The sharper factor in [data_bound.py](data_bound.py) gives $249.987389$ and $116.660782$ as outward bounds. For example, take $A=250.98/\epsilon$ for the larger test, or $A=250.98$ with the unweighted hypothesis. This proves (1). The bound deteriorates for narrow boxes, large boosts, bad coordinate growth or large smooth covariance data. The local construction of REACTING deliberately exploits some of these freedoms. Neither existence of a suitable family of boxes nor smallness of the costs follows just from a curvature cap.
