# An absolute inequality with a signed commutator term

Work in Hubble units with signature $-+++$. The included [transport derivation](foundations/HADAMARD.md) and [time restriction proof](foundations/QEI.md) are part of the proof here. We give the extension to variable fields and arbitrary time tests explicitly.

## Inputs

Take $N$ massless minimally coupled real scalar fields. For each, the two-point distribution $W$ is positive, Hermitian, a wave bisolution and has twice its imaginary part equal, up to convention of sign, to the canonical causal propagator. This means the difference of the retarded and advanced inverses of $\Box$ on smooth test densities, with volume factors included, causal support and smooth responses. These are state and field axioms. The local Hadamard condition used here is the expansion
\[
 8\pi^2 W=U/\sigma_++V_j\log\sigma_++w_j,\qquad
 V_j=\sum_{i=0}^j v_i\sigma^i,
\]
to arbitrarily high finite differentiability of the remainder as $j$ increases. Here $\sigma$ is half signed squared distance and the future normal time difference is continued from below. The subtraction length is one. On the samplers assume this near the diagonal, with smoothness of $W$ for the remaining strictly timelike pairs in a neighborhood of the sampler square. Causal isolation for the estimates is specified in [SCALE.md](SCALE.md). There is **no uniform estimate on the real smooth remainder**.

For one null projection of one field the renormalization is
\[
 T^{\rm ren}_{kk}=[\nabla_k\nabla_{k'}\Re w_j]/(8\pi^2),\qquad
 T^Q_{kk}=\sum T^{\rm ren}_{kk}-N\zeta I_{kk},\quad
 I_{kk}=2R\,\mathrm{Ric}_{kk}-2\nabla^2_{kk}R .
\]
Brackets mean coincidence and $R$ here is scalar curvature. This follows by polarizing the minimal stress and dropping multiples of the metric, including the conservation repair. Take $\zeta=0$ in the target. Bounded fixed $\zeta$ is also allowed.

## Restriction

Use a future timelike curve $\gamma(t)$, smooth real null field $k(t)$ there, $m=(t+t')/2$, $x=t-t'$. Restrict the two derivatives of $W$ to the curve. Thicken both time tests by spatial mollifiers, absorbing volume into the tests. Before taking limits positivity follows by moving the derivatives onto the tests. In orthonormal normal separation coordinates $(a,z)$, the pole comes from the damped massless Fourier integral and the logarithm from
\[
 \log\sigma_+=\log(i(a-|z|-i0))+\log(i(a+|z|-i0))-\log2.
\]
As derived in the time restriction proof, the large-frequency phases are $-p(a-n\cdot z)$ with polynomially bounded amplitudes, $n$ a unit vector. Near each diagonal point the derivative of $a-n\cdot z$ in the first time is bounded below by a positive constant by timelikeness, also for nearby spatial labels. Integration by parts in this time sufficiently often gives an integrable majorant independent of damping and labels. Away from the diagonal smoothness suffices. Thus restriction exists and has positive type.

Write $x_-=x-i0$. With $S=\nabla_k\nabla_{k'}\Re w_j/(8\pi^2)$ near coincidence the differentiated kernel has the decomposition
\[
 F=S+a_4(m)x_-^{-4}+\alpha(m)x_-^{-2}+
     \beta(m)\log(i x_-)+L_0(m,x)+iY(m,x), \tag{1}
\]
where $L_0$ is continuous real even, $Y$ real odd and $O(|x|)$. Cut $S$ off symmetrically away from the diagonal if needed. Only the diagonal of $S,L_0$ is used. To see the pole prescription, along the curve write $(a,z)=x(a_1,z_1)$ with $a_1>|z_1|$ near zero. In each oscillatory integral rescale the positive frequency by $a_1-n\cdot z_1$. The smooth factors multiply the one-sided boundary powers of $x$ and explicit $x$ factors cancel against them by $x/(x-i0)=1$. This fixes contacts as well as ordinary Laurent terms. For the logarithm the two positive slope factors give a smooth real log of their product. Symmetry of the undamped real Laurent expression removes the odd poles in midpoint coordinates. Direct differentiation, using $\sigma=\dot\gamma^2 x^2/2+O(x^4)$ and $k^2=0$, gives
\[
 a_4=\frac{2(k\cdot\dot\gamma)^2}{\pi^2(-\dot\gamma^2)^3},\qquad
 \beta=\frac{[\nabla_k\nabla_{k'}V_j]}{4\pi^2}.
\]
The remaining log coefficient vanishes quadratically. Its imaginary part costs $O(x^2)$, and the smooth imaginary remainder vanishes at zero by antisymmetry. Off zero $Y=\Im F-\pi\beta\,\mathrm{sgn}(x)/2$. Therefore $Y$ involves only the canonical propagator and geometry.

## Exact geometric cost

For real time test $q$ write $h=q(m+x/2)q(m-x/2)$ and $h_0=q(m)^2$, extending by zero. Define
\[
 \begin{split}
 \mathcal Q[q,k]={}&\int\left(\frac{a_4 h_{xxxx}(m,0)}{24}
 +\frac{\alpha h_{xx}(m,0)}2+
 (L_0(m,0)+\zeta I_{kk})h_0\right)dm\\
 &+\int\beta(m)\int_0^\infty
 \frac{h-h_0{\bf1}_{x\le1}}x\,dx\,dm+
 \frac1\pi\iint h\,Y/x\,dx\,dm. \tag{2}
 \end{split}
\]
Then $\int q^2 T^Q_{kk}\,dt\ge-N\mathcal Q[q,k]$. Start with a smooth compact test. Positivity on $q(t)e^{i\omega t}$ allows integration of $F h e^{-i\omega x}$ with weight $e^{-\delta\omega}d\omega/\pi$ on $\omega\ge0$. The kernel on continuous terms is $(\delta-i x)/(\pi(\delta^2+x^2))$. Its real part is a mass-one approximate identity and its imaginary part acting on $iY$ gives the last integral by domination.

The poles are the positive half-line transforms of $v^3/6$ and $-v$ by direct Laplace integration. At fixed $\nu=\omega+v$ integrating first in $v$ gives $\nu^4/24$ and $-\nu^2/2$ in the limit. The transformed test decays faster than any power by integration by parts. Even Fourier inversion (use the same approximate identity on derivatives of the test) gives the displayed pole terms. The real log kernel is
\[
 \frac{\delta\log|x|}{\pi(\delta^2+x^2)}+\frac{|x|}{2(\delta^2+x^2)} .
\]
On the unit cutoff the first integral is $\log\delta+o(1)$ by scaling and inversion of the new variable, the second is $\frac12\log(1+\delta^2)-\log\delta$. Subtracting that cutoff times $h_0$ permits ordinary dominated convergence by the quadratic zero. The remaining diagonal is exactly $\int q^2 T^{\rm ren}_{kk}$. Summing and shifting proves the claim. Compactly supported $C^4$ tests follow by mollification in $C^4$ with the same quadratic subtraction. Derivatives of $h$ in (2) are taken **at fixed midpoint**.

### Quintic comparison

With $t=u$, $p=(1-u^2)_+^5/\|(1-u^2)_+^5\|_2$, $k=X_s$, use bounds $a_4\le A_4$, $|\alpha|\le A$, $|\beta|\le B$, $L_0(m,0)+\zeta I_{kk}\le L$, $|Y|\le D|x|$. Each can vary with $s$. On the overlap the unnormalized product is
$[(1-m^2)^2-(1+m^2)x^2/2+x^4/16]^5$.
Thus $h_{xxxx}(m,0)\ge0$, $h_{xx}(m,0)\le0$, and their integrals are $\|p''\|_2^2=95$ and $-\|p'\|_2^2=-35/6$ by differentiating the autocorrelation and integrating by parts. Also $\|p\|_1^2=4199/4158$, using $\int_{-1}^1u^{2j}du=2/(2j+1)$.

For the log finite part, $h/h_0\le(1-x^2/4)^{10}$ for $0\le x\le2$ where $h_0>0$. Factor the bracket into $1-x^2/(4(1\pm m)^2)$ after division by the central value and apply the arithmetic mean inequality on the overlap. The resulting finite part divided by $h_0$ is bounded above by $\log2-\frac12\sum_{j=1}^{10}1/j<0$ by integrating the geometric sum. To compute its absolute integral put $C(x)=\int_{-1}^{1-x}p(u)p(u+x)\,du$ for $0\le x\le2$. Thus the answer is $-\log2-\sum_{j\ge1}2^j[x^j]C/j$. Expanding both polynomials and integrating monomials gives the following cost, independently replayed in [cert](cert/README.md):
\[
 Q_b=\frac{95A_4}{24}+\frac{35A}{12}
 +\left(\frac{11913079}{7759752}-\log2\right)B+
 L+\frac{4199D}{4158\pi}.
\]
This is an upper bound for (2). The absolute slope bound loses information. We next use (2) itself on a different foliation of the same bundle of rays.

