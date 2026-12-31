# Can smooth states oscillate this fast with backreaction?

There are two distinct tests. The first asks only for rapid variation of a coupled stress with bounded curvature. The second asks for the negative optical integral at the specified spherical cut. The answers differ even within the minimally coupled theory.

## Exact high-frequency solution of the minimal equations on a slab

Set $H_f=1$ as reference unit, $\epsilon=Ng$, and let $L>0$ be arbitrarily small, for example $L=\epsilon^{1/4}$. On $|u|<1$ take
\[
 ds^2=-2\,du\,dv+a(u)^2(dx^2+dy^2),\qquad
 a''=-\cos^2(u/L)\,a,\qquad a(0)=1,\quad a'(0)=0 .
\]
Twice integrating gives the convergent iteration for $a$, with successive differences bounded by $|u|^{2j}/(2j)!$ by induction. By evenness and concavity up to any first zero, $1-u^2/2\le a\le1$ and $|a'|\le|u|$ on the slab. The only extra Christoffels are $\Gamma^i_{uj}=a'\delta^i_j/a$ and $\Gamma^v_{ij}=aa'\delta_{ij}$ for $i,j=x,y$, and their lower-index symmetries. The independent nonzero curvature entries are $R_{uiuj}=-aa''\delta_{ij}$. Thus $\mathrm{Ric}_{uu}=-2a''/a=2\cos^2(u/L)$ is the only Ricci component and the scalar curvature vanishes. All curvature components in the frame with transverse axes divided by $a$ and longitudinal axes $(\partial_u\pm\partial_v)/\sqrt2$ are uniformly bounded. This includes the time axis of unit-speed freely falling observers at fixed transverse position. The $u$ derivatives of curvature have the expected frequency losses.

### State and subtraction

Let $U(u)=\int_0^u a(z)^{-2}dz$. The metric is $a^2\eta$ with $\eta=-2dU\,dv+dx^2+dy^2$. Directly expanding the divergence operator gives $\Box_g(a^{-1}f)=a^{-3}\Box_\eta f$ because $a$ depends on one null coordinate. Start with the Minkowski vacuum restricted to the null slab in these coordinates, multiplying the kernel in each slot by $1/a$. Positivity follows by multiplication of tests and the flat mode integral in [the field definition](foundations/HADAMARD.md). The slab is causally convex by monotonicity of $U$. The retarded and advanced inverses on densities transform with exactly these same factors by the wave operator identity and $d{\rm vol}_g=a^4 d{\rm vol}_\eta$, giving the canonical commutator. For the flat normalization the imaginary part of $1/(8\pi^2\sigma_{\eta,+})$ is $-\mathrm{sgn}(\Delta t)\delta(\sigma_\eta)/(8\pi)$ by the one-dimensional principal-value limit. Twice this is the cone propagator difference derived in [COMMUTATOR.md](COMMUTATOR.md).

In fact this kernel has **zero null stress** before adding the displacement. To see the subtraction exactly, write $a_1,a_2$ for the endpoint scale factors. Then
\[
 \sigma_g=\frac{\Delta u}{\Delta U}\sigma_\eta,\qquad
 U_{\rm Had}=\frac{\Delta u}{a_1a_2\Delta U}.
\]
The ratio extends smoothly where $\Delta u=0$ by the positive average of $a^{-2}$. Geodesics have constant $du/ds$ and constant $a^2 d(x,y)/ds$. Integrating their energy over unit parameter gives $-\Delta u\Delta v+|\Delta(x,y)|^2\Delta u/(2\Delta U)$, proving the first identity. In the endpoint map from initial velocity, the $u$ and $v$ diagonal entries are one and each transverse diagonal entry is $a_2^2\Delta U/\Delta u$ starting at point 2. Ordering the coordinates $u,x,y,v$ makes the derivative triangular. Multiplying its determinant by the volume ratio $a_1^2/a_2^2$ gives the normal volume Jacobian. Its inverse square root is the second expression.

The pulled-back kernel is therefore exactly $U_{\rm Had}/(8\pi^2\sigma_{g,+})$. Away from the vertex this follows by using the common cone equation as transverse coordinate, with the same time orientation. At the vertex both boundary values on a shrinking cutoff of radius $\delta$ times a fixed smooth test are $O(\delta^2)$ by homogeneity of the flat pole in normal coordinates or in conformal coordinates, with bounded rescaled smooth factors. Thus no contact term occurs. Since $U_{\rm Had}$ depends only on the two $u$ coordinates it solves the wave equation in each argument, and transport gives every $v_j=0$. The entire remainder vanishes. The allowed $I_{ab}$ is also zero.

Now shift each field by the smooth solution
\[
 F(u)=\frac{L}{\sqrt{4\pi gN}}\sin(u/L).
\]
Adding $F$ times the identity respects the field equation and commutator and is invertible by the opposite shift. Pullback of a positive state through this star algebra map is positive, and the added two-point term $F\otimes F$ is smooth. Its minimal stress is exactly $dF\otimes dF$ since the gradient is null. The conservation repair vanishes as $v_1=0$. With the classical scalar in the zero vacuum,
\[
 8\pi g T^Q_{uu}=8\pi g N(F')^2=2\cos^2(u/L)=G_{uu}.
\]
All other components on both sides vanish. In particular the curvature remains bounded as $L\downarrow0$, although the stress itself is of gravitational strength and derivatives of curvature are unbounded across the sequence.

This solution shows that an argument from smoothness, the full equation and bounded curvature to a uniform frequency cutoff would need additional hypotheses. The sign is positive, the geometry is plane symmetric and the slab supplies neither a spherical end nor the specified cut. This control tests how fast a coupled stress can vary.

## The negative optical test

For the spherical target the sign and average add a restriction absent above. Write $L$ for a common derivative length in a chart as in [SCALE.md](SCALE.md). If $L\asymp\epsilon^{1/4}$, a regular causal strip of width comparable to $\sqrt L$ suffices for exclusion. The same holds for any $W$ with $W/\epsilon^{1/4}\to\infty$ when the other controls are available on the corresponding smaller strip. Individual high-frequency negative pulses do not evade the averaged estimate. Remaining possibilities include extra fine structure $L=O(\sqrt\epsilon)$, failure of usable transverse room, loss of a bounded frame or degenerating radius, uncontrolled curvature amplitude, or failure of the local state or causal hypotheses. None has been realized here by a spherical negative-energy source satisfying the target data.

