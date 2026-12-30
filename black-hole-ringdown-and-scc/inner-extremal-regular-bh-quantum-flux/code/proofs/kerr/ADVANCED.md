# The open scalar state and its two event amplitudes

Background for the matched Kerr input on a common open slab. Statements about the simple Kerr inner end apply only to the reference Kerr spacetime.

This chapter gives the scalar inputs to the separate local limit argument, with all signed azimuths. The exterior transfer below uses decay of the **advanced solution** in reversed regular coordinates. This bypasses the need for positive conserved Killing energy in a superradiant channel.

Take $M=1$, $0<a<1$, signature $-+++$, $\Box=\nabla^\mu\nabla_\mu$. Use
\[
 A=r^2+a^2,\quad \Sigma=r^2+a^2\cos^2\theta,\quad
 \Delta=A-2r,\quad d=\sqrt{1-a^2},\quad r_\pm=1\pm d,
 \quad A_\pm=2r_\pm,\quad \Omega_\pm=a/A_\pm,\quad \gamma=d/A_+ .
\]
Fix the same primitive
\[
 \tau=r_*=r+(r_+/d)\log|r-r_+|-(r_-/d)\log|r-r_-|,
 \qquad u=t-\tau,\quad v=t+\tau
\]
on both sides of the event horizon. Write $\psi_+=\phi-\Omega_+ t$ and $y_+=(\theta,\psi_+)$. The event coordinates are $V_+=e^{\gamma v}$ and $U_+=\pm e^{-\gamma u}$, with $+$ in the black hole and $-$ in the right exterior. They extend locally across the event bifurcation sphere with $y_+$ fixed, by the same cancellation as in [INTERIOR §2](INTERIOR.md). The physical open domain consists of the right exterior, its future event horizon and the black-hole interior, $V_+>0$, ending before $r_-$. Write $d\Omega$ for round sphere measure. Use $\widehat h(k)=(2\pi)^{-1/2}\int e^{iks}h(s)\,ds$ in the indicated parameter. The scalar field is real, massless and minimally coupled.

## S1. Domain, state and open Hadamard input

### Geometry of compact sources

For smooth compact $f$ in the domain, write $P_f=G_{\rm adv}f$ for the advanced solution of $\Box P_f=f$. It can be computed using the two-exterior Kruskal block with both inner ends omitted and the source extended by zero. We recall the geometric reasons since the value at the event sphere need not vanish.

The $t=0$ exterior half slices joined at the sphere are spacelike, with $U_++V_+=0$ there. In the exteriors the time $t$ or $-t$ is temporal and open exterior causal segments have bounded speeds on any finite time interval. In fact completing the azimuthal square gives
\[
 |d\tau/dt|\le (1-a^2\Delta/A^2)^{-1/2}
\]
in the exterior and ordinary angular bounds on compact radial subintervals. Thus neither exterior end is reached at finite $t$. In the black hole $\tau$ increases toward the future and near the event root the analogous estimates are
\[
 |dt/d\tau|\le 1+C e^{2\gamma\tau},\qquad
 |dy_+/d\tau|_{S^2}\le C e^{\gamma\tau}.
\]
They follow from the metric squares of [INTERIOR §2](INTERIOR.md) with $\Omega_+$, since $|\Delta|=O(e^{2\gamma\tau})$ here. A past-inextendible segment in the open black hole therefore has bounded $U_+,V_+$ and limits of both coordinates and the angles at the event faces. Indeed the logarithmic derivatives of $U_+,V_+$ are bounded below by $-C e^{2\gamma\tau}$, integrable toward $-\infty$. At a finite interior $\tau$ the speed bounds on compact intervals permit continuation. The reversed statement applies in the white-hole part. Along each event face future causal tangents have nonnegative speed of its defining coordinate, with the sign set at the sphere by time orientation. Normalizing by a local temporal parameter gives a locally Lipschitz bound on the minimum speed by minimizing over a compact velocity ball in a smooth frame. Grönwall prevents crossing the face backwards or reaching it from its positive side in the future. A causal segment in the face follows a generator. These facts give exactly one crossing of the joined slice for each inextendible causal curve, including those passing through the sphere. They also give causal convexity of $V_+>0$. Classical Cauchy existence and uniqueness thus give the claimed smooth extension, with no extension assertion about the state.

The same bounds for the past of a compact interior source give compact $t$ support on each finite interior slice and
\[
 v\le C,\qquad u\ge -C
\]
uniformly at the interior event end. In the right exterior the support satisfies $t+\tau\le C'$ everywhere. Indeed $t+Q(\tau)$ with $Q'=\sqrt{1-a^2\Delta/A^2}$ is nondecreasing on future exterior curves, and $Q(\tau)-\tau$ has finite limits at both ends. Such curves reaching the source must cross the right event edge at bounded $v$. The exterior bound holds also for sources supported partly or wholly in the exterior. For compact sets meeting $U_+=0$ in $V_+>0$, the initial upper bounds on $V_+$ and on the interior $U_+$ are uniform and $v$ remains bounded above. On the exterior part $-u$ is bounded above near that edge. These observations allow compact source sets straddling the right event edge in the distributional argument below.

### Reversed-time estimates

We use [Hintz, Thm. 4.5, (4.2) and (4.8)](https://arxiv.org/pdf/2004.01664#page=38), for smooth compact forcing in the horizon-penetrating problem on $r\ge 1$. The theorem applies to each fixed subextreme spin here. The following reduction is needed because a half-slice with nonzero bifurcation value is involved.

Reverse $(t,\phi)$ to $(-t,-\phi)$ in the exterior. Use $s=-t+g(r)$ with $g=\tau+$ a smooth correction near $r_+$ from (4.2), and constant for large $r$. Cut its derivative off smoothly before infinity, preserving spacelike slices by convexity of the condition $|dg/d\tau|<\sqrt{1-a^2\Delta\sin^2\theta/A^2}$. The strip $S<s<S+1$ meets the past event horizon at $U_+<0$ and has bounded radial support for $P_f$ by $t+\tau\le C'$. Choose $S$ sufficiently large that the exterior source vanishes for $s\ge S$. For sources meeting the right future horizon this is possible since $v$ stays in a compact interval near that crossing and $s=-v+2\tau+O(1)$ tends to $-\infty$ there. Let $\chi$ rise from zero to one on the strip. The exterior field $\chi(s)P_f$ satisfies the reversed wave equation with forcing $[\Box,\chi]P_f$. Extend this forcing smoothly a short distance across the past event horizon using the classical extension with a radial cutoff there. Its support is compact in the regular coordinates of (4.2), including their time $s_*$, which can be translated to place the support at positive times. The forward solution in reversed time equals $\chi P_f$ on the exterior. Indeed the horizon is outflow in the reversed problem, and sufficiently early reversed Boyer–Lindquist slices have zero data for both fields. For the cutoff field this follows since $g$ is bounded above. For the forced field the exterior source has a lower bound on $-t$ and no support behind the horizon can enter the exterior. Uniqueness in the exterior gives the equality.

The two consequences we use are as follows.

* Near $r_+$, $s_*=-u+f_1(r)$ and $\phi_*=-\psi_+-\Omega_+ u+f_2(r)$, with smooth $f_1,f_2$ up to the root. The singular part of $\int a\,dr/\Delta$ is $\Omega_+\tau$. For $u$ sufficiently negative, the field and all fixed regular derivatives are $O(\langle u\rangle^{-3})$ uniformly down to the horizon, by the compact-radius estimate. Thus the affine horizon trace $H_f=\sqrt{A_+}P_f|_{V_+=0}$ obeys
\[
 |\partial_{U_+}^jH_f|\le C_j |U_+|^{-j}(\log |U_+|)^{-3}
 \quad(U_+\ll-1,\ 0\le j\le2).
\]
It vanishes for sufficiently positive $U_+$ and is smooth on finite intervals, including at the sphere. The same holds with any fixed angular derivatives.
* For large $r$, $s_*=-v+C_*+O(1/r)$, with radial derivative of the correction $O(r^{-2})$, and $\phi_*=-\phi+$ constant. At fixed $v$ the cutoff is one as $r\to\infty$, uniformly for $v\le C'$. By (4.8), when $s_*\gg1$,
\[
 |P_f|+|r\partial_r P_f|+|\partial_{s_*}P_f|+|\nabla_{S^2}P_f|
 \le C\langle s_*\rangle^{-2}/(r+s_*),
\]
where the radial derivative holds the regular coordinates fixed. This gives integrable tails for $\sqrt A P_f$ and its time derivative in $v$. The radiation limit $I_f(v,\theta,\phi)=\lim_{r\to\infty}rP_f(v-\tau,r,\theta,\phi)$ and its first time derivative exist locally uniformly. One can translate $s_*$ to ensure $s_*>1$ on the entire large-$r$ support $v\le C'$ while keeping the compact forcing at positive times. The global estimate and radiation assertion in Thm. 4.5 then apply throughout it. On compact $s_*$ intervals the uniform derivative bounds for the rescaled field imply local uniformity of the radiation limit, also for the first derivative using one more derivative and uniqueness of the distributional derivative. This justifies the vanishing $O(1/r)$ shift at infinity. In particular $I_f,\partial_v I_f\in L^2$.

For a fixed compact source set all strip and support choices are uniform. The weighted bounds are continuous in finitely many test seminorms. For example apply uniform boundedness on the Fréchet space of tests on that compact to weighted point evaluations and derivatives of the solution, continuous individually by the finite-time Cauchy problem and pointwise bounded as a family by the decay theorem. Limits satisfy the same bounds. This argument also applies with the forcing on the compact strip as input.

### Characteristic prescription and commutator

Define the ordered Unruh covariance on complexified tests by the Hermitian pairing
\[
 G^+(\bar f,g)=2\sum_{h=H,I}
    \int_{\mathbb R\times S^2} k_+\,
       \overline{\widehat h_f(k,y)}\,\widehat h_g(k,y)\,dk\,d\Omega,
 \qquad k_+=\max(k,0).
\]
The horizon variable is $U_+$ at fixed $y_+$, the infinity variable is $v$ at fixed limiting BL angles, and the horizon norm is homogeneous as detailed in S2. Both advanced traces change by a common sign if defined with the causal solution. This is the scalar characteristic prescription of [Häfner–Klein, Def. 9.7](https://arxiv.org/pdf/2602.09796#page=61), in the normalization of a single self-adjoint field. Positivity, stationarity and axial invariance follow from the formula, since the isometries act by positive affine dilations and common rotations or by translations. Compact sources of the form $\Box f$ have vanishing past traces, so this is a bisolution. S2 and the preceding estimates give distributional continuity. For real $f$, the symmetric form is
\[
 G^s(f,f)=\sum_{h=H,I}\int |k|\,|\widehat h_f|^2\,dk\,d\Omega.      \tag{S1}
\]

The normalization is checked by Green's formula. For real $f,g$ the current $P_f\nabla P_g-P_g\nabla P_f$ has integrated divergence $\int f(G_{\rm ret}-G_{\rm adv})g\,d{\rm vol}$ by adjointness. The outward covector at $V_+=0$ gives $-\sqrt{|g|}g^{V_+U_+}=A_+\sin\theta$ there, with no angular flux because $y_+$ is fixed along generators. At $r=R$ the flux is $\Delta(P_f\partial_rP_g-P_g\partial_r P_f)\,dt\,d\Omega$ in BL coordinates. Its limit in $v$ is $I_f\partial_v I_g-I_g\partial_v I_f$ with measure $dv\,d\Omega$, by $\partial_r v=A/\Delta$ and the regular derivative bounds above. In particular the $r$ derivative at fixed regular coordinates is lower order, and the integrand is bounded by $C\langle v\rangle^{-4}$ in the far past. At fixed $R$ first send a past cap on the reversed-time sections to infinity, using the compact-radius decay. The remaining support on the interior side is bounded in affine coordinates, with no term at the sphere. Integration by parts on the complete lines gives the total flux $2\sum_h\int h_f\partial h_g$. This equals $(G^+(f,g)-G^+(g,f))/i$ since the difference of the multipliers is $2k$ and $i\partial$ has multiplier $k$. Thus the real commutator holds on interior tests independently of any charged-field normalization.

### The open-domain wavefront input

Here are the hypotheses and details behind using the scalar construction for all three spins. We use standard propagation of singularities for real principal type operators, the null canonical relation of the scalar causal propagator and the wavefront restriction theorem. See [Khavkine–Moretti, Thm. 9 and Prop. 15](https://arxiv.org/pdf/1412.5945#page=49) for the corresponding Hadamard characterization and propagator results. The following argument needs the spectrum condition on the **interior**. It uses no horizon limit of a state.

Test the positive form on a compactly cut off oscillation $e^{-i\lambda X\cdot\xi}$ in a local chart $X$. With the transform above the wrong orientation has $\xi$ negative on future timelike vectors. It suffices to obtain rapid decay of the diagonal pairing in a neighborhood of each such null direction. Non-null directions are excluded by the wave equation. A diagonal null direction can be propagated in both slots along the ray while in $V_+>0$ by the bisolution property. The compact-source estimates above include neighborhoods across the right future event edge. Follow the underlying ray to the past from the interior.

1. If it hits $V_+=0$ at finite affine parameter, it is transverse, since a tangent null geodesic would be a generator. This includes a hit at the bifurcation sphere. On compact pieces use the causal propagator of the larger block, which gives minus the advanced solution on this past trace. Its null relation restricts to the horizon because a conormal null ray on that face stays there and cannot reach an interior source. For nearby source directions the transported generator frequency at the hit is strictly negative, bounded away from zero relative to $\lambda$ by transversality. Away from the hit the compactly localized trace has rapid decay with every derivative for these oscillatory tests. More explicitly, on the compact wavefront directions of the restricted kernel the source projection never vanishes, so the output frequencies are bounded by a fixed multiple of the source frequency. After shrinking the source neighborhood and cone, the joint directions with the prescribed input and nonnegative output generator frequency are disjoint from the relation. The localized Fourier transform there is $O_N((1+\lambda+|k|+|\eta|)^{-N})$ for angular frequency $\eta$. Integration against the positive multiplier gives rapid decay. To cover the noncompact ends choose the reversed strip so late that the ray has already left the physical quadrant. Its possible exterior segment before the hit has $s$ bounded above. The compact part of the strip containing the forcing, and a sufficiently thin continuation on the far side of the horizon, miss the lifted ray. This follows by closedness of the propagator relation on compact pairs. The forward ray stays inside the black hole. Thus the strip forcing is rapidly small in every fixed seminorm, using again the causal propagator there. The continuity just established makes the entire infinity trace and the far negative horizon tail rapidly small in the norms of S2. A cutoff separating this tail has only a compact transition. More explicitly, on the far negative bank the strip solution has a bound $C_N(1+\lambda)^{-N}$ multiplying each weighted estimate of S1, by continuity on the fixed forcing support. The cutoff trace therefore has the same rapid bound in the homogeneous norm by the truncation estimate of S2. At infinity the reversed-time cutoff is one throughout the support for sufficiently large radius, giving the rapid bound in $H^1_v$. This uses continuity in fixed seminorms, without any uniform decay assumption on families of rays.
2. Otherwise the ray passes to the right exterior through $U_+=0$ without a finite past hit on $V_+=0$. The event-end bounds above and smooth continuation of null geodesics at finite regular points exhaust the possibilities. For the future-directed momentum of the ray put $E_g=-p_t$, $L_g=p_\phi$. At the transverse right future horizon crossing, $E_g-\Omega_+ L_g>0$. Also $E_g>0$ in this second case. Indeed $P=A E_g-aL_g>0$ in the exterior since $A\partial_t+a\partial_\phi$ is future timelike. The separated null equation is
\[
 (\Sigma\dot r)^2=P^2-\Delta C_g,\qquad
 C_g=p_\theta^2+(L_g/\sin\theta-aE_g\sin\theta)^2\ge0 .
\]
The constancy of $C_g$ follows from the separated Hamiltonian multiplied by $\Sigma$ on its zero surface. If $E_g\le0$, then $C_g>0$ and the radial polynomial decreases strictly while $P>0$, by $4rE_gP-\Delta_r C_g<0$. It turns negative by $P=0$ for $E_g<0$, or at large $r$ for $E_g=0$. A simple turning point followed to the past by a transverse outgoing branch therefore gives a finite past horizon hit, a contradiction. At that end the divergent time and azimuth terms cancel in the outgoing horizon coordinates by $P(r_+)>0$.

   Move to an exterior point on the ray. A compact exterior test has horizon trace supported away from $U_+=0$ on the negative bank, by causal support. The ordered multipliers there and at infinity are $2\nu/(1-e^{-2\pi\nu/\gamma})$ by S2 and $2\max(\nu,0)$ respectively. Their translation generators on sources are $\partial_t+\Omega_+\partial_\phi$ and $\partial_t$ in BL coordinates. The wrong direction has negative phase coefficient $\xi_z<-c<0$ in a flow coordinate $z$ for each generator by the two strict energies. The trace maps intertwine translations by isometry and uniqueness and are continuous into $H^1$ in the corresponding line coordinate with values in angular $L^2$. For the trace $h_\lambda$ of the cut off oscillation this implies
\[
 \|(1+|\nu|)(\nu-\lambda\xi_z)^j\widehat h_\lambda\|_2
       \le C_j(1+\lambda)^m .
\]
Indeed $(i\partial_z-\lambda\xi_z)^j$ hits only the cutoff after removing the oscillation, and the fixed continuity order $m$ is independent of $j$. For $\nu\ge-c\lambda/2$ this gives every inverse power by increasing $j$. To its left the ordered multiplier vanishes or is exponentially small. Separate smooth flow boxes may be used for the two positive kernels by coordinate invariance of the wavefront criterion, also at a pole. This excludes the diagonal direction even if the ray is past trapped in the exterior.

Finally Cauchy–Schwarz for the positive form excludes any pair with one nonzero wrong slot. Its rapid bound absorbs the polynomial of the second slot in a cone where the first is comparable to the total frequency. A one-zero pair is impossible by applying the opposite ordering and the commutator, whose causal kernel has no one-zero pairs. The remaining oriented inclusion with the scalar commutator implies the local Hadamard property by comparison with a Hadamard state, since the symmetric difference has both opposite inclusions. These are precisely the inputs used in [INTERIOR](INTERIOR.md). The open-state proof is a written scalar argument relying on the cited analytic results. We do not infer horizon regularity from [Häfner–Klein Thm. 10.1](https://arxiv.org/pdf/2602.09796#page=64).

## S2. Both affine banks and zero frequency

Write $H=H_f$ for the event trace only, $h_\pm(u,y_+)=H(\pm e^{-\gamma u},y_+)$, and
\[
 p_\pm(k)=\widehat{\partial_u h_\pm}(k)/(-ik)\quad(k\ne 0).
\]
The symmetric horizon contribution in (S1) equals
\[
 \int_{\mathbb R\times S^2} k\left[
    \coth(\pi k/\gamma)(|p_-|^2+|p_+|^2)
   -2\operatorname{csch}(\pi k/\gamma)\Re(\overline{p_-}p_+)\right]dk\,d\Omega .
                                                                    \tag{S2}
\]
It is a positive quadratic form, including $k<0$. There is no extra atom at $k=0$.

For justification, first for compact smooth $H$ suppress the angles and use Plancherel with $\int(1-\cos kz)z^{-2}dz=\pi|k|$ to write
\[
 \int |k||\widehat H|^2 dk=\frac1{2\pi}\iint
      \frac{|H(U)-H(W)|^2}{(U-W)^2}\,dU\,dW.
\]
Truncate the horizon trace by smooth cutoffs of $U/L$, equal to one up to $L$ and zero beyond $2L$ in modulus. S1's bounds through order two hold uniformly for these truncations. The singular integral $\pi^{-1}{\rm pv}\int (H_L(U)-H_L(W))/(U-W)^2\,dW$ is bounded by $C/(1+|U|)$. For large $|U|$ subtract the odd linear term on $|W-U|<|U|/2$ and use the second derivative there, and use boundedness on the complement. On compact sets use a fixed local radius. Applying this bound to differences and pairing with the differences gives a norm tending to zero by the integrable logarithmic tail. Thus the cutoffs are Cauchy in the homogeneous norm. The difference quotients converge pointwise, identifying their $L^2$ limit. On each frequency annulus the weighted transforms are determined by the transforms of the derivatives. This identifies the full weighted $L^2$ limit, and also the ordered positive-frequency form, without an unweighted affine $L^2$ assumption.

Changing variables on the four quadrants, with $z=u-u'$, gives same-bank weights $\gamma^2\operatorname{csch}^2(\gamma z/2)/(8\pi)$ on each squared difference, and the two cross quadrants together have weight $\gamma^2\operatorname{sech}^2(\gamma z/2)/(4\pi)$ on $|h_-(u)-h_+(u-z)|^2$. For fixed $z$ each difference belongs to $L^2(du)$. Both banks decay as $u\to-\infty$ and approach the same $H(0)$ with exponentially small errors as $u\to+\infty$. Their difference has transform $p_i-e^{ikz}p_j$ almost everywhere, by differentiation. Use Plancherel and Tonelli on the **squared differences** before expanding at each $k\ne0$. The needed integrals are
\[
 \frac{\gamma^2}{4\pi}\int (1-\cos kz)\operatorname{csch}^2(\gamma z/2)dz
     =k\coth(\pi k/\gamma)-\gamma/\pi ,
 \qquad
 \frac{\gamma^2}{4\pi}\int e^{ikz}\operatorname{sech}^2(\gamma z/2)dz
     = k\operatorname{csch}(\pi k/\gamma).
\]
The first follows by expanding $4\sum_{n\ge1}n e^{-n\gamma|z|}$ and using the partial fractions of $\coth$. The second follows by substituting $e^{\gamma z}$ into the beta integral and applying reflection. At zero its value is $\gamma/\pi$, supplying the diagonal constant in (S2). In the case supported away from zero on the negative bank, $dU_+/du>0$ and the remaining signed multiplier $i\partial_{U_+}$ in the ordered form transforms with the measure to $i\partial_u$. Adding its $k$ to $k\coth(\pi k/\gamma)$ gives $2k/(1-e^{-2\pi k/\gamma})$, as used in S1.

## S3. Interior jumps with signed azimuth

From now on $f$ is compactly supported **strictly in the black-hole interior**. For a BL frequency $\omega$ and signed integer $m$ let
\[
 q=\omega-m\Omega_+,\qquad
 Y_{\ell m}=S_{\ell m}(\theta;a\omega)e^{im\phi}/\sqrt{2\pi},\qquad
 [-\Delta_{S^2}+a^2\omega^2\sin^2\theta]Y_{\ell m}=E Y_{\ell m},
 \qquad \|Y_{\ell m}\|_2=1 .
\]
Take $S$ real, the same for $(\omega,m)$ and $(-\omega,-m)$. Use the [angular resolution](DERIVATION.md). At an event edge resolve the angular coefficients of traces at frequency $k=q$ using $Y_{\ell m}$ evaluated at $y_+$, with parameter $a\omega=a(k+m\Omega_+)$. For fixed $k$ this is a complete orthonormal basis obtained separately in each $m$ sector. This change has unit frequency Jacobian and preserves the full matrix in S2. At infinity use $\omega$ itself and the BL angles.

Let $f_e,g_e=\bar f_e$ be the two interior **radial** waves, normalized by $\sqrt A f_e\sim e^{-iq\tau}$, $\sqrt A g_e\sim e^{iq\tau}$ at the event root. For $j=f_e,g_e$ put
\[
 J_j=\int_{r_-}^{r_+}\int_{S^2}
       \overline{j(r)Y_{\ell m}}\,\widehat{\Sigma f}(\omega,r,\theta,\phi)\,
                                 d\Omega\,dr .
\]
Denote the amplitudes of $\sqrt{A_+}P_f$ on the right future edge $U_+=0$ and left edge $V_+=0$, $U_+>0$, by $a_R,a_L$. These amplitudes mean the angular coefficients of the transformed derivatives in $v,u$ respectively, divided by $-iq$. For $q\ne0$ they are
\[
                    a_R=-J_{f_e}/(2iq),\qquad a_L=J_{g_e}/(2iq).     \tag{S3}
\]

Indeed at each finite radius the separated BL coefficient
$R=\langle Y_{\ell m},\widehat{P_f}(\omega,r,\cdot)\rangle$
exists by compact interior support. It satisfies
\[
 (\Delta R_r)_r+
 \left[\frac{(\omega A-am)^2}{\Delta}-(E-2am\omega)\right]R
       =\langle Y_{\ell m},\widehat{\Sigma f}\rangle .
\]
It vanishes near $r_-$ by advanced support and is $c_R f_e+c_L g_e$ near $r_+$. At fixed $y_+$ and fixed opposite null variable the derivatives are $\partial_v=\gamma V_+\partial_{V_+}$, $\partial_u=-\gamma U_+\partial_{U_+}$. Smoothness on compact affine patches and the bounds of S1 give $Ce^{\gamma v}1_{v\le C}$ and $Ce^{-\gamma u}1_{u\ge-C}$ as integrable majorants. Thus the transforms of these derivatives on approaching slices tend to those of the traces. With $t=v-\tau$ or $t=u+\tau$ and $\phi=\psi_++\Omega_+t$ the corresponding radial expressions on $P_f$ are
\[
 e^{iq\tau}(-iq+\partial_\tau)R/2,\qquad
 e^{-iq\tau}(-iq-\partial_\tau)R/2 .
\]
The Frobenius errors after stripping each phase are $O(|r-r_+|)$ also for the first $\tau$ derivative. Hence the respective limits are $-iq c_R/\sqrt{A_+}$ and $-iq c_L/\sqrt{A_+}$. This identifies $c_R=a_R,c_L=a_L$.

The bracket $[j,R]=\Delta(jR_r-Rj_r)$ satisfies $[f_e,g_e]=2iq$ because $\Delta\partial_r=A\partial_\tau$. Integrating the inhomogeneous equation from lower to upper radius gives $[g_e,R]_{r_+}=J_{f_e}$ and $[f_e,R]_{r_+}=J_{g_e}$. The left sides are $-2iq c_R$ and $2iq c_L$, proving S3. Conjugation of the radial wave here preserves the same angular and time label.

## S4. Exterior flux matrix

On the right exterior use the variable $\sqrt A R$. Write $h\sim e^{-iq\tau}$ at the event root and $o\sim e^{i\omega\tau}$ at infinity, each with unit leading coefficient. Use
\[
 \bar h+\rho h=T_{\rm up}o,\qquad
 \bar o+R_{\rm in}o=T_{\rm in}h,
 \qquad
 \mathcal S=\begin{pmatrix}\rho&T_{\rm in}\\ T_{\rm up}&R_{\rm in}\end{pmatrix}.
\]
Existence and the nonzero scattering division off $\omega q=0$ are the real-frequency statements of [§§1–2](DERIVATION.md). In particular $o=e^{i\omega\tau}+o(1)$ as $\tau\to+\infty$ by its sine-kernel equation. The current $\Im(\overline R\Delta R_r)$ for every linear combination, and the bilinear Wronskian between the two displayed solutions, give
\[
 \mathcal S^*D\mathcal S=D,\qquad D=\operatorname{diag}(q,\omega),
 \qquad q T_{\rm in}=\omega T_{\rm up},\qquad
 q(1-|\rho|^2)=\omega |T_{\rm up}|^2 .                              \tag{S4}
\]
The matrix $D$ is indefinite if $q\omega<0$. This is why the inverse carries a factor $q/\omega$ in the transmitted row.

## S5. Transfer of the actual advanced data

Suppress the labels on the angular coefficients $p_-,p_+$ of S2 and $\widehat I$ of S1. For $\omega q\ne0$,
\[
 (p_-,p_+,\widehat I)
      =(\bar\rho\,a_R,\ a_L,\ \overline{T_{\rm up}}\,a_R).              \tag{S5}
\]
The negative-bank coefficient uses the same $u,\psi_+$ origins as the positive bank. These phases are part of the formula.

At each fixed exterior radius the BL transform of $P_f$ and its needed derivatives exists as an ordinary integral by the compact-radius decay in S1 toward the past and its vanishing toward the future. The estimates are uniform on compact radial subintervals, so this gives the homogeneous radial equation. Near the event end write $\sqrt A R=c_- h+c_+\bar h$. To identify the coefficients it is necessary to control a tail outside any fixed affine neighborhood of the sphere. Split at $u=-R_0$ with $R_0$ large and fixed.

* On $u\ge-R_0$ the two affine coordinates stay bounded on the support by $v\le C'$. The $v$ derivative at fixed $u,y_+$ has the integrable envelope $Ce^{\gamma v}1_{v\le C'}$. At fixed $v$ the condition $u=v-2\tau\ge-R_0$ holds eventually as $\tau\to-\infty$. For the $u$ derivative at fixed $v,y_+$ the envelope on this part is $Ce^{-\gamma u}$.
* On $u<-R_0$ use the regular reversed chart of S1. At fixed $v,y_+$ the $u$ derivative has bounded coefficients there, giving $C\langle u\rangle^{-3}$. At fixed $u,y_+$ the $v$ derivative differentiates $s_*=-u+f_1(r)$ and $\phi_*=-\psi_+-\Omega_+u+f_2(r)$ only through $dr/dv=\Delta/(2A)=O(e^{2\gamma\tau})$. Thus its magnitude is bounded by $C e^{2\gamma\tau}\langle u\rangle^{-3}$. When integrating along a fixed $\tau$ slice, $dv=du$, so the latter part of the $v$ transform tends to zero in absolute value.

The same radial expressions as in S3 now identify $c_-=a_R$ and $c_+=p_-$. The first equality uses smooth classical transmission across $U_+=0$ at fixed $v,y_+$. The second is the trace at $V_+=0$ from the exterior with $U_+<0$. Continuity through the sphere was never replaced by a zero boundary value. The positive bank already gives $p_+=a_L$.

At infinity write $\sqrt A R=c_I\bar o+c_O o$. The transform at $v=t+\tau$ satisfies
\[
 e^{i\omega\tau}\sqrt A R
       = c_I+c_O e^{2i\omega\tau}+o(1)
       \longrightarrow \widehat I .
\]
The limiting assertion follows by dominated convergence in $v$ using S1, including the fixed angular projection. For $\omega\ne0$ the oscillatory function has no limit unless $c_O=0$, so $c_I=\widehat I$. It follows that
\[
 (p_-,\widehat I)^{\mathsf T}
    =D^{-1}\mathcal S^*D(a_R,0)^{\mathsf T}
    =(\bar\rho\,a_R,(q/\omega)\overline{T_{\rm in}}\,a_R)^{\mathsf T},
\]
which gives S5 by the transmission relation. In particular S2–S5 yield the column
\[
 \frac{1}{2iq}
   (-\bar\rho J_{f_e},\ J_{g_e},\ -\overline{T_{\rm up}}J_{f_e})^{\mathsf T}.
\]
The negative sign in the cross term of S2 combines with the opposite jump signs to give a **positive** interference coefficient multiplying $\Re(\rho\,\overline{J_{f_e}}J_{g_e})$ after factoring out $\operatorname{csch}(\pi q/\gamma)/q$. In the infinity term the identity $\omega |T_{\rm up}|^2=q(1-|\rho|^2)$ applies for $\omega>0$ even when $q<0$. Folding to $\omega>0$ pairs $(\omega,m)$ with $(-\omega,-m)$. All equalities are for the complete positive quadratic forms. S2 rules out a missing horizon atom, the infinity data are in $L^2$, and the countably many threshold frequencies can be omitted almost everywhere. These facts do not justify integrating the separate singular terms in an expanded form through the thresholds.
