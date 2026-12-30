# Quantum test on the branch reached at large advanced time

The projected calculation uses the full state restriction in [the local argument](../sphere/LOCAL.md). The all-degree result needs that separate argument.

Set \(\hbar=1\). Take a real massless minimally coupled scalar and \(N=1\). There are three different observables below. The conformal answer is exact for a 2D theory. The projected answer retains the **actual four-dimensional radial potential** and projects before squaring. The last question concerns the local four-dimensional renormalized square, with angular coincidence after subtraction. Interchanging these operations needs a proof.

## Coordinates and exact conformal comparison

Write \(s_*=r_*,\ ds_*/dr=1/f,\ u=t-s_*,\ v=t+s_*\), so \(ds_2^2=-f\,du\,dv\). At fixed \(u=u_0\) take \(V=r-a=x\), a signed affine distance. To define a double-null coordinate near that ray use \(V(v)=r(u_0,v)-a\). Then \(V'=f/2\) there, and \(ds_2^2=-2[f(r(u,v))/f(r(u_0,v))]du\,dV\). The ratio extends smoothly with limit one for a degenerate horizon by the smooth finite-\(u\) flow \(r_u=-f/2\). Thus
\[
 T_{VV}=4T_{vv}|_u/f^2,\qquad
 T_{vv}|_u\to C\ne0 \Longrightarrow T_{VV}\sim 4C c^{-2}V^{-2p}. \tag{7}
\]
For \(p=1\) this gives \(C/(\kappa_-^2 V^2)\). The definition \(V=-e^{-\kappa_- v}\) collapses at zero surface gravity. Subleading tortoise logarithms are automatically included by the exact choice of \(V\). A coordinate that retains only the leading power need not be regular to the order needed for a Schwarzian derivative.

For a 2D conformal scalar of central charge one, conservation and the trace anomaly give \(T_{vv}=(\rho_{vv}-\rho_v^2)/(12\pi)+t_v\), \(\rho=\frac12\log|f|\), in this chart. The outer Unruh and static Boulware choices both have \(t_v=0\). The Unruh choice has \(t_u=\kappa_+^2/(48\pi)\), while the Boulware choice has \(t_u=0\). The latter is already singular at a simple event horizon. This comparison uses the stationary state and no angular potential. With \(f=c V^p(1+d V+O(V^2))\),
\[
 T_{VV}^{(2)}=\frac{2ff''-f'^2}{48\pi f^2}+\frac{4t_v}{f^2}
 =\frac{p(p-2)}{48\pi V^2}+\frac{pd}{24\pi V}+O(1)+\frac{4t_v}{f^2}. \tag{8}
\]
Indeed \(2ff''/f^2-f'^2/f^2=2(\log|f|)''+[(\log|f|)']^2\). A double zero cancels the inverse square but generally leaves a simple pole. For \(p=2,d=0,t_v=0\) this component is bounded. A cubic zero leaves \(1/(16\pi V^2)\), a quartic \(1/(6\pi V^2)\). On IE4 and IE8 the next coefficients are \(-3/(8\pi)\) and \(-17/(48\pi)\). On the opposite branch at fixed \(v\), the Unruh \(t_u\) contributes \(\kappa_+^2/(12\pi c^2 V_{\rm left}^{2p})\) with \(V_{\rm left}=r-a\) on that ray. No factor of \(1/(4\pi r^2)\) has been absorbed into (8). Dividing a conformal tensor by area does not restore 4D scattering. Compare [McMaken](https://arxiv.org/pdf/2303.03562) and the [2026 compact-region calculation](https://arxiv.org/pdf/2607.03916).

## A spherical projection with scattering

Here is a separate calculation, with no imported numerical flux or angular subtraction constant. In the rest of the derivation write \(s=s_*\), \(a=1,\ b=r_+=4,\ \beta=4,8\) for the [IE metrics](CLASSICAL.md). Then
\[
 c=-3/(8+\beta),\qquad \kappa_+=27/[32(32+\beta)] .
\]
Let \(\chi=r\int Y_{00}^*\Phi\,d\Omega\) be the canonical spherical mode and \(D_v=\partial_v-f/(2r)\). Thus \(D_v\chi/r\) is the corresponding coefficient of \(\partial_v\Phi|_u\). Reconstructing the square of this mode at a point gives the factor \(1/(4\pi r^2)\). This is an angularly nonlocal observable of the four-dimensional field.

### Mode and state hypotheses

On the interior \(s\) increases from \(-\infty\) to \(+\infty\), and is timelike. Use the stationary Unruh **mode prescription** on the two outer characteristics. Incoming modes from infinity are empty. The outer horizon pair is a two-mode squeezed vacuum with occupation \(n=(e^{2\pi\omega/\kappa_+}-1)^{-1}\), cross correlation of modulus \(\sqrt{n(n+1)}\), and no other couplings. Include any convention-dependent phase in \(\rho\). The exterior transfer coefficients obey \(|\rho|^2+|\tau|^2=1\) by the real-potential Wronskian and reciprocity. Also test a Boulware-like interior prescription empty in both Killing-frequency streams (\(n=0\)). It need not extend through the event horizon. These are assumptions on two-point data. For the empty interior the monopole calculation specifies the derivative covariance. An unsubtracted field covariance would have an infrared logarithm, since the finite-radius zero-frequency solution \(r/b\) is nonzero and the vacuum measure contains \(d\omega/\omega\). Its constant physical field part drops out of the differentiated observable. No ordinary full-field vacuum on the strip is inferred from this control. No result here establishes quantitative convergence from an arbitrary collapse vacuum to this stationary state.

Put \(w=f/r\), and write a dot in this section only for \(d/ds\). The radial equation and an exact first-order factorization are
\[
 \ddot Z+(\omega^2-U)Z=0,\quad U=ff'/r=\dot w+w^2,\quad
 Z=B_s e^{-i\omega s}+A_s e^{i\omega s},\quad
 \dot Z-wZ=-i\omega(B_s e^{-i\omega s}-A_s e^{i\omega s}).
\]
Consequently
\[
 \dot B_s=w e^{2i\omega s}A_s,\qquad \dot A_s=w e^{-2i\omega s}B_s,\qquad
 (B_{-\infty},A_{-\infty})=(1,0). \tag{9}
\]
The interior integral \(\int |w|ds=\log(b/a)=L_0\) is finite even at a multiple zero. Picard iteration gives limits \(B,A\) for every frequency. Conservation of \(|B_s|^2-|A_s|^2=1\) and integration of the rapidity bound give
\[
 |A_s|\le S=\sinh L_0=15/8,\quad |B_s|\le M=\cosh L_0=17/8,\quad |A_s/B_s|\le15/17 .
\]
For example differentiate \(\operatorname{arsinh}|A_s|\) where nonzero and use continuity at zeros.

In \(D_v(e^{-i\omega t} Z)\) only \(-i\omega B_s e^{-i\omega v}\) survives. For the other positive interior mode \(e^{i\omega t}Z\) the derivative gives \(i\omega A_s e^{i\omega v}\). With mode normalization \(1/\sqrt{4\pi\omega}\), the annihilation coefficient at frequency \(v\) is \(B_s(\tau a_{\rm in}+\rho a_R)+\overline{A_s}a_L^\dagger\). The paired covariance therefore gives
\[
 N_s=|\sqrt n\,\rho B_s+\sqrt{n+1}\,\overline{A_s}|^2,\qquad
 C_0=\frac1{8\pi^2a^2}\int_0^\infty \omega N_\infty(\omega)\,d\omega . \tag{10}
\]
A phase does not affect the bounds below. The opposite occupation exceeds this by \(n|\tau|^2\). This checks the sign and normalization against the luminosity law. The following subtraction specifies the observable in (10).

### Finite-radius subtraction and endpoint limit

Split in \(t\) by \(\delta\) at fixed interior \(s\), keeping both \(D_v\) derivatives before restriction. This split is spacelike. The symmetric derivative covariance before the area factor is the Abel boundary value of
\[
 \frac1{4\pi}\int_0^\infty \omega(1+2N_s)\cos(\omega\delta)\,d\omega.
\]
Use the following explicit finite part for the projected Wick square. Subtract the same transform of \(\omega+\mathbf1_{\omega\ge1} w(s)^2/(2\omega)\) including the prefactor, then take coincidence. A fixed positive frequency scale in place of 1 changes the result by \(O(w^2)\). This prescription is for a projection. It is not a four-dimensional renormalization rule.

Here is a uniform majorant. The 1,024 closed radial cells in a uniform partition bound
\[
 \|w\|_\infty<W=1/32,\quad \|\dot w\|_\infty<W_1=1/256,\quad
 \int|\dot w|ds<V_1=1/16,\quad \int|\ddot w|ds<V_2=1/128.
\]
They integrate upper rectangles for \(|w_r|\) and \(|(fw_r)_r|\) in \(r\), so the infinite tortoise interval and both endpoints are covered. Integrate the second equation of (9) by parts. The boundary at the start vanishes. A first bound is \(|A_s|\le K_1/\omega\), \(K_1=[(W+V_1)M+WL_0 S]/2\). Retain the upper endpoint and integrate the term \(\int\dot w B_s e^{-2i\omega s}ds\) by parts once more. The remaining \(\int w^2 A_s ds\) uses the first bound. This yields
\[
 \left|A_s+\frac{w(s) B_s e^{-2i\omega s}}{2i\omega}\right|\le K_2/\omega^2,\quad
 K_2=\frac{(W_1+V_2)M+W_1L_0S}{4}+\frac{WL_0K_1}{2}.
\]
Using \(|B_s|^2=1+|A_s|^2\), it follows that \(|A_s|^2=w^2/(4\omega^2)+O(\omega^{-3})\) uniformly above unit frequency. The terms involving \(n\) or \(\sqrt{n(n+1)}\) are exponentially suppressed there, and \(\omega N_s\) is uniformly bounded below unit frequency. The subtracted integrand is dominated in \(L^1\), justifying both coincidence and the horizon limit. Since \(w\to0\), the resulting \(vv\) coefficient is exactly (10). This step would fail with a frequency-independent error per mode summed to infinity.

**Regularity test.** A projected covariance with ordinary 2D Hadamard form through the branch would instead give zero in this limit. To see the subtraction dependence explicitly, write its symmetric singularity in regular coordinates as
\[
 -\frac{1}{4\pi}[1+(u-u')(V-V')H]\log|(u-u')(V-V')|
\]
modulo a \(C^2\) remainder, retaining sufficiently many terms of the local expansion. The canonical equation has smooth potential and no first derivatives in these coordinates. Its logarithmic transport coefficient equals one on both characteristics from the source, so the rest factors as shown. A smooth change of the world-function prefactor inside the logarithm only changes the remainder. For the split above \(\Delta u=\delta,\ \Delta V=V'\delta+O(\delta^2)\). The double derivative of the bare logarithm gives \(-1/(4\pi\delta^2)\) plus a term proportional to the Schwarzian \(\{V,v\}=ff''/4-f'^2/8\). The two single derivatives times \(w\) cancel at order \(1/\delta\) and leave \(O(w V''/V')\). The undifferentiated term gives \(-w^2\log|\delta|/(8\pi)\) and \(O(w^2(1+|\log|V'||))\). These singular terms agree with the two frequency subtractions by Abel transformation. The factored term contributes at most \(O(|V'|)\) in the coincidence finite part, since the one potentially nonvanishing second derivative scales as \(V'^2\Delta u/\Delta V\). The smooth part is \(O((|V'|+|w|)^2)\). All finite remainders vanish at the degenerate endpoint. In particular a smooth local subtraction in the regular projected theory gives the same limiting coefficient.

This gives an obstruction to a Hadamard extension on a whole round-sphere neighborhood under the stated mode prescription and ordinary local field assumptions. More explicitly, on a causally convex globally hyperbolic spherical tube a 4D Hadamard two-point function projects to a 2D Hadamard one. Smooth angular integration over the compact fibers selects wavefront covectors with both angular parts zero. The surviving null geodesics are radial. Canonical scaling by \(r\) on both sides and harmonic normalization give the 2D causal commutator by mode reduction and uniqueness of retarded and advanced solutions. Subtract a local 2D Hadamard covariance for the same operator. The difference is symmetric, and its wavefront set has the positive-frequency orientation in one slot and negative in the other. Symmetry forces it to be empty. This argument requires a regular neighborhood supporting that local commutator, or the projected Hadamard condition explicitly. See [microlocal Hadamard theory](https://arxiv.org/abs/math-ph/0008029) and the [dimensional reduction anomaly](https://arxiv.org/abs/hep-th/0003290). Failure of this test need not be detected by any particular local Wick polynomial.

### An ingoing band that cannot cancel

The exterior problem near \(\omega=0\) needs an **upper** bound on transmission. Set \(R=512,\ \omega_0=2^{-14},\ \omega_1=2\omega_0,\ s(R)=0\) in the exterior. In (9) the zero-frequency sum \(B_s+A_s\) is \(r/b\). Duhamel's formula in the vector 1-norm bounds the change of that sum at \(R\) by
\[
 \frac Rb\,2\omega\int_b^R |s(r)|\,dr/r .
\]
Indeed a transfer between radii has norm at most their ratio, and the difference of the oscillatory matrices has norm \(\le 2\omega |s|\,|w|\). In the exterior \(1/f\le1+24/(r-b)\), directly from the lapse. Reversing integration gives \(\int_b^R \log(r/b) dr/f\). For \(t=\log(r/b)\) use \(t/(1-e^{-t})\le t+1\). Hence the relative error is at most
\[
 E=2\omega_1[R\log(R/b)-R+b+24(\log(R/b)+\tfrac12\log^2(R/b))]<0.580.
\]
For the physical wave incident from infinity the horizon data are multiplied by \(\tau\), so \(|Z(R)|\ge|\tau|(R/b)(1-E)\). From infinity the two free amplitudes have sum of moduli at most two. The sine-kernel integral equation gives \(|Z(R)|\le2e^\eta\) where
\[
 \eta=\frac9{\omega_0 R(R-b)}\ \ge\ \frac1{\omega_0}\int_R^\infty f'(r)\,dr/r .
\]
In fact \(f'\ge0\) outside, since \(r^2(8r+\beta)/[(r-1)^3(r-4)]\) decreases, and \(1-f(R)\le9/(R-b)\). This proves
\[
 |\tau|\le T=\frac{2e^\eta b}{R(1-E)}<0.066,\quad
 G=\sqrt{1-T^2}-e^{\pi\omega_1/\kappa_+} S/M>0.09 .
\]
For every frequency in the band, the reverse triangle inequality gives \(N_\infty\ge n(\omega_1)G^2\) since \(|B|\ge1\). There is no assumption about a reflection phase. More generally one can send \(\omega_0\downarrow0,\ R\propto\omega_0^{-2/3}\) for an exterior with the same simple-horizon and asymptotically flat bounds. Then \(E,\eta,T\to0\), so the gap tends to \(1-\tanh\log(b/a)>0\) for each finite ratio. This extends the noncancellation mechanism beyond the two points under the same scattering hypotheses.

For the empty interior prescription \(N_\infty=|A|^2\). At zero frequency \(|A|=S\). Set \(s(2)=0\) inside. On \(x=r-1\in(0,3)\), \(1/|f|\le640/[x^3(3-x)]\). On \(x<\delta_0=1/16\) use the trivial phase difference 2. On \([\delta_0,1]\), \(|s|\le160/x^2\), and on \([1,3)\), \(|s|\le640\log[2/(3-x)]\). Thus for \(0<\omega\le\Omega=2^{-18}\) the same Duhamel estimate gives
\[
 |A|\ge S-(b/a)[2\delta_0+2\Omega(160/\delta_0+1280)]=1.2578125 .
\]
