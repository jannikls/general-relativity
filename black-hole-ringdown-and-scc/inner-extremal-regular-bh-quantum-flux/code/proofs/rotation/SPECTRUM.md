# Signed scattering and two positive frequency bands

Equations (5) and (6) first illustrate the method on comparison bands. [Bands and collar](BANDS.md) gives the refined estimates used in the paper.

All quantities here use the [metric and ray](GEOMETRY.md). A dot denotes \(\partial_{s_*}\). Use a real massless minimally coupled scalar. The observable is the renormalized \(T(D,D)\) on the contracting ray. The radial time is future increasing on \(1<r<b\).

## State and normalization

On the Kerr collar use precisely the restriction of [Kerr ADVANCED S1–S5](../kerr/ADVANCED.md) after scaling the mass to 4. In particular use the complete continuous covariance of both affine banks with the matched logarithm constants, empty infinity, the scalar commutator and no extra distribution on any threshold. Take its Cauchy data on a common constant \(r\) slice inside the event horizon, above the switch. Evolve those data using the new scalar equation. The slice is Cauchy for the open trapped strip since \(r\) is temporal there and causal speeds are bounded on compact subintervals in radial time. This specifies the state uniquely on that strip, including correlations. It inherits the open Hadamard property by propagation, assuming the written scalar input of Kerr. No scattering condition at the regular core enters. A separate [small-spin proof](SMALL_SPIN.md) constructs the strip data directly where the event geometry is not Kerr.

Write \(Y=S_{\ell m}(\theta;a\omega)e^{im\phi}/\sqrt{2\pi}\) with unit spherical norm. The angular operator is \(-\Delta_{S^2}+a^2\omega^2\sin^2\theta\) with eigenvalue \(E\). Substituting \(e^{-i\omega t}Y R(r)\) gives
\[
 L=E-2am\omega,\quad w_r=\omega-m\Omega(r),\qquad
 (\Delta R')'+[A^2 w_r^2/\Delta-L]R=0 ,
 \quad Z=HR,\quad
 \ddot Z+K^2Z=0,\quad K^2=w_r^2-FL/A-\ddot H/H .                  \tag{2}
\]
The transformation follows by multiplying the wave equation by \(\Sigma\) and using \(\Delta\partial_r=A\partial_{s_*}\). The angular form for \(L\) is the sum of the polar derivative square and \((m/\sin\theta-a\omega\sin\theta)^2\).

Set \(q=w_b,\ p=w_1,\ X=\pi q/\kappa_+,\ z=e^{-X},\ t_0=1-z^2\), with \(p\) now a signed frequency. Use \(\omega>0,\ |m|\le\ell\). Let \(Z_e\sim e^{-iqs_*}\) at \(b\) from inside. Its exterior counterpart \(h\) defines \(\bar h+\rho h=T_{\rm up} o\), \(o\sim e^{i\omega s_*}\) at infinity. Then \(q(1-|\rho|^2)=\omega|T_{\rm up}|^2\). The signed bank matrix acting on \((Z_e,\bar Z_e)/H\) is
\[
 \mathcal M=\frac1{2q}
 \begin{pmatrix}
 1-|\rho|^2+\coth X\,|\rho|^2 & \rho\,\operatorname{csch}X\\
 \bar\rho\,\operatorname{csch}X & \coth X
 \end{pmatrix}.
\]
It enters with measure \(d\omega/(2\pi)\), real part, and the two angular factors, as in [Kerr MATCHING §1](../kerr/MATCHING.md). Its positivity includes the sector \(q<0\).

For fixed \(pq\ne0\) put \(\dot\Phi=w_r\). There are inner coefficients
\[
 Z_e=\mathcal A e^{-i\Phi}+\mathcal B e^{i\Phi}+o(1),\qquad
 p(|\mathcal A|^2-|\mathcal B|^2)=q .
\]
The expansion differentiates once with \(o(1)\) error. On a sufficiently late half-line \(|w_r|\ge |p|/2\). Variation in the basis of exponentials with derivative entries \(\pm iw_r\) has integrable coefficients, bounded by a constant times \(|\dot w_r|+|F|+|\ddot H|\). Indeed \(|F|ds_*=|dr|\). This also proves the current identity. Using \(p s_*\) in place of \(\Phi\) is generally wrong since \((\Omega-\Omega_-)ds_*\) need not be integrable.

## Exact coefficient and sign decomposition

The derivative \(D\) selects the signed minus wave, giving \(-ip(\mathcal A,\bar{\mathcal B})e^{-i\Phi}/H_-\) at leading order. Before subtraction the scalar density in units \(1/(8\pi^2 A_-)\), including the external \(S^2\) separately, is
\[
 D_0=\frac{p^2}{q}\left[(1-|\rho|^2)|\mathcal A|^2+
 \coth X(|\rho\mathcal A|^2+|\mathcal B|^2)
 +2\operatorname{csch}X\,\Re(\rho\mathcal A\mathcal B)\right].
\]
[Local comparison](LOCAL.md) gives the subtraction \(|p|\) for this limit. Define \(J=(D_0-|p|)/2\). Completing squares using the current yields
\[
 J=\begin{cases}
 \displaystyle\frac{p^2}{q t_0}|\bar{\mathcal B}+z\rho\mathcal A|^2,& p>0,\\[4pt]
 \displaystyle p^2\left[\frac{1-|\rho|^2}{q}|\mathcal A|^2+
          \frac{|\rho\mathcal A+z\bar{\mathcal B}|^2}{q t_0}\right],&p<0 .
 \end{cases}                                                       \tag{3}
\]
Thus **each label contributes nonnegatively** since \(q t_0>0\) and \((1-|\rho|^2)/q\ge0\). For \(q<0\) also \(p<0\). Discarding the transmitted current, replacing \(p\) by \(|p|\) in the wave matching, or using the first square on both sides would generally give a different answer. All formulas omit null frequency sets only under the full prescription.

A sign test is to extend the first square algebraically to either sign of \(p\). Its value is \((D_0-p)/2\), so at \(p<0\) it exceeds the required excess by \(|p|\), including in the sector \(p<0<q\). In the second square the transmitted term stays outside the modulus. These algebraic splits are made at fixed nonthreshold labels. Through a threshold, estimate the complete covariance before integration.

The exact normalized answer is
\[
 C(\theta)=\frac{1}{4\pi^2 A_-}\sum_{\ell=0}^\infty
 \sum_{m=-\ell}^{\ell}\int_0^\infty S_{\ell m}^2 J\,d\omega,\qquad
 C_{\rm rot}(\theta)=\frac{4}{c_\beta^2} C(\theta).                  \tag{4}
\]
At the pole restrict (4) to \(m=0\). At the equator restrict to \(\ell-m\) even. The first selection follows from polar regularity, the second from reflection and simplicity in each \(m\) sector. Equation (4) specifies the exact convergent integral. The numerical certificates below enclose lower bounds, leaving the full values and their ordering undetermined.

An equivalent test in **any** real unit-current oscillator basis uses
\[
 Z_c=(e^{X/2}\bar Z_e+e^{-X/2}\rho Z_e)/\sqrt{2q\sinh X},\qquad
 B_T=(1-|\rho|^2)/(e^{2X}-1)\ge0.
\]
Write its coefficients as \(H_c,G_c\) in order of positive and negative radial phase derivative, with basis moduli \(1/\sqrt{K_{\rm basis}}\). Then \(|H_c|^2-|G_c|^2=1+B_T\). Inserting the two basis columns into \(\mathcal M\) gives the two diagonal oscillator occupations \(|G_c|^2, |G_c|^2+B_T\), with the first attached to the negative radial phase. For example its normalized symmetric variance is \((1+2|G_c|^2)/2\). The mixed covariance is bounded by \(\sqrt{N_1(1+N_2)}\) or its exchanged counterpart by the positive ordered form. At the endpoint \(J=|p|(|G_c|^2+1_{p<0} B_T)\). This identity provides a second check on (3).

## A uniform band for every latitude

For \(\ell=m=0\), \(0\le L\le a^2\omega^2\) by the constant trial function. The positive normalized ground function as a function of \(t=\cos\theta\) obeys \(|[(1-t^2)S']'|\le(a\omega)^2\max S\). Integration from the nearer endpoint gives \(|S'|\le(a\omega)^2\max S\). Therefore \(S^2\ge(1-2(a\omega)^2)^2/2\) in the small band below.

For this mode use \(Z=HR,\ Y_1=H\dot R/\omega,\ W=\dot H/H\). The real first-order matrix has rows \((W,\omega)\) and \((-\omega+FL/(A\omega),-W)\). Factoring out the free rotation, the symmetric part has norm at most \(|W|+|FL|/(2A\omega)\). Its determinant-one transfer has singular values \(e^{\pm u}\) with
\[
 u\le\log(H_+/H_-)+\omega a^2/2
\]
since \(\int_1^b dr/A\le1\). Decomposing a real determinant-one transfer into rotations and a diagonal stretch gives \(|\mathcal B/\mathcal A|\le\tanh u,\ |\mathcal A|\ge1\). This estimate needs no monotonicity of the interior potential.

Choose \(w=2^{-25},\ w\le\omega\le2w,\ R_0=65536,\ Z_0=\log(R_0/b)\). On the four exteriors \(F'\ge0,\ 0<F<1,\ F^{-1}\le3+24/(r-b)\). For Kerr, \(A/[r(r-r_K)]\) decreases and its value at \(b\) is \(8/(2d)<3\). For the IE exterior the estimate follows by multiplying out \(1/f_\beta\). The same bounds hold along the interpolation up to \(a=3.6\). In the transition \(a\le1,\ b\ge4,\ r_K\le4-\sqrt{15}\), and each exterior term has the bounds individually. Also \(1-F(R_0)\le24/(R_0-8)\). Put
\[
 I=3R_0Z_0+24(Z_0+Z_0^2/2),\quad e_1=2wa^2/b,\qquad
 E_0=\sqrt2(4wI+e_1 e^{e_1}).
\]
Here is the event comparison for the comparison band. Set \(s_*(R_0)=0\), remove free rotation, and first suppress the \(L\) term. The conjugated stretch differs from the zero-frequency stretch by at most \(2\omega |s_* W|\). Transfer on any segment costs at most the ratio of \(H\)'s. Duhamel divided by \(H(R_0)/H_+\) therefore costs at most \(2\omega\int_b^{R_0}\log(H/H_+)\,dr/F\le4w I\) in operator norm. Use \(\log(H/H_+)\le\log(r/b)\) and \(t/(1-e^{-t})\le t+1\). Restoring the suppressed matrix costs at most \(e_1 e^{e_1}\) by another Duhamel step. The initial column \((1,-i)\) has norm \(\sqrt2\), and the zero-frequency first component grows by \(H(R_0)/H_+\). Thus \(|h(R_0)|\ge (1-E_0)R_0/H_+\).

The infinity sine kernel gives \(|o(R_0)|\le e^{j/w}\) with
\[
 j=\frac{24}{R_0(R_0-8)}+\frac{a^2}{3R_0^3}+\frac{(2wa)^2}{R_0}.
\]
Indeed \(\ddot H/H=FF'r/A+F^2a^2/A^2\) and the \(L\) term costs at most \(L/R_0\) in integrated potential. Incidence from infinity, reciprocity at \(q=\omega\), and \(|R_{\rm in}|\le1\) give the bound
\[
 |T_{\rm up}|\le T=\frac{2 e^{j/w}H_+}{R_0(1-E_0)},\qquad
 g=\sqrt{1-T^2}-e^{2\pi w/\kappa_+}\tanh(\log(H_+/H_-)+wa^2).
\]
By (3) and reverse triangle, \(J\ge\omega g^2/(e^{4\pi w/\kappa_+}-1)\) when \(g>0\). Integration proves
\[
 C(\theta)\ \ge\ C_0=
 \frac{(1-2(2wa)^2)^2}{2}\frac{3w^2 g^2}
 {8\pi^2 A_-(e^{4\pi w/\kappa_+}-1)}.                            \tag{5}
\]
The comparison estimates give \(E_0<1/2,\ T<0.01,\ g>0.02\). The uniform row uses \(b\ge4,\ H_+\le9,\ 1\le H_-\le5,\ a\le4,\ \kappa_+\ge1/60\) up to spin 0.90. These deliberately loose inputs give \(C_0>1.7851\,10^{-17}\) wherever the matched state exists. At any fixed higher subextreme spin with a Kerr collar the same argument works with spin-dependent constants, taking \(R_0=w^{-2/3}\) and \(w\downarrow0\). Then \(E_0,T\to0\) and the gap tends to \(1-\tanh\log(H_+/H_-)>0\).

## A second, strictly superradiant band

Take \(\ell=m=1,\ O=\Omega_+,\ l=2O/5,\ h=3O/5,\ l\le\omega\le h\). Now \(p,q<0\). Write \(S=\sin\theta\,v(\cos\theta)\) with \(v>0\). The transformed angular equation gives \(|[(1-t^2)^2 v']'|\le(a\omega)^2(1-t^2)\max v\) by \(2\le E\le2+(a\omega)^2\). Integrate from the nearer pole as before. Since \(\int_{-1}^1(1-t^2)dt=4/3\), one has \(S^2\ge\frac34(1-2(ah)^2)^2\sin^2\theta\).

In the exterior compare \(K^2\) to \(q^2\) on \([b,2b]\) and to \(\omega^2\) thereafter. The sum of both absolute errors integrated in \(ds_*\) is bounded by
\[
 J_e=6bO^2+\frac{18Oa}{5b}+\frac{3+(ah)^2}{b}+\frac{a^2}{3b^3}.
\]
For the first part use \(|w_r+q|\le 6O/5\). More precisely, writing \(z_r=\Omega(r)/O\), the difference divided by \(O^2\) is \((1-z_r)|2\omega/O-1-z_r|\). When \(r\le2b\), \(1-z_r\le2(r-b)/r\). The factor in absolute value can reach \(6/5\) near the horizon. The Kerr denominator gives
\[
 \frac{|w_r^2-q^2|}{F}
 \le O^2\,\frac{r+b}{r-r_K}\frac65 \le 6 O^2
\]
since \(b/(b-r_K)<2\) on the four examples. On the second part use \(\Omega(r)<2\omega\), \(|w_r^2-\omega^2|\le 2h a/r^2\) and \(1/F\le6\). The remaining two terms follow from \(L\le2+(ah)^2\), \(F'\ge0\) and the same radial derivative bound as above.

In coordinates \((\sqrt\nu Z,\dot Z/\sqrt\nu)\), \(\nu=|q|\) or \(\omega\), the symmetric generator norm is \(|K^2-\nu^2|/(2\nu)\). Matching at \(2b\) costs at most \(\sqrt{3/2}\). The outgoing unit solution has norm \(\sqrt{2\omega}\) at infinity and norm at least \(\sqrt{2|q|}/|T_{\rm up}|\) at the event root. It follows that
\[
 |\rho|^2-1\ge \tfrac23 e^{-J_e/l}=\tau_*,\qquad
 C(\theta)\ge C_0+C_1\sin^2\theta,\quad
 C_1=\frac{3(1-2(ah)^2)^2(\Omega_--h)(h-l)\tau_*}{16\pi^2 A_-}.       \tag{6}
\]
For the last implication use \(|\mathcal A|^2\ge q/p\) in the second line of (3). The extra floor cannot by itself compare the two total fluxes. At the pole all superradiant harmonics vanish exactly.
