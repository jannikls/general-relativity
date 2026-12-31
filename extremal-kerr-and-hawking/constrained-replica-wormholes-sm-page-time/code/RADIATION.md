# From horizon populations to a Page curve

Use \(\hbar=c=k_B=1\), areal radius \(R=2GM\), dimensional frequency \(\omega>0\), \(w=R\omega\), and \(\alpha=4\pi\). The field content, state and entropy rule are independent inputs. This calculation uses free massless fields, the regular outgoing Hawking population and no incident particles at infinity. It counts only the outgoing marginal. [The derivations of the radial systems](FIELDS.md) and [the enclosures](SCATTERING.md) concern stationary scattering on each instantaneous Schwarzschild geometry.

## Thermal population

Near the horizon put \(r_{\rm area}=R+\rho^2/(4R)+O(\rho^4/R^3)\). The normal line element at leading order is \(-\rho^2 d(t/2R)^2+d\rho^2\), so the affine outgoing coordinate is proportional to \(U=-\exp[-\kappa(t-r_*)]\) with \(\kappa=1/(2R)\), and a regular Euclidean angle requires period \(2\pi/\kappa\). The outgoing state is specified by positive affine frequency, i.e. boundary values analytic in the lower half \(U\)-plane since \(e^{-i\Omega U}\) decays there for \(\Omega>0\). For each fixed angular index the real potentials vanish at the horizon. Continuing the exterior factor \((-U)^{i\omega/\kappa}\) below the origin multiplies the interior partner by \(q=e^{-\pi\omega/\kappa}\). A spin-frame change with a real boost weight adds a real power of \(-U\) and thus a phase under this rotation, removable in the partner basis. The boost time runs oppositely relative to future-directed time in the opposite wedge. The continuation therefore pairs an annihilator with the other mode's creator. Equivalently, on the two halves of the regular Euclidean disk the amplitude for boost energy \(E\) carries \(e^{-\pi E/\kappa}\) by Euclidean evolution through a half turn. The two constructions give the same reduced occupation.

For bosons the two annihilation conditions on a pair are proportional to \(a-q b^\dagger,b-q a^\dagger\). The number-basis recurrence gives normalized amplitudes \(\sqrt{1-q^2}q^n\) on \(|n,n\rangle\). For fermions use the canonical anticommutators and \(a-q b^\dagger,b+q a^\dagger\). Acting on \((1+q a^\dagger b^\dagger)|0\rangle/\sqrt{1+q^2}\) gives zero in each case. Tracing over the partner leaves a geometric or Bernoulli distribution of mean
\[
 n_{\rm H}={1\over e^{\alpha w}-\epsilon},\qquad
 \epsilon=+1\quad\text{for bosons},\qquad\epsilon=-1\quad\text{for fermions}.
\]
This derivation uses the stated regular state. Occupying incident modes or changing the state can change the rates.

The static barrier mixes independent incoming modes unitarily without creation operators. The other input is vacuum. Conditional on \(k\) incident quanta the transmitted number is binomial, by expanding the transformed normalized creation monomial (only \(k=0,1\) for fermions). Substituting \(1-\Gamma+\Gamma z\) in the incident number generating function therefore preserves its geometric or Bernoulli form and gives
\[
 n={\Gamma_l(w)\over e^{\alpha w}-\epsilon},\qquad
 s_\epsilon(n)=\epsilon(1+\epsilon n)\log(1+\epsilon n)-n\log n .
\]
Indeed the probabilities are \(n^k/(1+n)^{k+1}\) or \(1-n,n\). Summing minus log probability against them gives the displayed formula in nats, continuous at zero. Inserting a transmission factor outside the entropy would give the wrong answer.

## Rates and weights

A time box of duration \(T\) has independent outgoing frequencies spaced by \(2\pi/T\). Dividing by \(T\) and taking the continuum limit gives \(d\omega/(2\pi)\). Multiply by \(\omega\) for each quantum's energy, or use the channel entropy. Angular harmonics and free species are independent in this Gaussian state. Per polarization,
\[
 (P_s,S_s)=\sum_{l\ge l_{\min}}{g_l\over 2\pi}\int_0^\infty
      \big(w n,\ s_\epsilon(n)\big)dw .
\]
Here \(l\) is the code index. For spinors \(j=l+1/2,\ g_l=2l+2,\ l_{\min}=0\). For integer spins \(g_l=2l+1,\ l_{\min}=s\). The spinor's two partner potentials describe the same scattering channel. Photon polarizations and the two gravitational parities give two each. The tail proof ensures absolute convergence, avoiding any uniform near-horizon replacement of the angular potential.

For counts \(c_s\) let \(P=\sum c_s P_s,\ S=\sum c_s S_s\). In [rates.csv](inputs/rates.csv) the directly comparable quantities are
\[
 -\dot M={P\over R^2}={\mu\over G^2M^2},\qquad
 \dot S_{\rm rad}={S\over R}={\nu\over GM},\qquad
 \mu=P/4,\quad\nu=S/2.
\]
We use \(\nu\) for the entropy **coefficient**, and \(\beta\) for the ratio. The signs in the table refer to positive power radiated. Integrating \(dS_{\rm BH}=dM/T_{\rm H}=8\pi GM\,dM\) with the Einstein normalization gives \(S_{\rm BH}=4\pi GM^2=A/(4G)\). Thus
\[
 \beta={S\over 4\pi P}={\nu\over8\pi\mu}
   ={\sum c_sP_s\beta_s\over\sum c_sP_s}.
\]
One must combine the rates before calculating the Page time. Multiplying all counts by the same positive constant leaves \(\beta\) and the normalized crossing unchanged.

| CSV model | Real scalar | Spinor states | Vector states | Graviton states |
|---|---:|---:|---:|---:|
| scalar | 1 | 0 | 0 | 0 |
| helicity | 0 | 1 | 0 | 0 |
| weyl | 0 | 2 | 0 | 0 |
| dirac | 0 | 4 | 0 | 0 |
| photon | 0 | 0 | 2 | 0 |
| graviton | 0 | 0 | 0 | 2 |
| pg | 0 | 0 | 2 | 2 |
| pg3w | 0 | 6 | 2 | 2 |
| pg3d | 0 | 12 | 2 | 2 |
| sm | 4 | 90 | 24 | 0 |
| smg | 4 | 90 | 24 | 2 |
| smg3d | 4 | 96 | 24 | 2 |

The Weyl count includes the antiparticle. Three Dirac species assume that the other chiralities also propagate and radiate. The minimal massless Standard Model count follows from a complex Higgs doublet, \(8+3+1\) gauge generators with two transverse modes each, and per generation \(6+3+3+2+1=15\) two-component fields, each with a particle and antiparticle. Three additional right-handed neutrino fields add six states. Gravitons are listed separately. The unbroken-field counts are an idealized free high-temperature limit. There is no common frequency-independent blackbody weight on these different potentials.

## Time dependence and what the crossing means

Assume a pure start, quasistatic scale-free loss to zero mass, and the model rule that the radiation entropy is the smaller of the accumulated outgoing entropy and the remaining area entropy. Integrate \(dM/dt=-P/(4G^2M^2)\) and \(dS_{\rm rad}=-\beta\,dS_{\rm BH}\). Writing \(x=M/M_0,\ u=t/t_e\) gives
\[
 t_e={4G^2M_0^3\over3P},\qquad x=(1-u)^{1/3},\qquad
 {S_{\rm model}\over4\pi GM_0^2}=\min\{\beta(1-x^2),x^2\}.
\]
The two strictly monotone branches cross once at \(x^2=\beta/(1+\beta)\). Hence
\[
 f(\beta)=t_*/t_e=1-\big[\beta/(1+\beta)\big]^{3/2},\quad
 f'(\beta)=-{3\sqrt\beta\over 2(1+\beta)^{5/2}}<0 .
\]
The **peak** column gives the entropy fraction at that instant. **lifetime** and **crossing** multiply \(G^2M_0^3\). A suffix 0 denotes retaining just the lowest allowed multiplet in each species, using the exact barrier. **lost_P** and **lost_S** are \(1-P_0/P\) and \(1-S_0/S\). **shift** is \(f(\beta)-f(\beta_0)\), comparing each calculation in its own normalized lifetime. Differences in absolute times must also account for the difference in \(P\).


With scale-dependent masses or couplings even the integrated functions change. In the same adiabatic approximation one would integrate \(4G^2 m^2/P(m)\) from \(M\) to \(M_0\) for elapsed time and \(8\pi Gm\beta(m)\) for accumulated entropy. A fixed endpoint \(x_f\) below the crossing changes the constant-content denominator to \(t_e(1-x_f^3)\). The massless mixtures provide no error bar on those physical corrections, a surrounding bath or the fine-grained minimum prescription.

## Transparent control in two and four spacetime dimensions

For \(p>0\),
\[
 \int_0^\infty {x^p\over e^x+1}dx
 =(1-2^{-p})\int_0^\infty {x^p\over e^x-1}dx.
\]
Subtract \(2/(e^{2x}-1)\) from the Bose factor and rescale the second integral. For an entropy integral with weight \(x^{p-1}\), insert \(s_\epsilon(n_{\rm H})=x n_{\rm H}-\epsilon\log(1-\epsilon e^{-x})\). Integration by parts gives \((1+1/p)\) times the corresponding power moment since the boundary term \(x^p\log(1-\epsilon e^{-x})\) vanishes. Thus the same statistics ratio applies to both integrals.

A single transparent 1+1 outgoing channel has \(p=1\). Expanding the Bose factor in positive exponentials gives \(\sum k^{-2}=\pi^2/6\) by Parseval on the sawtooth \(x\) on \([-\pi,\pi]\) with sine coefficients \(2(-1)^{k+1}/k\). Hence \(P_B=1/(192\pi),\ S_B=1/24\), \(P_F=P_B/2,\ S_F=S_B/2\), with \(\beta=2\) for each. The **7/8** factor applies to \(p=3\), where the volume of a three-dimensional momentum shell contributes two powers in addition to the energy. The half-space angular flux integral is common to both statistics. The transparent control differs from the Schwarzschild scalar monopole, whose potential is nonzero.
