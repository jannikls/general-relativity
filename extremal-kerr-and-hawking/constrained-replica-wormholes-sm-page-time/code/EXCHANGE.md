# The swap, the available entropy, and the action gap

## Necessary data at two replicas

A radiation calculation needs a specified state and radiation algebra. Formally one glues two copies cyclically along the radiation region and within each copy along its complement. With consistent normalization, \(\mathrm{Tr}\rho_R^2=Z[\mathrm{swap}_R]/Z[1]^2\). For two real positive contributions write the normalized disconnected and connected weights as
\[
  D=e^{-W_d},\qquad C=e^{-(I_2-2I_1+W_c)}.
\]
Here W includes the normalized matter and any other effective costs, with the same subtraction convention on both sides. Then exactly
\[
 C>D\quad\Longleftrightarrow\quad I_2-2I_1<W_d-W_c.
\]
At fixed positive period the free-energy and exponent orderings coincide. A negative mode can change the contour and phase, so the positive-weight premise requires checking. For complex saddles even a smaller real part of an action does not guarantee inclusion.

There is an explicit candidate exchange symmetry on the reflection-symmetric thermal double. Let x be signed distance from the neck. The map \((x,\tau,\Omega)\mapsto(-x,-\tau,\Omega)\) preserves orientation and the magnetic field and exchanges ends. Its fixed set consists of two spheres at \(x=0,\tau=0,\beta/2\). The local normal action is a half turn. The quotient of the compact annulus by this involution is a disk with two branch values (Euler characteristic one and one boundary), so the quotient times the sphere has Euler characteristic two. The volume wall is present even away from the fixed set. In particular it cannot be identified with the two codimension-two defects. For the smooth thermal three-form solution the same map flips the flux. Neither this symmetry nor the two thermal periods specify radiation sewing, the time orientation of the copies, the boundary state, or the effective cost \(W_c\).

Even the formal single-system Gibbs calculation \(I_1(2\beta)-2I_1(\beta)=2B\) for a smooth Schwarzschild cigar differs from an assumed cost B. It changes the outer period and does not compute a radiation swap. Flat-space canonical gravity also has the Schwarzschild negative mode and competing hot flat space. The double comparison here uses two black hole cigars as a chosen baseline.

## Computing the disconnected outgoing purity

Use precisely the independent massless outgoing marginals of [the radiation notes](RADIATION.md). With \(w=R\omega\), mean occupation \(p=\Gamma/(e^{4\pi w}\mp1)\), a boson is geometric and a fermion Bernoulli. Summing **squared** probabilities gives
\[
 s_{2,B}=\log(1+2p),\qquad s_{2,F}=-\log(1-2p+2p^2).
\]
Both are increasing in p on their physical ranges, for fermions \(0\le p\le1/2\). For a product of independent frequency packets the entropy is additive. With \(c_s=(4,90,24,2)\) and the original angular degeneracies, define
\[
 T_2=\sum_s c_s\sum_l{g_l\over2\pi}\int_0^\infty s_2(p_{sl})\,dw,\qquad
 \dot S_2=T_2/R,\qquad k_2=T_2/(4\pi P).
\]
The graviton is included in this convention. The no-incoming-flux state, adiabatic packet independence and stationary spin barriers are assumptions.

[The entropy kernel](cpp/purity.hpp) uses [the scattering integrator](cpp/flux.hpp) with [the purity polynomials](cpp/purity.inc) substituted solely for the band entropy jets. The [analytic estimates](SCATTERING.md) for the radial residual, interpolation disks and angular tails are inputs. Here is why the modified integration works.

* For the 29 angular multiplets through code index 7, at each precision enclose both fixed comparison polynomials \(|p_{\rm interp}|^2\pm e\) for the Wronskian denominator. Monotonicity transfers this sandwich to the purity integrand. The Fermi cap is checked for the entire subinterval. Positivity of the log argument is checked before each logarithm. No derivative of the interpolation remainder is used.
* Integrate center Taylor jets through degree nine with odd averages zero. The enclosure of the tenth coefficient over the whole panel times the normalized half-width to the tenth power divided by eleven bounds the average error. The solver recursively subdivides when needed. The same jets also enclose power, which is cross-checked against the separate reference results.
* For each IR and UV remainder use the hull of zero and the outward upper endpoint of the original entropy majorant. For indices 8, 9 and the entire 10+ tail take zero through the reference upper endpoint per family. Jensen applied to \(-\log\) with weights equal to the probabilities gives \(S_2\le S_1\). This is sufficient even for infinitely many channels by monotone limits. All positive frequencies and angular indices thus enter the enclosure.
* The tables preserve reference uncertainty. Increasing the working precision cannot remove the omitted-band bounds. An independent decimal recombination checks the emitted enclosures. A common error in the original scattering proof or the choice of state would remain possible.

## A conditional test that can fail

Let \(Y=B/B_0=(1-u)^{2/3}\), \(u=t/t_{\rm evap}\), using the scale-free evaporation model. Since \(-\dot M=P/R^2\), integration gives
\[
 S_i=k_i B_0(1-Y),\qquad {S_i\over B}=k_i(1/Y-1).
\]
Here \(k_1\) is the one-copy entropy-to-area-loss ratio, **not** the thermal period. Setting \(S_1=B\) yields the inherited 0.510261893988. The computed ratio \(S_2/B\) at that time is \(k_2/k_1\).

In this model grant the connected channel an advantage of at most the full disconnected outgoing second Rényi cost. Precisely, assume \(W_d=S_2\), \(W_c\ge0\), and for equality diagnostics take \(W_c=0\). Renormalized connected effective actions need not obey that bound in gravity. For the neutral direct double at \(x=b/R\),
\[
 c(x)=(I_2-2I_1)/B=16x/3-2.
\]
A necessary condition for no negative shape modes is \(x\ge 2/\sqrt3\). Hence \(c\ge32/(3\sqrt3)-2>4\), while \(S_2/B\le1\) at the one-copy Page point. **The normalized excess exceeds three area entropies there.** This excludes exchange in a right neighborhood of that time, uniformly over radii with nonnegative graph Hessian if the advantage bound persists there. At one time the bound on values alone supplies no bound on variations of the connected action.

The graph test matters. For example, take \(x=2/5\), giving \(c=2/15<S_2/B\) at the Page point. With full gain the formal connected weight is larger. This radius has two negative Fourier pairs and a nonzero released slope. The comparison gives no rule to drop its contribution from a modulus integral. At this age full-gain equality instead requires \(x=3(2+k_2/k_1)/16\). The mode count for that radius follows from [the exact graph spectrum](SPECTRUM.md). A cost-only equation does not extremize the released action.

For fixed positive c, full gain and zero shifts, equality occurs at
\[
 S_2/B=c,\qquad S_1/B=c k_1/k_2,\qquad
 u=u_*(c)=1-[k_2/(k_2+c)]^{3/2}.
\]
The connected weight is strictly larger for \(u>u_*(c)\).
This expression also gives a uniform lower bound on exchange time when c is only bounded below. For equal ADM masses \(x=3/2,c=6\). The case \(c=1\) is a separate area-cost illustration. The [results table](results.csv) reports these three thresholds. These comparisons follow prescribed x trajectories. Inferring a physical Page time would require proving stationarity and dominance. For full gain independent of b, the strict released slope already rules out an interior saddle at every time. Additional dependence on b could change that conclusion.

## Failure of identification from the data alone

The distributions \((1/4,1/4,1/4,1/4,0)\) and \((1/2,1/8,1/8,1/8,1/8)\) both have entropy \(\log4\) and purities \(1/4,5/16\). Thus an entropy rate alone does not determine the new calculation. Even with the entire radiation marginal specified, let a qubit R be maximally entangled with I, with a second qubit E pure, or with E, with I pure. The two RI purities are 1 and 1/2 with identical R. A bulk gluing cost cannot be extracted from the R marginal. Finally, one value of a Rényi entropy does not give a derivative of the normalized partition function at one. No inclusion or dominance claim for the evaporating path integral follows without these additional steps.

## A slope counterexample

Fix \(W_d=S_2\) and set \(W_c/B=100(x-2/5-2/75)^2\). This polynomial is nonnegative. At \(x=2/5\) its derivative is \(-16/3\), which cancels the Einstein slope. In fact
\[
 c(x)+W_c/B=46/225+100(x-2/5)^2.
\]
At its minimum the right side is below the available purity cost in units of \(B\). The first two Fourier pairs are still negative in the gravitational graph form. This example tests a logical implication of the value bound. A slope exclusion would require independent control of the connected effective action as a function of radius.
