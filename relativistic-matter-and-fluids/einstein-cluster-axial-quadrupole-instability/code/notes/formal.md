# Algebraic theorems and sample enclosures

The four principal modules use the numbering of [the operator note](operator.md). The seven auxiliary modules provide further conditional and finite results. Consult the [proof record](../evidence/lean.txt) for every theorem name and negative trial.

## What was proved

[Match.lean](../formal/Match.lean) encodes the dimensional equations of [the operator note, §3](operator.md). The variables are complex to allow nonreal frequencies. An interior point has \(r,\alpha,e,v,\tau\ne0\). The field coefficients satisfy the displayed definitions of \(\Lambda,\Omega,A,L,\mathcal H_{xx},\mathcal H_{xL},\mathcal H_{LL}\) by construction.

* `Cold.Transport` contains the eight components of (2). `Currents` contains (3) after multiplying both currents by \(16\pi r^2\). `Fields` contains (1), the curl definition, \(W=C+8\pi NL X_D\) and its differentiated identity. The symbol `shift'` is the same differentiated quantity in both equations. `Cold.four` proves its exact cancellation and derives (4).
* `Cold.unscale` proves that every raw jet is recovered by the normalization and its inverse. The components `G,F` mean \(g_D/L,g_E/L\), `ζ,ξ` mean \(\zeta_D,\zeta_E\), `P,S` mean \(P_D/e,P_E/e\), `q,c` mean \(r q_x,C/r^2\). The normalizations of \(Y,Z_1,h,j\) are those of the operator note. `Cold.radial_derivatives` proves that the stored components `hd,jd` equal \(r\partial_x h,r\partial_x j\), using the product and quotient rules for complex functions of real proper distance. With \(r_x=k\) these are \(k\dot h,k\dot j\).
* `Cold.scaled` scales all of (2) and (4). `Cold.phase` and `Cold.phaseJet` eliminate both \(g\) and the phase derivative. `Cold.five` derives the two force rows, including the unequal feedback shifts in \(B,C_0\). `Cold.six` derives both differential rows, including the angular current term \(R\). These steps require \(g_*=p+w\ne0\) and allow \(\Delta=0\). `Cold.cramer` is polynomial even on that locus. `Cold.seven` needs \(\Delta\ne0\) and derives the coefficients \(U,T_1,V_1\) and both diagonal signs in (7).
* `Cold.matching_of_four` composes (2),(4) into (5)–(7). `Cold.matching` begins with the full dimensional transport, currents and fields, obtaining (4)–(7) in one implication. Its domain excludes the material endpoints and singular frequencies as a physical application.

[Dispersion.lean](../formal/Dispersion.lean) computes the matrix \((sI+J)^2+\operatorname{diag}(b,c)\) and its determinant in `Axial.a11` and `Axial.a11_det`. It differentiates the given mass law and evaluates the coefficients at \(11/3\). `Axial.ring_root` proves existence and uniqueness on \(s\ge0\), with

\[
 \frac{18719986856918082396697034145496404397702303128047}{10^{51}}
 <s<
 \frac{18719986856918082396697034145496404397702303128048}{10^{51}} .
\]

The proof reduces rational endpoint signs by exact arithmetic, uses continuity and the intermediate value theorem, and proves strict increase by a factorization. `Axial.ring_null` checks the nonzero null vector.

[Link.lean](../formal/Link.lean) bridges (5) and (A11). `Link.determinant_link` proves \(\Delta=w^2\det(\mathrm{A11})\) when the background data \(u,d\) and \(s\) are real, \(u(1-2u)\ne0,\ w=u/(1-2u),\ \tau=vs\). A second unconditional certificate, `Link.sample_root`, gives the unique nonnegative root at the exact rational sample

\[
 r_q=3.95222994566910155890565728969070273795993,\qquad
 0.0413169618027559577118391037387734624151214814688970
 < s <
 0.0413169618027559577118391037387734624151214814688971 .
\]

[Rate.lean](../formal/Rate.lean) certifies the rate in time normalized at infinity at that same rational radius. `Rate.rate_sample` gives a root of the actual determinant with
\[
 0.0035804901391090749943785 <
 \Lambda(r_q) <
 0.0035804901391090749943786 .
\]
This theorem includes the integral for the lapse. In this file alone use \(x=30/r-7\), so the material surface is \(x=-1\). The functions
\[
 D=1536\cdot30^3-2662(23-x)^2(7+x),\quad N=1331(23-x)^2,\quad K=-N/D
\]
give \(K=-w/(7+x)\) and
\[
 \alpha(x)=\sqrt{1-2m(5)/5}\exp\left(\int_{-1}^{x}K(y)\,dy\right).
\]
The proof checks the exterior value, the rational identity for \(K\), and \(\alpha'=\alpha K\) using the fundamental theorem of calculus.

An integer polynomial \(P\) of degree 22 approximates \(10^{32}\alpha\). Its candidate coefficients were obtained by rounding the Taylor recurrence \(DP'+NP=0\) about zero. The rigorous verification begins with the explicit coefficients in `Rate.coeff`. On \([-1,1]\) the proof checks \(D>10^7\), expands \(DP'+NP\) exactly and bounds its absolute value by \(10^{13}\) using the sum of absolute coefficients. Therefore for \(i=\pm1\),
\[
 \frac{iP(x)+10^7(2+x)}{\alpha(x)}
\]
is increasing. A rational square-root comparison at \(-1\) bounds this ratio below by \(i\,10^{32}\). Evaluating both bounds at \(x_q=30/r_q-7\) and separately enclosing \(\sqrt w\) gives the displayed rate interval by multiplication with the certified \(s/r_q\).

The numerical searches only supplied candidates. These root and rate statements require no imported numerical hypotheses. The sample is one exact rational point near the maximizer. The [global optimization and tighter maximum enclosure](../cold/edge.py) use separate algebraic and interval calculations outside Lean.

The raw Einstein, Hamiltonian and current equations are hypotheses. The formalization does not derive them from spacetime geometry or establish differentiability of any particular solution. Field transmission in distributions, operator domains, essential spectrum, winding and finite-width dynamics are outside these theorems.
