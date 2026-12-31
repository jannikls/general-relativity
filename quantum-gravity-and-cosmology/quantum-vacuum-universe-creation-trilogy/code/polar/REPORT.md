# Polar Kerr flux and early optical reversal

**The stationary sign flip is locally unique and rounds to $0.861969859524787$ at 15 digits. The all-count optical thresholds hold under the early-source hypothesis.** Two goals remain open here. Additional zeros have not been excluded on the full spin continuum $[.80,.95]$. The early-source hypothesis has not been derived or refuted for prescribed global rotating collapse data and an incoming state.

## Scope ledger

| Question | Result | Supporting work |
|---|---|---|
| Is the stationary transition unique near the reported spin? | Yes, throughout $[.861969859496,.861969859554]$. The normalized flux derivative is strictly negative on both original brackets. | [Spin](SPIN.md), [derivative proof](DERIVATIVE.md) |
| Could the normalized flux decrease all the way to $.95$? | No. Disjoint intervals at $.87,.90,.95$ prove a decrease followed by an increase. | [Signed grid margins](verification.log) |
| Is the transition the only zero on $[.80,.99]$? | Open. Twenty short nonzero neighborhoods and the local certificate leave gaps. A finite second-derivative test with a certified tail is specified. | [Broad interval estimates](WIDE.md), [remaining cells](evidence/chords.tsv) |
| What follows from the multiplicative law and cap? | Every signed prefix passes at $A\epsilon\le117.2502$. The positive optical distance has strictly negative velocity through the endpoint at $A\epsilon\le250.98407$. | [Optics](OPTICS.md), [Lean results](../README.md) |
| Can either threshold be rounded up? | An optical profile violates the signed test at $117.25021$. Another turns at $250.98408$. | [Comparison tests](COMPARISON.md) |
| What initial data would suffice? | Explicit two-variable wave energy bounds of $560$ or $1200$ in the normalization of DATA imply the respective early bounds. | [Cauchy data estimate](DATA.md) |
| Does local Kerr matching, Hadamard regularity and a curvature cap force the early hypothesis? | No, if the state and classical matter may be chosen. A smooth local solution needs $A\epsilon>204458$ at the stated cap and turns while the area is positive. | [Local reaction](REACTING.md) |
| Does the compact example satisfy the cap? | Yes, with $N\max\lvert R_{abcd}\rvert<3.137\cdot10^{-37}$ in the specified frame. The compact model has a distinct state and topology. | [Compact calculation](COMPACT.md) |
| Do these examples settle global Kerr collapse or universe creation? | No. The global data, state selection, stability and continuation issues remain. | [Open estimates](QUESTIONS.md) |

## 1. Stationary result

[Zilberman, Casals, Ori and Ottewill](https://arxiv.org/abs/2203.08502) reported the polar $vv$ sign change numerically near $0.862$ and a separate $uu$ change near $0.870$. The advance claimed here is the enclosure and local uniqueness for the specified stationary mode functional. The earlier calculation supplies no numerical input.

Use $a$ for the dimensionless spin and $a_*$ for its critical value. The quantity is $T=M^4 T_{vv}^{\rm mode}/\hbar=gF$, $g=d^2/[16\pi(1-d)^2]>0$, $d=\sqrt{1-a^2}$. The prescription is the thermally subtracted polar sum for a neutral, real, massless minimally coupled scalar. [The derivation](inputs/FLUX.md) fixes the phases, currents, Jacobians and normalization. Identifying this sum with an absolute covariant point-split stress requires another theorem about the joint horizon and coincidence limits.

The root satisfies
\[
 \boxed{0.861969859524786588 < a_* < 0.861969859524786802}.
\]
It rounds directly to $0.861969859525$ at twelve digits. For $a\in[.86196985951,.86196985954]$ the outward enclosure is
\[
 -.000203659939\le \frac{dT}{da}\le-.000105277649.
\]
On $[.8619698595246,.86196985952495]$ this tightens to $[-.000154846860,-.000154090955]$.

The proof fixes $\chi=a\omega$ in the integrals, retaining the whole spectral domain with angular quantities independent of spin. A real forced exterior estimate controls outgoing responses without inverting the transmission coefficient. An interior zero-frequency determinant cancels before division. Transferring real-axis decay to small circles gives a uniform integrable majorant and $\sup |F^{(5)}|/5!<2.1\cdot10^{39}$ on $[.86196,.86198]$. Five value enclosures and the differentiated interpolation error then give the signed derivative over closed cells. The center evaluation straddles zero. Its magnitude and the derivative locate the zero using the mean value theorem.

For the wider question, the residual target is one-sided. In the $\chi$ representation one may restrict the second derivative integral to $0\le\ell<90$, $10^{-100}\le\chi\le53$ with error below $10^{-8}$. Proving $F_c''\le1.67$ on the left cells and $F_c''\ge-1.67$ on the right cells for this finite integral would suffice. The derivation and more permissive individual thresholds are in [NEXT_LEMMA](QUESTIONS.md). These are pending inequalities.

## 2. Reacting problem at spin $.90$

The experiment here uses a different spin from the stationary zero. In Planck units fix $M=10^{38}$, $L=2(1-\sqrt{.19})M/999$, $t=\lambda/L$, $D(0)=1$, $D'(0)=-.001$, and $\beta=-F(.90)/M^2$. The reference reduction gives
\[
 -.000195634794739129<F(.90)<-.000195634794739046 .
\]
This calibration sets the comparator scale. For a twist-free null sheet with $k=L\ell$ and a parallel frame normalized by $-U\cdot\ell=1$, the equation and cap are
\[
 D''=fD,\qquad f=-L^2R_{\ell\ell}/2-\|\sigma_k\|^2/2,\qquad
 N\max|R_{abcd}|\le\epsilon\ \Longrightarrow\ f\le K=4\epsilon L^2/N .
\]
For $N,A\ge1$, $0<\epsilon\le1$, put $B=NA\beta$. The extra early hypothesis is $(1-t)^2 f\le B$ up to $1-\sqrt{B/K}$ or the earlier validity end. If the time is negative the extra hypothesis is empty. The resulting total upper impulse is at most $2\sqrt{BK}$, independent of count at fixed $A\epsilon$. Retaining a correction to the impulse and using its weighted first moment improves the velocity test.

* At $A\epsilon\le117.2502$ every valid prefix has $\int_0^s(f-E_2)<.00068417663936$, where $E_2$ is the fixed capped $100\beta$ comparator. The independent Wronskian argument works even at equality in the signed bound. The original additive early budget $.00062099201136$ is another sufficient route.
* At $A\epsilon\le250.98407$ there is no turn on any valid positive prefix through $t=1$. The infimum of products permitting a turn in the optical class lies in $(250.98407555917,250.98407555928)$. At $250.98408$, $N=\epsilon=1$ the envelope gives a turn with $1.7357833467554<10^{82}(1-t_*)<1.7358239825591$.

[DATA](DATA.md) proves a sufficient criterion using subtracted initial covariance, geometry, two parametrix defects and an explicit energy growth calculation. With the larger cost limit it gives $A\epsilon\le250.98$, or $A\le250.98$ with the corresponding unweighted hypothesis. The values of those costs in a prescribed collapse are unknown.

[REACTING](REACTING.md) isolates the obstruction. A positive squeezed covariance can lower the smooth longitudinal mixed derivative over an entire null segment. A locally Kerr past and a smooth conformal change are supported by this state and a designed classical wave map of positive kinetic energy. With $N=10^{36}$ and $\epsilon=10^{-36}$, the mean frame curvature obeys $N\max|R_{abcd}|<6.5\cdot10^{-37}$. The source reaches $.004$ by $t=10^{-5}$, violates both signed budgets by $.25$, and turns the sheet at $t_*\in(.250020,.250031)$ with $D_*>.9998$. Even optimizing the admissible cap requires $A\epsilon>15000$.

This construction uses fine cancellation of large individual stresses, including in its Kerr past. Its matching is local across a spacelike patch. Auxiliary data can enter, and no global regular collapsing body, fixed incoming vacuum, or stable low-fluctuation preparation is exhibited. The [compact comparison](COMPACT.md) checks a different example with $t_*\simeq.250020836459$ and minimal product about $64123.48$. Neither example establishes a daughter universe or resolves the evolution from prescribed rotating collapse.

