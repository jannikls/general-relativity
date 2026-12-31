# Two tests that would close the open steps

## 1. A finite, one-sided integral for global spin exclusion

Use the stationary $F$ of [SPIN](SPIN.md), with $T=gF$, $g>0$. Work at fixed $\chi=a\omega$ in the notation of [DERIVATIVE](DERIVATIVE.md). Prove the following inequality for spin $u$ on each of the 20 intervals $[a,b]$ in the [table of targets](evidence/chords.tsv), with its indicated sign $s$. A single sufficient target is
\[
 \boxed{
 s\sum_{\ell=0}^{89}\int_{10^{-100}}^{53}
 \partial_u^2 f_{\ell+1/2,\chi}(u)\,d\chi\ \le 1.67 .
 }
\]
Only the left side of the zero uses $s=+1$. The right side needs a **lower** bound on the second derivative of $F$. One may replace $1.67$ by the last column of the table minus $10^{-8}$ on the corresponding cell. [WIDE](WIDE.md) proves the uniform error below $10^{-8}$ for passing from this finite integral to $sF''$. Its crude upper bound on the whole absolute sum is far too large to decide this target.

**Why this suffices.** The function $q=sF$ has certified positive lower margins $m_a,m_b$ at both ends by [grid.py](grid.py) and [spin.py](spin.py). If $q''\le C$ then
\[
 q(u)\ge m_a\frac{b-u}{b-a}+m_b\frac{u-a}{b-a}-\frac C2(u-a)(b-u)
\]
by subtracting the right side, which has second derivative $C$, and using concavity. Strict positivity holds if
\[
 C<\inf_{a<u<b}\frac{2}{b-a}\left(\frac{m_a}{u-a}+\frac{m_b}{b-u}\right)
   =\frac{2(\sqrt{m_a}+\sqrt{m_b})^2}{(b-a)^2}.
\]
The minimum follows by setting the two scaled inverse distances equal after taking square roots. The formula is sharp given only these margins and an upper curvature bound, since the quadratic itself touches zero at equality. The table rounds the two radicals down and then takes a strict lower decimal threshold. The smallest entry is $1.6798899$ between $.86196985954$ and $.87$. The table together with the local derivative bracket covers $[.80,.99]$ exactly. **The displayed integral bound remains open.** A proof would settle uniqueness there. Global monotonicity of $T$ is already disproved.

A weaker option preserves further signed cancellations. Put
\[
 G(u,v)=\frac{(\min(u,v)-a)(b-\max(u,v))}{b-a}.
\]
Piecewise integration by parts gives $q(u)=$ its endpoint chord $-\int G(u,v)q''(v)\,dv$. Thus a direct upper bound for the signed integral of $sF_c''$ against $G$, plus $10^{-8}(u-a)(b-u)/2$, strictly below the lower chord suffices. Here $F_c$ is the finite sum in WIDE. Use of a different Taylor center for each spin cell is legitimate. Keep the two thermal terms and the converted-wave interference in one numerator, certify the exterior determinant before dividing and bound derivatives of the matching error as well as derivatives of the finite wave. Fitting a polynomial to the grid alone leaves the error undetermined.

## 2. A closed estimate on a specified reacting solution

Use $M=10^{38}$, spin $.90$, $h=.001$, $D(0)=1$, $D'(0)=-h$, $t=\lambda/L$, $L=2(1-\sqrt{.19})M/999$, $-U\cdot\ell=1$, and $\beta=-F(.90)/M^2$. The new input required is a **specific** regular rotating collapse with classical matter action, a prescribed positive incoming covariance, fixed gravitational couplings, and a prescription for selecting the reacting solution. The matching patch must determine the segment or be supplemented by all entering data. Impose the frame cap $N\max |R_{abcd}|\le\epsilon\le1$ on a positive-distance prefix through $T\le1$.

For product $p$, set $B=N\beta p/\epsilon$, $K=4\epsilon L^2/N$ and $t_c=1-\sqrt{B/K}$. There is no early interval when $t_c<0$. Otherwise one sufficient lemma is
\[
 \sup_{0\le t\le\min(T,t_c)}
 \frac{\epsilon(1-t)^2}{N\beta}
 \left[-4\pi L^2\left(T^{\rm cl}_{\ell\ell}+
       \sum_i\langle T^{(i)}_{\ell\ell}\rangle_{\rm ren}\right)
 +\tfrac12 L^2 H_{\ell\ell}-\tfrac12\|\sigma_k\|^2\right]\le p ,
\]
where $H$ comprises any extra geometric terms on the left side of Einstein's equation and $k=L\ell$. This identity follows by the null projection on the same spacetime. The targets $p=117.2502$ and $p=250.98407$ close the signed and direct velocity tests respectively by [OPTICS](OPTICS.md) and [LEAN](../README.md).

For minimal free massless fields, the stated subtraction, $H=0$ and classical null energy, [DATA](DATA.md) gives a sufficient initial-data route. Bound the evolved metric and parallel boost in synchronous boxes. Enclose the subtracted Cauchy covariance norm $U_0$ and the two geometric wave defects $U_x,U_y$ there. It suffices to prove
\[
 \sup_{\rm early}\epsilon(1-t)^2\nu^2 b^{-3}
  (G^2 U_0+G U_x+U_y)\le 1200
\]
for $p=250.98$, or $560$ for $p=117.2502$. If the norm test is too costly, only the negative longitudinal part of the mixed derivative is dangerous. The packet family in [REACTING §4](REACTING.md) shows exactly which correlations must be limited by the physical data. Pointwise Hadamard regularity and a bound on mean curvature do not give this control.

The less restrictive signed target from original is still available. At $B=N\beta$ use the same $t_c$ and prove the supremum of the primitive of $f-B/(1-t)^2$ on the early interval is at most $.00062099201136$. The cap controls every subsequent prefix. A failed upper test alone does not prove a turn. A turn requires positive $D$ and an actual crossing of $\int_0^t fD=h$. A universe-creation claim would additionally need both expansions on closed sections, continued evolution, control of fluctuations and stability, and the global causal relation to the parent.
