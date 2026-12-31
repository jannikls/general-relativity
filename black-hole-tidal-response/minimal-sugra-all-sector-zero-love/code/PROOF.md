# Proof guide and reproducibility

## What the proof assistants actually check

The successful [Lean run](logs/results.txt) used Lean 4.37.1. There are **99** named theorems with printed axiom reports. No admitted or custom axioms are required. The reports use only the standard subset of `propext`, `Classical.choice` and `Quot.sound`. The 24 expected failures are separate from the successful development.

| Files | Count | Mathematical statement |
|---|---:|---|
| [Radial1](lean/Radial1.lean), [2](lean/Radial2.lean), [3](lean/Radial3.lean), [4](lean/Radial4.lean) | 16 | Four polynomial jet identities per row |
| [Cap](lean/Cap.lean), [Sources](lean/Sources.lean) | 32 | Endpoint factorizations and leading-power decompositions |
| [Minors](lean/Minors.lean) | 13 | Twelve two-row minors and Laplace sum |
| [Full](lean/Full.lean) | 3 | Direct determinant, bounded singular coefficient and finite-family version |
| [Physics](lean/Physics.lean) | 19 | Nondegeneracy, gamma evaluation, matrix algebra, associated equations, flux, shift, mass and error identities |
| [Breaker](lean/Breaker.lean) | 16 | Nontrivial unit-source recursion steps and the two negative signs |

For a field \(f\) the jet symbols are \(f_j=r^{2+j}\partial_r^j(c_i f)\). The row scales \(c_i\) are \(2L^2bs,6Lb^2s,2Lbs,6Lb^2s^2\). The indeterminates \(P,J,K,T\) in the radial files represent the scalar and three derivatives. Substitute \((DP')'-LP=0\) and its derivative. Lean checks the linear combinations over arbitrary reals. In the source files one substitutes \(P=r,J=\ell\) to avoid a negative power. Degree bounds and the map from the action to these expressions are checked in Python and explained in [the derivation](SUGRA_MAGNETIC_ZERO_LOVE.md).

The matrix lemma takes an invertible source matrix, the vanishing cap log combination and the response matching equations as premises. The gamma lemma evaluates mathlib's totalized expression at integers. The analytic limit follows separately from the simple poles of gamma and regularity of both transfer matrices. The all-centres lemma starts at the bound on each singular coefficient. This is a mixed analytic and formal certificate. Tensor calculus, endpoint theory, global harmonic extension, asymptotics, the definition of the SUSY observable and the PDE energy estimate are not formalized end to end.

## Equal-rod proof for the even modes

[even.py](src/even.py) searches for polynomials \(A(x,y)+S B(x,y)\) in the quotient \(S^2=x^2+y^2-1\). The derivatives of \(S\) are \(x/S,y/S\). Multiplying by \(2S^3Y\) clears denominators. A rational nullspace gives [the solutions](logs/even.log). For example, up to scale the \((3,2)\) solution is
\[
 y[3Sx^2-S-15x^3 y^2+12x^3+9xy^2-8x] .
\]
For \((2,2)\) one obtains \(Sx-3x^2y^2+2x^2+y^2-1\). Each [integer list](src/even.jsonl) is \([\ell,m,[(i,j,k,c),\ldots]]\), meaning \(\sum c x^i y^j S^k\). The second implementation in [replay.py](src/replay.py) uses \({\cal L}_0 S=2(x^2-y^2)/S\) and recomputes \(2SY{\cal L}\) coefficient by coefficient with Arb. All resulting balls are exactly zero. The top \(y^\ell\) coefficient is nonzero and \(i+k\equiv\ell\pmod 2\). Angular regularity plus the leading equation selects the indicated associated harmonic.

The functions are analytic in the three endpoint distances on the physical orbit space. Near a junction those distances are smooth in the two squared polar radii. At the outer axes the regular indicial power is \(Y^{|m|/2}\), enforced by the polynomial solutions and the equation. At \(x=1\) no logarithm occurs. The solutions therefore belong to the regular branch. In the degree-four sector any independent lower degree-two tide can be subtracted using the degree-two solution. The remaining even radial series cannot contain the diagonal odd relative power. Uniqueness follows from the positive energy of the difference with homogeneous boundary data. At \(m=0\) fix the additive constant as part of the source data.

## Odd modes with an error bound on the continuum solution

Let \(Y=1-y^2,\ t=S/x,\ V=m^2(1+1/t)/(2Y)\). Integrals below use \(dx\,dy\) on \(1<x<\infty,-1<y<1\). Write \(A=-{\cal L}\) and
\[
 a(f,f)=\int [(x^2-1)f_x^2+Y f_y^2+V f^2].
\]
On the finite-energy completion this is positive and controls the \(V\)-weighted norm. Regular rods have zero flux. At the middle joint \(S=0\), \(1/S\) is locally integrable in this measure. One can first remove a small neighbourhood and then take its radius to zero. The functions used below have finite interior energy, and no distributional source on the rods or junction. The finite-energy correction is uniquely defined by Riesz representation because the residual has finite \(V^{-1}\)-norm. Smooth elliptic regularity in the underlying rod charts gives the regular scalar.

Use \(H=Y^{m/2}p(y)\), with \(p=1,y,1,y^2-1/5\) for \((1,1),(2,1),(3,3),(3,1)\) respectively. Use the trial source
\[
 P=H\left(x^\ell-\mathbf1_{\ell\ge2}\frac{4\ell(\ell-1)+m^2}{4(4\ell-2)}x^{\ell-2}\right).
\]
The coefficient cancels the order \(x^{\ell-2}\) forcing when needed, since \(V-m^2/Y=m^2/(4x^2)+O(x^{-4})\). No independent lower growing harmonic is added. Then \(r={\cal L}P\) decays at least as \(x^{-1}\), and \(\Phi=P+u,\ Au=r\).

Green's identity on \(x<R\) gives \(\int\Phi{\cal L}P=\int_{x=R}(R^2-1)(\Phi P_x-P\Phi_x)dy\). Discard divergent powers at \(R\to\infty\). Matching equal angular harmonics gives the Wronskian factor \(D_\ell=(2\ell+1)\int H^2dy\). Pure source products have no constant term by parity. For \((3,1)\), a possible lower decaying dipole at \(x^{-2}\) is orthogonal to \(H\), including its next coefficient at \(x^{-4}\), since the first correction to the angular potential is angle-independent. Equivalently project the exact equation on \(H\) and solve the scalar Euler expansion through \(x^{-\ell-1}\). The first angular mixing is at \(x^{-4}\). It cannot force a resonance at the desired order. Hence
\[
 D_\ell K=\operatorname{FP}\int P r+a(u,u).
\]
For **any** finite-energy approximation \(f\) to \(u\), put \(h=r+{\cal L}f\). Then
\[
 B=\operatorname{FP}\int P r+2\int f r-a(f,f),\qquad
 0\le D_\ell K-B=a(u-f,u-f)
 \le\int h^2/V\le\int h^2\,Y(2t-t^2)/m^2.
\]
The first bound follows by weighted Cauchy–Schwarz applied to \(a(u-f,u-f)=\int h(u-f)\). The second follows from \(t^2(1-t)\ge0\). This last integral includes the full tail and the joint. There is no mesh or truncation assumption about the omitted solution.

### Evaluation of the residual integrals

[moments.py](src/moments.py) uses \(f\) in the span of
\(Y^{m/2}x^{-2+(\ell\bmod2)-i}y^{(\ell-m)\bmod2+2j}t^a\)
with \(0\le i<14,\ 0\le j<7,\ a=0,1\). There are 196 coefficients. Solving the finite energy system only chooses a trial function. Its dyadic midpoints are used for both bounds, so even an inaccurate solve cannot invalidate the inequality. The derivative identities follow from the product rule and
\({\cal L}_0 t=2Y/(x^2t)-2t/x^2\).
A separate symbolic check in [weyl_verify.py](src/weyl_verify.py) tests the residual implementation.

After products the moments are \(\operatorname{FP}\int x^n y^{2k}Y^u t^a\) with \(a\ge-1\). Expand \(t^2=1-Y/x^2\) finitely to leave 1 or \(1/t\). For the first case integrate powers directly. For the second, the central binomial series and the beta integral give
\[
 \sum_{j\ge0}'\frac{(2k)!}{2\cdot4^k k!}
 \frac{\prod_{i=1}^{u}(j+i)}
 {(j-(n+1)/2)\prod_{i=0}^{u+k}(j+i+1/2)} .
\]
A prime drops the \(x^{-1}\) term, whose finite part at lower limit 1 is zero. Only finitely many growth terms need subtraction. The remaining series is absolutely convergent by the rational expression, justifying the integration at \(t=0\). Partial fractions reduce simple-pole differences to rational shifts and \(-2\log2\), and double half-integer poles to \(\pi^2/2\) plus rational shifts. This gives exact rational triples, evaluated with Arb. The finite parts for (1,1) and (2,1) reproduce 0 and \(-23/11520\) within the logged balls. The sign enclosures in [the table](TWO_CENTER_AND_DOUBLE_BUBBLE.md) are wider than the logged endpoints.

## Reproduction

See [instructions](README.md) for all checks and the second implementation.
