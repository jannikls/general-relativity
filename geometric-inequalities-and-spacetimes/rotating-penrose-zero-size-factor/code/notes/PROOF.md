# Combined result and proof

Assume the [exterior hypotheses](SCOPE.md), put $A=4πR²$, $m=M/R$, $j=|J|/R²$. The following is a written proof using the cited HI, Dain–Reiris and boundary mass theorems and the finite inequalities certified in this directory.

\[
\begin{aligned}
 M &\ge R/2+\max\{.622,\ .6401-.245j^2,\ 1-19j^{1/3},\ 1-130j^{1/2},\ 1-6000j^{2/3}\}\frac{J^2}{R^3},\\
 M^2&\ge\frac A{16\pi}+.640100000003\,\frac{4\pi J^2}A,\\
 M &\ge .9503\sqrt{\frac A{16\pi}+\frac{4\pi J^2}A}.
\end{aligned}
\]

## Argument

1. [Weak-flow proof §§1–3](WEAK_IMCF.md) establishes the weighted Gauss identity W1, pairing convergence P and the graph energy measure W2. If $db$ denotes the normalized weak limit of squared logarithmic gradients plus squared horizontal shear, then
\[
 8r^{-1}dm_H=2\,db+(S-a)dt,\qquad db\ge(V+a)dt .
\]
This pays for both limit-leaf dissipation and singular losses. Sections 4–5 establish weighted upper evolution W3 and joint lower evolution W4. Their endpoint arguments use HI monotonicity and blowdown.
2. [Theorem A §§1–3](THEOREM_A.md) conserves Komar flux, charges its square to scalar curvature and the derivative losses to the remaining energy. A two-pass meridian estimate and Cauchy reduce the problem to A3 for every positive maximum orbit radius. The concave lower bounds in §4 and the Arb logs prove the required continuum inequalities. Section 5 independently recovers the constants of the earlier weak-flow note. Section 6 gives $m-1/2\ge(.6401-.245j^2)j^2$ since $j\le1/2$ by Dain–Reiris in vacuum or the stated area input with matter. Section 7 integrates one weight using ten time intervals. It gives $.62215$ for $j\le.316$. At larger spins the boundary Dain inequality $m^2\ge j$ from BKS supplies $.622$. The two ratios at the split give $.9503$ uniformly. This share uses BKS and the linear estimate together. The quadratic floor $.6401$ in isolation would only give $\sqrt{(1+.6401)/2}$ at $j=1/2$.
3. [Theorem B §§1–5](THEOREM_B_SMALL_SPIN.md) assumes $m-1/2<j^2$ and sets $L=\int e^{-3t/2}/\langle x^2\rangle\,dt$. Then $m-1/2\ge Lj^2$, and the integrated remainder $\int r(a+V)\,dt$ is bounded by $8j^2(1-L)$. The return-time and shell bounds B2–B3 and the cutoff moment bounds B4–B6 give B7. Solving first with the full budget and then with the remaining budget gives the three estimates. The other branch is automatic. This proves the maximum in the first assertion. If $j=0$ all assertions follow from HI.
4. For the quadratic assertion use $m^2-1/4=(m-1/2)+(m-1/2)^2$. When $j\le1/160000$ the square-root estimate gives $1-130\sqrt j\ge.675$. Above that threshold, A4 gives the coefficient
\[
 .6401+.0799j^2\ \ge\ .6401+.0799/(160000)^2
 \ >\ .640100000003 .
\]
The increment before rounding down is $.0799/(160000)^2=.00000000000312109375$. The optimized A estimate alone already exceeds .58. At intermediate spin the explicit B estimates add nothing to the linear floor .622.
5. Multiply through by $R$ or $R^2$ and substitute $R^2=A/(4\pi)$. This completes the proof.

## Machine boundary

[Certificate.lean](../formal/Certificate.lean) checks algebra for the flux, graph and Gauss reductions, the two nonnegative forms, kernel loss, profile inequality, exponential integral and integrated lower bound. The declaration combined consumes the variational and time-bin premises and the boundary inequality. The declarations smallSpin, thirdSpin and strongSpin expose the small-spin premises. The application of those implications supplies $s=\sqrt j$, $t=j^{1/3}$ and $z=j^{2/3}$ and proves the analytic bounds. The final declaration combinedFloor joins the mass estimates. The certificate does not construct the graph measure, prove the regularity of a leaf, or formally derive the numerical premises from table bytes.
