# Attempts to break the conclusions

## 1. Which number fails first?

Fix $M,L,h,\beta$ and $E_2$ as in [OPTICS](OPTICS.md). Write $p=A\epsilon$, $C=4\beta L^2$ and $Q=.00068417663936$. The total envelope impulse is strictly less than $2\sqrt{Cp}$. The all-count signed test therefore holds at $p_s=Q^2/(4C)$, which lies in
\[
 [117.250209302800910,\ 117.250209302849477].
\]
The following example brings the infimum of products violating the original signed test within $10^{-21}$ of $p_s$. It also shows why the larger velocity threshold is useful.

Take $\epsilon=1$, $N=10^{49}$, $f=E$ the comparison envelope, $B=NA\beta$, $K=4L^2/N$ and evaluate at $t=1-\delta$, $\delta=10^{-50}$. At $p_s\le A\le118$ the test envelope is already on its constant part there, while the reference $E_2$ is still inverse-square. Indeed $K\delta^2<B<K$ and $L^2\delta^2>100\beta$. The excess over the budget is exactly
\[
 \int_0^{1-\delta}(f-E_2)-Q
  =2\sqrt{CA}-Q-B-K\delta-100\beta(\delta^{-1}-1).
\]
The total cost of the last three terms has magnitude below $3\cdot10^{-28}$. With $A=p_s+10^{-21}$ the gain $2\sqrt{CA}-Q=4C\,10^{-21}/(2\sqrt{CA}+Q)$ is larger. For **$A=117.25021$** the excess lies between $2.0340\cdot10^{-12}$ and $2.0342\cdot10^{-12}$. The nonnegative forcing gives $D\ge1-ht$ by positive Volterra iteration, and [the no-turn theorem](../README.md) still gives strictly negative velocity. This example violates the signed test while satisfying the early and cap hypotheses. [optics.py](optics.py) checks the strict comparisons. The warped metric in OPTICS works with this count and cap as well.

At $A=250.98407$ the all-count velocity proof survives. At **$A=250.98408$**, $N=\epsilon=1$, the solution with $f=E$ has a positive minimum and a velocity zero strictly before 1. The computation keeps $\delta=1-t$ as a separate variable. Both $1-1.7360\cdot10^{-82}$ and $1-1.7356\cdot10^{-82}$ round to the same binary64 number. The velocity signs at those offsets are opposite by [the exact calculation](verification.log) and [the Lean proof](../formal/Sharp.lean). The metric realizes the optical hypothesis, with no demonstrated state generating this envelope.

## 2. Try to replace every prefix by the terminal integral

Set $N=\epsilon=1$. Take continuous $f=.004$ to $.26$, interpolate linearly to $-.004$ at $.30$ and keep it there. Its integral is $.004(.26-.70)<0$. Subtracting $E_2$ can only decrease this terminal value. The cap allows the whole profile. The Volterra operator for the linear part has sup norm at most $.004$, giving $\sup|D|\le1/(1-.004)$ and $D\ge1-h-.004/(1-.004)>.99$. Thus $D'(.26)\ge-h+.26\cdot.004\cdot.99>0$. An early turn evades the terminal check. This proves the prefix condition in the Wronskian argument is consequential.

## 3. Try to derive the early hypothesis from regularity and the cap

The following three examples use different freedoms. The last two have $N=10^{36}$ and the matched initial slope.

| Example | Component curvature test | First velocity zero | What it tests |
|---|---|---|---|
| Positive envelope at $250.98408$ | $N\max\lvert R_{abcd}\rvert\le1$ | $1-t_*\in(1.7356,1.7360)10^{-82}$ | Optical sharpness |
| [Compact product](COMPACT.md) | $N\max\lvert R_{abcd}\rvert<3.137\cdot10^{-37}$ | $t_*\in(.25002083645,.25002083647)$ | Anisotropic vacuum stress with a compact direction |
| [Locally matched axis](REACTING.md) | $N\max\lvert R_{abcd}\rvert<6.5\cdot10^{-37}$ | $t_*\in(.250020,.250031)$ | Smooth squeezed-state covariance and tuned positive classical stress |

In the compact model the null anisotropy comes from the twisted pairs. The least product exceeds $64123$ even using the smallest admissible frame fraction. Varying the rate, circumference and cosmological constant together lowers the infimum for turns before one to the interval $(4010.39070425,4010.39070426)$. This optimization allows a change of couplings. It gives no instability analysis.

In the axial example the total source vanishes in a Kerr past neighborhood by cancellation. It rises smoothly to the defocusing value $.004$ by $t=10^{-5}$. The required $A\epsilon$ exceeds $200000$ with the stated $\epsilon=10^{-36}$, and still exceeds $15000$ after optimizing the cap. By $.25$ both the additive early test and the fixed signed test fail. The construction checks the wave-map and Einstein equations locally. The spacelike matching patch need not determine the entire ray, the state uses auxiliary data, and the classical action is chosen to accommodate the desired cancellation. This leaves the global collapse problem open. Mean curvature control also leaves individual stress, noise, derivatives of curvature and stability uncontrolled.

For a prescribed physical model the logical test goes both ways. A high upper bound in [DATA](DATA.md) could reflect a large redshift, a shrinking chart or an overestimate in the energy inequality. Such a bound alone gives no positive lower bound on $f$. A state or geometry calculation would have to exhibit an actual violation or turn.

## 4. Try to break the spin certificate

* **Contaminate the finite integrand.** Three edits reverse respectively the interference sign, the inner subtraction and the exterior matching phase. On the center $\ell=1,j=54$ panel all nine changed runs across the three hosts give disjoint intervals from the unchanged control. Each variant itself passed paired release and checked execution. Agreement of two builds cannot establish the choice of physical formula. The derivation is in [FLUX](inputs/FLUX.md).
* **Contaminate the records.** Missing, duplicate, wrong-exponent, wrong-index and reversed-endpoint rows fail independently of the manifest. The first run's interrupted logs are never treated as complete. Exact key reconciliation is required. Three of the new value intervals differ in the last places between architectures. All overlap. [The release guide](../README.md) records the aggregation rule.
* **Remove a sign or force a center sign.** The center interval straddles zero. Only the flank signs are needed. A point enclosure, even if it had a sign, would give no derivative control. The fifth-derivative proof includes the full sum including small frequencies, uses a vanishing determinant before division by frequency and explicitly bounds the derivative of the interpolation remainder.
* **Extend monotonicity to the broad range.** In units of $10^{-6}$ the normalized $T$ intervals at $.87,.90,.95$ are respectively $[-1.060575,-1.019168]$, $[-2.336902,-2.310733]$ and $[-.822224,-.813194]$. Both global monotonic directions fail. This does not imply a second zero.
* **Infer continuum signs from smoothness.** As a test of the inference, replace a smooth scalar curve between $.88$ and $.89$ by an interpolation to a positive constant on a central subinterval using a smooth compactly supported cutoff equal to one there. This is obtained with the flat step of REACTING §1 on each side. All sampled data, the entire local bracket, and the short grid neighborhoods stay unchanged, but two additional crossings occur by continuity. The modified curve is only a counterexample to interpolation from those data. There is no evidence it solves the scattering equations. The remaining estimate must use those equations, for example via [the open estimates](QUESTIONS.md).
* **Alter the formal claims.** The 54 original edits and 23 additional controls for 67 polar theorems were rejected live, including an increase of the no-turn product to $250.98408$ and a decrease of the sharpness example to $250.98407$. Rejection of a proof after an edit need not refute the new proposition. In this pair the mathematical witnesses settle the distinction independently.
