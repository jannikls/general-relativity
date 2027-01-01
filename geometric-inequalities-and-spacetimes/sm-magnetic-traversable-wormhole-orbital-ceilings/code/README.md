# Magnetic wormhole ceilings under an orbital constraint

**Jannik Schilling · 1 January 2027**

This archive accompanies *Orbital ceilings in a four-dimensional model of magnetic traversable wormholes with Standard Model matter*. It treats a flat point-dipole exterior, prescribed transmission barriers, finite return length, a regular one-loop hypercharge branch and an imposed orbital tolerance $\Omega\ell\le\kappa$. These conditional scales do not establish an exact Standard Model ceiling.

| Question | Result |
|---|---|
| How much flux? | At $\Omega\ell\le1$, the sharp approximation gives $5.2801262\times10^{12}$ with reference inputs and $5.2826429\times10^{12}$ with updated central inputs. In the finite-length dipole model **$5.31\times10^{12}\le Q_{\rm sup}<5.38\times10^{12}$** for either central set. |
| How large? | The reference mouth radius at the finite-model supremum lies between **$3.6756$ and $3.7243$ in units of $10^{-22}$ m**. The isolated corona extends to picometer scales. |
| How fast? | Local null signals travel at $c$. The model's effective ratio of separation to optical transit time satisfies **$d/(\pi\ell)<0.430$** in light-speed units. At the sharp approximation's maximum charge it is about $6.45\times10^{-6}$. |
| How many states? | $0.80268225$ is an upper coefficient in **bits per unit central charge**. The logarithm of the number of free-loop states at one allowed occupation exceeds $1.8202\times10^{13}$ bits under the empty-orbit rule. Retesting the loaded orbit bounds the count below $8.8944\times10^{12}$ bits centrally and $8.916\times10^{12}$ bits in the box. Neither result is an operational capacity. |
| What about W condensation? | A broken electromagnetic vacuum at such fields is unstable. In a restored hypercharge throat the W carries no hypercharge. The actual two-mouth condensate remains unsolved. |
| Do positivity or energy conditions rule it out? | The tested EFT inequalities leave both signs for the stiffness shift. The flaring radial solution needs negative averaged null energy on a chronal path. QFC equality needs independent entropy data. |
| Can it spin? | A passive, undriven system has a stationary intrinsic spin obstruction. This leaves orbital motion open. |

The most consequential uncertainty is dynamical. [Maldacena, Milekhin and Popov](https://arxiv.org/abs/1807.04726) require $\Omega\ell\ll1$. Setting the tolerance to 0.1 lowers the sharp charge to $1.428785\times10^{12}$ with updated inputs. The forced orbital response and damping remain open. The charge range above tests a chosen tolerance and a specified field profile. It is not a prediction of a physical instability threshold. [PDG 2026](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-standard-model.pdf) provides experimental inputs with uncertainties. Across the documented sensitivity box the continuum enclosure widens to $[5.28,5.40)\times10^{12}$.

## Reading guide

* [Main findings, EFT variation and stationary spin](RESPONSE.md) and [input tables, sharp optimum and inspiral](MODEL.md)
* [Electroweak branches, mode counting and Schwinger effect](EW_W_BOSON_CORONA.md)
* [Loop spectrum, loading, backreaction and null tests](BIT_AND_ANEC.md)
* [Interval proof over all separations and the speed bound](PROOF.md)
* [Grid failure, sensitivity and unresolved dynamics](RESOLUTION.md)
* [Literature search](PRIORITY.md) and [verification and replay](SCOPE.md)

## Reproduction

First authenticate the archive against an independently obtained trusted digest. Run the following in the extracted directory with Python 3.12 and its standard library.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B src/test_release.py
~~~

The verifier works offline. It recomputes rational results, checks interval intersections and inspects saved proof diagnostics. The third command tests 62 altered copies or states, optimized execution and unknown options in temporary storage. It removes its scratch copy on completion. See [computational scope and replay](SCOPE.md) for fresh builds, dependencies, evidence conventions and the limits of these checks.
