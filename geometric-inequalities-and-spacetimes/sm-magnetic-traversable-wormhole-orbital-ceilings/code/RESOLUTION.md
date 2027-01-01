# Resolution and sensitivity

## The 48-node result is reproducible and unstable

The positive-part flux threshold moves through an integration cell as $x$ varies. Counting six fully reflected quark species as a step makes the unsplit integral especially sensitive to node placement. [The independent experiment](src/breakers.py) uses the analytic dipole coordinates, a fixed 128-node path rule, the grid map $h=1-0.999r$ with unit total weight and its main separation grid $x=0.3,0.4,\ldots,4.0$. It changes only the number of flux nodes between runs.

| Unsplit nodes | Last charge in $10^{12}$ | Selected $x$ |
|---:|---:|---:|
| 24 | 5.53332 | 1.2 |
| 48 | 5.40997 | 1.1 |
| 96 | 5.37672 | 1.2 |
| 192 | 5.33962 | 1.1 |

This reproduces the quoted 5.41 without using numerical tracing. Flux nodes that cross a discontinuity can move a sizeable number of entire species in a single step. The $0.999$ rescaling also excises the longest loops. These runs are diagnostics.

[The split calculation](src/continuum.py) uses the entire flux range, brackets both field crossings along each line, splits the flux integral at threshold values and resolves the square-root endpoint by a quadratic substitution. It solves the derivative criterion at fixed $x$, searches for the local maximum on $[1,1.37]$ and finds the charge root. [Raw refinements](evidence/continuum.txt) give the following floating-point estimates.

| Order | Reflected quarks | Current-mass quarks |
|---:|---:|---:|
| 12 | 5.32699192 | 5.34485303 |
| 40 | 5.32699238 | 5.34485363 |
| 96 | 5.32699238 | 5.34485363 |

The effect is about 0.335%, larger than a 0.1% change. These masses are perturbative proxies. Multiplying $m_e$ by 1.38 in the reflected model gives 5.31482. For that model at baseline, the endpoint has $x\simeq1.162$, $d\simeq4.227\,10^{-12}$ m, $\ell\simeq2.092\,10^{-7}$ m and $E_b\simeq872$ GeV. [The interval proof](PROOF.md) is wider and covers every separation, independent of this optimizer.

## Extrema on sampled windows

The [independent scan](src/scan.py) solves for roots of the admissibility residual. At fixed $Q$ the equilibrium $y$ decreases with $d$ because $W$ decreases and each denominator grows. Thus $\ell$ peaks at the upper edge and the free proxy count at the lower edge of a connected window. Time integration is uniform in $d^3$, with 36-point Gauss quadrature. The code only brackets windows from known interior seeds. A missing seed alone cannot certify closure. The [output](evidence/scan.txt) includes two orders and one-at-a-time sensitivity checks.

| Sample quantity | Coarse comparison | Order 32 scan | Approximate charge in the scan |
|---|---:|---:|---:|
| Largest separation (m) | $5\,10^{-12}$ | $5.41\,10^{-12}$ | $4.25\,10^{12}$ |
| Largest optical parameter (m) | $1.1\,10^{-6}$ | $1.08\,10^{-6}$ | $10^{11}$ |
| Longest optical crossing (s) | $1.2\,10^{-14}$ | $1.13\,10^{-14}$ | $10^{11}$ |
| Longest dipole lifetime inside the window (s) | 900 | 886 | $2.48\,10^9$ |
| Largest slow count estimate (bits) | $1.7\,10^{13}$ | $1.944\,10^{13}$ | $4.50\,10^{12}$ |
| Integrated count proxy (bits) | $5\,10^{30}$ | $3.93\,10^{30}$ | $4.07\,10^9$ |

The absolute slow count claim fails even without numerical maximization by the [one-level witness](BIT_AND_ANEC.md). The count column uses a Chernoff upper estimate. The coarse comparison integrates this proxy using a 14-point logarithmic trapezoid with repeated replenishment. That assumption warrants caution. Multiplying the fluctuation cut by $1/3$ or 3 changes the sampled longest lifetime to about 392 or 2028 s. The smooth estimates can be useful without being global bounds. In particular no lifetime to merger is guaranteed against fragmentation, radiation into the throat, a change of state or loss of the support mechanism.

## Physical consistency checks

* **Broken-phase continuation.** The aligned W mode would be grossly unstable at the quoted small mouth if the whole flux remained electromagnetic. Restoring hypercharge changes the charged vectors. It does not prove that the two mouths can be matched through the corona.
* **Minimal flux.** At odd charge the scalar BF condition loses one unit. At unit charge $D=12$. Small charges also invalidate a large-flux matching expansion. The isometry argument only fixes the local null contraction on the product. It cannot certify the coefficient, the sign of the full stress, a neutral gap, or suppression of all boundary effects.
* **Orbital forcing.** The energy minimum fixes a static curvature, with no coupling of a rotating tidal field to the clock mode specified. For a rotating traceless tidal tensor $E_{ij}\propto 3n_i n_j-\delta_{ij}$, the direct spherical projection vanishes because $\int \hat r_i\hat r_jd\Omega=4\pi\delta_{ij}/3$. The quadrupole has harmonics $0,\pm2\Omega$. An additively driven oscillator with frequency $1/\ell$ resonates at $2\Omega\ell=1$ if that drive couples, while parametric modulation has its first band near $\Omega\ell=1$. Both can have the same static energy. Neither determines the physical matrix element, damping or leakage. This precludes identifying the imposed cut with a computed instability.
* **Two-mouth condensate.** On undeformed lines a relative minimum-field error bounded by $\delta<1$ would bracket the sharp fraction between $[1-u/(1-\delta)^{1/3}]_+$ and $[1-u/(1+\delta)^{1/3}]_+$. At $u=9/13$ the lower bound is positive for $\delta<1-(9/13)^3$. No such error bound or preservation of flux labels follows from a single-hole solution. The proof uses the stipulated field exactly.
* **Channels.** Near-unit transmission for massless charged fermions supports the mechanism. Other perturbations can have nonzero transmission. The claim that only fermions can ever pass is stronger than the scattering evidence. Neither a transported macroscopic object nor an operational communication protocol follows.
* **Global issues.** At $\kappa=1$ the transit spans half an orbit at the edge. A globally stationary spacetime or an adiabatic approximation with a small remainder does not follow. Metastability in MMP's canonical comparison is distinct from a dynamical decay rate. Holding or driving the mouths externally changes the result.

## Computational rejection tests

All 30 changed Lean conclusions produce errors in their own proof spans. No import failure counts as a rejection. The consolidated negative run changes one statement per independent proof. The clean run has no errors or nonstandard axioms. [Diagnostics and substitution list](evidence/lean/lean.log) include the actual errors.
