# Page-time spin and relevance to accretion

The evaporation note, §4.3, gives the reference comparison. Its last tabulated initial spin is 0.998. **0.441 is the rounded value for the full massless field count at that initial spin.** The photon, graviton and three-Weyl case gives 0.27514. The same note gives the larger extrapolated ceiling 0.443 in its summary.

## Independent calculation

For an isolated hole put \(\dot M=-f/M^2\), \(\dot J=-ga/M\), \(\dot S_{rad}=H/M\) and \(D_J=g-2f\). Use \(s=\sqrt{1-a^2}\) as the clock. Then \(\dot s=(1-s^2)D_J/(s M^3)\). For \(R=S_{rad}/M^2\) the Page proxy is the first equality
\[
 R'=\frac{s(H+2fR)}{(1-s^2)D_J},\quad R(s_0)=0,
 \qquad R=2\pi(1+s).
\]
This is the thermodynamic crossover for an initially pure hole with the chosen radiation subsystem. Saddle dominance remains open. [Perez-Gonzalez, Fig. 4](https://arxiv.org/pdf/2502.04430#page=9) already treats Kerr Page evolution with Standard Model fields and gravitons, including superradiant area growth. The comparison here uses a specified free-field rate fit.

The [independent rates](evidence/rates.txt) are decimal piecewise cubics in \(s\) obtained from 31 sampled spins, with the first piece extrapolated to zero. On each row the first two numbers give the segment boundaries. The remaining triples of four coefficients describe \(f,g,H\) in descending powers about the left boundary. [transfer.cpp](src/transfer.cpp) uses Arb intervals for each step. Write \(R'=AR+B\). For step \(h\) use the hull between \(R_0\) and \((R_0+hB)/(1-hA)\) with interval coefficients to enclose the trajectory. The propagation adds the linear increment at the left endpoint and the interval Taylor remainder \(h^2[(A'+A^2)R+AB+B']/2\). Steps split at knots. Only a contiguous initial sequence of steps certified below the Page target advances the lower time bound. Positivity of the rate functions and \(D_J\) is checked. An upper right-end value below the left Page target excludes a crossing throughout the step by monotonicity of R. A lower value above the right target proves that the continuous trajectory has crossed.

| Fields | \(a_0=0.9\) | \(a_0=0.998\) | \(a_0=1\) formal limit | Polar onset estimate |
|---|---:|---:|---:|---:|
| photon + graviton | [0.05533, 0.05534] | [0.07096, 0.07098] | [0.07147, 0.07149] | 0.87175 |
| light | [0.24260, 0.24264] | [0.27511, 0.27515] | [0.27599, 0.27603] | 0.89535 |
| full | [0.36648, 0.36653] | [0.44068, 0.44075] | [0.44246, 0.44252] | 0.93111 |

The intervals enclose the fitted first equality. The value .441 applies to the full mixture at initial spin .998. The extrapolated start at one gives about .44250. The raw [Arb outputs](evidence/darwin.transfer.512) and the [floating cubic and shape-preserving interpolation comparison](evidence/diagnostics.txt) distinguish integration and model error. The exact extremal initial state lies outside the adiabatic derivation. Its column is a defined extrapolation.

For fixed fitted rates the ordering with initial spin is analytic. At a later start in \(s\), the solution from an earlier start already has positive R. Their difference subsequently evolves by the positive exponential of the integral of A. Thus the earlier start reaches the Page target at smaller or equal \(s\), giving the larger Page spin. Starts beyond that crossing have smaller initial spin already. This comparison applies on the positive spin-down branch. Scalar-only evaporation is different and was excluded from this argument.

For \(a_0=0.998\), the numerical fractions of Page time elapsed by the downward passage through each mixture's own **polar** onset are 0.00782, 0.03235 and 0.08680 respectively. Using a common 0.8731 for all three changes the latter two comparisons. Within this isolated model, a hole starting at .998 traverses the fitted window well before this thermodynamic crossover.

## Accretion

A thin radiating disk can spin a hole up toward 0.998 in [Thorne's idealized model](https://articles.adsabs.harvard.edu/pdf/1974ApJ...191..507T). High inferred spins in binaries can exceed the nominal switch, as in [Zhao et al. on Cygnus X-1](https://arxiv.org/abs/2102.09093), with important [spectral-model dependence](https://iopscience.iop.org/article/10.3847/2041-8213/ad43ed). These are comparisons of dimensionless spin only. An astrophysical accretor has incoming radiation, matter entropy, external torques and a different horizon history. Its age does not establish that it has passed a Hawking Page time. One would need the state of the incoming matter and its correlations with the selected radiation, both entropy derivatives and a new horizon solution. No present-day observable protrusion follows from a high inferred spin.
