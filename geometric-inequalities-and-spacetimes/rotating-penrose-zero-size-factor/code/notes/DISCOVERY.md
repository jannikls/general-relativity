# What changed in the argument

The earlier weak-flow note of 30 December 2026 and a related weighted-flow study are antecedents of this calculation. The six older tables are reproduced in full in this collection.

The improvement is in the mass estimate. It does not by itself give a corresponding improvement in the pure flow-radius estimate. Two leaves with the same axial moment can have very different logarithmic mean-curvature gradients and shear.

| Step | Retained information | Outcome |
|---|---|---|
| Earlier weighted flow | Weighted curvature remainders after discarding a square | .43 linear, .43343 quadratic, .928882 mass share |
| Earlier weak-flow note | Charge the mixed derivative to the existing Geroch gradient and shear budget | .533, .58, .9417 |
| New profile near the axis | More logarithmic intervals at small $x$ and a joint optimization of height and slopes | .5801 linear even with the worst spin frozen |
| Decaying derivative cost | $u=j^2 e^{-2t}$ instead of its maximum | .6401 quadratic without the boundary mass estimate |
| Fixed weight, ten time bins, BKS | Equal fractions of the time measure and the boundary spin estimate | .622 linear, .9503 mass share |
| Small-spin analysis | Tail error quadratic in spin and leftover energy proportional to $1-L$ | Explicit constants for $1/3$ (already qualitative in the earlier weak-flow note) and the improved powers $1/2,2/3$ |

## Three observations

**Concentration can be measured.** The approximating graph shear need not converge in norm. On the singular part of the time measure its contribution together with the gradient energy equals half of $8r^{-1}dm_H$. This is precisely where a lower bound on limit-leaf dissipation alone would be insufficient.

**One profile works at many effective spins.** Changing the weight itself between time intervals would introduce additional boundary terms. Only the lower estimate of its kernel changes in the ten-bin proof. For the zero-spin profile a global linear bound on the loss integrates exactly. The finite certificate proves the selected result without assuming a global maximizer.

**Small curvature and large orbits require different estimates.** A cutoff ramp with $p_0^2\le4 f_0$ turns the transport error into $\sqrt{qa}$. A future zero then bounds the tail by the energy. The cubic cutoff controls the omitted low-curvature moment using its own derivative. Finally, the flux term has already used part of the available energy, so the shear transport estimate improves when the spin integral is near one. This produces the two-thirds power in the coefficient.

The method leaves a gap to the Kerr value for finite spins. The closest competing claim is addressed in the [priority update](PRIORITY.md). The analytic arguments requiring the most scrutiny are the joint evolution and the measure identity.
