# Tests designed to fail

## Claim checks

| Proposed inference | Result |
|---|---|
| A scalar first protrudes at the poles near .873 | Rejected by the two appendices, independent spin scan and direct finite modes. The fitted scalar source stays strictly inside the AH across the disputed interval. |
| A factor of 345 in peak gain predicts a comparably large shift | Rejected by the mode balances. Pure spin two shifts onset by about −0.0172 relative to photons plus gravitons. |
| No classical superradiance implies no negative fermionic entropy contribution | Rejected by the sub-synchronous Weyl channel. |
| A nonnegative generalized current and an area switch determine the protruding angle | Rejected by the [same-area redistribution](DISCOVERY.md). |
| .441 bounds even the formal extremal start with all free fields | Rejected for the fitted Page ODE. From .998 the model does give about .44071. |
| A large observed spin identifies a post-Page island | Unsupported. The relevant subsystem, quantum state and horizon evolution change under accretion. |
| Increasing Arb precision alone certifies the physical threshold | Rejected. Input modeling and truncations dominate. |

## Live Lean controls

The [map](evidence/mutation_map.tsv) gives the generated line number, test name, namespace, original theorem and replacement. [The generator](src/mutate.py) applies each replacement to the declaration only and preserves the proof. It makes 32 renamed positive controls and 32 variants, importing compiled unaltered modules for prerequisites. This avoids failure of a prerequisite triggering a downstream test. The controls compile together. The changed declarations compile as a separate batch and every declaration has an error within its own line span. The [build](evidence/lean.log), [diagnostics](evidence/mutation.log) and [line checks](evidence/mutations_checked.txt) are retained. The variants include flipped potential and flux signs, a changed Laplacian coefficient, reversed contact ordering, loss of strictness, changed relative entropy inequalities and changed clock constants. These are proof-rejection tests. A rejected proof alone does not establish that a statement is false.

## Numerical controls

[Node comparisons](evidence/breakers.txt) use 24 signed transmissions, with scalar, Weyl, vector and tensor channels and both signs of co-rotating frequency. The maximum relative difference against the displayed Arb midpoint was \(1.84\times10^{-14}\) or less for the original positive-spin double solver. The independent negative-spin double solver gave \(1.28\times10^{-8}\) or less. Its larger cancellation in extracting the incident coefficient motivates the separate ball run. The [compact-coordinate cross-check](evidence/leaver.txt) agrees within \(3.3\times10^{-25}\) fractionally with the displayed midpoints. Its use of rounded recurrences makes that last number empirical.

A double-precision answer is generally outside a 25-digit ball. The original strict criterion requiring these decimal values themselves to lie in the tight balls fails. The discrepancy was measured without inflating the balls. Signs, agreement at their working accuracy and membership of an exact decimal in a rigorous interval are different tests.

The first-law residual uses the vacuum outgoing population as a separate input. At a sub-synchronous graviton node it changes from about \(3\times10^{-17}\) to −0.11045 after replacing the amplifier by an attenuator. Using laboratory frequency yields +0.63658. Dropping Pauli blocking gives +0.00268 at the Weyl test. Replacing the radial spin at a graviton node changes the transmission by a factor of about 111. Replacing only the angular basis by scalar functions for both spins changes the pole-minus-equator difference from positive to [−0.00002809](evidence/wrong_basis.txt) at .8727. In that mutant both endpoints are inside at this spin.

Dropping reflection averaging leaves a nonzero first moment −2/3 for the positive-weight quadrupole at zero spheroidicity. Flipping the potential permits the constant solution \(y=+2\) for source −1 and potential −1/2. Swapping the surface gravities changes the leading clock ratio at .9 from .78573 to 5.09081.

## Stability checks and open tests

The high-cutoff floating scan compares \(L=14\) with 12 nodes per panel against \(L=18\) with 16, at a central spin per field. Absolute changes of the two QES–AH endpoints reach about \(1.5\times10^{-9}\) for the full mixture. Some comparisons also include interpolation of the coarse scan. The direct Arb sums use a smaller cutoff. At .8727 the direct mixed pole value differs from the higher-cutoff estimate by \(4.60\times10^{-6}\). The large-cutoff differences cannot be substituted for analytic remainder bounds.

The appendix [cut test](evidence/cuts.txt) changes the photon–graviton window from .87175–.87371 at constant time to .87442–.87624 or .86998–.87177 at deformation parameters −.6 or +.6. In the [two-channel fermion example](evidence/edge.txt) a rotation of .1 changes the local contribution by roughly \(6.38\times10^{-4}\) of the total while leaving the total essentially unchanged. This test supplies no bosonic Kerr error bar.

The historical NumPy appendix replay emitted matrix-operation warnings. The reported tables have finite threshold entries and the independent spectral method reproduces the crossings. In the evaporation logs the `nan` entries for half-spin event times indicate that the event was absent in the integration window. They are excluded from the Page comparison.
