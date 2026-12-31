# Scope of the certification

## Findings and limits

| Statement | Status |
|---|---|
| Appendix A.1 is public and contains 95 usable rows | Verified from the downloaded Lee thesis by two text extraction modes. |
| A seven-nuisance reconstruction gives Newtonian χ² near 275 | Reproduced. It agrees in total score but has wider Yukawa errors than the original. |
| Gaussian R₀ < 37 µm at 95% without further qualification | Unsupported. 37.06 µm is the rounded ΔQ = 3.84 result. A normalized profile and a calibrated CLs inversion yield different answers. |
| The Gaussian result improves on the 1.05 mm sphere benchmark by about 28× | True as a length comparison, with different geometries and definitions of the thresholds. |
| Super-K I has exactly 376 events in the whole displayed distribution | 376 events in 17 full markers plus evidence of one event at the clipped boundary. Both totals are carried through. |
| The six headline scales follow from the proposed inputs | Reproduced conditionally. The photon, coloured X-ray and heating responses lack dedicated experimental calibration. |
| 4.9–37 µm is the remaining joint 95% confidence region for postquantum gravity | Unsupported. The endpoints mix tests, priors, fitted proxies and a measured noise budget. The model also requires strong extrapolations. |
| Priority is established or gravity must be quantized | Neither conclusion follows. |

## Assumptions with scientific consequences

**Shared definition of radius.** One-body Cartesian standard deviation, Gaussian for the combined comparison, is used for both the force law and stochastic coupling. A theory with different force and noise kernels, different lengths or different constituent couplings needs its own mapping. The joint calculation does not assign Gaussian lower limits to the other two density shapes.

**Local and low-frequency reduction.** The ultra-local master equation has constant x and y, with the continuous Markovian inequality $xy\ge1/4$. The calculation selects a regulated, finite-body observable. It does not settle the earlier continuous local exclusion discussion in [Oppenheim et al., Eqs. 44–45 of the preprint](https://arxiv.org/pdf/2203.01982). The LPF floor uses the measured central amplitude and an ideal cube model. Any excess-noise inference presumes nonnegative additive spectra. A model with retarded feedback, correlated backgrounds, jump dynamics, dissipation or bath redistribution may obey a different constraint.

**Scale-free full positivity.** [Oppenheim and Sajjad](https://arxiv.org/abs/2605.05375v2) give the tensor constraint under a cosmological spectrum. This calculation applies the direct scalar coefficient inequality from their Eq. 101 to an effective Newtonian local noise term over a very large range of scales. On transverse positivity alone the scalar diffusion ratio can be unbounded. The direct coefficient still exceeds α/3 if the same two-coupling formula is kept. Running between gravitational-wave and laboratory scales can also invalidate the inference. The authors separately discuss an integrated-energy estimate requiring a UV length of order 100 m or more for fixed couplings. It could already cause a conflict if extrapolated literally. A low cutoff imposed across sectors could remove even the heating constraint. The present intervals only test the named reduced inequalities. In particular, they leave open the independent near-light-cone objections in [Sperzel, Hexagon 2611.00594v1](https://hexagonmath.org/pdf/2611.00594v1).

**Spectral shape.** A preferred-time Lorentzian and a spatial Gaussian are illustrative factors. The cutoff construction does not supply a covariant ultraviolet completion. SK-I requires approximately white power through tens of MeV for the narrow band. The numerical 64 nm fallback assumes a particular heating response. Neither case establishes that the underlying theory realizes the assumed spectrum.

**Statistical interpretation.** The calculations use corrected torque data, a public histogram, published limits and a heating estimate. No new SK photon simulation, XENONnT spectral fit, LVK strain likelihood, LPF time-series fit or full apparatus reconstruction was available here. The white full-positivity row combines a frequentist count limit with a Bayesian LVK cap and a chosen upper threshold. The tied version uses a heat allowance in place of that count. The central LPF amplitude enters the separate ultra-local row. The intersection supplies a conditional consistency check. It cannot certify simultaneous 95% coverage. Satisfying the displayed necessary inequalities does not guarantee a consistent theory at every radius in the band.

## Evidence that would most improve the result

1. A release of run-by-run lateral positions, relevant covariances and exact correction conventions would test the surrogate centring choices against a faithful Eöt-Wash likelihood.
2. An SK-I photon injection and reconstruction study, including energy migration and pair topology, could replace the assumed selection factor.
3. A coloured-spectrum XENONnT likelihood and material-resolved heat calculation could replace both endpoint proxies.
4. A derivation linking scalar decoherence and tensor diffusion with running couplings and a common physical regulator would determine which cross-experiment bounds apply.

These gaps prevent an unconditional discovery or publication-level experimental certification. The data extraction, conditional arithmetic and reproducible fits can be evaluated independently.
