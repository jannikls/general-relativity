# Tests that challenge the result

## Torque model

The most consequential unresolved experimental input is the per-run lateral alignment. These tests reprofile the other nuisances and use the same 3.84 increment. The alternative fits use a sampled minimum and a continuous crossing solve. Costs from different data subsets cannot be compared directly.

| Gaussian reconstruction | Q at Newton | Endpoint in µm |
|---|---:|---:|
| Four offsets, 35 µm prior | 275.11 | 37.06 |
| One common offset | 282.75 | 35.21 |
| Perfect centring fixed at zero | 290.31 | 38.37 |
| Double the centring width | 270.11 | 35.64 |
| Gap prior centre −1.4 µm | 277.47 | 36.64 |
| Gap prior centre +1.4 µm | 272.86 | 37.45 |
| 120ω alone | 56.40 | 37.81 |
| 18ω and 54ω only | 218.92 | 52.77 |
| Nominal gap at least 60 µm | 223.16 | 42.61 |

The closest data and the 120-fold pattern matter. The 35 µm scale and the four run groups are assumptions. The high-precision agreement of the two quadratures does little to reduce their uncertainty. Normalizing the score and correlating the three gap errors raises the full Gaussian 3.84 result to 37.44 µm. [Fit output](logs/profile.txt) and [normalized checks](logs/likelihood.txt) give details.

**A validation that does not fully agree.** Fit a free Yukawa amplitude on the same measurements, and compare the external [Lee table](data/yukawa.csv). Uncertainties here come from the residual Jacobian. Our Newton off-centre factor multiplies both terms.

| λ in µm | Reconstruction α ± σ | Lee α ± σ |
|---|---:|---:|
| 20 | 10.24 ± 7.67 | 10.1 ± 6.47 |
| 28 | 1.586 ± 1.381 | 1.75 ± 1.17 |
| 40 | 0.315 ± 0.339 | 0.394 ± 0.286 |
| 100 | −0.00675 ± 0.04242 | 0.021 ± 0.0326 |
| 2000 | −0.00211 ± 0.00636 | −0.00375 ± 0.00599 |

Around the signal scale the reconstructed errors are about 18% larger. In Lee's own table the negative limit crosses −1 near 26.99 µm. Approximating each profiled α curve as quadratic about a ± σ gives $\Delta Q=(-1-a)^2/\sigma^2-a^2/\sigma^2=(1+2a)/\sigma^2$ against Newton. Log interpolation yields 28.87 µm at 3.84, compared with our 31.38 µm in the same potential. The table cannot substitute for a direct Gaussian fit.

## Statistics and physics

- At Gaussian R = 37 µm the normalized signal p-value is about 0.018, while CLs is about 0.124. The latter fails the 0.05 criterion. See [the full toy study](EOTWASH_FIT.md) and [slow-exit bounds](results/calibration.csv).
- The left frame of the Super-K plot carries a one-count whisker. Dropping it changes DP from 6.37976 to 6.38517 nm. Neither digitization nor the zero-background convention resolves the photon efficiency issue.
- Reducing the adopted photon response by half changes the white covariant bound from 4.93 to 4.29 µm. Reducing it to one tenth yields 3.11 µm. With no justified lower bound on photon acceptance, the SK constraint cannot have unconditional experimental coverage.
- Replace white noise by the tied Lorentzian and the nominal covariant ratio grows from 7.52 to 575. Remove the approximate heating cap and the largest of the remaining covariant cutoff proxies is just 21.27 nm. Relying on a white-spectrum XENONnT limit for that number remains a spectral extrapolation.
- Relaxing full positivity loses the 3α/8 floor. Transverse positivity alone still gives α/3 under the same coefficient map, even though the diffusion ratio can diverge. Scale evolution that breaks the LVK-to-local map can remove the inference. The independent ultra-local calculation has its own assumptions.
- For N = 377 the unrounded white ratio to the fifth power is approximately 24,070. Closing that reduced window at the same upper endpoint would require such a factor of improvement in the product of the LVK and radiation caps if the assumed scaling persisted.

## Live negative controls

[verify.sh](proof/verify.sh) recompiles a separate altered statement for each line. All twelve failed mathematically and the clean file passed. [The transcript](logs/lean.txt) retains compiler errors. The threshold and central-bin edits test the statistical comparison and arithmetic sum.

| Change | Outcome |
|---|---|
| White DP 6.379 → 6.5 nm | Rejected |
| White ultra-local 26.19 → 27 nm | Rejected |
| White covariant 4.927 → 5 µm | Rejected |
| Tied DP 0.04457 → 0.046 nm | Rejected |
| Tied ultra-local 0.505 → 0.52 nm | Rejected |
| Tied covariant 64.43 → 65 nm | Rejected |
| Threshold 3.84 → 3.85 with the same bracket | Rejected |
| Central bin 211 → 210 with the total held fixed | Rejected |
| Ratio below 7.52 in place of 7.53 | Rejected |
| Full-positivity floor raised to α/2 | Rejected |
| LPF floor raised to 2.6×10¹¹ | Rejected |
| Witness reduced to 1 µm | Rejected |

The [input mutation test](src/mutate.py) also changed one angle count, one efficiency ordinate, the first torque and a fitted gap coordinate, separately, on scratch copies. The 256-bit production checker rejected all four for their intended reasons. [Input failure log](logs/input-mutations.txt). The summary now checks the ordered grids, trial and refit accounting, hit fractions, CLs denominator and Q contrasts and all 48 independently reoptimized normalized contrasts. Use `--check-seal` to detect otherwise consistent changes against the archived run. Passing negative controls shows that specific checks bind. It cannot validate choices common to the original and the test.

The separate transverse file passes and the stronger mutation fails. The numerical [interval controls](logs/interval.txt) distinguish five changes of convention and a false 65 nm threshold. The [solver control](logs/solver.txt) flags 2376 of 16000 fits under the discarded curvature rule. The independent [binomial inversion](logs/calibration.txt) checks all 97 rows. [Arithmetic alone](logs/statistical-unsealed.txt) rejects 13 of 14 table mutations. [Sealed mode](logs/statistical.txt) rejects all 14.
