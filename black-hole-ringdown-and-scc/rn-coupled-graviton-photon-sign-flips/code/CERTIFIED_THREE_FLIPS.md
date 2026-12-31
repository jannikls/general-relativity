# Status of the three coupled crossings

The continuum argument establishes **two** coupled crossings. The first proposed crossing remains unresolved. Each listed \(Q/M\) and the panel base are exact terminating decimals. The scalar bracket refines [Zilberman, Levi and Ori's 2020 sign change](https://arxiv.org/pdf/1906.11303#page=3). The following intervals round the final Arb strings outward, including radii, in canonical \(T_{vv}\) units. See [the complete log](logs/verified.log) for mode sums, panel counts and combined error budgets. The individual rows are in [data](data/).

| Field | \(Q/M\) | Enclosing interval | First index in angular tail |
|---|---:|---:|---:|
| Coupled | 0.93 | [−7.52, −6.48] × 10⁻⁶ | 34 |
| Coupled | 0.96 | [7.74, 7.86] × 10⁻⁷ | 28 |
| Coupled | 0.992 | [−2.716, −2.714] × 10⁻¹¹ | 18 |
| Coupled | 0.93843404816 | [−1.75, −1.65] × 10⁻¹⁴ | 32 |
| Coupled | 0.93843404825 | [1.97, 2.03] × 10⁻¹⁴ | 32 |
| Coupled | 0.98780448535 | [4.34, 5.66] × 10⁻¹⁸ | 22 |
| Coupled | 0.98780448544 | [−4.52, −3.48] × 10⁻¹⁸ | 22 |
| Scalar | 0.96502052040 | [2.56, 2.64] × 10⁻¹⁴ | 26 |
| Scalar | 0.96502052049 | [−2.75, −2.65] × 10⁻¹⁴ | 26 |

Each close pair brackets at least one zero by [continuity](TAIL_AND_QUADRATURE_BOUNDS.md). The width is \(9\times10^{-11}\) in each case. No derivative bounds or global zero counts are inferred. Positive conversion to \(T_{vv}/\kappa_-^2\) preserves the brackets.

## Why the first row of the proposed pattern is missing

The angular bounds at 0.50 and 0.597596689 from indices 100 and 48 are below \(1.21\times10^{-24}\) and \(1.21\times10^{-20}\), respectively, in [series C](data/seriesC.tsv). The separate UV estimate there starts extremely far out. Neither bound pays for the retained frequency range. At these charges \(d>m\). The inner-horizon disk extending to \(r=1\) crosses zero, violating the series majorant used for complex-frequency interpolation. A new bound for that propagation and a much longer frequency computation are needed. No low-charge finite sums from the predecessors enter the certified signs.
