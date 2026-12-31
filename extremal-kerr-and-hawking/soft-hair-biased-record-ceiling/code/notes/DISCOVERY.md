# What moved the upper endpoint

The main saving comes from keeping two terms together until after the distance between a pair of flux points has been fixed. The compact bias kernel is largest at coincidence. At precisely that separation the negative contribution of the rounded-count estimator is also largest in magnitude. Bounding the first by its peak and the second by an unrelated trial measure pays for incompatible pair geometries.

For scaled mass \(x\), row \(j\), count correction \(t=1-\{x\}(1-\{x\})/x\) and \(Q=xs_j^2\), the new scalar optimization is
\[
 J(H)=\sup_{0\le r\le\sqrt2}\{QK_b(ar)-tW_j(r)-Hr^2\},\qquad H\ge0.
\]
There is no need to prove a minimizing slope. Every upper enclosure of \(J(H)\) gives a valid plane in \(|z|^2\) and the edge charge \(C(z)\). This replaces the central-potential bound, the trial parameter and the need to prove monotonicity of the new radial transform.

Three more choices matter.

1. After splitting across an edge, keep the actual \(Q\) of each cell. The public shift integrates a common maximum of the resulting position-dependent costs. Conditioning on the cell mass before declaring the point uniform would be invalid.
2. Use a count-dependent Gaussian reference. The light row reports a point under reference width \(0.29366038a\) when the count is one, and \(0.43625941a\) for two. The correct mixing weight is the size-biased \(2(x-1)/x\). This allows the record to charge center and boundary concentrations differently.
3. At high masses switch off the bias completely and keep a fine-scale marked record. A geometric count reference with slope 0.395 costs at most \(\max(-\log q_{6,26}/26,0.395)/b\). The asymptotic term cannot be dropped. A floating-point proposal with slope 0.71050697 looked competitive near 26 but the verified upper sum exceeded 3.5045. [This failure is replayed](../certificates/x86-b.log).

The search used floating-point radial quadrature and constrained variation of grid, spectrum, kernels, count weights, bias scales, position widths and slope caps. Only the decimal witness and the independent verifier enter the proof. Neither global optimality nor uniqueness of the chosen parameters has been established.

| Comparison | Planar endpoint or historical allowance | Reciprocal cube, truncated | Gain against 110.3295168 |
|---|---:|---:|---:|
| Corrected spherical comparison | 4.65461 | 0.00991631023 | 13,317.58 |
| Earlier shifted grid | 3.768230 | 0.01868907434 | 25,099.38 |
| Seven rows, limiting | **3.479151** | **0.02374543694** | **31,890.06** |
| Seven rows with explicit finite losses | **3.492** | **0.02348428244** | **31,539.33** |

The planar entries concern the limit. The gains use the untruncated reciprocal cubes of the displayed denominators and are rounded to the nearest hundredth. The denominator reduction relative to the earlier shifted grid is 0.289079. The limiting gain relative to the repaired spherical estimate is about 2.39458. The comparator is truncated downward, to give a conservative comparison. The gain concerns a coefficient in a log-time inequality, so it is dimensionless and independent of the entropy. The ratio of observation times is a different quantity.

The ratio of the upper and lower endpoints is below 2.26221.
