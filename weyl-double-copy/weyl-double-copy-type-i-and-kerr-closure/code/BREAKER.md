# Failure tests

| Possible failure | Test and outcome |
|---|---|
| A Petrov partition is omitted | The pencil construction starts with any two factors with disjoint roots. Coincident square lines would force a common root. |
| A cross-ratio or first-jet divisor vanishes | The constant \(m=-1\), singular row, \(R=0\), constant shape and off-diagonal connection branches are addressed before division. Here R denotes the one-form in the type I proof. |
| Differentiating a specialized value | Only identities on patches are differentiated. Point gauges are imposed after the product rule. The aligned calculation redoes elimination at both singular A-values and checks the additional pivot curves. |
| Rank at a sample is mistaken for classification | Both augmented systems are consistent at the two type I samples. They fail at the next brackets. Rank loss and simultaneous zeros of the new defects remain open. |
| Spurious obstruction from ignoring the other chirality | Five primed Weyl entries are retained as independent variables in the second system. The transverse sample has independent gradients and fails all thirty bracket tests. |
| A mistaken Leroy exponent or conjugation | The printed page was inspected. The Maxwell differential, Ricci tensor, second principal direction and uncharged coordinate transformation provide separate tests. |
| Kerr ratio fixed with the background | Normalization keeps all entries of the transformed background. The rank determinant uses only \(h\) and \(1+h\). The branch at \(-1\) gives two inconsistent residuals. |
| Invalid pivot in a trial Hessian | The provisional Hessian is substituted into all 28 equations. A new full-rank minor establishes uniqueness. The 36 derivative and 24 bracket pullbacks are checked separately. |
| Empty Kerr fiber at a single background | The variable ideal is over \(\mathbb Q(h)\) with the other seven variables retained. The differential equation selects the only possible constant value, checked over \(\mathbb Q\). |
| One extreme disappears | The one-sided proof does not divide by the missing field. It derives a separate Cramer remainder with a nonzero normal derivative at the equator. |
| Arithmetic regression | [Lean runner](lean/run.sh) compiles the baseline and adds one to the right sides of 18 distinct identities in a mutant file. A second batch subtracts seven from 32 right sides. The runner requires an unsolved-goals diagnostic on every modified line. These are batched live rejections, not independent proofs of the geometric reductions. |
| False numerical certainty | The [three transcripts](results/) record both precisions. Some data changes preserve all monitored numerical outputs. The launcher verifies both tables, the C++ source and its reference header against the manifest. The program itself checks all bytes. Numerical tests do not prove a global differential or algebraic claim. |

The most important unresolved test is whether the differential closure of the type I residual ideal is empty on every real stratum. A solution must also meet the conjugacy and frame reconstruction conditions. Neither sign of that existence question follows just from the two failed samples.
