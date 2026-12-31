# Proof map and verification boundaries

## How the conclusions follow

1. [The classical comparison](SEPARATOR_THEOREM.md) fixes the background subtraction. Plane parity forces a defect in each independent plane. A two-pair quaternion inequality charges the defect to the twisted Wilson plaquette and four hopping terms. The 34-only minimum is realized by copying a transverse minimizer. An additional contour argument treats a finite hopping example at $\beta=8$.
2. [The trial fields](SU2_SU3_BPS_VORTEX.md) supply explicit upper bounds in the same normalization. The periodic trial is elementary. The localized trial uses a corrected rank-one spectral projector, exact twisted Fourier algebra and translation averaging. The topological input is the central limiting holonomy. No existence theorem for a self-dual solution is required.
3. [The range proof](N4_FLOOR_CERT.md) gauges a quiet box, multiplies the short trial onto it, averages both base point and translation, and bounds the cost of a positive-volume neighborhood. A forest in a long direction bounds the entropy. Reflections and the center-character projection then give the claimed rate. Of the two displayed trials, the localized one has the required flat exterior.
4. [The measurements](MEASUREMENTS.md) use the full finite-volume actions. No Monte Carlo output enters a proof.

## What Lean checked

[Lean transcript](logs/lean.txt) records version 4.37.1, commit 6be762c4573d467cf3159beda61a8e74cc269a36 and Mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. The options were `-j1 -M 2450`. The 25 printed declarations depend on a subset of `propext`, `Classical.choice` and `Quot.sound`. All positive builds are free of `sorry` and project axioms.

| File | Declarations | Mathematical content |
|---|---|---|
| [Separator](lean/Separator.lean) | `defect`, `plane`, `stack`, `discreteStack`, `frameStack` | Two shift permutations, negative plane parity, witness cost and summation over $N^2$ planes |
| same | `pair`, `higgs` | Two-link inequality from the dot bound and the finite-hopping minimum |
| same | `splitLoop`, `transplant` | Ordered group-word identity and plaquette inequality for a bi-invariant distance with a quantitative conjugation bound |
| same | `pressure`, `pressure2`, `pressure3`, `budget` | Scalar pressure implication, rational margins and benchmark rounding |
| [Algebra](lean/Algebra.lean) | `projected`, `eig`, `diagBound` | Projector correction in a noncommutative ring, eigenvalue gaps and diagonal-basis commutator sum |
| same | `lagrange`, `joinPairs`, `roundedLink`, `triangleCross`, `su3Gain` | Imaginary dot bound, two-pair cost, hopping inequality, weighted square and three-sector loss |
| [Toron](lean/Toron.lean) | `toron` | Strict Wilson trial inequality for the exact trigonometric expression and all $r,N>0$ |
| [Floor](lean/Floor.lean) | `tail`, `floor`, `growing` | Bad-weight comparison, logarithmic tension step, and all-size exponential budget from the analytic cell inequalities |

For `Wall.growing` use $L=1+\log N$, $e=C_e(c+.0001)^2$, $a,C,A$ from the range table, $k=\lceil10000\sqrt L\rceil$, $r=e^{-(A-.001)\beta}/(8k^2)$ and $p=p_0$. The verified surplus implies $e+3\le .8Ca$. The inputs `hbad`, `hσ` and `hgain` are the analytic bounds of sections 5–7 of the range proof. In particular supplying arbitrary $\sigma$ without the loop estimate cannot prove anything about a lattice measure.

**Formalization boundary.** Lean does not construct Haar integration, matrix spectral calculus, continuum transport, the cell decomposition or the reflection inequality. The concrete substitutions into the abstract group and quaternion lemmas are written out on paper. Lean does not evaluate the JSON or invoke Arb as an oracle. The numeric thresholds in `budget` are hypotheses. The `frameStack` sum is an abstract implication. Use a single auxiliary defect per plane as described in the separator proof to avoid double charging links. The kernel result for the periodic trigonometric inequality is unconditional under its stated positivity hypotheses. The continuum profile is an auxiliary trial for a lattice inequality. No full formal Yang–Mills theorem or continuum limit is claimed.

## Machine arithmetic

[certify.py](code/certify.py) represents decimals as scaled integers and takes exact finite convolutions. Each radial piece uses rigorous Arb moment arithmetic. The core residuals, degree bounds and uniform caps are recomputed. The spectral perturbation estimate is analytic. [floor.py](code/floor.py) checks the envelope arithmetic, checks the original Note B scalar margins under its trial inputs, evaluates noncommuting plaquettes and checks the conditional moment constants. [toron.py](code/toron.py) evaluates the explicit finite matrices with complex Arb. The three hosts used python-flint 0.9.0. All ran 256 and 512 bits.


The suffixes A (arm64), B and C (x86-64) identify three runs. Each has 186 profile lines, 28 range lines, 28 periodic lines and seven entropy lines. See [profiles](logs/arb_A.txt), [range](logs/floor_A.txt), [periodic](logs/toron_A.txt) and [entropy](logs/entropy_A.txt). All 249 lines matched the archived results on each machine in order apart from elapsed seconds. The common evaluator cannot exclude a shared programming error.

The [matrix evaluator](code/independent.py) consumes the JSON inputs independently at 384 bits. It multiplies matrix rows over the cyclotomic integer ring and integrates binomial expansions in the physical radius, sharing the underlying arithmetic library. See [matrix enclosures](logs/matrix.txt) and [separate controls](logs/bounds.txt). In row order of the profile table the long corrected expressions are strictly below 9.876160035974 and 4.387529823057. The upper expressions bound the corrected fields by the analytic perturbation inequality. No particular lattice offset was numerically integrated.

See [reproduction instructions](REPRODUCE.md), [negative controls](logs/numerical-mutations.txt) and [the selected simulation replays](logs/sample.txt).
