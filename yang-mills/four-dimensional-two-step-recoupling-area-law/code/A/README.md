# Two-step recoupling for four-dimensional Wilson theory at fixed spacing

**Under the inherited seed bounds and mixed-precision assumptions in [SCOPE](SCOPE.md), the two computer-assisted endpoints are 1.025049 for SU(2) and 2.409227 for SU(3).** They improve the intervals from the transfer calculation by 0.009049 and 0.023836 respectively. Both improvements are under 1%. The proposed targets of 1.15 and 2.60 remain beyond these bounds.

| Group | Earlier endpoint | Combined closed interval | Gap lower bound | Fundamental area exponent lower bound |
|---|---:|---:|---:|---:|
| SU(2) | 1.016000 | [0, 1.025049] | 0.006 | 0.000000551358 |
| SU(3) | 2.385391 | [0, 2.409227] | 0.006 | 0.000001129314 |

These are uniform lower bounds in lattice units, including at the right endpoints, for the common infinite-volume limit of periodic boxes. The one-face convention is $\exp(\beta\,\mathrm{ReTr}(U_p)/N)$. For the normalized fundamental rectangle of integer sides $R,T$ the conclusion is $0\le W(R,T)\le\exp(-\sigma RT)$, with the tabulated guaranteed exponent. The gap refers to physical transfer away from the simple vacuum. At zero coupling use the rank-one and vanishing-loop interpretation.

**Scope of the certificate.** The conclusion uses the inherited transfer analysis prefix, analytic estimates and mixed-precision error models documented in [SCOPE](SCOPE.md). The printed final cell ceilings agree across three hosts and two precisions on shared inputs. Node generation has separate error budgets. Lean 4.37.1 checked 106 statements with zero placeholder proofs, including integer coverage and conditional inequalities. It rejected 29 live mutations. The physical transfer argument and numerical enclosures require separate review. The [literature screen](PRIORITY.md) does not establish world priority. This is a fixed-lattice result with no continuum claim.

## What changed

* [SU(2)](RECOUPLING_RECORD_SU2.md) restricts interference to compatible products of electric states, improves the diagonal estimate on partially observed links and recovers additional transfer minors. Its 305 new cells have maximum defect ceiling 0.054299724861.
* [SU(3)](RECOUPLING_RECORD_SU3.md) keeps the 27 magnetic twists through the second and fourth moments and controls the error of both box doublings. Its 72 new cells have maximum ceiling 0.054299865669.
* Both use the same sufficient cap 0.0543. [PROOF](PROOF.md) explains the propagation from the small transfer box to the infinite-volume gap and area law. [DISCOVERY](DISCOVERY.md) compares alternatives on common inputs. [CONVERGENCE_BARRIER](CONVERGENCE_BARRIER.md) distinguishes failures of the tests from a true convergence radius. [BREAKER](BREAKER.md) records the first rejected cells and negative controls.

## Check the archive

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B breaker.py
~~~

[Replay instructions and numerical assumptions](SCOPE.md) give the full procedure. The [integer cover](lean/Extra.lean), [SU(2) receipt](logs/nodeA.su2), [SU(3) receipt](logs/nodeA.refined), [lift](logs/nodeA.lift) and [Lean log](logs/lean.log) are the shortest audit path.
