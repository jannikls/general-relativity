# Transfer purity and flux doubling in 4D Wilson theory

**30 December 2026 · Fixed lattice spacing · SU(2) and SU(3)**

The main result is a computer-assisted argument for $z_{2L}<0.80\,z_L$ for **every integer $L\ge2$** on periodic cubes. Here $z$ is the total fraction in nonzero electric sectors for a single spatial cut. The second result extends the separate one-box purity criterion. Both use the Wilson convention $\exp(\beta\,\operatorname{ReTr}U_p/g)$ for SU($g$).

| Result for $0<\beta\le b$ | SU(2) endpoint | SU(3) endpoint |
|---|---:|---:|
| Uniform flux contraction | **0.610** | **0.507** |
| Full-trace seed for area decay and a lattice gap | **1.016000** | **2.385391** |

These are sufficient endpoints for the estimates used here. The flux proof is independent of the upstream numerical seeds. The second row incorporates earlier interval and recoupling inputs. In particular **flux contraction up to the second row is open**. There is no continuum construction or Clay claim.

For $D_n=2\log Z(n,(2n)^3)-\log Z((2n)^4)$, the small-box test now accepts $D_2\le0.0543$. On a separate large-box branch, $0<D_n<0.05474109032544$ at $n\ge44$ suffices for strict growth of the shifted negative log radius. [The derivation](TRANSFER_PURITY_GEN2.md) gives the exact threshold and the infinite-volume conclusions.

**The estimated first-step log purity ratio changed sign in all four scans.** At the upper ends the estimates for both 4D nonabelian groups favor lower purity on the doubled box. The result is a Monte Carlo estimate for $n=1\to2$. Large hot/cold differences persist in 5D. [View the four panels](data/steps.svg) or [the full measurements](data/scan.summary).

## Reading order

1. [Discovery and remaining distances](DISCOVERY.md) distinguishes the two coupling ranges and states the missing signed RG inequality.
2. [Uniform all-size theorem](ALL_L_MONOTONICITY.md) develops the layer projection, winding count and comparison at every integer size. [Proof appendix](PROOF.md) gives the group integrals and seed reductions.
3. [Transfer purity](TRANSFER_PURITY_GEN2.md) proves conditional strict growth, the 13-step table criterion, the periodic limit, the lattice gap and Wilson area decay.
4. [Four-theory crossover](CROSSOVER_4THEORY.md) explains the estimator, data and sign checks.
5. [Failure tests](BREAKER.md), [priority screen](PRIORITY.md) and [scope and reproduction](SCOPE.md) document what remains unproved.

## Verification

FLINT/Arb ran at 256 and 512 bits on nodeA, nodeB and nodeC. Lean 4.37.1 on leanhost compiled the abstract implications with no placeholder proofs. [The audit](logs/lean.log) covers 104 named theorems and 20 live mutation rejections. **Lean does not formalize the entire lattice proof or certify the Arb executable.** The analytic estimates and their realization of the formal hypotheses need independent review.

From this directory, with Python 3.12 and NumPy, run

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
~~~

The local verification is read-only. See [SCOPE](SCOPE.md) for regeneration commands.
