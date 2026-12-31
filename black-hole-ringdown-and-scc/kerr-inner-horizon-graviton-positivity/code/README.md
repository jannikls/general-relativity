# Kerr inner-horizon optical graviton positivity from 12/37

Jannik Schilling · Code and certificates · 31 December 2026

Under the [state, optical and scattering premises](SCOPE.md) and [numerical assumptions](PROOF.md), the integrated graviton optical-shear coefficient satisfies
$$
\boxed{\displaystyle
 C_{\rm opt}(a,\theta)\ge 0.013296>0
 \quad\text{for}\quad 12/37\le a/M<1,\quad 0\le\theta\le\pi.}
$$

The new lower endpoint is **12/37 ≈ 0.324324**, exactly **1/111 below one third**. The unbroken interval has length **25/37 ≈ 67.5676%** of the positive subextremal spin range. This is a length in spin coordinates. The targets 0.30, 0.25 and exact extremality $a/M=1$ remain open in this certificate. The quoted floors are lower bounds. They need not be sharp.

| Result | Spin range | Lower bound |
|---|---|---:|
| [Cell containing one third](lean/Third.lean) | $[3675/11117,29100/87181]$ | **1.867073** |
| [Ten new closed cells](COVER_TABLE.md) | $[12/37,135/377]$ | **1.187196** |
| [Full cover](UNIFIED_THEOREM.md) | $[12/37,1)$ | **0.013296** |

## Why the barrier moved

A single loss ceiling applied everywhere gave **−0.495843** on the cell containing one third. Restricting the angular energy estimate to the two polar intervals lets each of seven latitude regions use its own grouped loss. With the same retained gains, the weakest certified margin becomes **+1.867073**. [Discovery](DISCOVERY.md) compares the budgets. [Intermediate-mode closure](INTERMEDIATE_MODE_CLOSURE.md) derives the angular, spectral and thermal inequalities.

## Evidence

* [Numerical verification](logs/verify.log) with remote Arb/Acb at 256 and 512 bits, padded binary64 loops and exact rational reconstruction. See the [proof](PROOF.md), [latitude ledger](data/latitude.csv) and [full 310-row table](data/cover.csv).
* [Lean 4.37.1](logs/lean.log) verified the conditional implication, all 70 regional comparisons, exact seams and half-open endpoint. The [one-third calculation](logs/third.log) checks the stronger local floor. The two stronger bounds are proved in Lean on a hemisphere and extend by the same reflection assumption. The physical identification, spectral enclosures, numerical estimates and reflection are external inputs.
* [Reproduction and failures](BREAKER.md) includes 36 live Lean mutation rejections, 33 numerical or input changes and 618 microscopic seam edits. [Provenance](PRIORITY.md) records the imported results. To check integrity from the package root, run `shasum -a 256 -c SHA256SUMS`.

## Reading and replay

Start with [scope](SCOPE.md), [analytic estimates](PROOF.md) and [the exact implication](UNIFIED_THEOREM.md). [Reproduction](BREAKER.md) describes the dependencies and commands. The [numerical records](records/payloads.txt) index all 7,214 trials by input key and payload digest. The [supplementary checks](controls/) include independent angular elimination, a radial loop, MST comparison, symbolic identities, numerical changes and the complete formal dependency scan. The [publication record](records/publication.txt) identifies the paper and source archive checked with this release. The top-level manifest applies to the public distribution.
