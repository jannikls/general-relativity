# Quantitative Vortex-Action Separators Between Four-Dimensional Lattice SU(2)/SU(3) Yang-Mills Theory, Z_2 Gauge Theory, and Adjoint-Higgs Models

Jannik Schilling · 31 December 2026


The main result is a **classical separator at finite hopping**. At fixed lattice spacing, with the transverse flux held fixed, the added 12 twist costs bounded action in the two pure theories. The difference of sector minima is exactly $2N^2$ for signs and at least $2\min(1,\kappa)N^2$ for two frozen orthonormal SU(2) adjoints at $\kappa>0$. The latter is sharp for $\kappa\ge1$ in the convention $e^{-\beta(S_g+\kappa S_{\rm hop})}$. Here $N=L_T\ge2$. This separates growth with $N$. Strict ordering at a given size follows from these estimates only if the pure cap is at most the control lower bound on a common box.

| Pure theory | Localized trial with flat exterior | Periodic trial | Sufficient range and loop-rate floor |
|---|---:|---:|---|
| SU(2) | $S<9.87617$ | $S<\pi^2$ | $\beta\ge625000N^4(1+\log N)$ gives $u\ge e^{-11\beta}$ |
| SU(3) | $S<4.38754$ | $S<4\pi^2/9$ | $\beta\ge14500000N^4(1+\log N)$ gives $u\ge e^{-5\beta}$ |

On periodic planes the corrected long action bounds are 9.876160035974 and 4.387529823057, for minimum sides $\lceil4.8N\rceil$ and $\lceil7.2N\rceil$. With a fixed wall the localized trials fit cells of side $\lceil4.8N\rceil+1$ and $\lceil7.2N\rceil+1$ respectively. The periodic trial uses $N\times(n-1)N\times N\times N$ at $n$ colors. The range proof uses smaller, separately certified profiles. The rate $u=N^2\sigma$ uses the liminf for growing axis-aligned fundamental rectangles in the large plane, after a periodic tiled subsequential limit at fixed $N,\beta$ with primitive transverse flux.

**Evidence.** The range and separator arguments are paper proofs. Three hosts reproduced the witness and constant calculations at 256 and 512 bits with Arb. Lean 4.37.1 checked 25 algebraic and scalar results without placeholders, including the periodic cosine bound and the growing-range implication from stated cell hypotheses. All eight Lean and twelve numerical mutations were rejected. A separate 384-bit implementation checked matrix products and radial integrals. The measure, gauge and continuum-to-lattice transport arguments remain paper proofs. No fixed-$\beta$ all-size floor, continuum construction, continuum confinement, mass gap or solution of the Clay Millennium problem is claimed.

**Source correction.** Note B's proposed one-link lower bound slightly exceeds the exact Haar integral. The chord-density estimate in [section 8](N4_FLOOR_CERT.md) repairs it. Both scalar thresholds still pass conditional on Note B’s trial inputs.

## Finite-box estimates

See [the measurements](MEASUREMENTS.md) and [all summary statistics](logs/summary.txt).

At $\beta=2.4$ the estimated pure SU(2) geometric-mean partition ratio rose from .028 to .859 across the four sizes. Its negative logarithm fell. The two control ratios fell rapidly and their free energies grew. The sign run at 2.4 resolved only the flat-sheet contribution. An additional run at .8 resolved fluctuations in both controls.

## Where to look

| Topic | File |
|---|---|
| Main ideas and differences from the supplied notes | [DISCOVERY.md](DISCOVERY.md) |
| Sign, finite hopping, background subtraction and cold contour proof | [SEPARATOR_THEOREM.md](SEPARATOR_THEOREM.md) |
| Exact periodic links, localized profiles and core correction | [SU2_SU3_BPS_VORTEX.md](SU2_SU3_BPS_VORTEX.md) |
| All-size estimates, entropy, reflection and loop bound | [N4_FLOOR_CERT.md](N4_FLOOR_CERT.md) |
| Monte Carlo estimator, sampling limits and results | [MEASUREMENTS.md](MEASUREMENTS.md) |
| Machine verification, source links and reproduction | [PROOF.md](PROOF.md) |
| Failure modes and live rejections | [BREAKER.md](BREAKER.md) |
| Prior work and attribution | [PRIORITY.md](PRIORITY.md) |
| Quantifiers and open problems | [SCOPE.md](SCOPE.md) |


## Reproduction

Verify the complete archive from its root with `shasum -a 256 -c SHA256SUMS`. The manifest excludes itself. See [the reproduction guide](REPRODUCE.md) for the numerical, Lean and sampling procedures, and [the PDF number ledger](verification/NUMBERS.md) for the typesetting checks. The archived results are from the recorded computations. No fresh simulation is needed for either theorem.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
