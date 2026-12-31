# What was certified

[Formal source](proof/Audit.lean) · [Lean transcript](logs/lean.log) · [Symbolic source](src/eh.py) · [Symbolic transcript](logs/eh.log) · [Arb source](src/cert.cpp) · [Six-run comparison](logs/comparison.log)

## Lean 4.37.1

The proofs were checked using the release binary, commit `6be762c4573d467cf3159beda61a8e74cc269a36`. The transcript gives the exact commit and the SHA-256 of the source. It reads the prebuilt Mathlib library through remote `LEAN_PATH`. All 21 theorems compiled. Every declaration's axiom report is limited to the standard axioms `propext`, `Classical.choice` and `Quot.sound` or subsets. No placeholder proof was used.

* `Leg` specifies \(P_0=1,P_1=x\) and Bonnet's recurrence. `descent` and `leg_energy` bound \(E(a,b)=(1-x^2)a^2+(b-xa)^2\) by its initial value \(1-x^2\). The decrease in a step is \((1-r^2)(xa-b)^2\) with \(r=(n+1)/(n+2)\). `leg_bound` deduces \(P_l\le1\) for \(x^2<1\). This proof takes no per-mode positivity hypothesis beyond the recurrence and the nonnegative weights.
* `covariance_identity` proves the exact finite unweighted difference formula for an arbitrary finite set. `cutoff_positive`, `band` and `no_zeta` prove nonnegativity, monotonicity under inclusion and incompatibility with the negative number in (16) for \(A>0,\theta\ne0\). `quadratic_sum` sums the small-angle coefficients to \(N(N+1)/8\). `green_weight` proves the [2, 2.16] comparison for \(l\ge1\). These lemmas do not justify interchanging an infinite sum and the angular limit.
* `adm_trace`, `boundary`, `action` and `relative_sign` check the trace contraction, the expanded divergence identity, the −2 ratio and opposition of the two kinetic signs. `constraint`, `trace_only`, `scalar_normalization` and `weyl_null` check the nonzero-mode implication, trace plus Hamiltonian equations, field rescaling and conformal null identity. The actual Christoffel, Ricci and tensor-mode computations are in SymPy. Lean takes reduced scalar expressions as inputs.
* `ir`, `s5_sufficient`, `s5_inverse` and `conservative_limit` check the suppression inequality, a sufficient numerical low-frequency inequality at 460 Hz, its general inversion and ordering of the floored and unfloored limits. These are deterministic lemmas. They do not prove an experiment's sampling law.

The core transcript records four live changes. The [extended transcript](logs/lean_extended.log) also covers the IR, S5 and source changes, seven in all. Removing the negative sign from `no_zeta`, changing −2 to +2, changing 8 to 4 in the angular coefficient, and negating the variance prefactor all failed type checking at the affected proofs. The first rejection is a failed proof of a modified assertion. Mutation failures alone are not counterexample proofs. The transcripts record cleanup as `CLEANED`.

## Arb on three hosts

| Host | System | FLINT | Evidence |
|---|---|---|---|
| arm64 | Darwin arm64 | 3.6.0 | [log](logs/arm64.log) · [values](results/arm64.tsv) |
| linux_a | Linux x86_64 | 3.0.1 | [log](logs/linux_a.log) · [values](results/linux_a.tsv) |
| linux_b | Linux x86_64 | 3.0.1 | [log](logs/linux_b.log) · [values](results/linux_b.tsv) |

Each job uses three standard C++ threads without OpenMP. Precisions run in sequence. Both Linux processes ran with a virtual memory ceiling of 2457600 KiB. Each temporary workspace was removed and its absence verified.

Each of the six runs prints 814 named real balls, including controls and alternative conventions. [Comparison](src/compare.py) reparses the printed intervals at 640 bits, checks finite values, absence of duplicate keys, equality of key sets and all 15 pairwise overlaps per entry. It also checks the Lean source digest, axiom-report count, mutations and cleanup. The report tests **printed enclosures**. Decimal output is rounded to at most 23 significant digits, and several analytic or quadrature enclosures are deliberately much wider. Agreement across builds cannot eliminate a shared algorithm error. The updated checker also compares 11 headline outputs with the archived independent quadrature at relative tolerance 1e-8 and rejects repeated precision blocks. These additional checks are regression tests. The comparison transcript includes them. See the [eight corruption tests](logs/mutations.log).

### Response bounds

For length ratio \(b\) evaluate moments
\[
 M_n(x,b)=\int_0^1 (br)^n\cos[x(1-r)]dr
 = b^n\sum_{j\ge0}{(-x^2)^j n!\over(n+2j+1)!}.
\]
Taylor's theorem through degree \(2N-1\) followed by the beta integral bounds the remainder after \(N\) terms by the absolute first omitted term. Shifted moments follow by the binomial theorem. Expand each sinc to index \(N\), using the sine polynomial through degree \(2N+2\) and its remainder. Here the squared dimensionless distance is bounded by 3. The two omitted tails together are at most \(2(9x^2)^{N+1}/(2N+3)!\). `arb_add_error` uses an absolute magnitude even for a signed argument. Indices 84, 58, 16 and 24 cover the 704 h, 145 h, S5 and O4 fits respectively. The early-run tridiagonal covariance is handled by bidiagonal Cholesky solves. All other primary cross fits use diagonal published or digitized errors.

### Angular bounds

With \(z=\sin^2(\theta/2)\), the terminating hypergeometric polynomial for \(P_l(1-2z)\) and reversal of two **finite** sums give
\[
 \sum_{l=0}^N{1-P_l\over l+1}
 =\sum_{k=1}^N(-1)^{k+1}z^k{2k\choose k}
   \sum_{j=0}^{N-k}{ {j+2k\choose2k}\over j+k+1}.
\]
Writing \(m=N-k\), reduce the inner sum \(H_r=\sum_{j=0}^{m}{j+r\choose r}/(j+k+1)\) by
\(H_r=[{m+r\choose r}+(r-k-1)H_{r-1}]/r\).
This follows by splitting \(j+r=(j+k+1)+(r-k-1)\) and summing the binomials. Start at \(r=2k\) and stop at \(k+1\). It avoids iterating through \(10^{24}\) terms or subtracting nearly equal floating point numbers. At fixed \(l\) the next absolute term ratio is \(z(l-k)(l+k+1)/(k+1)^2\). Its upper bound at \(l=N\) decreases with \(k\). After 85 terms, or 32 at \(N=32\), the program checks that bound is below 1/2 and adds twice the bound times the last magnitude. For 32 it also compares a direct recurrence at 0.03 rad. Cases with \(N\theta>10\) are omitted by the driver. Exponential windows use the generating function directly.

For the flat propagation model expand
\[
 I(U)=\sum_{n\ge1}{(-1)^{n+1}(U/2)^{2n}\over(n!)^2\,2n(2n+1)}.
\]
At \(U\le170\) the omitted alternating tail after 300 terms is bounded generously by \((U/2)^{600}/(300!)^2\). For larger \(U\) use \(\log(U/2)+\gamma-1\) with error at most \((6+\log U)/U\). To see the bound, put \(F(v)=\int_0^v(1-J_0(t))dt/t\). The Bessel Mellin transform \(2^{s-1}\Gamma(s/2)/\Gamma(1-s/2)\) has constant term \(\log2-\gamma\) at zero, so \(F(v)-\log(v/2)-\gamma=\int_v^\infty J_0(t)dt/t\). Using \(J_0=J_1'+J_1/t,\ |J_1|\le1\), the tail is bounded by \(3/v\). More sharply, \(I(U)=F(U)-1+U^{-1}\int_0^U J_0(t)dt\). The last integral has magnitude at most \(3+\log U\) by splitting at one and using the same identity. This proves the stated error. The continuous cutoff roots use 90 bracket steps and monotonicity. The relation between these functions and astronomical propagation remains a physical assumption.

### Statistical inversions

Normal quantiles use Arb inverse erf. The S5 calibration trial has \(v=\log[(1+.102^2)(1+.103^2)]\). Integrating a flat prior in nonnegative amplitude introduces a factor \(1/g\) in the gain mixture, shifting \(\log g\) from mean \(-v/2\) to \(-3v/2\) at variance \(v\). The root equation is
\[
 E_{\rm tilted}\Phi((gU-\hat\alpha)/\sigma_*)=1-0.05\Phi(\hat\alpha/\sigma_*).
\]
The integrand is monotone. The program brackets its normal integral on 640 intervals from −9 to 9, adds both tail probabilities to the upper bound and verifies opposing signs around the root. O4 uses the integer-shape gamma CDF \(1-e^{-q}\sum_{k=0}^{n-1}q^k/k!\), 100 bisections and interval comparisons for each minimum. The [fit report](HOLOMETER_LIGO_FIT.md) gives the sampling assumptions.

The enclosures start with the decimal inputs as stored. The source also prints a separate example with uncertainty in \(G\). Extraction from PDF paths, the data masks and FFTs, interpretation of published fits, and the long-distance optical approximation are outside the certified arithmetic. [Independent SciPy calculations](src/independent.py) use Gauss–Legendre quadrature, normal-weight Gaussian quadrature, direct Bessel integrations and SciPy's gamma inverse. See the [numerical comparisons](results/independent.log).
