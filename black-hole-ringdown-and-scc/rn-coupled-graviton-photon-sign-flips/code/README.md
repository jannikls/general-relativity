# Reissner–Nordström radiative flux with continuum bounds

**Two coupled sign changes and the scalar crossing are bracketed.** The proposed low-charge crossing near 0.59760 is still a numerical conjecture. Its retained frequency integration remains open. This archive does not establish a three-flip theorem.

| Canonical Unruh ingoing model | Lower charge | Upper charge | Endpoint signs |
|---|---:|---:|:---:|
| Graviton and photon | 0.93843404816 | 0.93843404825 | −, + |
| Graviton and photon | 0.98780448535 | 0.98780448544 | +, − |
| Minimal scalar | 0.96502052040 | 0.96502052049 | +, − |

[Zilberman, Levi and Ori (2020)](https://doi.org/10.1103/PhysRevLett.124.171302) discovered the positive-to-negative ingoing Unruh scalar sign change near 0.9650. The scalar row refines its location.

The [sign table](CERTIFIED_THREE_FLIPS.md) includes all-frequency, all-multipole enclosures at nine charges. [Discovery](DISCOVERY.md) explains the simplifying identity. The [analytic proof](PROOF.md) and [error estimates](TAIL_AND_QUADRATURE_BOUNDS.md) support the computer-assisted results for the prescribed model. The [near-extremal proof](NEAR_EXTREMAL_LAW.md) derives the ingoing coefficient \(-59/(5544\pi^2)\) multiplying \((1-Q^2/M^2)^5\) at \(M=\hbar=1\).

The [exterior emission rates of Brown, Iliesiu, Penington and Usatyuk](https://doi.org/10.1007/JHEP01(2026)109) already determine the order and magnitude of the gap. The interior current and domination prove that the outgoing component is of smaller order.

[Verification](BREAKER.md) records the division of work. Three hosts evaluated angular bounds and the exact moment at 256 and 512 bits. The frequency panels were distributed across hosts. Lean 4.37.1 checked 44 supporting theorems with 12 rejected mutations. The ODE analysis, numerical verifier and full continuum conclusion remain outside Lean. Read [scope](SCOPE.md) and [priority](PRIORITY.md) before citing.

Verify file integrity with **shasum -a 256 -c SHA256SUMS**. The core manifest covers 180 files. See checks/README.md for the supplementary evidence and its separate manifest.
