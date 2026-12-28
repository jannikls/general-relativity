# History & Errata Log

All releases, pre-release audit repairs, gap notices, retractions, and priority updates are recorded here chronologically.

## `v1.0.0` — 2026-12-28 (Initial Public Release)

Published **9 distinct, non-subsumed self-contained monographs** (214 pages total) across 5 problem families, with reproducible LaTeX sources, standalone FLINT/Arb verification suites, explicit TCB documentation, and SHA-256 manifests.

### Deduplication Notes
- Earlier standalone sub-results (the uncharged $Q=0$ Kerr superradiance slice and individual axial/polar Choptuik sector stepping stones) were omitted from `v1.0.0` because they are strictly subsumed by `Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf` and `Choptuik-All-Ell-Mode-Stability.pdf`.

### Notable Pre-Release Audit Repairs Included in `v1.0.0`
- **`Kerr-Resonance-Multiplicity.pdf`:** Repaired an invalid interval intersection in `outer.cpp` that previously dropped 21,287 boxes; re-closed the enlarged 372,450-node cover and hardened boundary assertions in `opt.cpp`.
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`:** Closed a Theorem 1 boundary-injectivity gap on $|\xi|=1$ via exact recovery $\xi = i(P - P_0)/\mathcal{D}_j(0, P)$ and added a worked degree-4 ball-arithmetic contraction step.
- **`Choptuik-All-Ell-Mode-Stability.pdf`:** Resolved a notation index swap in the triangular principal inverse subsection, added an explicit 4-page symbolic geometric derivation appendix (Appendix C), and verified all 15 bibliography links against Crossref/DataCite.
- **`Christodoulou-3D-Polar-Instability.pdf`:** Added an explicit tensor-derivation appendix verifying all 64 linearized connection-difference components, Einstein contractions, and Weyl scalar expressions, plus stricter framing checks in the native certificate reader.
- **`Hirschmann-Eardley-Polar-Instability.pdf`:** Applied a symmetry repair to the odd-parity matrix-positivity check (re-verified via direct interval Cholesky across 238,996 cells).
- **`Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf`:** Explicitly distinguished fixed-charge spin–mass concavity and strictly negative charge-squared derivatives throughout the certified domains from the indefiniteness of the unused full three-variable Hessian at an interior point.
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`:** Verified both exact 10-digit rational coefficients of the 5th-order elliptic splitting via blind Phase-1 independent conformal-Einstein derivation prior to unblinding.

### Planned Follow-Up (`v1.0.1`)
- Populate the minted Zenodo DOI in `CITATION.cff` and each manuscript's Data Availability section once Zenodo archival is enabled.

## Pre-Release Scaffold — 2026-12-27

- Initialized repository scaffold (`README.md`, `CONTENTS.md`, `HISTORY.md`, `CITATION.cff`, Apache 2.0 + CC BY 4.0 licenses, issue templates, and GitHub Actions workflow).
