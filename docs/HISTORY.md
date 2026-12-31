# History

## v3.0.0 (2026-12-31)

- Added Wave 3 preprints, LaTeX sources, and verification suites covering conditional all-spin ($0 < a/M < 1$) Kerr inner-horizon optical graviton positivity on the rotation axis and on two fixed $1/4$-radian polar caps, conditional all-spin rotation-axis positivity for optical gravity, photons, and up to five massless Weyl fields, all-latitude optical graviton positivity across $[1980/9901, 1)$ ($80.002\%$) and across the small-spin cap $0 < a/M \le 10^{-8}$, conditional all-latitude free Standard Model positivity across $[165/557, 1)$ ($70.38\%$) and $[1580/6341, 1)$ ($75.08\%$), corrected slow-spin Standard Model profiles and the 34-digit asymptotic Weyl-flavor threshold ($N_\nu^{\mathrm{crit}} \approx 575.675$), two-parameter Kerr–Newman quantum inner-horizon phase diagrams and critical cones, uniform all-azimuthal Kerr–Newman transformed Morawetz estimates through $M|\omega_{\mathrm{phys}}| = 1$ and high-frequency non-trapping regimes, regular angular Starobinsky positivity and exact thermal flux-transfer quotients for axisymmetric Kerr–Newman perturbations, four-dimensional JMaRT soliton spin ceilings and $5{,}476\times$-enhanced gravitational Love numbers, complete zero-kernel 4D Weyl contact classification through sixteen derivatives ($220/220$ directions across weights 8–16), and real-data DESI DR2, ACT DR6, SPT-3G, Planck PR4, and supernova constraints on exponential dark energy and Swampland slopes.
- Attached four large verification archives (23.1 MB to 138.3 MB) to the `v3.0.0` release and recorded their SHA-256 digests in `docs/SHA256SUMS.release-assets`.

## v2.0.0 (2026-12-31)

- Added Wave 2 preprints, LaTeX sources, and verification suites spanning Kerr and Reissner–Nordström inner-horizon graviton and Standard Model quantum flux positivity, full-triangle Kerr–Newman transformed Morawetz estimates and all-$m$ trapping, five-dimensional topological stars and minimal supergravity all-sector zero static Love numbers, multi-bubble elliptic zero-Love selection and continuum three-rod tidal bounds, all-orders four-dimensional graviton contact visibility and higher-derivative rigidity, curved-space Weyl double copy obstructions and classifications, rotating and charged Penrose inequalities and non-axisymmetric vacuum counterexamples, symmetry-free three-era Mixmaster Cauchy coding on $S^3$, four-dimensional Euclidean de Sitter and Nariai one-loop Standard Model determinants and observer contour phases, Kerr–Newman–de Sitter entropy-deficit bounds and rotating exterior algebras, relativistic clusters, Einstein–Euler collapse and I-Love-Q bounds, covariant Einstein–GRMHD shocks and Onsager thresholds, public gravitational-wave and pulsar-timing analyses (GWTC-4.0, NANOGrav 15-year, LVK O4, GW250114, DESI DR2, Eöt-Wash, and LIGO S5/Holometer), and fixed-spacing lattice and continuum Yang–Mills theory.
- Attached four large verification archives (8.9 MB to 75.7 MB) to the `v2.0.0` release and recorded their SHA-256 digests in `docs/SHA256SUMS.release-assets`.

## 2026-12-30

- Added preprints on Evans–Coleman radiation-fluid critical collapse (`50 pp.`), inner-extremal regular black hole quantum Unruh flux blowup (`27 pp.`), eternal Kerr inner-horizon all-mode quantum flux bounds (`21 pp.`), the Demmel–Saueressig–Zanusso $f(R)$ fixed-point smoothness obstruction and analytic crossing (`25 pp.`), near-extremal Kerr spin-two Efimov scaling and quadratic-gravity throats (`37 pp.`), arbitrary-multipole black-hole gyroscopic tidal exchange (`27 pp.`), dimensional-regularization scheme conversion for 4D black-hole cubic Love numbers (`34 pp.`), 4D $SU(3)$ and $SU(2)$ strong-coupling lattice mass gap and Wilson area law (`37 pp.`), 3D $SU(3)$ and $SU(2)$ strong-coupling lattice mass gap and Wilson area law (`42 pp.`), and the uniform all-finite-$N$ bosonic $SU(2)$ Yang–Mills matrix mass gap (`26 pp.`).

## 2026-12-29 (post-v1.1.0)

- Upgraded relativistic-fluid self-similar quadrupole instability (`21 pp.` → `31 pp.`) with the 41-digit Ori–Piran local visibility threshold, strict growth-rate monotonicity, moving-disk zero uniqueness, and Lipschitz-to-analytic sonic regularity; upgraded 3D sine-Gordon and $\phi^4$ breather nonexistence (`42 pp.` → `82 pp.`) through $45\varepsilon/\sqrt{\lambda}$ with nonradial restrictions and 90 auxiliary Lean 4 theorems.
- Added preprints on nonlinear teleparallel $f(T)$ metric non-uniqueness (`41 pp.`), near-horizon extremal Kerr–Newman spectral crossings and local one-loop heat kernel (`29 pp.`), and rotating Kerr quadratic quasinormal modes (`32 pp.`).
- Reorganized the repository into top-level topic folders, placing each paper's PDF, `source/`, and `code/` together and moving repository metadata into `docs/`.
- Replaced the restricted Kerr–AdS Hawking–Reall mode-stability draft (`24 pp.`) with the sharp necessary-and-sufficient Hawking–Reall threshold preprint (`56 pp.`), and added preprints on all-subextremal Kerr–de Sitter spin-two mode stability (`53 pp.`), Kerr–Newman–de Sitter separated-mode exclusions (`44 pp.`), and tree-level graviton positivity and crossing spin bounds (`39 pp.`).
- Replaced the extremal Kerr second-order horizon charge balance draft (`15 pp.`) with the repaired compensated manuscript (`24 pp.`), replacing the uncompensated Theorem 3 rate with all 210 compensated quadratic coefficients certified to 54 decimal places and passing all 8/8 dynamical tolerance checks.
- Updated smooth non-analytic Kerr–de Sitter uniqueness (`43 pp.` → `48 pp.`) with expanded attributions and derivations, explicit scope comparison against Kuang's Physics Commons Theorem G, explicit Lean-vs.-prose demarcation, and a standalone Lean 4.37.1 replay log (`evidence/lean-replay.log`).
- Rebuilt Kerr–Newman scalar superradiance and Choptuik all-$\ell$ mode stability sources and refreshed the unbundled 27 MB Choptuik release asset on `v1.1.0`.

## v1.1.0 (2026-12-29)

- Unpacked all tracked LaTeX sources (`preprints/*/*-source/`) and verification suites (`verify/*/`) directly into the repository tree for direct browsing and local verification.
- Removed prebuilt platform binaries (`vendor/flint/`) so all verification suites run against standard local FLINT and `python-flint` installations.
- Omitted third-party `RefAplusB.dat` (Reiterer and Trubowitz, `arXiv:1203.3766`) from the `Choptuik-All-Ell-Mode-Stability-code.zip` release asset and documented the fetch-and-hash procedure.
- Renamed `Unconditional-3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf` to `3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf` to reflect its explicit small-amplitude threshold.
- Updated `README.md`, `VERIFICATION.md`, `CITATION.cff`, and `LICENSE-MANUSCRIPTS` with pinned dependency versions, zero-dependency spot checks, and per-paper scope limits.

## v1.0.0 (2026-12-28)

Initial public upload of preprints, LaTeX sources, and verification archives, with the two large Choptuik verification archives attached as GitHub release assets.
