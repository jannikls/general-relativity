# History

## 2026-12-29 (post-v1.1.0)

- Replaced the restricted Kerr–AdS Hawking–Reall mode-stability draft (`24 pp.`) with the sharp `iff` Hawking–Reall threshold monograph (`56 pp.`), and added monographs on all-subextremal Kerr–de Sitter spin-two mode stability (`53 pp.`), Kerr–Newman–de Sitter separated-mode exclusions (`44 pp.`), and tree-level graviton positivity and crossing spin bounds (`39 pp.`).
- Replaced the extremal Kerr second-order horizon charge balance draft (`15 pp.`) with the repaired compensated manuscript (`24 pp.`), replacing the uncompensated Theorem 3 claim with all 210 compensated quadratic coefficients certified to 54 decimal places and passing all 8/8 dynamical tolerance checks.
- Updated smooth non-analytic Kerr–de Sitter uniqueness (`43 pp.` → `48 pp.`) with expanded attributions and derivations, explicit scope comparison against Kuang's Physics Commons Theorem G, explicit Lean-vs.-prose demarcation, and a standalone Lean 4.37.1 replay log (`code/evidence/lean-replay.log`).
- Rebuilt Kerr–Newman scalar superradiance (removing internal cross-references) and Choptuik all-$\ell$ mode stability (removing pending-DOI and in-preparation placeholders and refreshing the unbundled 26.7 MB release asset).

## v1.1.0 (2026-12-29)

- Unpacked all tracked LaTeX sources (`preprints/*/*-source/`) and verification suites (`verify/*/`) directly into the Git tree so every source file and script is directly readable and greppable.
- Removed 42 prebuilt macOS arm64 binaries (`vendor/flint/`), internal audit/scrub scripts, leaked local host paths, and unshipped audit references from verification directories.
- Removed third-party `RefAplusB.dat` (Reiterer and Trubowitz, `arXiv:1203.3766`) and stale intermediate log banners from the `Choptuik-All-Ell-Mode-Stability-code.zip` release asset (reducing it from 80 MB to 27 MB) and documented the exact fetch-and-hash procedure.
- Renamed `Unconditional-3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf` to `3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf` to match the manuscript's small-amplitude hypothesis.
- Updated `README.md`, `VERIFICATION.md`, `CITATION.cff`, `LICENSE-MANUSCRIPTS`, and `.github/workflows/verify.yml` to fix entry-point paths, pin dependency versions, restore zero-dependency spot checks, and document known scope limits (including the uncompensated Theorem 3 caveat on the extremal Kerr charge-balance draft and the Kuang Physics Commons Theorem G overlap on Kerr–dS uniqueness).

## v1.0.0 (2026-12-28)

Initial release of preprints, LaTeX sources, and FLINT and Arb verification archives, originally cut with 9 preprints and updated prior to public announcement as additional preprints were added (with 3 subsequent preprints — smooth non-analytic Kerr–dS uniqueness, 3D sine-Gordon and $\phi^4$ breathers, and the updated 3D cubic Klein–Gordon breather manuscript — committed after the `v1.0.0` tag). The two large Choptuik verification archives were attached as GitHub release assets.
