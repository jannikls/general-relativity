# Kerr gravitational quadrupole modes

Supplement to Jannik Schilling, *All-spin simplicity and extremal bifurcation of Kerr gravitational quadrupole quasinormal modes*.

## Reproduce the proof calculations

Unpack into an empty writable directory. Run in that directory.

    shasum -a 256 -c SHA256SUMS
    python3 -B verify_all.py
    shasum -a 256 -c SHA256SUMS

Expect OK lines on each checksum pass, a PASS line and exit status zero. The verifier checks the 37 continuation files in INPUTS.sha256. Do not disable assertions. Run in a fresh process. Eight workers are used and their output may be interleaved. The reference transcript is a record of the original calculation. Library paths and message order can vary.

The tested environment is Apple Silicon macOS with Python 3.12, SymPy 1.14.0, Apple clang++ with C++17 and native FLINT 3.6.0 under /opt/homebrew (including headers and dependencies). Install `python-flint` (tested with 0.9.0) and SymPy (tested with 1.14.0) in the active Python environment. Native and Python arithmetic exchange enclosing decimals. The project kernel is compiled locally each time. The replay uses no network, external data directory, or prebuilt project kernel. Other platforms require a matching Python binding and an adapted native build. Check the original manifest before any port. No cross-platform bitwise guarantee is intended.

The entry point checks the separation identities and frequency comparisons, regenerates charts.csv, replays the two compact-spin continuations and complex double root, and produces two diagnostic SVGs. In charts.csv the first complex coordinate is P for zero damping and w otherwise. Columns ex, eA and ez are absolute radii. Use exact panel endpoints from the article, clipping at zero and b0. The narrow join calculations run separately. The last two messages refer to the corrected phase-dependent theorem only.

For the article figures, with Matplotlib 3.10.3 installed, run

    python3 -B reference/plots.py

This creates two PDFs in figures. Plot rounding is for display only. The optional command python3 -B reference/independent_qnm.py separately checks the three extremal roots by interval shooting and compares 27 finite-depth near-extremal approximations. The latter are diagnostics.

## Provenance

The two continuation directories in inputs contain just the required modules, path data, anchors and double-root witnesses. Paths for those continuation imports are self-contained inside `inputs/`. The arithmetic, cut checks, thresholds and chart data are unchanged. Use the top-level manifests (`SHA256SUMS` and `INPUTS.sha256`) for this release. See the article for the analytic hypotheses, sheet, normalization and proof.
