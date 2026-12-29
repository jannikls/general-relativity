# Separated massive scalar resonances

This is the standalone proof replay for Jannik Schilling's Kerr–de Sitter manuscript. The Python sources and text seeds require no other project. Use CPython 3.12 and the packages pinned in requirements.txt. Run from this directory. The supplied checksums cover the distributed files before a replay.

```sh
shasum -a 256 -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify_all.py
python3 -O -B verify_all.py
```

The first invocation must finish successfully. The last must fail with RuntimeError reporting "no optimization". Assertions are part of the proof. A local installation of python-flint 0.9.0 in .vendor takes precedence if present. The portable distribution contains no platform-specific binaries. The project working copy has an additional local installation for offline use. The numerical runtime and BLAS may affect diagnostic last digits and aggregate hashes. Check the original manifest before regenerating files. All outputs are written here.

## What to inspect

* verify_all.py runs the symbolic calculations, interval tests and independent diagnostics in fresh processes. It recreates verification.log, individual stage logs, the three output CSVs and two auxiliary SVGs. refusal.log records the separate negative control. Inputs are in proof.py, modes.py, raw.py and tracks_seeds.csv. No generated table is needed to start.
* derive.py and identities.py check the metric, gauges and polynomial identities. metric.py and barrier.py give independent symbolic derivations. HIGH_M.md records the analytic argument. Functional analysis and the interpretation of a residue require mathematical review.
* model.py supplies the quartic chart and polynomial coefficients. proof.py implements the spatial recurrence, uniform tails, truncated parameter jets and Newton centers. certify.py proves the real inclusions and uniform complex-loop estimates. Read the box entries in order s, L, x, b, L1, L2. A printed radius includes decimal and ball rounding.
* arms.py validates double roots. Its ds is a nominal offset from a refined dyadic center. modes.py and tracks.py check complex inclusions, parity, rational control groups, frequency disjointness and the uncharged cubic cutoff. The labels indicate seed families only. In modes.csv the a, Lambda and mu columns are a/M, Lambda M^2 and M mu. The CSVs are rounded for plotting. Use the stage logs for bounds.
* shoot.py integrates both original second-order equations with SciPy. raw.py independently solves the first-order flux equations from decimal inputs, discarding ball radii. Its runs at 60, 68 and 80 digits include the real crossing. loop.py follows the larger complex loop numerically. These tests are separate from the certificates.
* figures.py produces the original diagnostic SVGs. The publication figures use the same CSV and log data with the source archive's make_figures.py. The source archive also contains audit_manuscript.py and check_pdf.py. Place this directory beside manuscript.tex for the joint audit.

The exterior infimum is bounded at each fixed rotating, uncharged, simple-horizon geometry and finite scalar mass. The proof does not address generic interior transmission or nonlinear censorship. The cubic poles are sector-specific. Both physical inputs are real and their local cyclic permutations use complex mass squared.
