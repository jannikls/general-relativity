# Timelike translations and scalar resonances of D1–D5–KK solitons

Jannik Schilling · Reproducibility supplement · 1 January 2027

This supplement accompanies the mathematical derivations in the paper. It contains the two positive Lean sources, the generated census, complete decimal spectral centers, search and enclosure programs, independent checks, fit parameters and numerical evidence. All computations refer to the smooth quotient and conventions of the paper.

## Reading the results

* The soliton rows of `logs/setC-512.jsonl` give the 14 pairs of centers. Each `z` and `L` is a real and imaginary pair of decimal strings. Parse them directly in ball arithmetic. The radius is 2 to the power −64 in each complex coordinate. The extra rows are controls. The independent Kerr (2,0) calculation appears in `evidence/roots-full.log` and the test at the archived Kerr center in `evidence/constants.log`.
* The `.infinite` files give the radial and angular infinite-system bounds. Files ending in `.check` concern finite sections. Three archived runs, each at two precisions, use the same underlying software. Their public labels are setA, setB and setC. Recomputations use a separate replay label. The timing field is incidental.
* `data/family.csv` is the fixed reconstructed sample. The four parameter columns determine the exact votes. The last two columns are diagnostics. Row 1062 reverses the earlier grid vote. Neither the sample nor the equal split defines a probability measure.
* `data/fits.txt` lists the trial coordinates. The two grid summaries are `data/ff.csv` and `data/fisher.csv`. The 180 continuous projections are in `data/continuous.csv`. Continuous overlaps and the fixed time slopes are in `logs/*.continuous`. Use `evidence/overlap.log` for the six independent integrals, support losses and interval bounds on curvature crossings. The grid estimate of retained power in the curvature program is a diagnostic only.
* `evidence/optimizer.log` records each start, least-squares flag and evaluation count, simplex flag and iteration count, and match. The summary in `evidence/termination.txt` gives the detector, two masses, number of starts, successful stops at each stage, highest match and its final flag. Three of the six principal winners reached the 200-iteration limit. The legacy search returned a poor match for the EMRI. We assign no validated nonlinear threshold to it.

The nominal intervals between 9 and 47 concern overlap of extrapolated functions. All six principal fits violate the diagnostic support and curvature conditions. Empty support means no in-band template power. The normalized match is then undefined. These results carry no calibrated significance or observational exclusion.

## Running the checks

Verify the distributed ZIP against the external checksum before extraction. From the extracted root verify the included manifest, then run each group in a compatible environment. Each command checks the manifest again and creates a new temporary directory for its outputs. The shell driver returns nonzero on any failed check. The commands below assume Bash, standard POSIX utilities and Python 3.12. Use absolute paths when setting PYTHON, LEAN_BIN or TMPDIR.

```sh
shasum -a 256 -c SHA256SUMS
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
export PYTHON="$(command -v python)"
bash verify.sh controls
bash verify.sh algebra
bash verify.sh numerics
bash verify.sh tables
```

The Python checks require assertions. The optimized-mode rejections are intentional. The controls compare all six archived sets, regenerate the summaries, exercise the 24 bad cases in three interpreter modes and directly test both optimization flags on all 15 core programs. The algebra group recomputes polynomial identities, spherical expansions, the reconstructed grid and the original search starts. The numerics group regenerates both precisions, finite and infinite proofs, the fine grid, both continuous calculations and the independent checks. Run with one computational thread. No network access is required once dependencies are installed.

For exact regeneration of optimizer text the reference environment was x86-64 Linux, Python 3.12.3, with the versions in `requirements.txt`. The main spectral replay used Python 3.12.15 on arm64 with python-flint 0.9.0 and FLINT 3.6.0. Strict comparisons can expose platform-dependent floating-point or optimizer differences. The fixed-trial integrations take the sealed coordinates and require no optimizer success flags. The two text files in `reference/` are archived source inputs. Their event-like labels and distance shorthand belong to the legacy search. The driver checks their digests before loading instrumented code. No event data are used.

For the formal group use Lean 4.37.1 with built Mathlib v4.37.1 at revision `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Start in a project with those imports available.

```sh
export LEAN_PATH="$(lake env printenv LEAN_PATH)"
export LEAN_BIN="$(lake env which lean)"
cd "$SUPPLEMENT"
bash verify.sh formal
```

Set SUPPLEMENT to the absolute extracted directory beforehand. The imported paths must be absolute. No precompiled proof objects are included. The script runs Lean with one worker, checks the exact 137 dependency lines and the axiom-free census, regenerates 51 altered statements, and checks individual diagnostic locations and counts. The errors in `lean/Mutants.log` are intentional. The analytic energy, tail and fixed-point arguments and the interpretation of the model functions are given in the paper. Lean proves the indicated algebra, inequalities, conditional implications and fixed integer census.

## Printed numbers

With Poppler pdftotext 26.12.0 available, supply the published PDF as a second argument to the tables group.

```sh
bash verify.sh tables ../manuscript.pdf
```

The group regenerates the TeX data rows, including outward bounds, and checks the independent arithmetic comparisons. To retain generated rows in a new directory, run `python checks/tables.py generated`. The 438 rounding and bounding records are in `evidence/rounding.tsv`. The PDF test matches 91 signed data rows, six component values and three uncertainty intervals, the degree table, bibliography and numbering. The reviewed analytic ledger in `evidence/analytic.tsv` links the other ordered tokens to equations, input conventions, axes, citations and proof sources. This is a transcription check for the written mathematics. It adds no formal proof of the analytic steps.

The occurrence index `evidence/tokens.tsv` counts digit runs with an optional fractional part in raw PDF text, including labels, indices, versions and page numbers. Poppler can join a base and superscript, for example 80 squared as 802, 25 to powers five and six as 255 and 256, or powers of ten as 106. The numerical row tests account for this extraction convention. Other extraction versions can change line numbers or glyph grouping.

## Integrity and provenance

The original 94-item manifest was checked before staging. Its SHA-256 was `e2430d4b43ba69e06b0f289b5cafcd1e6eb50cc62dde92ee918086346e3eba5e`. All 34 parent files were checked against the parent manifest with digest `dff7d59083269e34e4f5f7e21c7d118caea8cc335499fc0e9b28f7630732093c`. The parent report digest was `8c9863dc653e56830607177ddf1ff6128964accc6f786b2102c533a4cda0c954`.

The verification patch had SHA-256 `7f004c24327b27058d1cfef59b5bfee9595b3c103c405db9712cae0d8767c616`. The before and after fingerprints in `evidence/inputs.tsv` describe those development inputs with public names. The normalized diff in `evidence/changes.diff` documents the changes. It is already applied. For the files here use the separate release manifest. The public edition replaces run identifiers, renames the comparison program and Lean namespace, uses an environment-supplied compiler and strengthens diagnostic checks. The paper supersedes the earlier narrative reports. Checksums bind bytes and do not establish authorship or priority.
