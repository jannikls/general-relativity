# Memory-burdened black holes in four dimensions

Jannik Schilling • Numerical data, verification code and mathematical certificates • 2 January 2027

This supplement accompanies *The GSL mirror absorption theorem and multi-messenger bounds from KM3-230213A*. It contains the numerical inputs needed for the paper's certificates. No network connection, private notes, external data directory or prebuilt executable is required for verification.

## Verify the release

First authenticate the ZIP against an independently obtained SHA-256 digest. Extract it into an empty directory and run these commands from its root using Python 3.10 or later. The default check uses only the standard library. The reference environment is Python 3.12.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B code/check.py
```

The last line must be `PASS`. The verifier refuses optimized Python, additional files, symlinks, missing entries and manifest edits. It pins the manifest with only the verifier’s own digest masked and checks the actual verifier digest as well. A separate inventory entry binds the verifier text after replacing just its embedded manifest comparison with the token PIN. This catches accidental edits to the verifier even when its ordinary checksum has been refreshed. This cannot authenticate simultaneous replacement of the code and its trust anchor. Keep the release intact. Use a second extraction for any calculations that rewrite tables.

## What the tests establish

- `code/rational.py` proves equality of the rational upper and lower bounds on the full 44 by 28 decimal matrix, checks both bounds against both precisions of each run, and verifies the grid summary.
- `code/saddles.py` solves the proposed active systems and checks all retained row and column inequalities exactly. It also checks the alternative 2 EeV limit, one-cut and five-cut deletions, wider count band, three changes of the first ceiling and the first feasible multiplier. See `results/saddles.txt` for the exact fractions, inactive margins and binding sets. Indices start at zero. The 2.5505335744 minimum applies to the printed nonnegative cone. Dropping only the first KASCADE-Grande cut reduces it to 0.61023726.
- `code/observables.py` checks the single-mode example, direct and proxy exposure statistics, and the stationary burst intensity using the tabulated spectra. `code/screen.py` separately reconstructs the seven screens from the formation nodes with decimal arithmetic.
- `code/check.py` compares the six archived Arb blocks at 256 and 512 bits as exact decimal enclosures in row order. All 610 rows intersect simultaneously. The three occurrences of C4Teq represent different bath contents. The individual spectra use affine integration. The mixture matrix instead uses an augmented logarithmic grid. High precision refers to calculations on fixed inputs.
- `code/Mirror.lean` proves 15 algebraic, logarithmic and inequality statements. `logs/lean.txt` contains the compilation record and six rejected edits. Seven further variants were rejected in a separate verification. Those seven outcomes are reported in the paper and their edits are reproducible with `code/controls.py`. The offline checker verifies the archived six, the source digest, and the 15 standard axiom reports. It does not invoke Lean or infer the physical assumptions, likelihoods or data from these proofs.

Archived transcripts have machine names and temporary paths removed. The three run identifiers describe a processor family or distinguish two Linux executions. One group of numerical labels is standardized to `proxy` in the C++ source and printed records. The compiler records retain the original source digest explicitly marked as historical. The 19 numerical inputs in each record are unchanged. The manifest authenticates the public source, and recompiling it with FLINT 3.0.1 reproduced the public Linux output byte for byte.

## Recompute the Arb enclosures

In a clean extraction with a C++17 compiler and development libraries for FLINT 3, MPFR and GMP, use the following command. The source reads only the verified input tables. Do not feed untrusted tables to the stand-alone C++ program.

```sh
python3 -B code/rebuild.py
```

This first runs the offline checks, then creates a temporary executable and tests both new blocks against all six archived blocks. Compiler and library search options can be set with CXX, CPPFLAGS and LDFLAGS. The two precision workers share a source. Agreement does not control astrophysical uncertainties.

## Repeat the physical folds

Use a separate working copy with Python 3.12, NumPy 2 and SciPy. A C++17 compiler is required for the optional scattering calculation. Run each step from the root of that copy. The first command recomputes the archived greybody table and may be skipped to reproduce the shower folds on the archived primary inputs.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B code/scatter.py
python3 -B code/exposure.py
python3 -B code/comparison.py
python3 -B code/shower.py
python3 -B code/grid.py
```

The last two commands write data and the floating scan. Regeneration may change the last digits. Compare numerical values with the sealed copy before interpreting differences. The exact certificate belongs to the released decimals. The 22,000 g comparison uses its own archived spectral input and inversion prescription and yields 2.714265968. The independent piecewise affine fold gives 2.734848. Neither is the minimum over the mixture matrix.

## Formal replay

Use Lean 4.37.1 (commit `6be762c4573d467cf3159beda61a8e74cc269a36`) and an already prepared Mathlib project at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Set RELEASE to the absolute path of this extracted directory. From the Mathlib project run

```sh
lake env lean -DwarningAsError=true "$RELEASE/code/Mirror.lean"
python3 -B "$RELEASE/code/controls.py" "$RELEASE/code/Mirror.lean"
```

The second command first checks the clean file, then compiles each of 13 changes separately. The dilute edit targets the statement alone. The older transcript changed two occurrences. A failed proof after an edit does not establish a general impossibility result. Only propext, Classical.choice and Quot.sound occur in the 15 axiom reports.

## Data

[Data dictionary and provenance](DATA.md) gives units, conventions and optional primary-source extraction details. The code and data are research materials. The stationary population comparison cannot be applied to a single burst as simultaneous observations. The dark-matter results are grid screens with shared inputs and varying statistical coverage.
