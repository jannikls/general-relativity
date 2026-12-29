# Polar instabilities of the Hirschmann–Eardley solution in gravitational collapse

Jannik Schilling

This supplement contains all project sources and numerical inputs for the calculations in the paper. It uses no files outside its own tree other than installed software. Run the scripts in a writable extraction. The full calculation requires substantial memory for the 224-node complex interval solve.

## Environment

The tested environment used Python 3.12, Apple Clang 17, C++20, FLINT 3.6.0 with Arb, MPFR and GMP on arm64 macOS. Python package versions are in `requirements.txt`. The C++ programs need the native development headers and libraries in addition to the Python wheel. On macOS the script locates Homebrew prefixes. On Linux it uses the standard compiler and linker search paths. Use a recent FLINT 3 with integrated Arb. The compiler can be selected with `CXX`. Matplotlib is only needed to redraw the two figures.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
sh replay.sh
```

The program exits on a failed stage. Use unoptimized Python because the interval algorithms include assertions. All six stages write their reports under `logs/`. The final comparison is `python3 check.py`. A successful run ends with the late-time relative error. Machine timings and the last digits of floating-point diagnostics may vary. Symbolic expression order, decimal ball output and cell counts can depend on library versions. The distributed checks use the reference versions for exact comparisons.

## Stages

| Command | Calculation |
|---|---|
| `sh replay.sh backgrounds` | Enclose the two spherical matches and regenerate the profile used for evolution. |
| `sh replay.sh polar` | Generate signed spherical expansions, compile the Bondi solver, propagate both eigenmodes and substitute their jets into the four-dimensional equations. Compare the curvature table exactly. |
| `sh replay.sh axial` | Regenerate both background disk families. Check the six currents, the uniform inverse-degree inequalities and the cone derivatives. Compare the sign report exactly. |
| `sh replay.sh symbolic` | Derive the harmonic field equations and Bianchi identities. Compare the regenerated axial expressions with the reference file. |
| `sh replay.sh independent` | Use the stored covariant solutions for raw substitution, gauge reconstruction, curvature comparison, ADM evolution and finite interval Newton at 224 nodes. Run polar first. |
| `sh replay.sh pulse` | Evolve compact outgoing data, change resolution and viscosity, and fit both pulse families. Run backgrounds first. |

Individual stages print to standard output. The unqualified replay collects the files for `check.py`. Work files go to `polar/.build`, `axial/.tmp` and the respective source subdirectories. The native certifiers are the original numerical sources. The axial matrix is formed once on its lower triangle and reflected before subtraction of the row sums. The required C++ wrapper is included under `include/grproof`. The fluid driver stops after enclosing the radiation background. The independent scale comparison uses only the regenerated curvature table and covariant data. The optional refinement uses an explicit tensor contraction for its double-precision matrix-vector product.

## Independent spectrum

The default comparison uses fixed background and mode files. These are starting points for the finite interval solve and numerical comparisons. The analytic proofs use none of the covariant data. The independent spectral search uses the covariant background, its own finite pencil, and no Bondi polar seed. To regenerate the independent files, work in a separate copy of the extraction, as these commands replace the included nodal files.

```sh
cd covariant
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B blind_scan.py 2 1
python3 -B bg_run.py 164,9 188,9
python3 -B refine.py 2 164 188
python3 -B refine.py 1 164 188
python3 -B post_refine.py
python3 -B -c 'from interval import *; ctx.prec=310; certify(224)'
```

The name of a mode file encodes degree, node count, map parameter and frequency index. Index zero is the quadrupole or faster dipole. Index one is the slow dipole. The first line holds the real and imaginary parts of the exponent. The finite interval calculation encloses the 224-node quadrupole. The dipole refinement and the interpolation of the 188-node Weyl amplitudes are numerical. Differences in the least significant nodal digits can affect the last digits of reconstructed residuals. The independent data do not establish completeness of a polar spectrum.

## Data and figures

The input centres in `polar/*.seed` are decimal strings converted to 352-bit midpoints. The two radii are specified in `he_polar_cert.cpp`. The optional octupole seed is unused by the two theorems. In `reference/`, `bondi.log`, `radiation.log`, `generator.log` and `scale.log` contain verbatim subsets of the numerical reports. The other reference data include the signed-current report, the upper-half-plane finite inclusion, direct residuals, the ADM comparison, symbolic axial equations, the pulse trace and curvature table. The `recorded/` directory contains the outputs from a full run of this distribution. Reference files are never used as substitutes for the analytic propagation.

Run `python3 figures.py` from the extraction to produce `curvature.pdf` and `pulse.pdf` from the reference data. To check the manuscript, supply the main TeX file from the separate source archive and optionally the PDF. The second command needs Poppler.

```sh
python3 decimal_audit.py /path/to/manuscript.tex
python3 decimal_audit.py /path/to/manuscript.tex /path/to/paper.pdf
```

The audit checks decimal strings in order, including repeated occurrences, strict lower and upper bounds, exponents, rounding and the distinction between disk centres and spectral estimates. For the common Weyl normalization it tests membership in the intersection of 54 constraints. The file `provenance.tsv` links original numerical inputs and report excerpts to their digests. The replay logs are an independent local record. The mathematical implications and mode regularity hypotheses are in the paper.
