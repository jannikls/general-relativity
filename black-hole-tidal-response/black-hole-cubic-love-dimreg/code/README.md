# Scheme conversion in four-dimensional black-hole cubic Love numbers

Jannik Schilling

This companion gives the field solvers, inputs, angular reductions, exact tables, proof sources and figure generators. The convention for MS includes the shifted radial weights of the pole insertions. The all-rank relation assumes the regularity, flux and projection hypotheses in the article. The unrestricted growing branch and the treatment of the low charges remain open. No result here identifies an invariant binary energy.

## Quick verification

Use Python 3.12 with python-flint 0.9.0. Keep assertions enabled. The distribution includes the data, so after dependency installation these commands work offline.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

The verifier reconstructs the endpoints and weighted point terms, checks both test orderings for each comparison, substitutes all interior fits, checks the independent angular calculation, rebuilds the predictions, and compares them with the solver records. It reads the proof receipts and checks the source hashes. A live compilation is a separate step below.

## Reading the calculations

* [The direct nonorthogonal calculation](TILTED.md) isolates the vector contribution using the Schur complement. This calculation preceded the general vector formula. [The endpoint argument](SCHEME.md) treats the regular part. The notes incorporate clarifications on the gauge, the primitive and the bilinear exterior derivative.
* The restricted continuation uses [the Laurent solver](chart/match.cpp) and [the tilted Maxwell solve](chart/tilted.cpp). For the 27 zero-based IDs concatenate chart/cases and chart/high. In data/grid.txt the first 63 lines give local Arb bounds, followed by the tilted JSON record and then the 27 Laurent records. The additional 19 orderings are in data/rotate.txt. In [the readout](chart/readout.py) each residue carries a mask, mass order, rank, charge, pole amplitude and coefficient of the homogeneous insertion. The last line of data/orderings.jsonl includes the zero control in the exposed list. Intersect with the empty nonzero list for the count of ten.
* [The harmonic solver](chart/physics.py) works in a different basis. Its second-order Gram entries can be checked against data/gram.txt. [The interior solve](chart/four.py) and [the local curvature test](chart/curvature.py) use exact rational polynomial arithmetic. The control labeled “s-exchange” in data/controls.txt scales closed.t_channel. Changing H2 scales that function in both formulas. Those tests are distinct from the deletion in every sector in data/interior.json.
* [The three-coordinate sample](physical/rows) uses one line per ordered row, numbered from zero. Each token gives the species, rank, signed charge and lift N. The sample contains permutations. The original 75 comparisons including 47 previously unseen rows were reported with an incomplete manifest. This release uses an explicit new sample for independent replay. Its ordering and negative-control counts need not equal the original ones. The five full rational repeats use the same five named tests.
* [The field solver](physical/solver.cpp) writes one JSON record per row. The three folders under data are modular, second and rational. A Laurent vector records the first exponent followed by successive coefficients. A zero jet gives a precision bound. The first prime uses nine terms except for rows 44 and 46, which need fourteen here. The other prime uses eleven. The verification checks pole cancellation and the three-leg endpoint equation after combining basis terms at fixed source pair and rank. Individually they can have physical parts.
* [Polynomial frames](physical/frames.py) independently verify the harmonic constraints and differentiate the angular projection. The resulting data/sectors.jsonl uses zero-based pair indices. [Operator projection](physical/combine.py) combines these results with the interior equations, enforces full column rank and reproduces the 23 rational rows in the Exchange proof. No four-leg readout is supplied to the vertex calculation. [The comparison](physical/compare.py) tests both endpoints and the even and vector contributions against the field solver. Modular agreement is a finite-field test. A proof over the rationals needs more information.
* [The symbolic family proofs](lean/Families.lean) start after radial and angular reduction. Independent Gaunt evaluations cover ranks 2 through 16. The continuous theorem uses an assumed channel representation. The six-leg entries in data/perturb.txt depend on the seed convention.

## Recompute from the equations

Use a C++17 compiler with 128-bit integer support, FLINT 3 with Arb, and GMP. The driver accepts CXX, CPPFLAGS and LDFLAGS. It builds in temporary copies, checks the outputs and leaves the supplied records in place. Some large jobs can take hours. The following lines can be run separately.

```sh
python3 -B recompute.py gram kernels hand arb
python3 -B recompute.py physics controls perturb
python3 -B recompute.py grid rotate gauges extensions
python3 -B recompute.py interior frames
python3 -B recompute.py modular second rational
```

For a single solver example use `python3 -B recompute.py modular/0 second/0 rational/0`. Use a comma-separated list after the slash for a subset. The grid calculation increases the regulator cap, depth and both angular grids. The gauge tests keep the original settings. The extensions and rotations increase the depth. The kernel comparison and interior tests use the documented input records.

For the three PDF plates run `python3 -B make_figures.py --check` with pdfLaTeX, TikZ and mathpazo installed. Omit the option to regenerate. Byte comparison is sensitive to TeX and font versions. The release used TeX Live 2022 and pdfTeX 1.40.24.

## Live proof check

Use Lean 4.37.1 and a built Mathlib checkout at revision `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Start in a shell with Mathlib and its dependencies on LEAN_PATH, for example one created by Lake in that checkout. In a working copy of this archive run

```sh
cd lean
export LEAN_PATH="$PWD:$LEAN_PATH"
python3 -B check.py > main.json
python3 -B stress.py > stress.json
lean -j2 Exchange.lean > exchange.txt
```

The scripts build the core modules, check their axiom dependencies and compile two sets of modified statements with the proofs unchanged. The second script checks renamed positive controls. Compare with data/main.json, data/stress.json and data/exchange.txt. The version line includes platform information. The Exchange module is counted separately. Compilation establishes identities and conditional algebra. The reduction from the Einstein equations, branch selection, generated records and physical interpretation are outside the kernel.
