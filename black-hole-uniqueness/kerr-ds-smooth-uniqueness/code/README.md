# Curvature equations for smooth Kerr–de Sitter uniqueness

Companion to Jannik Schilling, *Smooth Non-Analytic Uniqueness of Four-Dimensional Kerr–de Sitter Black Holes via a Nonlinear Chiral Weyl Maximum Principle*.

## Reproduce the checks

Use a fresh extraction. The reference environment is CPython 3.12.0, SymPy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0 with its Python backend. For byte comparisons use these versions, including the Python patch release printed in the numerical transcript. From the directory containing this file, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
python3 -m pip install sympy==1.14.0 python-flint==0.9.0 mpmath==1.3.0
python3 -B -u verify_all.py
python3 -B box.py
```

The verifier refuses optimized Python, validates the package manifest and supplied Lean transcript, and runs the symbolic and coordinate calculations in separate processes. It compares all stored numerical outputs and the plot data byte for byte. It leaves the files in the distribution untouched. The interval calculation in `box.py` is separate. It checks the unshifted unit-mass rectangle using Arb and evaluates the minimum of the belt margin with exact rationals. The vector figures and their generator are included with the distribution.

## What each calculation checks

| File | Scope |
| --- | --- |
| `tensor_checks.py` | Chiral curvature wave with free coefficients of both chiralities, Bianchi trial for the principal two-form, real-current commutator and the rotating reference derivative. |
| `polarization.py` | Independent quadratic check on 66 polarized inputs with 36 curvature components each. |
| `exact_checks.py` | Orbit Gram determinant, equatorial Killing form, radial Hessian, root signs and comparisons with the two reference operators. |
| `pd_exact.py` | Polynomial identities for eight independent parameters and coordinates, using degree-two metric jets. Checks the sign of the NUT term and the reference specialization. |
| `outside_lineage_check.py` | Fourth-order coordinate Taylor calculation at 160 working digits, including the scalar wave, trace identity, sign controls, fixed-set limits and the complex primary. |
| `frame_metrics.py 140` | A second metric calculation on 52 samples at each of 140 and 170 decimal digits, with comparison of ten observables per sample. |
| `observations.py` | Repeats both precision passes and regenerates `evidence/observations.json`, including 33 corner samples. Values in the JSON are decimal strings. |

The residual target for the numerical identities is \(10^{-60}\). Finite-distance approximations to boundary limits have their own tolerances. The signed splitting can differ by a sign between the two numerical choices of basis. Both the homogeneous equation and the squared splitting are independent of this choice. These samples test formulas at particular points. The uniform estimates and the conclusions of the uniqueness theorems rely on the analytic proof.

## What Lean 4.37.1 proves

**Neither Theorem A nor Theorem B is formalized end to end in Lean.** The 82 named auxiliary theorems below prove implications with the hypotheses in their Lean statements. Each row refers to a file under `lean/NoHair/`. The import module `lean/NoHair.lean` and the 82 queries in `lean/CheckAxioms.lean` add no theorems to this count.

| Module | Count | Formal result |
| --- | ---: | --- |
| `Differential` | 13 | Directional jets, product and conjugation rules, the squared-norm identity, energy positivity and a compact maximum principle for a two-direction operator. |
| `Chiral` | 10 | Bilinear Lorentz contractions, squaring a Bianchi row, the product rule for `z²f`, cancellation of first derivatives, the projected scalar equation and conditional vanishing. |
| `Reference` | 4 | Carter quartic cancellation, reduction of the scaled potential and its real upper bound of −6Λ. |
| `Model` | 3 | Type D coupling, the reference contractions and the sign of the model potential. |
| `Corner` | 8 | Inverse Gram formulas, two-scale quadratic estimates and sign control from prescribed edge and corner limits. |
| `Moments` | 6 | Integration of an affine numerator divided by the cube of an affine function, reality from sphere moment data, intersection of distinct boost lines and uniqueness of the real coefficients. |
| `Geometry/Potential` | 12 | Reflected rows, coupling and elimination identities, Gram contractions in an arbitrary orbit basis, boost and rotation contractions, the frame-free potential and its equation. |
| `Geometry/Scaled` | 7 | The rotation period integral and its projection, scaled inverse limits, the linear error estimate and absorption at the boundary and in the interior. |
| `Geometry/Boundary` | 7 | The Weyl trace discriminant, isotropy weights at fixed sets, continuity of the weighted squared norm and vanishing on a compact section under the stated assumptions. |
| `Geometry/PD` | 5 | The two coordinate derivatives, complex current coefficients and the acceleration and NUT reality criterion for either prescribed NUT sign. The separate polynomial calculation fixes the sign in the paper. |
| `Geometry/Reconstruction` | 7 | Algebra of the conformal Killing–Yano candidate, the primary coefficient from a contracted commutator, the event-root gap and nonvanishing test, and uniqueness of positive comparison parameters. |

For example, `Projection` takes the projected wave and Bianchi rows and regularity as data. `NoHair.Geometry.vanishing` uses that projection, reflection, a negative real part of the potential, continuous scalar data and vanishing discriminant off the ordinary set. `SphereData` assumes the two moment constraints. The paper derives these hypotheses from spacetime geometry. It also supplies the uniform estimates on the marked exterior, characteristic and Carleman arguments, construction and matching of the two rotations, and global extension of the isometry. The Lean files do not establish these geometric and PDE steps.

## Replaying Lean separately

The complete record in `evidence/lean-replay.log` contains the hashes of all 13 Lean files and three configuration files, Lean and Lake versions, the nine pinned dependency revisions, the local library build, every axiom report and both kernel replays. Only `propext`, `Classical.choice` and `Quot.sound` occur. All paths in the record are relative to the copied Lean project.

For an offline check of the recorded evidence, use only Python's standard library. Run from a fresh extraction of this distribution.

```sh
python3 -B -u verify_all.py --lean-only
```

This checks the file inventory, hashes, module imports and all declaration names against the record. It does not invoke Lean. To rebuild and replay, install Git and the Lean 4.37.1 toolchain with Lake and `leanchecker`. With elan, use `elan toolchain install leanprover/lean4:v4.37.1`. Then run

```sh
python3 -B -u verify_all.py --lean-only --live-lean
```

The live command uses a temporary copy, fetches the pinned revisions and the required mathlib cache, and runs both per-module replay and a fresh kernel replay of the import module with its dependencies. It requires network access and free space for mathlib. Append `--save-lean-log FILE` to write a new transcript in the same format. Choose a new file outside the extraction so the package inventory stays unchanged. Omit `--lean-only` to include the Python calculations. No compiled Lean files or dependency cache are distributed.

To run the same Lean commands by hand, start at the top level of the extraction and use a separate working copy. These commands use the shipped manifest. Platform strings, build timings and the order of module completion may differ.

```sh
work=$(mktemp -d)
cp -R lean "$work/lean"
cd "$work/lean"
export LEAN_NUM_THREADS=1 MATHLIB_CACHE_PARALLEL_MAX=2
lean --version
lake --version
lake exe cache get NoHair
lake clean curvature
lake build NoHair
lake env lean -DwarningAsError=true CheckAxioms.lean
lake env leanchecker -v NoHair
lake env leanchecker --fresh -v NoHair
```

See `evidence/attribution.txt` for the relationship between the paper and prior work.

## Plots and numerical crosswalk

Run **python3 -B make_figures.py --check** with pdfLaTeX, Palatino and Pazo Math for the byte comparison on the reference TeX setup. Run without the flag in a working copy to regenerate with a different TeX distribution. The figures use paths and typeset labels. The article build used TeX Live 2022 with the Palatino and MathPazo runtime packages at revisions 77161 and 77682. The numerical work runs independently of TeX.

In **audit/numerals.csv** the first columns locate each numeric token in the article's UTF-8 Poppler content-order extraction. Subsequent columns identify the corresponding source numerals, locations and evidence. Figure locations index the labels in **figures/labels.json**. Article source names refer to the accompanying arXiv submission, with bibliography entry locations in the editable database. Some TeX symbols extract as digits in this font encoding. They are identified separately. Matching a numeral to the proof text establishes transcription fidelity. Only the computational claims described above have executable numerical checks.
