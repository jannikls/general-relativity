# Curvature equations for smooth Kerr–de Sitter uniqueness

Companion to Jannik Schilling, *Smooth Non-Analytic Uniqueness of Four-Dimensional Kerr–de Sitter Black Holes via a Nonlinear Chiral Weyl Maximum Principle*.

## Reproduce the checks

Use a fresh extraction. The reference environment is CPython 3.12.0, SymPy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0 with its Python backend. For byte comparisons use these versions, including the Python patch release printed in the numerical transcript. From the directory containing this file, run

```sh
python3 -m pip install sympy==1.14.0 python-flint==0.9.0 mpmath==1.3.0
python3 -B -u verify_all.py
python3 -B box.py
```

The verifier refuses optimized Python, checks the package manifest when present, audits the supplied Lean transcripts, and runs the symbolic and coordinate calculations in separate processes. It compares all stored numerical outputs and the plot data byte for byte. It leaves the files in the distribution untouched. The interval calculation in `box.py` is separate. It checks the unshifted unit-mass rectangle using Arb and evaluates the minimum of the belt margin with exact rationals. The vector figures and their generator are included with the distribution.

## What each calculation checks

| File | Scope |
| --- | --- |
| `tensor_checks.py` | Chiral curvature wave with free coefficients of both chiralities, Bianchi trial for the principal two-form, real-current commutator and the rotating reference derivative. |
| `polarization.py` | Independent quadratic check on 66 polarized inputs with 36 curvature components each. |
| `exact_checks.py` | Orbit Gram determinant, Killing-form obstruction, radial Hessian, root signs and comparisons with the two reference operators. |
| `pd_exact.py` | Polynomial identities for eight independent parameters and coordinates, using degree-two metric jets. Checks the sign of the NUT term and the reference specialization. |
| `outside_lineage_check.py` | Fourth-order coordinate Taylor calculation at 160 working digits, including the scalar wave, trace identity, sign controls, fixed-set limits and the complex primary. |
| `referee_metrics.py 140` | A second metric calculation on 52 samples at each of 140 and 170 decimal digits, with comparison of ten observables per sample. |
| `observations.py` | Repeats both precision passes and regenerates `evidence/observations.json`, including 33 corner samples. Values in the JSON are decimal strings. |

The residual target for the numerical identities is \(10^{-60}\). Finite-distance approximations to boundary limits have their own tolerances. The signed splitting can differ by a sign between the two numerical choices of basis. Both the homogeneous equation and the squared splitting are independent of this choice. These samples test formulas at particular points. The uniform estimates and the conclusions of the uniqueness theorems rely on the analytic proof.

## Lean evidence and its scope

The eleven theorem files under `lean/NoHair/` contain **82 named theorems**. The six files in the top directory contain 44 and the five in `Seal/` contain 38. The twelfth library module, `lean/NoHair.lean`, imports the development. The separate `lean/CheckAxioms.lean` inventories the declarations.

- `Differential`, `Chiral`, `Model`, `Reference`, `Corner` and `Moments` cover directional derivatives, the projected wave and Bianchi identities, Kerr–de Sitter contractions, two-scale estimates, the sphere moments and the intersection of the boost lines.
- `Potential`, `Scaled` and `Boundary` cover the potential, scaled Gram limits, rotation integral, margin estimates, isotropy constraints and a compact maximum principle. The projected equations, regularity, geometric limits and sign hypotheses are inputs where specified in the statements.
- `PD` and `Reconstruction` cover the complex current, the acceleration and NUT criterion, chiral algebra, the event-root gap and comparison parameters.

The supplied transcripts `evidence/axioms.log` and `evidence/kernel.log` retain the mathematical build evidence with the machine name and unrelated files omitted. The verifier derives the declaration list directly from the sources, reconstructs the independent sorted query called `Referee.lean` in the logs and checks all 16 source and configuration hashes plus that query hash. It checks the build and module inventories and both recorded axiom lists. Only `propext`, `Classical.choice` and `Quot.sound` occur. The object hashes identify the recorded build. Compiled objects and the Lake cache are excluded.

The default command inspects these records offline. To repeat the compilation and kernel checks locally, install Git, Lean 4.37.1 and Lake, then run

```sh
python3 -B -u verify_all.py --live-lean
```

This optional command uses a temporary copy, fetches the pinned dependencies and mathlib cache, checks the nine Git revisions, builds the library and runs both the fresh and per-module kernel replays. It also checks the independent sorted axiom query. Allow network access and enough temporary disk space for mathlib.

The formal development proves the indicated implications under their hypotheses. The geometric derivation of the spacetime equations, continuation of symmetry, uniform analytic estimates on marked exteriors and global isometry argument remain paper proofs. The two literature comparisons concerning the overlapping public classification claim and the positive-cosmological-constant extension problem are recorded in `evidence/attribution.txt`.

## Plots and numerical crosswalk

Run **python3 -B make_figures.py --check** with pdfLaTeX, Palatino and Pazo Math for the byte comparison on the reference TeX setup. Run without the flag in a working copy to regenerate with a different TeX distribution. The figures use paths and typeset labels. The article build used TeX Live 2022 with the Palatino and MathPazo runtime packages at revisions 77161 and 77682. The numerical work runs independently of TeX.

In **audit/numerals.csv** the first columns locate each numeric token in the article's UTF-8 Poppler content-order extraction. Subsequent columns identify the corresponding source numerals, locations and evidence. Figure locations index the labels in **figures/labels.json**. Article source names refer to the accompanying arXiv submission, with bibliography entry locations in the editable database. Some TeX symbols extract as digits in this font encoding. They are identified separately. Matching a numeral to the proof text establishes transcription fidelity. Only the computational claims described above have executable numerical checks.
