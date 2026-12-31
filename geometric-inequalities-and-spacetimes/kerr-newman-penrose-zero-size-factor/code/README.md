# Quantitative four-dimensional charged and rotating Kerr–Newman Penrose inequality without size factors

**Jannik Schilling**  
95.04 percent mass share via weak inverse mean curvature flow and certified small-spin asymptotics  
December 31, 2026

This archive accompanies the 32-page paper. The inputs are exact integers or decimal strings interpreted as rationals. Work from the unpacked package root. The stored records use anonymous machine labels A, B and C. No machine-specific paths, compiled proofs or installed libraries are required from the author.

## What is proved

With area radius R, set b = (1 + Q²/R²)/2, m = M/R and j = |J|/R². Under the maximal, axisymmetric, source-free Maxwell, material, end and weak exterior hypotheses in Section II, the bounds are

* m² ≥ b² + 0.64015 j²,
* m ≥ b + 0.3695 j²,
* m ≥ 0.9504 √(b² + j²).

The third comparison uses its own relative-deficit test and the Bryden–Khuri–Sokolowsky bound. The effective small-spin squared coefficient is the larger of 0.64015 and G(Q/R) − 400 j^(2/3). The limiting minimum lies strictly between 0.9656619264667 and 0.9656619264668. This describes the estimate, with no assertion of sharpness. M is ADM energy and J includes the electromagnetic angular current. See [Conventions and scope](CONVENTIONS.md).

The geometric proof in Sections II–X requires expert mathematical review. Lean 4.37.1 checks 78 algebraic, combinatorial, integral and conditional declarations. No theorem in this package purports to formalize the manifold argument. The finite computations use python-flint 0.9.0 with FLINT 3.6.0. All four principal checks passed on three machines at 256 and 512 bits, giving 24 replays. The independent computation covers the physical branch with 541 rational rectangles. A separate set of 589 witnesses is checked twice.

## Integrity and replay

Verify the distributed files before regenerating any output. The inner SHA256SUMS covers all other files of this archive. The record checker requires only Python 3. The numerical and symbolic programs use Python 3.12 with the versions specified in requirements.txt.

    shasum -a 256 -c SHA256SUMS
    python3 -B src/check.py

For fresh numerical checks install the listed dependencies in a dedicated environment on a computation worker. Confirm that the reported FLINT version is 3.6.0. Each command runs both precisions unless indicated otherwise.

    python3 -B src/profiles.py
    python3 -B src/domain.py
    python3 -B src/poynting.py
    python3 -B src/legacy.py
    python3 -B tests/independent.py
    python3 -B tests/legacy.py
    python3 -B tests/algebra.py
    python3 -B tests/optimization.py

Use the numerical mutation program only in a fresh disposable copy, with no concurrent verification of that copy. It temporarily changes the two input tables, restores their bytes in finally blocks and requires the expected failing assertion at each precision. The missing last shift is now rejected at the explicit row-count test.

    python3 -B tests/controls.py
    shasum -a 256 -c SHA256SUMS

All five primary checkers terminate if Python assertions are disabled. The optimization test also exercises a changed electromagnetic multiplier under ordinary Python, -O, -OO and PYTHONOPTIMIZE=1. Each of the thirteen numerical changes fails at both precisions. A failure at a subdivision limit only means the modified target was not certified by that calculation.

## Lean

Use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) with a matching installed Mathlib import environment. The command lean must be able to resolve import Mathlib. In an existing compatible project one can use its environment to run the following Bash commands in a disposable copy of this directory. They rewrite the proof records.

    bash formal/lean.sh
    bash formal/mutate.sh
    python3 -B src/check.py

The positive driver appends one axiom query per declaration. Each result names only propext, Classical.choice and Quot.sound. The negative driver generates formal/Mutants.lean from the 26 substitutions in formal/changes.txt. That file is intentionally unprovable. The driver requires a nonzero compiler result and locates a proof error in each changed declaration. The record checker cross-checks the individual edits and their locations. No proof cache is part of the archive.

## Reading the evidence

| Files | Interpretation |
|---|---|
| weights/full.json, src/profiles.py | Section VII gives all scaling factors, the right-to-left height recursion, the corrected kernel, the rate at each shift and the common lower cutoff for both radius endpoints. |
| src/domain.py, logs/A.domain through logs/C.domain | The primary cover in squared charge and spin accepts 638 flow rectangles and 48 by the separate mass comparison. |
| src/poynting.py | Exact polynomial residuals, the cotangent calculation, the limiting minimum and seven stationary horizon examples by even moments. |
| tests/independent.py, logs/independent.txt | Independent root formula, complementary primitive, Bernstein interpolation and a second cover in squared charge and squared spin with 501 flow rectangles and 40 by the mass comparison. |
| weights/legacy, weights/witness.txt | Six families with 108 profiles and 106 strips. Section XIII describes the row scales and the split threshold. |
| src/legacy.py, tests/legacy.py, logs/legacy.txt | Polynomial integration and a second reconstruction using exact-degree four-node Gaussian integration. |
| tests/algebra.py, logs/algebra.txt | Symbolic residuals and independent complex ball quadrature of the two horizon fluxes, including a negative spin. |
| logs/controls.txt, logs/optimization.txt | Failing assertions for altered input and tests of the startup guard. |
| design | Optional floating-point search programs, outside the certificate. The older search expects the six family files in its working directory. Search needs NumPy and SciPy. Its output never substitutes for the certified tables. |

For a fresh computation compare the mathematical output with the records, allowing for elapsed times and process metadata. The integrity check applies to the issued records. The prefixes in src/check.py are historical consistency checks on six families. The inner manifest binds the full files.

## Figures and manuscript checks

The archived arXiv source contains the three vector PDFs. To regenerate illustrations on a worker, run the following in a fresh copy. The partition export adds a print statement at the successful rectangle predicates. The plotting code uses ordinary floating-point values only for drawing.

    python3 -B plots/partition.py
    python3 -B plots/draw.py
    (cd plots && for name in branch profiles spin; do pdflatex -halt-on-error "$name.tex" || exit 1; done)

The manuscript was rebuilt in two empty directories with pdfTeX from TeX Live 2022 and BibTeX, with the Palatino and Pazo fonts available. In a separate unpacked arXiv source directory use

    pdflatex -halt-on-error manuscript.tex
    bibtex manuscript
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdftotext -raw manuscript.pdf raw
    for name in branch profiles spin; do pdftotext -raw "figures/$name.pdf" "$name.txt"; done

Set BOOK to that directory. From this archive run

    python3 -B tests/pdf_tokens.py "$BOOK"

The comparison uses Poppler 26.12.0 raw extraction. Layout and superscript grouping may vary between versions. The checker reconciles the complete numeric multiset with TeX, generated counters, the bibliography and the three graphics, including joined superscripts and indicator functions. It separately checks reported targets, limiting digits, margins, verification counts and table entries against the numerical data. The ordered page and token ledger in logs/pdf_tokens.tsv detects later changes. This checks transcription and reported values. It cannot certify the analytic meaning of a formula.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
