# Universal Zero-Size-Factor Four-Dimensional Rotating Penrose Inequalities and Explicit Small-Spin Bounds

**Jannik Schilling** · 31 December 2026

This collection accompanies the 30-page preprint. The [scope](notes/SCOPE.md) specifies one maximal, axisymmetric, asymptotically flat vacuum exterior with a connected outermost minimal boundary. The separate matter extension requires additional assumptions. Energy is ADM energy in the chosen frame.

For $A=4\pi R^2$, $m=M/R$ and $j=|J|/R^2$, the [proof](notes/PROOF.md) gives
\[
 m\ge\tfrac12+0.622j^2,\qquad
 m^2\ge\tfrac14+0.640100000003j^2,\qquad
 m\ge0.9503\sqrt{\tfrac14+j^2}.
\]
The standalone quadratic floor is $0.6401$. The last comparison uses the linear estimate together with the boundary mass theorem. Penrose's [1973 argument](https://doi.org/10.1111/j.1749-6632.1973.tb41447.x) supplies the area benchmark. The rotating mass on the physical branch is discussed by [Mars](https://arxiv.org/abs/0906.5566), Eqs. (72)–(73).

For positive spin the one-sided deficit $1-(m-1/2)/j^2$ is at most $\min\{19j^{1/3},130j^{1/2},6000j^{2/3}\}$. At zero spin use the Riemannian area inequality directly. Even the Kerr solution has a linear coefficient below one for positive spin. The sharp coefficient-one question here concerns squared mass.

## Reading the evidence

| Material | Purpose |
|---|---|
| [Weak IMCF](notes/WEAK_IMCF.md) | Compactness, graph energy and two distributional estimates |
| [Universal estimates](notes/THEOREM_A.md) | Flux, kernel reduction, covers, time bins and mass share |
| [Small spin](notes/THEOREM_B_SMALL_SPIN.md) | Return times, cutoff moment and explicit rates |
| [Evolution of the proof](notes/DISCOVERY.md) and [literature](notes/PRIORITY.md) | Antecedents and the conditional overlap with the October 5, 2026 OpenAI preprint |
| [Jump and Kerr](notes/JUMP_NUMERICS.md) | A calibrated example outside the theorem class and instantaneous first variations |
| [Controls](notes/CONTROLS.md) and [record of verification](PROVENANCE.md) | Failure modes, comparisons and scope of the checks |
| [Lean source](formal/Certificate.lean) and [axioms](logs/formal.lean) | 76 conditional algebraic, scalar and integral proofs in Lean 4.37.1 |
| [Weights](weights/) and [interval program](src/profile.py) | Nine integer tables and 18 kernel tests |
| [Second covering](checks/independent.py) and [rational comparisons](checks/bounds.py) | A second interval algorithm and independent scalar bounds |
| [Numbers](reproduction/numbers.tsv) | Extracted number index, including figure text and references |

The weak-flow arguments and the translation of numerical checks into real inequalities are outside Lean. Repeated interval runs share the arithmetic library. The C++ finite differences are diagnostics. No priority claim or reliance on a competing sharp preprint is required.

## Verify the distribution

Run from the root of a fresh extraction using Python 3.10 or later. These commands read the distribution without numerical replay.

    shasum -a 256 -c SHA256SUMS
    python3 -B src/check.py

With the companion PDF available, supply its filename to the following command. It uses Poppler's pdftotext and compares the PDF digest and number order with the released index.

    python3 -B reproduction/verify.py ../manuscript.pdf

The two files listed in reproduction/products.sha256 belong beside the extracted package. Run the number check with the actual PDF path. Keep extra files outside the sealed tree for the strict file-set check.

## Recompute remotely

Use a disposable copy because these commands replace transcripts. Python assertions must be active both in the dispatcher and on each worker. The dispatcher sends each input over SSH, creates a fresh remote directory and checks its removal on exit. Host keys must already be known to SSH. Choose separate hosts for the four roles.

| Environment variable | Remote prerequisite |
|---|---|
| STUDIO_HOST | SSH destination for the first serial Arb run, default studio |
| NODEB_HOST and NODEC_HOST | Two Linux SSH destinations with Bash and GNU time, the latter with a C++17 compiler |
| STUDIO_PYTHON, NODEB_PYTHON and NODEC_PYTHON | Remote interpreter names or absolute paths, default python3, with python-flint 0.9.0 and FLINT 3.6.0 |
| STUDIO_PYTHONPATH, NODEB_PYTHONPATH and NODEC_PYTHONPATH | Optional remote module search paths |
| FORMAL_HOST | SSH destination with matching Lean and Mathlib already installed |
| LEAN_BIN | Absolute remote directory containing the Lean 4.37.1 executable |
| MATH_PACKAGES | Absolute remote package directory containing Mathlib and its dependency directories with their built Lean libraries |

The first two commands below send the profile and constants programs to each of the three numerical roles. Linux numerical jobs use a 1,950,000 KiB virtual memory limit. The C++17 job uses three standard-library worker threads and a waiting main. The proof checker reads from standard input with the preinstalled libraries.

    bash src/run.sh profile
    bash src/run.sh constants
    bash numerics/run.sh
    python3 -B formal/verify.py
    python3 -B replay.py negative
    python3 -B replay.py independent
    python3 -B replay.py bounds
    python3 -B replay.py jump

The numerical payloads expect tables supplied by the dispatcher. The nine integer files suffice for all checks. Optional generation tools are for a separate disposable compute environment. The importer takes a JSON Lines file with six objects whose j, x and p values are decimal strings or arrays of decimal strings. The profile search requires NumPy and SciPy. Its floating-point objective and trial factor 1.06 play no part in verifying the fixed profiles. The certified loss uses 1.07. Recheck any changed weights.

## Typesetting

The separate submission archive contains the manuscript, bibliography, bibliography style, generated bibliography, three PDF figures and a manifest. Use pdfLaTeX with REVTeX 4.2, Palatino and Pazo fonts, microtype and the packages named in the preamble. The release was built using TeX Live 2022 and BibTeX 0.99d. Run pdfLaTeX, BibTeX and then three pdfLaTeX passes on the job named manuscript. Both isolated builds matched the product digest. For figure regeneration run pdfLaTeX separately on paths.tex, share.tex and loss.tex in the figures directory of a disposable copy. The two coordinate tables are included. The optional generator prints both tables with a commented separator.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.

