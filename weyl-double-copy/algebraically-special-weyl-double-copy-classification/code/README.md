# Exact curved-space Weyl double copy in real vacuum

**Jannik Schilling · 31 December 2026**

Code and certificates for *Complete Classification of the Exact Same-Metric Weyl Double Copy for Four-Dimensional Algebraically Special Vacuum Spacetimes*.

On a smooth, real Lorentzian Ricci-flat four-dimensional region of fixed nonzero algebraically special Petrov type, **a copy exists on a nonempty open subpatch if and only if the type is D or N**. Here a copy means one symmetrized product of two possibly distinct smooth source-free Maxwell test spinors on that same metric, divided by a smooth nowhere-zero complex scalar determined with the fields. No scalar equation is imposed. The result is local with patch restriction allowed.

The accompanying material supports this result by a written geometric proof and checked scalar algebra. **Lean proves the combined iff conditional on the explicit geometric reductions and existence inputs.** It does not formalize the Lorentzian manifold, the differential reductions or all elimination computations. A square of one Maxwell spinor already restricts nonzero curvature algebraically to D or N. The additional exclusion concerns distinct factors. In the separate Schwarzschild analysis, the determinant lemma assumes a nonzero derivative pair which vanishes on the one-sided branch. A separate local argument supplies the missing exclusion.

## Findings and proof map

| Question | Outcome | Evidence |
|---|---|---|
| Proper type II, nonzero complex optical scalar | Both root partitions excluded, including twisting and twist-free expansion | [Held derivation](COMPLETE_TYPE_II_PROOF.md#1-nonzero-complex-optical-scalar) · [exact log](logs/held.log) |
| Real Kundt II | Both partitions excluded, including conjugate, zero-shear and real branches | [Kundt derivation](COMPLETE_TYPE_II_PROOF.md#2-real-kundt-regions) · [elimination](logs/kundt.log) |
| III, D and N | Corrected type III curvature contradiction and positive D and N constructions | [Common proof and Lean interface](PROOF.md) |
| Type I | Open dense obstruction on formal vacuum four-jets. Exceptional type I remains open | [Jet argument](GENERIC_TYPE_I_AND_WAVES.md) |
| Curzon and Zipoy–Voorhees δ = 2, 3 | All six Maxwell candidates fail in each metric. ZV 1 is the D control | [Exact radicals](logs/static.log) · [calculation](src/static.py) |
| Regular Schwarzschild perturbations | Both regular background splittings excluded through first metric order for a nonzero extreme. No spectral cutoff | [Local proof](GENERIC_TYPE_I_AND_WAVES.md#3-linearized-schwarzschild-precise-assertion) · [square branch](logs/wave.log) · [null pair](logs/null.log) |

Read [DISCOVERY.md](DISCOVERY.md) for revisions, [BREAKER.md](BREAKER.md) for failure tests, [SCOPE.md](SCOPE.md) for assumptions and [PRIORITY.md](PRIORITY.md) for the literature review. No claim of absolute historical priority is made. No classification of all type I metrics or arbitrary-spin Kerr waves is claimed.

## How to verify the record

Run these two lightweight checks at the root of the unpacked archive. The first should report every listed file as OK. The manifest covers every regular member except itself. The second matches the source digests, theorem names, all axiom lists, targeted failure locations, original exact output digests and precision counts. It only inspects the recorded material.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B tools/verify.py
```

The mathematical supplement uses S for the primed shear within the Kundt derivation only. The article uses capital sigma for this coefficient and reserves S for the scalar. In the optical calculation the code identifiers P, Q in the derivative elimination stand for U and its conjugate. In the scalar Lean structures the names P and B play these roles. The angular derivative called j in the supplement is written with subscript zero in the article. The exact geometric argument is in the article and the proof notes. The proof assistant checks implications under explicit scalar premises.

### Running the calculations again

Use a computation host with the required packages. The Bash entry point creates an isolated work directory and removes it on exit. Each command runs separately. The source and reference logs remain unchanged. Output goes to the terminal. Do not use Python's optimization flag because the calculations contain assertions.

```sh
bash replay.sh exact
bash replay.sh lean
bash replay.sh balls
bash replay.sh variants
```

* **Exact computations.** The recorded environment was Linux x86-64, Python 3.12.3, SymPy 1.14.0, python-flint 0.9.0, passagemath-singular 10.8.17 and Singular 4.4.1. The script uses venv and pip with network access for the pinned packages. The binary wheel must support the host and Python version. The first five runs compare output and rational input byte for byte with the references. The second implementation in checks derives frame, optical and Kundt equations and tests the coordinate examples. Its symbolic mutations run in fresh processes. The final short projection calculation was run separately for the archived record. It is included at the end of the exact command for convenience.
* **Lean.** Use Lean 4.37.1 with the matching Mathlib already built and on LEAN_PATH. The compiler commit appears in [the transcript](evidence/lean.txt). In an existing compatible Mathlib project, the command can be run with `lake env bash "$REPLAY_SCRIPT" lean` with REPLAY_SCRIPT set to the absolute location of this script. Only the source and two test drivers are distributed. Use a Linux shell with GNU sed, diff and sha256sum. The drivers run the clean baseline and twelve then four individual mutations. Errors following the REJECTED lines are expected compiler diagnostics for the altered files.
* **Complex ball arithmetic.** Use a C++17 compiler and FLINT 3 with MPFR and GMP. Set CXX, CPPFLAGS and LDFLAGS for a nonstandard installation. The program uses two standard C++ worker threads and one internal FLINT thread, with no OpenMP. The variants command also compiles and tests the three one-edit negative controls in sequence. An abort of a variant is expected. The harness requires an actual ball failure in each case.

### What the runs establish

| Evidence | Contents |
|---|---|
| [Symbolic and coordinate checks](evidence/algebra.txt) | Five matching logs, reproduced metric input, independent derivations, 17 targeted rejections and the coordinate controls at 80 and 150 decimal digits |
| [Finite projections](evidence/projections.txt) | Integer polynomial construction, reductions modulo 101 and last Euclidean remainders 55, 70 and 100 |
| [Lean](evidence/lean.txt) | 57 theorem names, standard axiom lists, zero warnings on the original and 16 rejected variants |
| [arm64](evidence/arm.txt) | FLINT 3.6.0 on Darwin, both precisions and three rejected variants |
| [x86-64 A](evidence/x86-a.txt) and [x86-64 B](evidence/x86-b.txt) | Two separate Linux machines running FLINT 3.0.1, both precisions each |
| [Numeral trace](evidence/numerals.tsv) and [summary](evidence/numbers.json) | Complete extracted numeric token inventory with source coordinates or numbering basis |
| [Build record](evidence/typesetting.json) | PDF and submission digests, vector files, typesetting and two isolated reproduction checks |

Every one of the six positive precision runs at 256 or 512 bits reported 1,976 inclusions and 1,968 exclusions. The calculations share rational input jets and exact reference values. The inclusions test consistency, and the exclusions certify separation at the tested inputs. The analytic jet continuation, finite-image reasoning, smooth CR geometry and the Singular basis computations are outside Lean. The second implementation covers the algebraically special classification. The general static jet and two-extreme perturbation solvers were replayed with the original mathematical algorithms.

The records here are fresh runs of the distributed mathematical sources. Machine names are omitted. On the constrained Linux machine the C++ jobs used a virtual-memory cap of 1,100,000 KiB. Historical resource figures for an earlier build of the same ball source on that machine were 140,972 KiB peak compiler RSS and 7,424 KiB peak executable RSS. The recorded precision counts do not depend on these historical timings or memory figures.

## Paper and figure reproduction

The companion submission archive contains manuscript.tex, the bibliography source and generated bibliography, the citation-order style and three vector PDFs. In an empty directory unpack it and run the following sequence with pdfLaTeX, BibTeX, REVTeX 4.2, Palatino and Pazo fonts, Latin Modern and the standard LaTeX packages listed in the preamble.

```sh
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
bibtex manuscript
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
```

The initial pass resolves labels for later passes. The typesetting checks apply to the converged run and BibTeX. Reproduction of the precise bytes depends on matching the engine, package and font versions. The preamble fixes the date and removes variable PDF timestamps and identifiers. To regenerate the supplied vector drawings, run `bash figures/build.sh` in a working copy of this bundle with TikZ installed. Paper builds use the prebuilt PDFs.

For the numeric trace, run `python3 -B tools/numerals.py BUILD OUTPUT` from the unpacked code directory, replacing BUILD with the converged manuscript directory and OUTPUT with a new directory. Use Python 3.10 or later and Poppler pdftotext. This verifies printed numbers, including math coefficients and indices. The script labels each literal source digit by four decimal positions in four temporary typesetting passes. It requires the recovered labels to be a bijection and checks the original digit at every position. It checks generated equation numbers, structure and citation counts, printed page numbers and separately extracted figure digits. The primary tokenizer uses raw content order, grouping decimal strings with internal points. Default and layout extraction are checked independently for equal page-by-page digit inventories. Spacing of adjacent numerals can vary between extraction modes. The trace verifies transcription. The mathematical justifications are separate.

