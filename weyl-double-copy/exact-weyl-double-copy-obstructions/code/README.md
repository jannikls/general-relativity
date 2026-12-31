# Exact Four-Dimensional Curved-Space Weyl Double Copy Obstructions Across Vacuum Petrov Types III, II, and I

**Jannik Schilling** · 31 December 2026

This archive accompanies the [31-page preprint](manuscript.pdf). The question is whether two source-free Maxwell test spinors on the given four-dimensional Ricci-flat Lorentz metric reproduce its Weyl spinor in a single symmetrized product divided by a smooth nonvanishing complex scalar. The optional strict version imposes the homogeneous scalar wave equation on that same metric.

## Reading guide

| Domain | Result | Derivation |
|---|---|---|
| Vacuum type III, with or without twist | No source-free non-null Maxwell test field can share both distinct Weyl directions. The frame bracket contributes to the curl. | [Spin frame](TYPE_III_NOGO.md) |
| Robinson–Trautman II and nonparallel null-Killing II | Neither splitting works on the stated patches. | [Type II and I](TYPE_II_AND_I_OBSTRUCTIONS.md) |
| Kasner I and fixed diagonal class A I with non-null normal | All axes fail. The elimination works over the rationals. | [Flow](src/classA.py) |
| Khan–Penrose | Six factors fail at each of two points. Analyticity extends the obstruction throughout the smooth interaction region. | [Frame calculation](independent/kp.py) |
| Schwarzschild exterior | Both splittings fail for regular perturbative lifts with a nonzero first-order extreme in a fixed finite angular set. Time dependence is arbitrary. The opposite-null branch admits a separate smooth-data exclusion. | [Waves](SCHWARZSCHILD.md) |

See the [conventions](PROOF.md), [proof outline](DISCOVERY.md), [precedents](PRIORITY.md), [controls](BREAKER.md) and [limits](SCOPE.md). General type I and II and infinite angular support in the Schwarzschild square branch remain open here. The exact product test places no restriction on a sum, auxiliary-background map, sourced gauge equation, asymptotic relation or linearized twistor construction. No absolute priority is claimed.

## Integrity and evidence

Run `shasum -a 256 -c SHA256SUMS` at the extraction root. The manifest covers every regular member except itself. The text files in logs are evidence, including intended failures after successful baselines.

* [Seven symbolic comparisons](logs/replay.txt) are byte comparisons with the named reference outputs. The coefficient header is regenerated as a separate check. Python 3.12.3, SymPy 1.14.0 and pure Python ground types were used. The [independent derivations](logs/extended.txt) include the second collision point, the two nonzero integer witnesses, 288 exact wave jets and the negative tests. The calculations share a symbolic library.
* [Lean 4.37.1](logs/lean.txt) reports the source digest, 50 named standard axiom lists and the diagnostics for ten live mutations at their intended declarations. The proofs are finite implications. The geometric and analytic arguments and the resultant computation lie outside this formalization.
* [arm64](logs/arm64.txt), [x86-64 A](logs/x86-a.txt) and [x86-64 B](logs/x86-b.txt) each ran the same C++17 source at 256 and 512 bits, with two standard threads and one internal FLINT thread. The Linux address-space cap was 1,200,000 KiB. Each precision on each host gave 6,772 zero inclusions and 9,942 exclusions, with minimum relative accuracy of exclusions 218 and 474 bits respectively. Zero containment alone cannot establish equality. The [interval negative control](logs/negative.txt) intentionally changes the type III commutator after a successful baseline. Its abort is the expected rejection.
* [Printed values](logs/values.txt) check the determinant signs, normalizations, collision magnitudes, plot coordinates, source digests and precision reports. [Digit provenance](publication/numbers.tsv) is a separate transcription check.

## Replaying the calculations

Use Bash and SSH with an already trusted remote host. The following variables denote reader-supplied SSH destinations and installed remote toolchains. PYTHON_REMOTE is a remote Python executable. LEAN_PROJECT is an existing remote project with compiled Mathlib and dependencies in its standard package directory. The Lean launcher uses the matching installed elan binary and reads compiled libraries on that host. It does not invoke Lake or transfer libraries. Linux needs GNU tools, the system time utility, C++17 and FLINT 3 development files including Arb. The Darwin branch uses Homebrew and Clang. Each launcher creates a disposable remote directory, removes it on exit and tests its absence.

```sh
bash remote.sh exact "$SYMBOLIC_HOST" "$PYTHON_REMOTE"
bash remote.sh extended "$SYMBOLIC_HOST" "$PYTHON_REMOTE"
bash lean/run.sh "$LEAN_HOST" "$LEAN_PROJECT"
bash src/run_balls.sh "$ARM_HOST"
bash src/run_balls.sh "$LINUX_A"
bash src/run_balls.sh "$LINUX_B"
bash remote.sh negative "$LINUX_A"
bash remote.sh values "$SYMBOLIC_HOST" "$PYTHON_REMOTE"
```

The exact job checks the archived Lean and interval transcripts. The separate launchers perform fresh compilation. The extended job exercises the direct derivative in the class A code and the rejection of disabled Python assertions. The values job reads the shipped evidence. Job completion order, resource counters and diagnostic wording can vary. The two precision blocks are compared in full.

## Typesetting and print checks

The submission contains manuscript.tex, manuscript.bbl, references.bib, preprint.bst and the three PDFs in figures. The bibliography style prints literal publication details in citation order. The paper uses pdfLaTeX with REVTeX 4.2, T1 Palatino, MathPazo, Latin Modern and microtype. The release was built on TeX Live 2022 with the palatino and mathpazo font collections available on the TeX search path. In a disposable copy run pdfLaTeX, BibTeX on manuscript, then three pdfLaTeX passes on manuscript.tex. The supplied BBL also allows a pdfLaTeX-only build. No shell escape is needed. See the [font and build notes](publication/BUILD.md) for a minimal installation. The standalone vector figures can be rebuilt in the figures directory with `pdflatex -no-shell-escape -jobname=partitions frame.tex` and similarly with the job names collision and waves.

Run `python3 -B publication/trace.py` from the extracted archive with the reference fonts, pdfLaTeX and Poppler pdftotext available. This performs typesetting only in a fresh temporary directory. It compares the rebuilt PDF to the distributed bytes, checks for image objects and runs five digit-tagging passes. Each directly printed digit is traced back to the TeX or BBL file by line and column. For the figures the index counts digits in standalone raw extraction order. Page numbers are verified per page. The other counters are reconciled with independently counted display rows, theorems, figures, references, citations and bibliography entries, allowing for compressed citation ranges. See [the summary](publication/numbers.json) and [isolated builds](publication/rebuilds.json).

A token is a digit run with optional decimal components or a leading decimal point in raw Poppler output. Adjacent indices and powers can be extracted together. The ledger records every constituent digit separately for source and figure tokens. Offsets in the ledger are one-based characters within a page. This checks transcription and coverage. The mathematical meaning of formulas depends on the proofs and specialized checks. PDF bytes and text order can differ with other font maps, engines and extractor versions.

