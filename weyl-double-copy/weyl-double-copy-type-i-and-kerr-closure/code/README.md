# The exact four-dimensional Weyl double copy

Jannik Schilling · Code and certificates

**Research result, 31 December 2026. The unconditional D-or-N classification remains open.** This package gives a symmetry-free exclusion for type I regions with dependent invariant gradients and further necessary equations. It does not construct an exceptional vacuum or eliminate every possible one.

A copy means a single symmetrized product of two source-free Maxwell test spinors on the same metric divided by an arbitrary nowhere-zero scalar with no imposed field equation. The setting is local on smooth, nonflat, Ricci-flat Lorentzian four-manifolds. See [scope](SCOPE.md).

| Question | Result in this package |
|---|---|
| General type I | A copy requires \(dI\wedge dJ\ne0\) on a dense open set for the usual complex Weyl invariants. The shape differential is non-null on the same restricted dense open set. [Prolongation and proof](GENERAL_TYPE_I_PROLONGATION.md) |
| Exceptional type I | Two exact solutions of the lower algebraic system fail 14/30 and 30/30 higher bracket tests. [Residuals](logs/regular.log). The simultaneous zero and rank-drop loci remain unresolved. |
| Leroy 1979 | For (30.37) with nonzero coupling and charge, the metric is doubly aligned and strictly type II. The ordinary neutral limit is flat, verified by curvature and explicit coordinates. [Calculation](LEROY_AND_KERR_CLOSURE.md#1-leroy) |
| Kerr square background | A regular lift through first metric order from \((o\iota)(o\iota)\) with a nonzero extreme is excluded for every nonzero mass and spin under the stated expansion. [Derivation](LEROY_AND_KERR_CLOSURE.md) and [two exact bases](logs/jac.log) |

[Findings](DISCOVERY.md) · [Proof map](PROOF.md) · [Failure tests](BREAKER.md) · [Sources](PRIORITY.md)

## What to check first

The type I obstruction is local. The two example jets solve necessary algebraic equations and do not establish the existence of a spacetime. The Kerr result assumes vacuum through order λ², metric change at order λ², potential splitting of both factors at order λ and a nonzero extreme Weyl variation at metric order. The charged classification and flat vacuum limit were stated by Stephani, Kramer, MacCallum, Hoenselaers and Herlt in *Exact Solutions of Einstein's Field Equations*, 2nd edition, section 30.6, pp. 462–463, Eq. (30.37). The explicit flat coordinates and two tensor computations are included here.

The public manifest covers every file except itself. The [input receipts](results/provenance.txt) concern the source collections before preparation of this distribution. Executable programs and working environments are built on demand. No saved interpreter state is needed.

~~~sh
shasum -a 256 -c SHA256SUMS
~~~

The [primary record](results/exact.txt) includes the command outcomes and all symbolic logs. The corresponding records under logs are convenient standalone extracts. The [independent derivation](results/independent.txt) starts from spinor polynomials, tetrad and coordinate data and the determinant-one Kerr section. Its comparisons include the support of both sets of failed brackets, each of the 125 entries of the serialized solve, all 1200 specialized minor entries and all 60 frame quantities. The 59 Kerr generators are compared up to rational units, and the inverse equation is checked separately. Both derivations use Singular 4.4.1 with slimgb. The constant case substitutes h = 3 before computing a basis. The [two direct inputs](ideals/) can also be run as follows on a machine with Singular installed.

~~~sh
Singular -q ideals/variable.sing </dev/null
Singular -q ideals/constant.sing </dev/null
~~~

Each must print size 1, dimension −1 and G[1]=1. The proof of the specialization step uses continuity and the differential law for h. There is no independent list of ideal multipliers.

## Replay on remote machines

The launchers take SSH destinations supplied by the reader. Assign the shell variables below to available destinations. The symbolic destination needs a Linux environment with Python 3.12, venv and package access. Each run creates a remote scratch directory and removes it on exit. The reference environment used SymPy 1.14.0, python-flint 0.9.0 and passagemath-singular 10.8.17. The source scripts use assertions, so use an ordinary Python environment with optimization disabled.

~~~sh
bash src/replay.sh "$SYMBOLIC_HOST"
bash independent/run.sh "$SYMBOLIC_HOST"
~~~

The primary replay isolates the child job from standard input, checks the ranks, vanishing differentiated rows and the exact failure counts, and requires byte comparisons of both Arb tables and both Singular inputs. Look for “both Singular inputs identical” before the logs. The independent computation imports no primary Python module. It reads the published tables, reference frame log, polynomial inputs and theorem statements for comparisons.

For the proof check set LEAN_PROJECT to a path on the remote machine, absolute or relative to its home directory, without spaces. Use a prebuilt Mathlib project with a lean-toolchain file for Lean 4.37.1 and the usual Lake layout. No library transfer is needed.

~~~sh
bash lean/run.sh "$LEAN_HOST" "$LEAN_PROJECT"
~~~

The [positive and negative results](results/lean.txt) cover 49 distinct declarations with only propext, Classical.choice and Quot.sound. Both batches require an unsolved goal on each changed line. The 18 additions and 32 subtractions overlap in declaration names. All 50 changes failed. These are formal field computations. The geometry, array solves and basis calculations have separate justifications.

Use machines with a C++17 compiler and FLINT including Arb, MPFR and GMP. The Darwin branch assumes Homebrew under /opt/homebrew. The Linux branch limits virtual memory to 1100000 KiB. Each execution uses two standard threads.

~~~sh
bash src/balls.sh "$BALL_HOST_A"
bash src/balls.sh "$BALL_HOST_B"
bash src/balls.sh "$BALL_HOST_C"
~~~

The [first](results/arb-1.txt), [second](results/arb-2.txt) and [third](results/arb-3.txt) records each show 901 inclusions and 389 exclusions at each of 256 and 512 bits. The launcher checks both data files, the C++ source and the pinned header before compiling. The executable verifies the exact data bytes before using the embedded copy. Changed and appended tokens in each file were rejected in all three runs. An inclusion of zero is a numerical consistency check. The symbolic calculation proves the corresponding identities.

## Article, figures and numerical text check

The separate submission archive contains the compiled figure PDFs, manuscript, bibliography and bibliography style. Build in an empty directory with the usual TeX Live fonts including palatino and mathpazo installed. The reference build used pdfTeX 1.40.24 in TeX Live 2022 and BibTeX 0.99d. The figures can be regenerated independently with pdfLaTeX on each of the three source files in figures.

~~~sh
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdftotext -raw manuscript.pdf raw
~~~

For a fresh text check, run the following in that build directory with CODE set to the absolute path of this extracted distribution. The reference extractor was Poppler 26.12.0. Other versions may segment the same text differently. The comparison is intentionally sensitive to changes in tokenization.

~~~sh
cp "$CODE"/results/*.txt "$CODE"/src/*.dat "$CODE"/src/balls.cpp .
cp "$CODE"/lean/Checks.lean "$CODE"/*.md .
python3 "$CODE/verify_numbers.py"
cmp numbers.tsv "$CODE/results/numbers.tsv"
~~~

The [ledger](results/numbers.tsv) retains all 2167 maximal decimal digit runs in raw extraction order within each page and line, including indices, exponents, citations, page folios and figure labels. Preserve leading zeros when importing it. Section 0 is the front matter and section 16 denotes the references. The script reconciles occurrence counts by section with the typesetting source, counters and figure data. It checks section-specific numerical vocabularies and ties the reported results to signed rational values, ranks, minor selections, polynomial and mutation checks, and precision records. Bibliography numbers are checked in sequence. A token inventory by itself cannot verify a sign, geometric interpretation or proof. See the [build and comparison results](results/publication.txt).
