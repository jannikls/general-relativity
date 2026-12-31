# Nonlinear Stability of Near-Nariai Finite-Spin Dyonic Four-Dimensional Kerr–Newman–de Sitter Black Holes

Jannik Schilling · Version 1.0 · 30 December 2026

[Journal text](manuscript.pdf) · [Expanded mathematical supplement](Supplement.md) · [File checksums](SHA256SUMS)

## Scope

Theorem A concerns smooth constrained data on the extended exterior, at fixed positive cosmological constant. It uses the closed parameter block in (I.1) and arbitrary charge angle. The subsidiary estimate has a strict lower edge. The positive solution rate is qualitative. The count of nondecaying vector modes and a numerical spectral gap for the full wave operator remain open.

The mathematical supplement preserves the expanded proofs, with local section and equation numbers. The journal text supplies the global notation and dependency chain. In particular, see Sections IV–V for the stationary graph and contour arguments, VI for the four contractions, VII–VIII for the endpoint and optical arguments, IX for the vector calculation and X–XI for the perturbed inverse and convergence. Appendix A separates interval claims, formal auxiliary statements and numerical comparisons. Independent specialist assessment of the complete argument is still needed.

## Reproduction

Use an extracted copy on a case-sensitive filesystem. Run the following from the directory containing this file. The reference numerical environment is x86-64 Linux, Python 3.12.3, Clang 18.1.3, C++20, FLINT 3.0.1 with Arb, MPFR, GMP and the C++ GMP bindings. Install the system development headers and libraries, including the Clang sanitizer runtime for the optional instrumented build. Use an isolated Python environment. The packages in requirements.txt are the versions used for replay. The Python FLINT bindings can use their bundled libraries. The C++ programs link the system libraries.

~~~sh
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
python3 -B verify.py --mode quick
python3 -B verify.py --jobs 2
python3 -B verify.py --mode sweeps --jobs 2 --instrument
~~~

After provisioning, the numerical workflow runs offline. The default uses one job. Each shard is a separate single-threaded process. Use a writable temporary directory for compiler work. Leave Python assertions enabled. Each run first checks every file in the manifest. Extra local build products are ignored. A failed assertion, failed subprocess or changed reference output stops the run.

* The quick check verifies file digests, shard indices and totals, printed lower bounds, damping tests including two adverse records, the formal inventory, expression generation, operation trees and algebraic comparisons. It does not execute the sweeps.
* The checks mode adds exact identities, fresh negative trials, independent polynomial, bulk, path, scalar and matching checks, and a two-dimensional comparison. Five of the negative trials compile deliberately changed C++ sources in disposable directories.
* The sweeps mode builds all eight C++ programs anew. It compares each ordered output with the stored reference. It runs all 256 determinant shards and 16 path shards. The path replay additionally marks each fine index in a byte array and checks its unique assignment. The default mode combines checks and sweeps.
* The instrument option selects AddressSanitizer, UndefinedBehaviorSanitizer and signed overflow traps for the eight programs. Linked system libraries are outside the instrumentation. The diagnostic comparison is strict. Other FLINT versions may legitimately give different interval endpoints. All strict inequalities must pass independently of any comparison to a saved record.

The JSON files beside the C++ sources retain one ordered standard output per program. Equal copies from multiple builds are stored once. The logs in checks and lean are compact reference records. All indexed outputs and negative tests can be regenerated without a stored per-cell trace. The coefficient witness is modes/intertwiner.tsv.

## What to inspect

| Mathematical step | Files and test |
|---|---|
| Background, symbol, scalar estimate and loss | analysis/knds.cpp, wave.cpp and check.py |
| D.6–D.9 | damping/damping.cpp and bounds.py, independent integer south.py, geometry and curvature jets, mutations.py and checks/bulk.py |
| Tetrad and matrix separation | modes/radiation.cpp and the exact polynomial routines in modes |
| S.4, S.10, S.11, S.13 | modes/paths.cpp, checks/cells.py and the coverage test in verify.py |
| S.6 | modes/rows.cpp, angular_bounds.py and exact_checks.py |
| S.7–S.9 | modes/spin.py, det_identity.py and det.cpp, checks/polynomial.py and real_bound.py |
| Rigidity and parameter rank | kernel/kernel.cpp and pressure.hpp |
| B.1–B.3 and scalar brackets | independent, checks/zeros.py and checks/unsplit.py |
| Formal statements | lean/Stability.lean, Check.lean, changes.py and check.py |

The path mass is 16 × 64 × 16 × 1794 = 29,392,896, covered by 1,392,056 adaptive evaluations. The labels refer to the complex radial paths. The frequency rectangle is controlled analytically. The bulk floor 0.00272 is a lower bound for a specific subsidiary form. The determinant floor 0.095439583380 is for the normalized real determinant. None is a decay rate.

The formula directory contains four straight-line expression specifications and four C++ templates. Each specification is restricted to integer constants, named quantities, ordered arithmetic, comparisons, explicit choices and function calls. Names refer to the enclosing scope at the matching template slot. Run the following from the root to check them separately.

~~~sh
python3 -B formula/generate.py
python3 -B formula/structure.py
python3 -B formula/derive.py
python3 -B modes/det_identity.py
~~~

The generator compares complete source files byte for byte. Its optional --write flag regenerates them in a working copy. A second parser checks all 394 emitted expression trees without algebraically reassociating interval operations. The 41 symbolic reductions include the path numerators, the current determinant with both signs, the scaled face, the endpoint derivative and tail polynomial, the radial jet and the bulk expression. The determinant identity also has a separate coefficient expansion. The specifications were factored from one implementation. These tests do not independently derive every coefficient from Einstein–Maxwell. Interval primitives, selection logic, auxiliary tensor calculations, compiler semantics and the analytic interpretation require separate scrutiny. The additional implementations check selected regions and identities. Only the main implementation performs the entire cover.

The seven matching zeros have a separate enclosure test. The two-dimensional calculation discretizes the four radiative equations before angular separation, using no angular eigenvalue. It is a floating-point consistency test. Neither test establishes a solution of the full metric reconstruction problem. The external coupled comparison uses a preprint and shares the separation.

## Formal replay

Install Lean through Elan with Git available. The toolchain file selects Lean 4.37.1. The Lake manifest pins Mathlib and its dependencies. The initial fetch and build require network access unless these dependencies are already available. Run in an extracted working copy.

~~~sh
sh lean/replay.sh
~~~

The script builds the module, checks Mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf, repeats source elaboration, invokes leanchecker and checks dependencies for 40 theorems and three definitions. The allowed axioms are propext, Classical.choice and Quot.sound. The controller checks the clean declarations, type-checks all mutated propositions by identity implications and demands a proof failure from each individual change. A malformed proposition, environment error or timeout is not a successful control. The formalized results are algebra and abstract implications. In particular slabHyp is an assumption in the exclusion argument. The PDE estimates, geometry, separation and nonlinear theorem have no formal certification here.

## Typesetting and numeric text

The edition directory contains the journal source and bibliography. The PDF inputs are vector graphics. The figures directory contains their TikZ sources. To regenerate them, copy that directory to a working directory, enter it, run python3 -B coordinates.py and compile exterior.tex, paths.tex and convergence.tex with pdfLaTeX. The data files are generated from the stated parameters and recorded comparison errors.

The reference build uses TeX Live 2022, pdfTeX 1.40.24, REVTeX 4.2e, mathpazo 9.3 and microtype 3.0c. Install the Palatino and Pazo Math fonts and metrics. The reference used TeX Live runtime packages palatino revision 77161 and mathpazo revision 77682. Identical bytes depend on the same fonts, package revisions, engine and compression libraries. From a working copy of edition use

~~~sh
export SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
bibtex manuscript
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
pdflatex -halt-on-error -interaction=nonstopmode manuscript.tex
~~~

From the archive root run python3 -B checks/pdf_numbers.py with Poppler 26.12.0. The edition/numbers.tsv ledger enumerates every numeric token by page, line and one-based character column in the UTF-8 layout extraction. Decimal points bind adjacent digit runs. Leading decimals, dot-separated versions, indices, powers, labels, references, pagination and vector text are included. Signs are operators. Thin-space thousands give separate groups. The script additionally tests the grouped enclosure totals and key bounds. It compares numeric multisets with word-level extraction on each page, and the per-page digits with raw extraction. The edition/pages.tsv ranges are from a separate SyncTeX pass that left the PDF unchanged. The source window column lists candidate lines in that page range with four lines of context. These are candidate occurrences for matching values, not unique semantic assignments. Generated counters, literature and figure labels have separate classifications. The ledger contains 2,486 occurrences, 273 distinct strings and 3,575 digits. This checks printed transcription and reproducibility. Mathematical validity still depends on the underlying derivations and tests.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
