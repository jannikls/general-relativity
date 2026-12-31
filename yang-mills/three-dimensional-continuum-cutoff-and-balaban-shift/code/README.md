# Three-Dimensional Continuum Yang-Mills Cutoff Laws, KKN Strip Gaps, and Certified Balaban One-Loop Block-Spin Shifts

Jannik Schilling · 30 December 2026

This distribution contains code, data, formal statements and reproduction records for the preprint. The nonperturbative continuum mass gap remains open. See [the scope and derivation notes](RESULTS.md) for what the certificates cover.

## Offline verification

Use Python 3.12 with assertions enabled, python-flint 0.9.0 and SymPy 1.14.0. Run in the extracted distribution root. The manifest covers every regular member except itself. For systems providing sha256sum, the first command can also be run as `sha256sum -c SHA256SUMS`.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -B checks/faults.py
```

The first Python command compares exact rational decimal endpoints, proof and mutation digests, the six capacity enclosures, four separation margins and auxiliary rows. It regenerates the finite cases and Taylor records, checks the Laurent data and alias bound, and recomputes independent color, oscillator and fixed-width controls. The second injects ten faults in memory. All are expected to fail their corresponding checks. Offline replay verifies recorded evidence. Fresh integrations and theorem compilation use the commands below.

## Reproducing the numerical programs

Work on a copy when building. The shell scripts write an executable named `run` in the current subdirectory. Dependencies are Bash, Clang with C++17 and C++20 support, FLINT with Arb, MPFR, GMP and the sanitizer runtimes. The recorded platforms used FLINT 3.6.0 on Darwin arm64 and 3.0.1 on two Linux x86-64 machines. Each command runs both build types at 256 and 512 bits. Execute in sequence.

```sh
(cd cutoff && bash run.sh)
(cd block && bash run.sh)
(cd block && GRID=40 bash soft.sh)
(cd block && GRID=32 bash soft.sh)
```

Each block run emits decimal balls. The 40-point setting uses the rescaled error allowance of Eq. (IX.4). The column called flat is a partial flat response used as a diagnostic only. The independent program uses a real-momentum expansion and deliberately keeps the coarser divisor 4000 in its printed lower and upper controls. Compare its mean and rms columns. The offline verifier uses those columns and the exact grid-size multiplier for the final 40-point bounds.

```sh
(cd block && python3 -B ../checks/waves.py 256 40)
(cd block && python3 -B ../checks/waves.py 512 40)
```

On macOS the distributed scripts discover the Homebrew prefix at run time, with an optional BREW_PREFIX override. This replaces a fixed installation prefix in the three original shell drivers. The records preserve the original driver digests for provenance. The verifier checks the seven compiled source, header and data hashes directly and checks agreement of driver hashes across machines. The distribution manifest separately covers the portable scripts.

The three platform records retain input hashes, machine class, compiler, largest timed process RSS in bytes, all successfully completed numerical rows and the expected rejection messages. They omit shell timing noise and machine identifiers. The largest timed process used 2,254,389,248 bytes. The two Linux maxima were 1,184,223,232 and 1,183,391,744 bytes. These measurements do not represent total machine use. The instrumented translation units link against existing libraries.

## Formal files

Use Lean 4.37.1 and a prebuilt Mathlib at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. With Lean on the executable search path and the compiled libraries on LEAN_PATH, run

```sh
(cd formal && python3 -B test.py)
```

The driver feeds each file to Lean with dependency queries appended, then changes one theorem statement at a time and requires an error within that declaration. The stored proof receipt reports the source digests, dependencies, altered input digests and error lines. The two developments use the same namespace in separate runs. Their 16 and 17 theorems are identified in Appendix A of the manuscript. The distribution contains no compiled dependencies.

## Manuscript and figures

The companion submission contains the main TeX source, a BibTeX database and style, the generated bibliography and the three vector figures. With TeX Live 2022, REVTeX 4.2, Palatino and Pazo fonts, microtype and the standard AMS and graphics packages, extract it into an empty directory and run

```sh
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
pdflatex -halt-on-error manuscript.tex
```

For figure sources run pdfLaTeX separately on `capacity.tex`, `strip.tex` and `block.tex` from the figures directory. They share the start and end files and require TikZ. The precomputed vector PDFs in the submission suffice to rebuild the paper.

The following command is run from this distribution root with the companion PDF and submission archive in its parent. The extraction ledger was made with Poppler 26.12.0. Other versions may segment mathematical expressions differently.

```sh
python3 -B printed.py ../manuscript.pdf ../arxiv-submission.tar.gz
```

The check compares 1,884 raw numeric runs against 1,895 source units by section including figures, citations, displayed equations and page numbers. Eleven raw runs join adjacent symbols. It also checks 1,869 reading-order and layout runs, and reconciles the digit counts per page with bounding-box extraction. The token table contains every raw occurrence with its context. The decimal table identifies computed values, stated inputs and reference numbers. Displayed decimal signs and multiplicities are checked separately. These comparisons detect transcription errors. Their mathematical interpretation depends on the proofs in the paper.

Two fresh extractions of the submission produced byte-identical copies of the 33-page PDF on the stated TeX setup. Companion file SHA-256 values for this version are given below.

```text
e57b705414e3a744d45822f2e395ae48fa1d443634ac5b6c13e30ef0224cb2f7  manuscript.pdf
65e47647600d7f58073c55610ff895e6a1c5ea1750a9374d660c372d2661180b  arxiv-submission.tar.gz
```

