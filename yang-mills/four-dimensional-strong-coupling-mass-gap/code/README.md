# Computer-Assisted Strong-Coupling Mass Gap and Asymptotic Wilson Area Law for Four-Dimensional SU(3) and SU(2) Lattice Gauge Theory

Jannik Schilling, December 30, 2026

This archive accompanies the fixed-spacing pure Wilson theory in free boxes. The chosen upper couplings and radii are (1.150, 1.0001) for SU(3) and (0.8232, 1.00005) for SU(2). The paper supplies the representation theory, the induction proofs, the insertions and the finite- and infinite-volume conclusions. The radius is for the multiplier of the nonconstant part of a normalized plaquette weight.

## Check the archive

Extract to a clean directory and run the following command there with Python 3.12 and assertions enabled.

    python3 -B verify.py

Only the standard library and the included files are needed for this check. It verifies the manifest, constructs the graph ball, checks exact rational character envelopes and the finite vector, enumerates short words, checks the two scalar budgets and independently recombines the saved outputs. It checks the stored Lean receipt and mutation identities. It reads stored long C++ computations. It runs neither a C++ compiler nor Lean. Byte differences, failed inequalities or disabled assertions cause an error.

For a fresh numerical regeneration use

    python3 -B verify.py --rebuild

Use a C++20 compiler supporting unsigned 128-bit integers, and FLINT including its Arb headers and library. The reference build used Apple Clang 17 and FLINT 3.6.0. CXX selects the compiler. CPPFLAGS and LDFLAGS can supply the include and library search paths. For a nonstandard installation prefix use, for example,

    CPPFLAGS="-I$PREFIX/include" LDFLAGS="-L$PREFIX/lib" python3 -B verify.py --rebuild

The largest split search stores up to 244140625 arm keys plus bucket arrays. Allow several GiB of RAM, temporary disk space for the alternate integer system, and several minutes or more. Programs run in sequence. The job compares all generated logs to the archive and constructs a second 8076-entry table from the product cap. The alternative construction reads no stored vector. It runs 72 rounds and checks the printed root numerators. The temporary build directory is removed on exit.

## Evidence map

| Files | Content |
|---|---|
| cert/geometry.py, ball.py, ball.inc | Coloring, incidence, signs, height, symmetry reduction and radius-seven ball |
| cert/controls.py, triality.py, check.py | Tensor Taylor coefficients, tail arithmetic, 504 pattern entries and scalar exponential bound |
| cert/wilson.cpp, balls.hpp, logs/wilson256.log, logs/wilson512.log | FLINT/Arb checks of coefficients by Weyl determinants and Bessel functions |
| cert/finite.py, verify3.py, logs/frontier.json | State order, single and double actions, marks, product test and root subsets |
| cert/iterate.py, iterate.cpp | Alternative table generated from scratch |
| cert/memory.cpp, logs/memory.log | Two powers on 3100985 histories, labelled maxima, quotient and loss sequences |
| cert/strands.cpp, extended.cpp, logs/strands.log, logs/extended.log | Upward torus rows and compressed split-search upper bounds through length 26 |
| cert/packets.py, joint.py | Signatures, joint moments, return obstruction, sources and packet bound |
| cert/endpoints.py, logs/bounds.json | Recomputed endpoint outputs and integer root vector |
| cert/recombine.py, printed.py | Separate rational recombination and checks on the numerical entries in the paper |
| lean/ | Lean statements, proofs, checker, toolchain pin and receipt |
| figures.py, numerals.py, numerals.tsv | Vector artwork generator and rendered numeral crosswalk |

The integer scale for the SU(3) witness is 10^14. The root vector is scaled by 10^28. The SU(2) fields under upper12 are upward-rounded integer multiples of 10^-12. The two length-26 split rows are upper bounds. The compressed equality test can admit extra arm pairs. The incoming direction test remains exact.

The two loss bases in memory.log are named by iterate. In the proof using v = f35 and w = f36 the seventh loss starts at max(w) - w. Write rho = max(w)/(c max(v)). The transferred deficit is 1 - rho (1 - L7/max(w)). The six-transition base case is checked from all six first directions. This gives a packet bound of 0.004355610063. Direct comparison on f36 using f37/f36 and L6/max(f36) gives 0.004356245294. Both are below 0.00436. Only the former satisfies all the smaller intermediate premises used by computedPacket. The recombination also checks the direct f35 comparison from f36/f35.

## Formal layer

The Lean source imports Mathlib at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. The toolchain file specifies Lean 4.37.1. The default verification binds the receipt to the exact source, toolchain pin and checker. The recorded run checked all 41 theorems, queried their axioms and rejected one statement change per proof, with the first error in the changed declaration. Only propext, Classical.choice and Quot.sound occur in the axiom lists.

For a fresh replay in a prepared Mathlib environment, expose the compiled dependencies through LEAN_PATH, ensure that lean --version reports the pinned version, and run

    python3 -B lean/check.py --run

The command writes a new JSON receipt to standard output. The original is left intact. No compiled Lean files are distributed. Appendix B identifies nine auxiliary comparisons, the active scalar implications and the mathematical and numerical inputs outside Lean.

## Paper and figures

The matching manuscript.pdf has SHA-256
5bb88dfe20a60414e2ab21099bb1b61c6f77d00347d89f1a9c29b296e8fe17ca.
The matching arxiv-submission.tar.gz has SHA-256
ba2615b604bfc0635abb980d639aabf996c1bf6aac874351ac30c640d096f8df.

The paper archive includes its BBL and three vector plates. A full rebuild in its extracted source directory uses pdfLaTeX, BibTeX and pdfLaTeX three more times on manuscript. The reference environment is TeX Live 2022 with REVTeX 4.2, Palatino and MathPazo. Byte identity is expected for repeated isolated builds in the same environment. Other tools or font releases can change PDF bytes.

To rebuild the figures into a separate directory, run python3 -B figures.py OUTPUT with pdfLaTeX, TikZ and the above fonts installed. To regenerate the numeral crosswalk, run python3 -B numerals.py PAPER_DIRECTORY and redirect standard output to a new TSV file. PAPER_DIRECTORY must contain the compiled paper with its auxiliary file, BBL and figures. The reference extractor is Poppler pdftotext 26.12.0 in raw order. The ledger aligns each printed token to the source, equation and reference counters, page furniture, bibliography or figure. It retains joins such as a base adjacent to a superscript. Poppler renders the bar of a mapsto symbol as a 7 on this font setup. The script accounts for this separately. The ledger checks transcription and rendering. The arithmetic checks and the arguments in the paper establish the mathematical meanings.

## AI Assistance Disclosure

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
