# Computer-Assisted Strong-Coupling Mass Gap and Asymptotic Wilson Area Law for Three-Dimensional Lattice SU(3) Yang-Mills Theory on [0, 2.000] and SU(2) on [0, 1.362]

Jannik Schilling  
December 30, 2026

This archive accompanies a fixed-lattice-spacing proof for free boxes. One Wilson factor uses the real trace divided by the number of colors on each unoriented plaquette. The two lower bounds apply to the physical transfer gap and the lower asymptotic area exponent for fundamental rectangles as both sides diverge. They are log(1.0005) for three colors and log(1.0002) for two. The infinite-volume conclusion concerns free exhaustions. The two-color endpoint makes no priority claim. Appendix A concerns separate finite grids.

## Reproduce the numerical checks

Extract this ZIP into an empty directory and run commands from that directory. Keep generated files outside it. The manifest checks the complete file set. No other project files or downloads are needed once the dependencies are installed. Use Python 3.11 or later with assertions enabled, NumPy and SciPy. The release was checked with Python 3.12.0, NumPy 2.1.3 and SciPy 1.15.3.

```sh
python3 -B verify.py
```

The default command verifies the manifest, compares the stored logs of each C++ program at the two precisions, checks the Lean receipt, recomputes the discrete certificates, performs rational comparisons and runs numerical controls. It checks the manifest again before reporting success. It does not compile C++ or invoke Lean. The long enumerations can take several minutes. Exit status zero and the line `All checks passed` indicate completion.

For a fresh calculation of all twelve C++ logs, use

```sh
python3 -B verify.py --rebuild
```

This also runs all default checks. Use a C++20 compiler supporting `-ftrapv`, FLINT 3 with Arb headers, MPFR and GMP. The driver uses `clang++` by default and accepts `CXX` for the compiler executable, `CPPFLAGS` for include flags and `LDFLAGS` for library search paths. Keep C++ assertions enabled. It builds executables in a temporary directory, runs each program at 256 and 512 bits and requires byte equality to the archived output. Agreement between runs is a reproducibility check. The error estimates rely on directed arithmetic and the arguments in the paper.

## Where the inputs and checks live

| Part of the proof | Files and checks |
| --- | --- |
| Character coefficients | `cert/bridge.cpp` computes normalized Bessel coefficients, tails, tensor entries, planar controls and ratio enclosures. `cert/controls.py` and `cert/recompute.py` include independent power expansions and rational comparisons. |
| Three colors | `logs/witness.json` is a candidate integer vector. `cert/finite.py` fixes the ordering. The inequalities in `cert/verify3.py` and the independent tests in `cert/positions.py` verify the candidate. The table contains 6,505 states, of which 6,489 improve the product cap. The positional calculation checks 1,756 representation products by two rules and reconstructs the root sums using link midpoints. It shares the tensor bounds and candidate vector. |
| Two colors | `cert/returns.cpp` counts histories and neutral returns. `cert/history.py` rebuilds 327,904 histories using vertex tuples. `cert/recount.py` checks 576 neutral counts with explicit label sets. `cert/packets.py` and `cert/joint.py` assemble the packet estimates. `cert/barrier.py` and `cert/stress.py` test the specified obstructions at 1.60 and 1.65. These concern the method. |
| Fixed grids | See `SLAB.md` for `mesh.cpp`, `slab.cpp`, `rectangles.cpp` and `gaussian.cpp`, all under `cert/`. The binary and face row tests at five nodes are distinct from the interval estimates. |
| Numerical tables | `logs/results.json` records the comparison data. `cert/printed.py` checks reported bounds and rounding, including the savings at the marked packet, the square sizes, the finite-volume examples and the two-color ratio table. |

The analytic reduction of the Wilson integrals to these tests is in the manuscript. A reader can verify the inequalities without rerunning the optimization that proposed the witness. The floating-point diagnostic in `cert/diagonalize.py` is independent of the ball proof.

## Conditional Lean proofs

`lean/Certificate.lean` contains 26 conditional implications and identities. Appendix D identifies each one and separates the five auxiliary declarations from the main argument. The correspondence between hypotheses and the lattice model, the infinite-dimensional estimates and the enumerations require the mathematical and numerical arguments. The main theorems are not formalized end to end.

`python3 -B lean/check.py` checks the saved receipt against the three files it identifies. This covers the dependency reports and the rejection of one altered statement per declaration, with the first error inside that declaration. The only reported axioms are `propext`, `Classical.choice` and `Quot.sound` where used.

To replay from source in a prepared Lean 4.37.1 environment, expose the compiled Mathlib libraries and their dependencies on `LEAN_PATH`. The reference Mathlib commit is `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The replay writes a fresh JSON receipt to standard output. Diagnostic messages go to standard error.

```sh
python3 -B lean/check.py --run > ../fresh-lean-receipt.json
```

## Rebuild the paper and reconcile numerals

The manuscript sources are in the separate `arxiv-submission.tar.gz`. Extract them in a second empty directory. Use pdfLaTeX, BibTeX, REVTeX 4.2, mathpazo with Palatino fonts, Latin Modern and the packages listed in `manuscript.tex`. The supplied bibliography style, formatted bibliography and three vector figures are included. In the source directory run

```sh
pdflatex -no-shell-escape -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -no-shell-escape -halt-on-error manuscript.tex
pdflatex -no-shell-escape -halt-on-error manuscript.tex
pdflatex -no-shell-escape -halt-on-error manuscript.tex
```

Two separate builds with TeX Live 2022 reproduced the reference PDF byte for byte. Different typesetting systems or font files may change pagination and the binary output. From the numerical archive directory, assuming the compiled article is in `../paper`, run

```sh
python3 -B numerals.py ../paper > ../printed.tsv
cmp numerals.tsv ../printed.tsv
python3 -B figures.py ../regenerated-figures
```

The first command requires Poppler `pdftotext` and the compiled source tree including auxiliary files. The reference extraction used Poppler 26.12.0. The ledger maps all 2,023 extracted numeric tokens, containing 3,913 digits, to source locations, figure labels and automatic counters. It records 25 joins where the extractor merges neighboring numbers. This checks transcription. The mathematical validity of a number is a separate question addressed by the proofs and numerical checks. The final command uses TikZ and pdfLaTeX to redraw the illustrations. The plotted samples are illustrative.

Reference SHA-256 digests for the matching article files follow.

```text
aed0c10372c09ba48408b0ef2938bbe00529159de0db598213fea3e432fe8955  manuscript.pdf
f510e0dd0680e72343a293f1b56945112b8c9979bc7a00273441fd2f127c13d8  arxiv-submission.tar.gz
```

## AI Assistance Disclosure

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
