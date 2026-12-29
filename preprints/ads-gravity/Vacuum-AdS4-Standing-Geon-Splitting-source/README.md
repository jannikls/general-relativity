# Cubic vacuum resonances and elliptic splitting of a standing geon in AdS4

Jannik Schilling

## Build the paper

Extract the source ZIP into an empty directory and run `sh build.sh` there.
It builds both TikZ figures twice and the article three times, checks
the converged logs and writes `Vacuum-AdS4-Standing-Geon-Splitting.pdf`.
The bibliography is in `manuscript.tex`. The build works offline.

Use pdfLaTeX with REVTeX 4.2, the packages listed in the preamble, Latin
Modern for the monospaced text, TikZ, `shasum` and an xz-capable `tar`.
The build checks both TeX Live font packages under `tools/texlive` by SHA-256,
extracts them into a temporary local TeX tree and removes it on exit.
No system font installation or external project directory is needed.

The reference build uses pdfTeX 1.40.24 from TeX Live 2022. It fixes the
epoch and omits PDF dates and trailer identifiers. Byte comparison applies
to the same TeX installation. Other releases can change PDF bytes.

## Check the calculation and publication

Extract the separate code ZIP into its own directory. See its README for
compiler and library requirements. Run the following in the code directory
to replay all three calculations with one worker per polynomial solve.

```sh
WORKERS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -Bu verify.py
```

For the publication checks use Python 3.12 with python-flint 0.9.0,
SymPy 1.14, pypdf 7.4.2 and Poppler tools. In the built source directory,
pass the original code ZIP to the audit.

```sh
python3 -B audit.py ../Vacuum-AdS4-Standing-Geon-Splitting-code.zip
```

The audit checks the code archive digest and its contents, tests the three
decimal prefixes with 512-bit Arb bounds, compares coefficient pairs and
integer tables, computes the two six-mode Taylor coefficients from the ODE,
checks plotted coordinates and verifies the bibliography fields. It compares
every signed numeric token, including layout constants, against `numbers.txt`.
A second check uses the original post-title inventory. The original source
digest for the math macros, abstract, all nine sections and bibliography
is checked after reversing the two changes to array rules.
The four figure sources have their own numeric inventories. For the PDF
the audit checks both text extractors for all 233 numeric strings of length
three or greater, including their required occurrence counts. Short indices
are checked in the ordered source inventory because PDF extraction can
combine adjacent subscripts and exponents.

The audit checks the author and the exact disclosure, scans the TeX files
and PDF text using pypdf and Poppler, and verifies vector graphics, embedded
fonts and arXiv links. The token checks guard against transcription changes.
The analytic arguments remain in the paper. The independent derivation
concerns the splitting coefficient. The conformal residual checks use the
same explicit fields as the direct calculation, including the three
quintic quadratures in Eqs. (VII.1) and (VII.2).
