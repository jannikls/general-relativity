# Self-similar collapse, free-boundary stability and I–Love–Q bounds in four-dimensional Einstein–Euler theory

Jannik Schilling

## Reproducing the calculations

Unpack this archive into a new directory. All application sources, arithmetic headers, seeds, certificate records and comparison data are included. After installing the dependencies the calculations run offline. Start in the directory containing this file.

    python3 -B verify.py integrity
    python3 -B verify.py tables

The first command checks the file manifest and the seven recorded section exits, then compares the static table digest with each of four recorded native runs. The second also checks the response manifest, tests the tabulated intervals with exact fractions and computes an independent numerical endpoint comparison. These commands read the archived results. To recompute the enclosures and the other results run

    python3 -B verify.py all

The driver copies the calculation directories into temporary storage and removes the working copies on exit. Allow space for compiler output and enough time for high-precision interval integration. A failed assertion, mismatch or nonzero process exit interrupts the run. The following scopes can also be run separately as the last argument to verify.py.

| Scope | Calculations |
| --- | --- |
| collapse | Radiation, visibility, node, stars, harmonic reduction, identities and diagnostics, followed by a separate tensor calculation |
| static | Interval tests and two fresh C++ builds, each generating all 16 ordered parts of the response table |
| response | Static checks, symbolic reductions, numerical shooting, plots, independent endpoint calculation, table checks and all independent comparisons |
| independent | Tensor samples, radial estimates, polar reconstruction, a high-precision finite-model comparison and sign tests on narrower brackets |

## Software

Use Python with assertions enabled. The full Python calculations were tested with Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0. Matching versions are useful for reproducing the exact ordering of the generated common expressions. The integrity check only requires the Python standard library.

The native calculation uses clang++ with C++20, the address and undefined-behavior sanitizer runtimes, FLINT 3 with Arb, GMP and MPFR, including development headers. CXX selects the compiler executable. FLINT_PREFIX selects the installation prefix for headers and libraries. Its default is /usr on Linux and /opt/homebrew on macOS. The native driver runs the 16 parts in sequence. The collapse driver runs up to four section jobs concurrently.

## Reading the evidence

- **collapse/** contains the singular Taylor bounds, interval matching, hydrostatic and radial equations, symbolic derivations and numerical diagnostics. The section outputs are in evidence/part1.log. The files ell0.txt and ell2.txt give the generated harmonic rows in evaluation order. The mass plot is in evidence/masses.svg.
- **response/certificates.txt** contains 42 grid rows, ten fixed-deformability matches and one uniform-density limit. The first three fields are the row type, twice the polytropic index and a key. The key is 100 times the central pressure to energy density ratio for grid rows, the target deformability for matches and B for the endpoint. A match also supplies a pressure-ratio interval and the two signed deformability residuals at the exact seed minus and plus 10⁻⁶⁶. The printed pressure interval rounds outwards.
- The final five fields are compactness, quadrupole Love number, dimensionless inertia, tidal deformability and dimensionless quadrupole, in that order. Each [a,b]e-p denotes the closed interval [a,b] times 10⁻ᵖ. Of these 265 intervals, 255 have width 10⁻⁴² and ten have width 2 × 10⁻⁴². The individual block hashes are in response/shards.txt. The complete file has SHA-256 c8de6375e4268dd9b96973c946788a2f4382e3efa296f0a7221d46c79ea181cd.
- **evidence/arm.log** and **evidence/x86.log** report byte comparisons for the optimized and instrumented executables on each architecture. The latter file also records the symbolic checks, trajectory comparisons and separate endpoint calculation. Additional comparisons are in evidence/extra.log and evidence/more.log. The checks in checks/precision.py and checks/matches.py use numerical truncations.
- **response/modes.csv** contains numerical estimates. The 30 independent local frequency reconstructions in evidence/extra.log test agreement. They give no rigorous enclosure of a complex outgoing frequency. The radial estimates used to select the three apparently stable models at deformability 1000 are also numerical. The two softest models have negative estimated fundamental squared frequencies there. At 100000 all five estimates are positive. The interval proof of transverse radial crossings concerns the separate free-boundary sequences in collapse/.

## Reproducing the printed numbers

The companion source archive contains the compiled vector figures and four table inputs. In a separate empty directory, running checks/display.py with Python generates the table inputs and standalone TeX figure sources from the records. The plots use TikZ. The paper builds with REVTeX 4.2, pdfLaTeX, BibTeX, Palatino and MathPazo. Two clean builds with the same TeX Live 2022 toolchain produced byte-identical PDFs.

Unpack the paper into a sibling directory of the code directory, here named kit. From the paper directory run

    export SOURCE_DATE_EPOCH=1798675200 FORCE_SOURCE_DATE=1
    pdflatex -halt-on-error manuscript.tex
    bibtex manuscript
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdftotext -raw manuscript.pdf raw.txt
    pdftotext -raw figures/directions.pdf directions.txt
    pdftotext -raw figures/matches.pdf matches.txt
    pdftotext -raw figures/waves.pdf waves.txt
    python3 -B ../kit/checks/print_numbers.py .

Keep the .aux and .bbl files for this comparison. The script reconciles extracted numeric tokens with the generated tables, proof and numerical records, figure labels, typeset mathematical constants, references and counters. The breakdown in evidence/numbers.log distinguishes the sources of those tokens. Pagination and extraction conventions can depend on the TeX and Poppler versions.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
