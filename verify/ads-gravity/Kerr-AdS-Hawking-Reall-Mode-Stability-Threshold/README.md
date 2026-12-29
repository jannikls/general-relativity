# The Hawking–Reall Threshold for Spin-Two Mode Stability on Four-Dimensional Kerr–AdS

Jannik Schilling

This companion contains the Lean project, interval calculations, exact data, execution records, symbolic comparisons and figure sources. The global dichotomy for the paired Teukolsky equations is an analytic argument. The finite examples and the two formal implications have separate scopes and assumptions.

Start in the unpacked directory. The check of file integrity precedes any calculation. On systems with GNU coreutils, sha256sum can replace shasum -a 256.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
shasum -a 256 -c SHA256SUMS
python3 -B lean/replay.py
python3 -B count/upper.py
python3 -B count/tail_replay.py
python3 -B count/phase.py
python3 -B provenance/identity.py
~~~

These commands are offline with Python 3.10 or later, python-flint and SymPy installed. The Lean record check uses the Python standard library. The phase calculation reads the supplied interval enclosures. The other two count programs recompute the form bounds from rational inputs. The symbolic calculation verifies eight identities in the comparison with Tianyu Chen's accepted Physics Commons submission PCR-11457. The file [record.json](provenance/record.json) identifies public sources, digests and revision data.

## Fresh computations

* [Lean](lean/README.md) gives instructions for a new build with Elan, Lake and Git, including all 13 mutation tests. Run python3 -B lean/replay.py --build with access to the pinned dependencies. The directory includes the public build record and a normalized record of an earlier edition. All 161 theorem reports agree. The README discusses the differing structure report.
* [Stationary intersections](interval/README.md) describes the 896-bit C++ integration, its error bounds in the paper and the required FLINT development libraries. Run python3 -B interval/run.py to compute all 45 inputs and their phase consequences. The --both option repeats the work with instrumentation. In the interval directory, bash controls.sh repeats the rejection tests.
* [Signed counts](count/README.md) describes the variational inequalities, phase lifts and integer levels. In the count directory, bash run.sh regenerates the 193-cell partition with two builds. The counts at fixed radius 3/5 include every angular index. Additional contacts could cancel in the net change. The two fixed-spin records beyond the counted range test only their specified labels.
* Run python3 -B make_figures.py --check with the matching pdfLaTeX environment to regenerate the two vector figures and compare their bytes and label records. Without --check the command replaces the local figure files. Different TeX installations can give different PDF bytes.

## Typesetting

The separate source archive contains the manuscript, its bibliography and both figures. From its unpacked directory run the following command three times, with no BibTeX step.

~~~sh
pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode manuscript.tex
~~~

The reference environment uses pdfTeX 1.40.24 (TeX Live 2022), REVTeX 4.2, Palatino and Pazo Math (TeX Live package revisions 77161 and 77682), Latin Modern, microtype and the standard LaTeX mathematics and graphics packages. The reproducibility settings are TZ=UTC, SOURCE_DATE_EPOCH=1798502400 and FORCE_SOURCE_DATE=1. The source suppresses PDF dates, trailer identifiers and source file metadata. Exact binary identity assumes the same engines, maps, fonts and packages.
