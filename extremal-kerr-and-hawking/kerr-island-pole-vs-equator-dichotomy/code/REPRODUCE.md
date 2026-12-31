# Reproduction guide

## Check the sealed archive

Extract to an empty directory. From its root use Python 3.11 or later with assertions enabled. These commands check the intact archive without modifying it.

    shasum -a 256 -c SHA256SUMS
    python3 -B src/verify.py

The second command checks the row structure, signs and replicated numerical streams, the full central comparison transcripts, the optional endpoint coverage, proof dependencies, mutation counts, document links and manifest. It has no network dependency. If the three earlier notes are available, a sibling directory named notes with the aliases listed in evidence/inputs.sha256 enables the optional digest comparison. The notes are unnecessary for the included solvers.

Read [the evidence map](PROVENANCE.md) and [the scope statement](SCOPE.md) before interpreting the intervals. Every calculation below should use a fresh working copy because it creates outputs. Keep the sealed extraction intact for comparison. Discard each calculation directory after use.

## Numerical environment

The C++ programs use a C++17 compiler, POSIX threads, GMP, MPFR and FLINT with Arb and ACB. The recorded platforms used FLINT 3.0.1 and 3.6.0. Set the compiler include and library search paths for a nonstandard installation. The four shell launchers use three standard C++ worker threads plus a coordinator. Run sequentially. There is no OpenMP requirement. Python dependencies for the independent computations are pinned in requirements.txt. Use a separate environment with the packages installed and the following settings.

    export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1

In a fresh copy run the following from the root.

    sh src/hosts.sh
    sh src/bands.sh
    sh src/endpoints.sh

The first command rebuilds the point, angular and transfer programs and checks 256- and 512-bit outputs. The second runs the central deck at those precisions. The third is the larger optional endpoint workload at both precisions and 384 bits, followed by the separate 384-bit Weyl row. Outputs go to results. Comparisons use exact printed bytes for common streams and interval overlap for angular responses. On a new platform, a byte difference should be investigated at the level of the intervals and their signs. The program src/make_band.py regenerates src/band.cpp from the point program and the band-specific source tail. The deposited C++ file is already complete.

For a new floating input scan run the next command in a different copy. It replaces the job list, multipole moments, fixed source tables, diagnostic spline and rates.

    sh src/scan.sh

The two integer cutoff and node count pairs for the main and fine scans are 14 with 12 and 18 with 16. The rate scan uses 12 with 10. Last digits of new floating coefficients may vary. To isolate changes in the fits, run the angular solver on a new sources.txt in that copy. The paper's interval claims use the deposited decimal inputs. File formats and the independent distinction between moment interpolation and spline regression are in [the numerical description](NUMERICS.md).

## Independent comparisons

From a clean copy on Linux with the Python environment active, use the following sequence.

    python3 -B src/geometry.py > geometry.txt
    cmp geometry.txt evidence/geometry.txt
    python3 -B src/polynomial.py > polynomial.txt
    cmp polynomial.txt evidence/polynomial.txt
    python3 -B src/leaver.py
    cp checks/weyl.txt weyl.txt
    python3 -B checks/bounds.py
    python3 -B checks/profiles.py
    c++ -O3 -std=c++17 -fPIC -shared checks/radial.cpp -o radial.so
    python3 -B checks/scatter.py
    python3 -B checks/thermo.py
    python3 -B checks/weyl.py
    python3 -B checks/bounds.py
    bash checks/tower.sh

The power-basis calculation recomputes 192 sets of 17 moments from multipole rows before testing the fitted source problems. The first call uses the archived Weyl decimals. The later one uses a new positive-spin calculation. The tower comparison overwrites the working Weyl inputs with alternative negative-spin results. The compact-coordinate and second scattering calculations are empirical tests. A full numerical recreation of earlier work on the inner horizon is outside the exterior result.

For the wrong-basis test create an empty scratch subdirectory and run python3 -B src/wrong_basis.py. To run the deliberate solver and archive perturbations, create an empty parent directory containing an intact disposable copy named bundle. From this parent run the following on Linux with the same dependencies.

    bash bundle/checks/regression.sh
    cp bundle/*.md .
    c++ -O3 -std=c++17 -fPIC -shared checks/radial.cpp -o radial.so
    python3 -B checks/stress.py

The first script compiles control and reversed-sign executables and tests disabled assertions, a sealed change and five coordinated corruptions. It temporarily removes the test copy's manifest to exercise checks independent of the hashes. Deliberate process failures inside the driver are expected. The final control must succeed. The last program checks the direct and fitted display precision, altered scattering laws and two symbolic radial coefficients. The historical literature snapshots are included only as provenance. The optional online collector in src/literature.py uses requests and changes the snapshots.

## Lean

Use Lean 4.37.1 with the Mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf and its dependencies on LEAN_PATH. In a separate fresh copy, run the following with the compiler and package environment already selected.

    bash checks/lean.sh

The driver regenerates the declaration list and mutation map, checks exact agreement, compiles all three modules, and prints their axiom dependencies. It compiles the positive controls and checks for compiler errors inside all 32 distinct variant spans. The variants challenge 31 distinct declarations. Only standard axioms are admitted. No compiled package cache is distributed.

## Article, figures and numerical text

The companion source tarball contains manuscript.tex, the prebuilt bibliography, references.bib, preprint.bst and the three vector PDFs. Use a fresh extraction with pdfLaTeX, BibTeX, REVTeX 4.2, Palatino and the standard mathematical packages. The recorded build used TeX Live 2022 and the palatino and mathpazo font collections.

    pdflatex -halt-on-error manuscript.tex
    bibtex manuscript
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex
    pdflatex -halt-on-error manuscript.tex

Two isolated builds in the same TeX environment reproduced the distributed PDF byte for byte. Other font files or TeX releases can change the bytes. Each figure is also a self-contained TikZ source in figures. Run pdfLaTeX on its .tex file to rebuild. The plotting program prints LADDER positions in plotting points, TRACE positions as integer horizontal indices and ten to the fifth times the two displacements, and SHAPE values as colatitude in degrees and ten to the fourth times the two displacements. The corresponding records are in figures/coordinates.txt.

For the following checks, use the code archive as working directory and set ARTICLE to the path of the separate article directory containing the PDF and extracted sources. Put all text output outside the sealed distribution.

    pdftotext -layout "$ARTICLE/manuscript.pdf" "$ARTICLE/layout.txt"
    python3 -B checks/tables.py "$ARTICLE/layout.txt"
    python3 -B checks/paper_tokens.py "$ARTICLE/manuscript.pdf" "$ARTICLE" > "$ARTICLE/numbers.tsv"
    cmp "$ARTICLE/numbers.tsv" records/numbers.tsv

These tests use the published pagination and Poppler text layout. The table test checks numerical evidence. The occurrence test checks extraction and source correspondence, including typeset digit combinations. Differences in extraction software may require inspection of page and column positions.
