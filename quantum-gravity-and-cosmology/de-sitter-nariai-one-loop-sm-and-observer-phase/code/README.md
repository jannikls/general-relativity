# Nariai and de Sitter instantons

Numerical enclosures and formal algebra for *All-Mode Observer Contour Phases, Localized Spectator Dipole Cancellation, and 42-Digit One-Loop Standard Model Determinants on Four-Dimensional Nariai and de Sitter Instantons* by Jannik Schilling.

The phase is conditional on the common normalized constraint prescription for a primitive probe. The localized coefficient uses the finite mass convention of the paper. The one-loop magnitudes use connected isometries, trivial gauge backgrounds and massless Gaussian fields. The projective comparison is bosonic. The physical integration cycle and real-time evolution remain open.

## Check the enclosed data

Use a fresh extraction for each workflow. Check the SHA-256 file before running programs. The following commands run from the distribution root with Python 3.12. They need no numerical packages.

```sh
shasum -a 256 -c SHA256SUMS
(cd certificates && python3 ../src/compare.py)
(cd reference && python3 -O ../src/compare.py)
python3 scripts/check.py
python3 -O scripts/check.py
```

The two sets of six heat calculations contain 79 labeled intervals each at 256 or 512 bits. The two Linux x86-64 runs have identifiers alpha and beta. The macOS arm64 run is gamma. Machine names are omitted and both sets use the same descriptive names for the ring and its exponent coefficient. The reference set predates the new calculations. The numerical inputs of the algorithms are independent of these saved intervals.

- `certificates/rounding.txt` lists the 42-place results. The comparator requires the exact label set and parameter rows. It rejects duplicate or disjoint entries, invalid radii, inconsistent rounding and missing completion markers.
- `certificates/cpp-*.txt` give two sets of four C++ evaluations. The check program verifies common intersections, strict 42-place rounding of the full range of endpoints, the tighter 55-place rounding of the intersection, rational powers and the three Volkov–Wipf comparisons. The 55-place statement is only about the intersection.
- The labels S, N and C refer to the round sphere, the product and the complex projective plane. The fields g, v, f and h are gravity, vector, Weyl magnitude and real conformal scalar. The f spectral entries use the four-component Dirac square. The suffixes z0, zp and log denote the value at zero, derivative and finite log. Models G, GV, GV1, GV3 and SM follow Table VII in order. The suffix observer is the curvature-scale ratio times the orbit coefficient, excluding the inverse mass variable.
- The ring is the regular traceless part on the first factor. The label inclDipole includes the exceptional trace, and backRing and backInclDipole are the corresponding half-differences from the round finite part. The alternative line coefficient is a negative control.

## Regenerate the interval calculations

For the heat calculation use python-flint 0.9.0 with FLINT 3.6.0. The Python program sets one FLINT thread. A two-precision evaluation on each of three systems supplies the six logs. Set the name to alpha, beta or gamma as appropriate. Collect the six generated files in one clean directory and run compare.py there.

```sh
name=alpha
for bits in 256 512
do
  python3 src/balls.py "$bits" > "$name-$bits.log"
  python3 -O src/volkov.py "$bits"
done
```

The independent serial implementation uses C++17 and the FLINT, GMP and MPFR development libraries. The archived runs used GCC 13.3 with FLINT 3.0.1 and Apple Clang 21 with FLINT 3.6.0. On Linux the sanitizer build also used -no-pie. The system libraries were used as installed. Example commands with development headers on the compiler search path follow.

```sh
set -eu
c++ -std=c++17 -O3 -DNDEBUG scripts/independent.cpp -o fast -lflint -lmpfr -lgmp
c++ -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all scripts/independent.cpp -o instrumented -lflint -lmpfr -lgmp
for mode in Release sanitized
do
  exe=fast
  if [ "$mode" = sanitized ]; then exe=instrumented; fi
  for bits in 256 512
  do
    echo "RUN $mode $bits"
    "./$exe" "$bits"
  done
done > independent.txt
```

To test regenerated results, replace the two cpp text files with the corresponding runs and the six new heat logs in a disposable copy of certificates. Run both comparison programs again. The paper derives the heat, lattice and gamma tail estimates. Both implementations trust the underlying ball arithmetic and special functions.

## Formal results

Use Lean 4.37.1 and a compiled Mathlib at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Start in an environment where LEAN_PATH includes Mathlib and all of its compiled dependencies. Bash, Python 3 and standard shell utilities are needed. The scripts create test declarations, compiler output and diagnostics in the working directory. Work in a disposable copy.

```sh
cd src
export LEAN_PATH="$PWD:$LEAN_PATH"
bash check-lean.sh
python3 ../scripts/mutate.py
```

The log in certificates/lean.txt includes intentional compiler errors. All 128 baseline theorems passed with dependencies limited to propext, Classical.choice and Quot.sound. All 44 individual and 67 additional controls passed. All corresponding changed statements were rejected. The second program checks disjoint theorem names and assigns errors to declarations using compiler JSON locations. The algebra, recurrence sums and conditional derivatives are formal. Spectral inputs, analytic estimates and the physical choice of contour are described in the paper.

## Symbolic and source checks

Use SymPy 1.14.0 with mpmath 1.3.0 for `python3 -O src/residuals.py`. The expected output is reference/residuals.log. The nonzero radial-pressure difference is tested as a specific expression. It has no role in the numerical invariant.

The optional index and failure tests require separately obtained sources of arXiv:2605.03015v3 and arXiv:2504.00920v2. No external papers or source trees are distributed. The reference/sources.sha256 file lists digests for the versioned arXiv source downloads and their selected files. The suffix .tar labels the downloaded bytes before decompression. Put the verified top-level TeX files of those two versions under 2605.03015 and 2504.00920 respectively, omitting the version suffix from the working directory names. The indexer reads the files as text. It never runs TeX on them.

```sh
python3 src/index.py | shasum -a 256
python3 scripts/adversarial.py
```

The index digest covers 377 parsed display blocks after comment handling. The projection digest covers lines 699 through 708 inclusive in the main source of arXiv:2605.03015v3, including line endings. The same slice in version 1 has the same digest. The failure tests check the source digests, the symbolic results, both numerical precisions and 15 faults per interpreter mode. They require the same Linux Python and FLINT setup as the alpha logs and create a new adversarial directory. The fault certificate records the observed exits. Exit one is expected only for deliberately damaged inputs.

## Printed numbers

The paper was built with pdfTeX from TeX Live 2022, REVTeX 4.2, Palatino and mathpazo. The source distribution supplies a bibliography style and a compiled bibliography. Run pdflatex on manuscript.tex, bibtex on manuscript, then pdflatex three times in a fresh source directory. Use Poppler pdftotext 26.12.0 with the -raw flag for the recorded reading order. Other versions may tokenize mathematical glyphs differently.

From the code root use `python3 scripts/printed.py path/to/raw.txt` after extracting the PDF text. The program checks the signed 42-place sequence, the rational and error tables, the reference numbers and token provenance. For the independent multiplicity check run the following in the compiled article directory with CODE set to the absolute path of this distribution.

```sh
pdftotext -raw manuscript.pdf raw.txt
for fig in phase dipole lattice
do
  pdftotext -raw "figures/$fig.pdf" "$fig.txt"
done
python3 "$CODE/scripts/inventory.py"
```

The inventory compares the body to the literal source numbers plus resolved references, structural counters and extracted figure numbers. The reference sequence is checked separately by printed.py. Token coverage establishes transcription consistency. It cannot prove the interpretation of a formula.

