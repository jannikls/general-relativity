# Static tidal response in five-dimensional minimal supergravity

Jannik Schilling

This companion contains analytic notes, executable witnesses, proof sources, negative controls and numerical certificates for the four theorems of the accompanying monograph. The six-dimensional Weyl calculation is a comparison problem. The supersymmetric pair coefficient refers to motion of the poles about the midpoint with the explicit source variation removed.

## Reading the evidence

- [Magnetic and complementary modes](SUGRA_MAGNETIC_ZERO_LOVE.md) and [coupling controls](BREAKER.md) give the conventions for the star and the Legendre maps.
- [Scalar, displacement and rod results](TWO_CENTER_AND_DOUBLE_BUBBLE.md) give the interval table read by the verifier. [Proof guide](PROOF.md) gives the finite parts, trial basis and continuum inequality.
- [Scope](SCOPE.md), [interpretation](DISCOVERY.md) and [related work](PRIORITY.md) distinguish the boundary problems. The paper's [references](references.bib) contain the primary records.
- [Live proof results](logs/live.log) identify all accepted statements and 86 rejected changes. The accepted sources are in lean/. Expected failures are generated in disposable directories only.
- [Independent calculations](logs/independent.log) use alternative equations for the star, orbit space, two-center expansion and rods. The numerical [intersection report](logs/intersection.log) compares all 22 enclosures per odd mode by exact decimal arithmetic.
- [Negative controls](logs/negative.log) exercise disabled assertions, corrupted log data and an altered polynomial witness. An expected failure is counted only if the corresponding check rejects it.
- The four TeX files under figures/ generate the three illustrations with pdfLaTeX, TikZ and Palatino. Run pdfLaTeX twice on each of running.tex, origins.tex and rods.tex from that directory.

## Check a fresh copy

The numerical environment used Python with SymPy 1.14.0 and python-flint 0.9.0. Use ordinary Python with assertions enabled. Check the manifest before generating files. The root manifest lists all other shipped files. Run the following in a fresh unpacked copy on a numerical worker.

~~~sh
sha256sum -c SHA256SUMS
python src/verify.py
python checks/overlap.py .
python checks/star.py
python checks/geometry.py
~~~

For the corruption tests use a separate disposable copy. The script edits test files and restores them on exit. Run ALLOW_TEST_COPY=yes python checks/attacks.py there. An interrupted copy should be discarded. All original numerical entry points reject optimized Python. The verifier compares declared names, axiom reports, exit codes, failed proofs, mode identities, moduli, finite parts, normalizations, endpoints, widths and signs. An internal digest detects a changed member, but authentication requires an independently obtained digest of the archive.

## Symbolic and numerical replay

Start in a new copy. The generators write under src/. The proof comparison below uses the original five archived negative inputs. Additional even-mode candidates from the search are exploratory.

~~~sh
set -eu
cd src
export OPENBLAS_NUM_THREADS=1
for program in tensor electric families rank breaker lean_break mutate bw metric_tail even weyl_verify fp_check
do
  python "$program.py"
done
for f in lean/*.lean
do
  cmp "$f" "../$f"
done
for f in Bad*.lean
do
  cmp "$f" "../logs/rejected/$f.txt"
done
sh arb.sh
~~~

Each precision starts a new process with a single arithmetic thread. The three stored replays are logs/arm.log, logs/x86a.log and logs/x86b.log. Machine identifiers have been removed from the headers. The smaller trial in fp_check.py uses 100 functions. The table uses 196. The degree-three dipole admixture is treated in the continuum argument in the paper.

## Native integration

Use a C++17 compiler and FLINT with Arb, MPFR and GMP. The native implementation integrates in the angular coordinate first and directly encloses the energy of the continuum error. It uses a single standard-library worker and one FLINT thread.

~~~sh
c++ -std=c++17 -pthread -O3 -DNDEBUG checks/rods.cpp -lflint -lmpfr -lgmp -o rods
./rods 256
./rods 512
~~~

The files ending in .native use common 80-bit trial coefficients. To reproduce the .fulltrial series apply patch -p1 < checks/rods-fulltrial.diff in a disposable copy and compile again. Both choices recompute the residual on the selected dyadic trial. For the instrumented client use -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all in place of -O3 -DNDEBUG. Add -no-pie on the Linux configuration used here. Both series include the optimized and instrumented clients on Arm and x86. The independent algorithms share FLINT arithmetic.

## Lean replay

Use Lean 4.37.1 and a compatible prebuilt Mathlib. Set LEAN to the matching executable and LEAN_PATH to the library directories of Mathlib and its dependencies, or run the command in an equivalent configured Lean environment. Use a disposable copy with a clean lean/ subdirectory containing only the ten shipped sources.

~~~sh
bash checks/lean.sh
~~~

The first group must succeed. The Bad group must fail at the stated proofs. A separate set of ordinary filenames with changed statements must cause a failing wrapper exit. The final reader verifies the locations and counts. The 99 axiom reports use only propext, Classical.choice and Quot.sound. These proofs cover algebraic identities and conditional lemmas. The analytic steps are given in the manuscript. No toolchain or library tree is bundled.

## PDF numbers

The file checks/pdf_values.py compares the published raw text extraction with the scientific records, the bibliography and the paper's numbering. From the package root run pdftotext -raw manuscript.pdf - | python checks/pdf_values.py using the accompanying PDF. Use Poppler 26.12.0 with the same extraction convention to reproduce the token order. The ledger records each token, its page and the evidence category. It includes page numbers and cross-references. The signed tables and principal rational results receive separate checks. Numerical token coverage is a transcription check and does not formalize the surrounding equations.
