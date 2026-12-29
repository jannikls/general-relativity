# Gravitational mode stability of Kerr–AdS up to the Hawking–Reall bound

Jannik Schilling

This supplement contains all project-specific inputs, including the eight symbolic modules and the required C++ header. Extract it to an empty directory. The offline check requires only Python 3.12 and its standard library.

    python3 -I -B verify.py
    shasum -a 256 -c SHA256SUMS

The check rejects additional files and tests every Python source with both optimization flags. Use unoptimized Python with bytecode disabled. The offline run verifies the inventory, rebuilds the majorant bounds with rational arithmetic, parses every interval and crossing, checks tile overlaps and seed containment, and reconstructs the remote shard digests. It makes no network requests and invokes no compiler. The analytic proofs, including the degree and limiting arguments, must be read in the paper.

## Full replay

The launcher is deliberately restricted to the named personal Modal profile for this calculation. With the Modal client installed and authenticated in that profile, unset any token environment overrides, then run

    MODAL_PROFILE=personal python3 -B replay.py

The launcher checks the workspace before deploying. It requests 32 single-use Linux workers with eight CPUs each. Each receives only the inputs listed by payload() in verify.py. No reference output or compiled executable is sent. The launcher compares each new result with the packaged bytes. It writes its output to standard output. Save any new logs outside this directory.

For reproduction on an independently provisioned remote Linux machine the underlying calculations have no Modal dependency. The recorded environment was Ubuntu 24.04 x86-64, Python 3.12, SymPy 1.14.0, Clang 18.1.3, FLINT 3.0.1 with GMP and MPFR, and NumPy and SciPy for the floating point example. From the extracted directory on the remote machine, the following commands use an external temporary output directory.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    out=$(mktemp -d)
    python3 -B derive.py > "$out/symbolic"
    cmp "$out/symbolic" symbolic.log
    python3 -B stationary.py
    clang++ -std=c++20 -pthread -O2 -Iinclude certify.cpp -o "$out/check" -lflint -lmpfr -lgmp
    "$out/check" -1 > "$out/light"
    cmp "$out/light" light.txt
    for i in $(seq 0 255); do "$out/check" "$i" || exit 1; done > "$out/full"
    cmp "$out/full" certificate.txt

The second build substitutes the flags in worker.py for -O2 and requires identical stdout and empty stderr. These sanitizer checks instrument the C++ program. The system libraries are distribution builds. The algebra program checks the generated coefficient stream against coefficients.txt. The floating point program compares two formulations of the synchronous shooting example. Its output is illustrative.

## Reading the certificate

Each indexed row belongs to the job given by its index modulo 256. Job zero also writes U. Decimal intervals use two integer endpoints multiplied by the power of ten following the closing bracket.

| Record | Meaning |
| --- | --- |
| U | 328 monomials, 60 comparisons, scale floor and growth height |
| G | Tile 64h+k for increasing radius and normalized spin on the 64 by 64 grid, including the current checks on 32 radial subintervals and the continuous action enclosure |
| A | Point index, quadrature panel count and action enclosure. Indices 0 and 1 are the small holes. The grid uses 2+33h+k in the order of the paper. |
| W | Edge index, accepted leaf count, signed Dirichlet and Robin crossings. The walk starts at -12 and goes counterclockwise. |
| Q | Seed index, branch sign, m, spin and bounds for Re f, minus Im f, Re lambda and Im lambda. The radius is 1/5. |

The file ratios.txt reports independent upper bounds at the cutoff and powers in the square root of the scale. Rows 1–14 treat the scalar change and boundary charts, 15–22 the shifted energy, 23–47 the signed phase, 48 the Frobenius series, 49–54 the geometry and current, 55–57 the separation faces and 58–60 the common contours. The tiled checks supply the stronger geometry constants. The large-label conclusion uses the analytic reduction of all spherical labels, while the 36 finite solutions carry no certified radial overtone index.
