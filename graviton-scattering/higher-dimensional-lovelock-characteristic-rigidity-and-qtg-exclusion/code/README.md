# Lovelock characteristic rigidity

Jannik Schilling · 1 January 2027

This archive accompanies the preprint on five-, six- and seven-dimensional characteristic tests. It includes the numerical and algebraic certificates, source code and compact mathematical notes. The complete proof and the bibliography are in the preprint.

## Reproduce the checks

Begin in the unpacked directory. Use a fresh output directory for each run. The two replay modes are independent. The first requires Python 3, a C++17 compiler supporting signed overflow traps, FLINT 3 development headers, GMP and Bash. The second requires Lean 4.37.1 and a project with an already built matching Mathlib package and dependencies. Set the environment variable M to the absolute path of that project. The scripts use one computational thread for the numerical calculations and two Lean workers.

```sh
shasum -a 256 -c SHA256SUMS
bash replay.sh numerical ../numerical-results
bash replay.sh lean ../proof-results
```

The numerical runs used Python 3.15.1 with Clang 21 and FLINT 3.6.0, and Python 3.12.3 with GCC 13.3 and FLINT 3.0.1. Use CPATH and LIBRARY_PATH if the headers or libraries are outside the default compiler search. The proof run used Lean commit 6be762c4573d467cf3159beda61a8e74cc269a36 and Mathlib commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. The latter is the first line of the proof run record. The environment script reads the built package directories without invoking Lake.

## Matrix records

The file `evidence/pencils.json` contains 45 named records. Each has integer arrays A and B, a derivative step and ascending coefficients of the normalized determinant as reduced rational strings. In a name the initial digit is spacetime dimension. The suffixes rest and tilt refer to the covectors in Eq. (IV.12). The single and double gradients have step one. The fourth-order tests have step two, as do the second-order controls with zero B. The reduced count is twice the matrix size minus twice spacetime dimension plus the step times the ratio degree.

| Inputs | Test and output |
| --- | --- |
| `code/exact.py`, `check.py` | Sparse integer contractions, profile identities, exact interpolation and canonical JSON |
| `render.py`, `export.py` | Shared validation of inventory, unique keys, steps, integer arrays, dimensions and every recomputed coefficient |
| `cases.hpp`, `density.cpp` | Strict record schema and dense four-corner comparison of 14 matrix pairs |
| `flint_check.cpp`, `whole.cpp` | Rational characteristic polynomials and direct polynomial determinants across 675 positions |
| `rebuild.py`, `transfer.py` | Independent pair-tensor construction, power traces, byte comparison and 347 Horner coefficients |
| `profiles.py` | Diagonal wave basis proof, cofactor and off-diagonal product |
| `span.py`, `space.py` | Curvature spans in two coordinate systems, coefficient ranks and full gradient bases |
| `planes.py`, `flags.py`, `geometric.py` | Jacobi ranks, signed minors, orbit enumeration, meeting and tangent tests |

The two runs are in `evidence/alpha` and `evidence/beta`. The dense test compares A and B for its selected cases. Validate the serialized records and run the polynomial comparison to check the ratios. A consistent replacement of an entire mathematical problem would require a separate check against the published witness definitions. The independent tensor reconstruction supplies that check here.

The negative tests change expected results or inputs in a disposable copy. The primary Python checks reject all 21 cases across ordinary, -O and -OO runs. The auxiliary programs also reject optimized Python. All three C++ sources refuse NDEBUG. Invalid names, sizes, steps, duplicate records and broken streams are tested separately. The dense implementation is built with -ftrapv.

## Proof coverage

Read `PROOF.md` together with `Algebra.md` and `Characteristics.md`. The formal theorem assumes the regular Einstein branch and Hypothesis F. It gives necessity at all orders in six dimensions and through degree seven in five. The higher-dimensional wave calculation supplies no seven-dimensional classification. The five-dimensional square requires an invertible scalar multiplier on the Ricci-flat branch.

The four source modules in `lean` contain 93 general and 55 concrete theorems. The files in `evidence/lean` include one axiom report per theorem, the printed inventory, mutation lists and diagnostics. The parser requires 148 distinct names and anchored allowed dependencies. The positive build has no admissions or custom axioms. The 45 changed counts and 12 further proof challenges all failed. Four malformed report tests check the parser independently. These proofs cover algebra, degree and inverse witnesses. The field equations, specialization argument, formal lifting and invariant-theoretic steps are hand arguments.

## Printed numerals

With Poppler 26.12.0 and the released PDF and expanded source directory, run

```sh
bash publication/check.sh ../manuscript.pdf ../submission
```

The verifier compares all decimal strings in content order. It reads the published numerical records, recomputes the determinant ratios, checks the table entries and references, and identifies the page and ordinal of any disagreement. The equation and notation ledger is a reviewed transcription of formula constants, labels, indices and inputs. It records text extraction conventions separately from mathematical content. See `publication/README.md`. The checks do not convert the analytical arguments into machine proofs.
