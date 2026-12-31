# All-Orders Four-Dimensional Graviton Contact Visibility, Exact Multi-Leg Helicity Ledgers, and Conditional Two-Mode Scattering Rigidity

Jannik Schilling · 31 December 2026

This supplement contains source files, exact witnesses, ball enclosures, algebraic proofs, sensitivity tests and the vector figure sources. The manuscript proves the arbitrary-multiplicity contact statement on paper. Its scattering implication uses uniform H1, formal H2, the assumed cubic H3 and C1–C3 at every possible first contact. The unconditional metric classification is open.

## Starting points

Run commands from the unpacked distribution root. Use a disposable working copy for regeneration. No binaries or dependency trees are distributed. On a suitable research machine with Bash and Python 3.11 or later, the first two commands use only the saved records and the Python standard library. The second also recomputes the decorated cycle counts and the five-point examples.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -B -OO code/verify.py
~~~

The expected report is in `logs/verification.txt`. The basic reconciler checks the directed families, six ordered-moment limits and the original proof inventory. The extended checker also reads both balanced families, verifies all six quantities across fourteen ball evaluations and reconciles the additional twelve mutations. The manifest covers every file except itself. Comparing a digest checks the record. Regenerating a matrix checks its construction.

## Reading the evidence

| Manuscript | Files and conventions |
| --- | --- |
| Secs. III–V and Table I | `code/attacks.py` and `logs/rays.txt` give the conserved point, two slopes, null-transfer control and exact differences. Shift degrees are twice the balanced degrees here. |
| Sec. VI and Tables II–IV | `dimensions.txt` gives m, h, D, n. The level D equals twice the extra derivative pair count. The positive weight uses angle spinors. `cycles.txt` records five signed exterior contributions before the equals sign. `burnside.txt` provides a separate class sum. |
| Sec. VII and Table V | A and B label two sample sets. Each has a modular graph search, a directed integer calculation and a balanced integer calculation. The three primes are 1000003, 1000033 and 1000037 in that order. |
| Sec. XIV and Table VI | `A.arb`, `B.arb`, `C.arb` each contain two ordered-moment runs. The two `.overlap` records each contain four more sets, from the unordered and center-derivative methods. Intersections use exact decimal rational endpoints. |
| Sec. XVI and Table VII | `axioms.log` records dependencies. `mutations.log` and `extra.log` contain the intended negative diagnostics. The two `.controls` files list 45 optimization tests apiece. |

All evidence filenames in the table are relative to `logs/` unless a different path is given.

## Integer and ball reconstruction

Use a 64-bit platform with C and C++17 compilers, FLINT 3 with Arb, MPFR, GMP and its C++ interface. Set CPPFLAGS and LDFLAGS if headers or libraries are outside the search path. The Python interpreter selected by PYTHON must provide python-flint for the two full runs. The recorded center-derivative evaluations used python-flint 0.9.0. The ordered-moment records used FLINT 3.0.1 for A and C and 3.6.0 for B. C is a separate low-memory ball run on Linux. All numerical programs run serially.

~~~sh
bash code/controls.sh
bash code/replay.sh A
bash code/replay.sh B
bash code/replay.sh C
~~~

Each reconstruction writes to a new run directory. The controls driver creates and removes a private test copy. Python checks are explicit under all three optimization settings. Each native source using assertions rejects a build defining NDEBUG. The C program for the neutral model sums 27 ordered triples. The C++ program uses ten unordered triples. The Python program differentiates the Gaussian overlap and checks the eight Pauli products. Compare `sample.arb`, `sample.symmetric` and `sample.centers` with the corresponding enclosures, allowing for library-dependent ball widths. The neutral observable is the whole-line Frobenius norm divided by the cube of the positive expansion parameter. The majorant bounds the error at the stated finite parameter.

The replay driver records all seeds. The A and B runs use directed search seeds 101 and 719, integer seeds 12021 and 72019, balanced seeds 292999 and 910057, and boundary seeds 113 and 231. The pivot files start each block with the multiplicity, positive count, extra derivative count, dimension, prime and search seed. Each pivot carries a row index, a field pivot and the graph word. An angle edge with increasing endpoints i and j has code 8i+j, with 64 added for a square edge. The rank record terminates the block. The independent program uses only the candidate columns, fills their signed orbits by adjacent swaps and evaluates new kinematics.

In a directed determinant row the fields are family, m, h, D, size, det_mod, three residues, det_Z and the signed integer. A balanced row omits the two text separators. The base dimensions and the three nonempty product representatives give 62 matrices per family per run. In product rows D belongs to the undressed contact. The seven products including conjugates have weight 72 and hard degree 18 and are separate from the 1566 base dimensions. The two balanced files record exact determinants reconstructed with proof enabled and checked against modular determinants of reduced entries. Both methods agree on ranks. Distinct test matrices generally give different integers.

## Algebra in Lean

Use Lean 4.37.1 and a built Mathlib project. The checked Mathlib revision was `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Set MATHLIB_PROJECT to the project containing the built dependencies, or supply LEAN_PATH directly. LEAN_BIN selects the executable, defaulting to lean on PATH. With the matching toolchain and libraries, run

~~~sh
bash lean/replay.sh
~~~

The driver builds the original full proof, inventories 143 theorem declarations and checks both mutation sets. Each mutation changes one literal in the designated theorem. The harness requires an exit status of one and a diagnostic in that theorem and excludes parsing, unknown identifier and timeout failures. Byte comparisons of diagnostics assume the recorded compiler version, platform and libraries. Rejections establish sensitivity of these proofs. A modified statement may still admit a different proof.

The algebraic file takes chart and prime hypotheses, filtered module inputs, free-data assumptions and one-step lowering estimates where indicated. It does not construct the affine variety or the operator calculus, prove the exact-shell comparison, formalize the analytic scattering integral or classify metric actions. Those distinctions are explained in Sec. XVI.

## Publication checks

Compile the three independent TikZ sources in `figures/` twice each with pdfLaTeX for page-relative positioning. The article archive already contains the resulting vector PDFs. For the article use pdfLaTeX, BibTeX on manuscript, then repeat pdfLaTeX until stable. The release used TeX Live 2022 with the Palatino and Pazo fonts. Two isolated builds gave the same PDF, including one that regenerated the bibliography without the supplied bbl file.

The following check uses the companion PDF and the bibliography from the source archive. Place them in the working directory for these commands. The saved token stream uses Poppler 26.12.0 in raw text order. Other extractors can reorder labels or join subscripts differently.

~~~sh
pdftotext -raw manuscript.pdf extracted.txt
python3 -B -OO code/pdf_values.py extracted.txt references.bib values.tsv
cmp values.tsv logs/pdf_tokens.tsv
~~~

The checker visits every occurrence, including labels, powers and citations. A dotted decimal or version is one token, as is the grouped total 1,566. Signs are checked separately in the signed tables and designated controls. It reconstructs the sector rows, residues, cells, point and plot data from evidence, verifies decimal bins against all fourteen balls and checks the cited publication fields in order. Equation numbering, indices, notation, source locators, prose and small formula constants use reviewed reference sequences with additional arithmetic checks. For example, 1020 in the raw text of Table VI joins base ten and exponent twenty. This is a transcription and data-consistency check. It cannot establish the truth of a proof from the presence of its numbers.

The release PDF has SHA-256 `f9b8fd748efa443512815305f792d6313ca5e21c31c9b31b9ad607b5878dc8ed`.
