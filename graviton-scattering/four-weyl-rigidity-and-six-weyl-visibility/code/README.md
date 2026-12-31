# Four-Weyl rigidity and six-Weyl visibility

Jannik Schilling · 31 December 2026

This collection accompanies “Four-Weyl All-Derivative Rigidity, Exact Contact-Space Rank Classifications Through Weight 14, and Six-Weyl Plane-Wave Visibility in Four-Dimensional Higher-Curvature Gravity”.

## What the tests establish

The contact calculation is over characteristic zero. It gives 72 real directions through weight 14. The stationary conditions have codimensions 40 in the base model, 48 with the normalized additive condition and 72 with the normalized graded Taylor condition. The base model requires flat Einstein propagation, the cubic input, a stable tilted phase presentation, positive energy, regular specialization and local branch matching. Neither stronger frame condition follows here from mode counting. The symbol arguments require rational parity, algebraic angular dependence, covariance, the real Hermitian normalization and transport gauge. The Taylor calculation counts free curvature insertions at positive even scale orders.

The weight-72 example has six Weyl tensors and 60 further derivatives. Crossing a fixed stationary triple with a plane wave gives rank 7 at hard degree 18. The balanced pp collision has rank 5 there and rank 7 at degrees 18 and 16 together. These visibility results leave the dynamical question open.

The general four-point Regge estimate is due to Dutta Chowdhury et al. (arXiv:1910.14392, section 2.10, equation 2.66 and sections 6.5–6.6). Ruhdorfer, Serra and Weiler (arXiv:1908.08050, equations 47–52) give the low-weight basis and the pure Weyl series. McGady and Rodina (arXiv:1408.5125) and Henning and Melia (arXiv:1902.06754) provide the exchange and leg-space context. See the accompanying article for the precise comparisons and proofs.

## Reproduction

Unpack on a suitable compute machine. Run each suite from this directory. The programs use Bash, shasum, standard Unix tools and a private temporary directory per invocation. The manifest covers every distributed file except itself. The replay verifies it before copying any inputs. A manifest records consistency and carries no digital signature.

    shasum -a 256 -c SHA256SUMS
    bash replay.sh exact
    bash replay.sh independent
    bash replay.sh balls
    bash replay.sh determinants
    bash replay.sh faults
    bash replay.sh lean

- **exact** uses Python 3.12.3, python-flint 0.9.0 and SymPy 1.14.0 on Linux. Set PY to the absolute path of the Python executable if needed. Run with assertions enabled. Regeneration uses up to five processes. The script compares the named JSON files, signed stream, primary logs and both quaternion series byte for byte. It checks every generated file against the distributed set as well.
- **independent** uses the same Python environment with separate implementations. The recurrence for symmetric powers, direct graph sums, centered integer digits, sheared polynomial chart, independent beam and quaternion tests are in the independent directory. The scripts use the published graph representatives and test coordinates.
- **balls** builds the C reader with a C compiler and FLINT, GMP and MPFR development files. The Linux build uses a virtual memory cap of 1100000 KiB. **determinants** uses Clang and Clang++ with C++17, the same libraries and the address and undefined behavior sanitizer runtimes. FLINT runs on one numerical thread. The C++ driver uses one std::thread. Library versions tested were FLINT 3.0.1 and 3.6.0. The installed libraries were used as supplied.
- **faults** requires the Python and C environments. It exercises disabled assertions, a changed growth entry, omitted, excess and repeated records, an incomplete header and a one-unit determinant change. Expected failures occur inside a temporary copy.
- **lean** requires the Linux Lean 4.37.1 binary and a compatible already built Mathlib dependency. Export L as the absolute path to the lean executable and M as the absolute path of the enclosing Lake project. Its .lake/packages directory must contain the built dependency trees. Use Python 3 for the independent control generator. No package cache is distributed. The primary harness compares diagnostics against the pinned toolchain. The negative logs deliberately show errors for changed statements. The positive report permits only propext, Quot.sound and Classical.choice. Arithmetic, identities and parts of the witness are formalized. The field theory and the complete representation proof are outside the kernel checks.

## Reading the data

Each evidence/block_w_n_b.json stores weight, valence and minority count, dimension, multiplicity, graph edge lists, generic point columns, mixed and threshold minors and counts of monomial rows at rank drops. Indices start at zero. An edge triple gives bracket type, first vertex and second vertex. A growth key gives soft spinor pairs, signs and balanced degree. Generic matrices have graphs as rows. Growth matrices have graphs as columns. The static and pp files implement separate equal and opposite helicity cuts. See evidence/counts.log and evidence/ranks.log for the aggregate and sector tables.

In evidence/crossing.json each family includes bare, finite, excess and leading matrices. The example contains the six momenta as spinors and all fifteen signed volumes. The fixed soft configuration is in evidence/fixed.json with both stripped and weighted matrices. Read evidence/minors.txt as a header with identifier, dimension and signed determinant followed by the indicated number of square matrix rows. Independent linkage consumes all 237 records exactly once. Ball enclosures certify nonzero lower witnesses. The rank ceilings use the full polynomial expansions and analytic vanishing arguments.

Receipts contain the two build transcripts, the limited-memory run, the control diagnostics, the exact and independent calculation summaries and the fault tests. Figures contains the three vector sources. Run pdflatex twice on each figure in a fresh directory using TikZ, geometry, Palatino and Pazo fonts. The article archive already contains the compiled figures. The manuscript was built with pdfTeX 1.40.24 and BibTeX 0.99d in TeX Live 2022 with REVTeX 4.2, mathpazo, Palatino and Pazo installed. From the article source directory run pdflatex manuscript, bibtex manuscript and pdflatex manuscript twice more.

## AI Assistance Disclosure

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
