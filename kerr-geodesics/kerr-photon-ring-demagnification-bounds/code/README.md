# Sharp All-Spin Kerr Photon-Ring Demagnification Bounds and an Exact Critical-Curve Degeneracy Counterexample for Space-VLBI Inference

Jannik Schilling · 31 December 2026

This supplement contains source code, interval tables, formal proofs, figure sources, transcripts and checks for the accompanying preprint. The matching equations use exact polar Kerr data at squared spin 2187/3700. The decimal locations of the static solution serve as orientation for the reader. A contracting map and a root count establish the coincidence.

## Reading guide

- [Kerr derivation and cap](KERR_PHOTON_RING.md) gives the analytic reduction and normal-angle conventions. The range starts at 0.807067135593501380… through spin 0.9999. The lower endpoint tends to zero as the cap tends to one.
- [Circular comparison](DEGENERACY_BREAKING.md) explains the fixed-scale strip and the coupling conventions. [Exact match](DISCOVERY.md) gives the witness inequalities. For the matched pair the Kerr advance exceeds the static advance by 1.0569423663 rad. The static delay exceeds the Kerr delay by 0.0931985415 GM/c³ per half-libration. Both require markers.
- [Source and scale assumptions](EHT_BHEX_CONSTRAINTS.md) defines radial support widths and conditional thresholds. Independent edges between metrics allow a single annulus per metric to match both widths. The coincidence does not imply equality of brightness profiles or visibilities.
- [Scope](SCOPE.md), [prior work](PRIORITY.md), [mathematical certificates](PROOF.md) and [sensitivity tests](ROBUSTNESS.md) identify hypotheses and limits. The manuscript contains the full bibliography.

## Checking the archive

Run the following from the extracted archive root. The manifest covers every other file. Use Python 3 with assertions enabled.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B src/verify.py
python3 -B checks/compare.py
python3 -B checks/values.py
```

The first Python command rebuilds the decimal intersections, checks the specific arithmetic diagnostics, tests both signed differences at two display precisions and rejects separate changes in each signal. The second uses rational endpoints and six reference table digests. It verifies all 20 Lean dependency lists, the nine formal rejections, and seven malformed or inconsistent table variants. The third checks the printed body decimals, including interval directions and model-centered percentages. Input constants, bibliographic references, versions and analysis settings have separate literal checks.

For the symbolic and independent numerical calculations install the packages in requirements.txt in a disposable Python environment. Run `bash checks/replay.sh`. This includes the first two Python checks above and the independent polar, optical, sky, finite-ray and algebraic calculations. The corresponding [transcript](evidence/replay.log) distinguishes the 9,798 independently reconstructed sky values from 90 adaptive diagnostics. The 61,206 arithmetic entries are six runs of one driver. The independent solver is a separate floating-point check.

## Fresh computations

Use an appropriate compute machine. The following commands each allocate a disposable working directory. Running the shell workers by themselves in the source directory would overwrite test inputs. Use the Python wrapper.

```sh
python3 -B checks/build.py arb
python3 -B checks/build.py stress
python3 -B checks/build.py lean
```

- The arithmetic command needs Bash, a C++17 compiler, FLINT 3 development headers, MPFR and GMP. On Darwin it uses Homebrew prefixes. Four standard C++ threads handle the sky samples. It prints each new table and the rejection tests, then checks the two tables against the archived intersections. The two Linux runs used FLINT 3.0.1 and the Darwin run used 3.6.0. The driver accepts exactly 256 and 512 bits. The optional SciPy routines in src/seeds.py and src/estimate.py generate untrusted starting points or an illustrative floating solution. Regenerate seeds only in a copy.
- The additional stress test needs Linux and GNU sed. It reproduces [three extra rejections and a joint signal change](evidence/stress.log). The altered driver can still accept the signs. Exact comparison rejects both signals and both derived error tolerances. The distributed validator tests each signal separately as well. These checks are additional to the 12 numerical and nine formal rejections.
- The formal command needs Linux, Lean 4.37.1 and a compatible prebuilt Mathlib in LEAN_PATH, with absolute search paths. It checks the baseline and requires diagnostics for nine separate changed copies. The original source and the captured [formal output](evidence/lean.log) are included. Lean checks the stated analytic implications under their hypotheses. It does not check the geodesic model, numeric enclosures or astrophysical assumptions.

## Tables and print checks

- [Full intervals](data/bounds.tsv) has 10,201 distinct keys. The columns are quantity, lower endpoint and upper endpoint. Slash-separated key components give the observable, model or sample. For sky keys spin is in units of 0.0001 and angles are in degrees. The [display table](data/sky.tsv) uses decimal spins. The normal angle is measured from the horizontal. Finite source indices 0 and 1 designate annuli A and B. The twin shares the model/Kerr values for the exactly matched observables.
- [Numeric tokens](data/numerals.tsv) records all 2,180 occurrences by page, line and column in Poppler raw text. A token is a maximal run of digits with optional dot-separated digit groups. Extraction can join a base and superscript. The checker accounts explicitly for these cases, the auxiliary references, compressed citations, item numbers, figures, page numbers and generated equation numbers. The multiset check includes all occurrences. The position ledger additionally fixes the extracted context. Separate checks cover 310 signed decimal or dotted occurrences, table ordering and the [239 source decimal and version occurrences](data/printed.tsv). This tests transcription. It does not formally prove every equation.
- To reproduce the text check, unpack the companion arXiv archive in a separate directory. Run pdflatex on manuscript.tex, bibtex on manuscript, then pdflatex twice more. From this supplement run `python3 -B checks/numerals.py PATH_TO_BUILT_ARTICLE` with that directory as argument. Poppler versions may differ in spacing or line order. The strict ledger corresponds to the supplied PDF. The reference build used TeX Live 2022, REVTeX 4.2, Palatino, MathPazo and microtype. Both isolated builds yielded the same SHA-256, `aefe53d3264fea90f8e3c39522a5a2843052e54afe1b4bec15626617db0af1d3`.
- The [figure sources](figures/) include the drawing paths. Run pdflatex in that directory on envelope.tex, separation.tex and widths.tex. To regenerate paths in a working copy, run `python3 -B curves.py` there first. Curves are illustrative. The continuous bounds use the analytic and interval certificates.
