# Elliptic zero-Love selection and three-rod tidal breaking

Jannik Schilling · 31 December 2026

This supplement accompanies *Elliptic zero-Love selection and three-rod tidal breaking in multi-bubble Weyl chains, with pure-gravity two-center effective mechanics*. References to sections and equations use the accompanying 32-page PDF. The paper supplies the analytic proof, including hypotheses for the computational bounds. The table files, checks and run transcripts here are sufficient to reproduce the computational part without a numerical boundary solver.

## Scope of the results

The neutral scalar is static, minimally coupled and independent of the compact directions. Simultaneous reversal of the signed distances at fixed complex Weyl coordinates defines the independent response. Bianchi and Di Russo [reported an azimuthal parity effect](https://arxiv.org/pdf/2212.07504#page=36) for circular two-charge fuzzballs in Sec. 5.3, Eq. (5.62), with a zero for even azimuthal number and an apparently finite nonzero value for odd azimuthal number. The two-rod theorem here concerns arbitrary positive lengths on different compact circles, with periods chosen for smoothness. It gives vanishing even columns and injectivity for finite odd incident data. An individual odd entry can vanish.

For three equal rods use endpoints −1, −1/3, 1/3, 1. Circle labels specify which compact direction shrinks. The intervals include the continuum correction, analytic quadrature allowance and ball rounding.

| Labels | Minimal spacetime dimension | Trial | Strict lower bound | Strict upper bound |
|---|---|---|---|---|
| ABC | 7 | trial0_5.dat | 0.00147681155 | 0.00147681220 |
| ABA | 6 | trial1_5.dat | 0.00454789899 | 0.00454790060 |

Each row of a trial file gives i, j, k and the integer numerator of a coefficient with denominator 10^17. Each table contains all 34 admissible triples, exactly once. Indices satisfy i ≥ 1, j ≥ 0, 0 ≤ k ≤ 3 and i+j+k ≤ 5. Identical neighboring labels merge. The distinct result does not apply to a chain with one repeated label throughout.

The finite axisymmetric result is conditional on balance and common normalization. In the separate two-center action the gravitational forcing and the aligned drive are different experiments. The position readout uses [Bena and Mayerson, Eqs. (4.14)–(4.15)](https://arxiv.org/pdf/2007.09152#page=16) with a vanishing mass dipole. The factor 17/81 at t = 2 tests centering outside weak binding. The family coefficient 71/9 includes the variation of the leading prefactor and needs the stated assumptions on both vertices and the kinetic function. The full five-dimensional gravitational response remains open.

## Check the archive first

Use a fresh extraction. From its top level run `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. Preserve the extracted original and do any regeneration in a separate working copy. All scripts expect the working directory to be the root of that copy unless indicated.

## Numerical replay

Use ordinary Python 3 with assertions enabled, python-flint 0.9.0 and SymPy 1.14.0. The optional coefficient generator additionally requires NumPy and SciPy. No coefficient generation is needed to verify the result. Further software revisions may change last printed digits. Negative tests operate in disposable copies.

```sh
python3 validate.py
python3 check_failures.py
python3 exact.py
python3 algebra.py
bash replay.sh new
for bits in 256 512
do
  python3 domain.py "$bits"
  python3 cross.py "$bits" 40 64 88
done
```

Set PYTHON to select an interpreter for replay.sh. The command writes logs/arb-new.log and logs/breaker-new.log. It checks the library version independently of Python assertions. To run one precision explicitly, use `python3 jets.py 256` and `python3 breaker.py 256`, or substitute 512. The primary numerical code uses one arithmetic thread. No additional argument should be supplied for a proof run. A coverage-only run ends before integration, and an order override cannot issue the final certificate.

- **Sections III–VII.** exact.py clears rational identities and jets.py constructs the two-rod polynomials exactly. The latter evaluates 240 physical-coordinate second-order jets per precision. A zero-containing residual ball is a consistency check. algebra.py tests a separate resultant calculation, an explicit quadrupole, finite nullspaces, axial limits, the mass Hessian and majorants.
- **Sections VIII–X.** breaker.py evaluates both trials and their two error functionals on the same grid. The twenty panels belong to five charts. Only the upper left panels in charts 3 and 4 need order 115. The remaining eighteen use order 87. The 162,692 tensor nodes are shared across four accumulated integrals. Each printed partial line is cumulative. The program adds 5 times 2^−43 to each radius before multiplying by 3/8. The output width bounds only the variational energy correction. The upper endpoint uses the sum of both enlarged balls.
- **Independent checks.** domain.py encloses both orders of one-variable complex extension with cyclic subdivision and checks the Gauss moments. cross.py uses the direct prolate operator with different nodes and physical jets. Its refinement results are diagnostic. It shares the trial data and arithmetic library. The analytic tail estimate applies to the primary panel partition.
- **Sections XI–XIV.** jets.py also makes 72 period evaluations for one quadrupolar distortion at two amplitudes and five partitions, followed by five pair tests. The last case evaluates the algebra outside the weak-binding regime. Values marked formal LO there are not physical predictions at that separation.

The labels arm, linuxA and linuxB in logs/ refer to one Darwin arm64 and two Linux x86-64 machines. Each transcript contains both 256 and 512 bits. The three pairs of transcripts reproduce the same algorithm. validate.py checks these archived blocks, the proof reports and the exact calculation. check_failures.py tests rejection of optimized Python, missing or duplicate coefficients, inflated counts, panel changes, inconsistent endpoints and incorrect completion markers.

To explore the original trial generation, copy fit.py into an empty working directory and run `python3 fit.py 5` there. It writes candidate trial files. The certificate uses the archived rational files regardless of the least-squares library or platform.

## Lean replay

Use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) with a built Mathlib at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Use Bash, GNU awk or a compatible awk, and standard Unix text utilities. In a working copy on a machine with that Mathlib environment, run the following from the copy, with PATH and LEAN_PATH already set for the project.

```sh
bash prove.sh
```

Alternatively run `lake env bash prove.sh` with these files in the root of a compatible Mathlib project. LEAN_BIN can specify a particular Lean executable. The driver writes working files and replaces the proof logs in the working copy. The clean file must compile. Compiler errors in the two negative-test transcripts are expected. The first file batches the 44 changes in changes.tsv. The thirteen records in live.tsv run one at a time. Both lists use vertical bars as delimiters.

The baseline has 89 theorem reports, no proof holes and only standard axioms. The log checks localize all 57 failures. The formalized results cover algebra, selected derivatives and conditional implications. The spectral analysis, PDE existence, complex continuation, quadrature domains and runtime behavior of Arb are justified separately in the paper.

## Printed numbers and figure sources

The artwork directory contains three independent TikZ sources. Run pdflatex on each in a temporary working directory to reproduce the vector artwork. The paper source archive already includes the resulting PDFs. Its build uses pdfTeX from TeX Live 2022, REVTeX 4.2e, BibTeX 0.99d, Palatino and Pazo Math. The font packages used here are TeX Live palatino revision 77161 and mathpazo revision 77682. Run pdflatex on manuscript.tex, bibtex on manuscript, then pdflatex three times. The source archive includes a prebuilt bibliography.

For the numeric comparison, put the following two extractions beside manuscript.tex, manuscript.aux and references.bib in a compiled source tree. The printed ledger uses Poppler 26.12.0. Run the final command from this supplement with the compiled tree supplied as its argument.

```sh
pdftotext -raw manuscript.pdf raw.txt
pdftotext manuscript.pdf extract.txt
```

```sh
python3 print_check.py path-to-compiled-tree
```

numeric.tsv records every digit run, including decimal and dotted version components, by page and position under each extraction. Signs, powers and digit grouping are checked in context for the quantitative tables. The raw sequence follows the PDF operators. The reading-order extraction can separate thousands or combine superscripts differently. The checks compare the ordered body digits to source with TeX script ordering, count equations and cross-references, check the figure and table streams, verify bibliographic identifiers and years, then compare data to the numerical and exact records. Symbolic indices and numbering are source consistency checks. The ledger does not formalize the mathematical argument. The exact tokenization depends on the extractor version.

The printed PDF has SHA-256 `468c209626504cc5a821742f964aa83b0c85bdd7ba9ec7574677dd08265f87f4`. Two isolated builds from the source archive reproduced these bytes, including one that regenerated the bibliography from scratch.

## AI Assistance Disclosure

Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
