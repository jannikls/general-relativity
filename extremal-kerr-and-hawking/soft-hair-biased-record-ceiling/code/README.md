# The cube-root information ceiling for four-dimensional soft hair

Jannik Schilling · 31 December 2026

This collection accompanies the paper on biased records and a finite Schwarzschild purification threshold. The quantity optimized is the entropy of an ensemble of leading coherent angular-flux signals. Entropies are in nats.

| Result | Scope |
|---|---|
| \(1.53795<C_{1/3}<3.479151\) | Positive flux, one real displacement per electric harmonic, common finite-band radial mode |
| \(1.53795419343387856\ldots\) | Explicit lattice witness, independently evaluated from its alphabet |
| \(3.479150101417073\) and \(3.479124448944397\) | Approximate costs of two one-sided computations for the seven-row design |
| \(H_{\rm soft}<3.492N\) | \(N^3=S_{\rm Sch} L\), \(N\ge25\cdot10^{24}\), branchwise mass cap |
| \(T_{\rm obs}/T_{\rm evap}\ge\exp(0.02348428 S^2)\) | Schwarzschild, \(S\ge10^{26}\), soft marginal alone required to supply \(S\) nats, assumed channel and sharp-band time map |

The coefficient gains of 31,539.33 at finite entropy and 31,890.06 in the limit compare lower bounds on log observation time. No change in the physical evaporation time is inferred. Exact capacity and global optimality of the auxiliary weights remain open.

## Reading the evidence

- [Scope](notes/SCOPE.md), [analytic argument](notes/PROOF.md), [record construction](notes/BIASED_RECORD_DUAL.md), [design choices](notes/DISCOVERY.md), [finite comparison](notes/PURIFICATION_EXPLICIT_S0.md) and [normalization](notes/NORMALIZATION.md) give the proof context. The paper includes the lower construction and both directions of the spherical limit.
- [Design data](code/params.json) are exact decimal inputs. [Primary verification](code/certify.py) and [scalar checks](code/scalars.py) are separate from the [independent implementation](code/independent.py). The latter imports only the parameter data from the first calculation. Both rely on the same mathematical reduction and ball arithmetic library. Interval widths around costs describe the arithmetic, without determining the optimizer.
- [The alphabet](code/new.txt) gives the layer index, a reserved zero, the number of symbols, then alternating amplitudes and weights. Normalize the weights within each line. [The lower computation](code/witness.py) rebuilds the disk Gram matrix and all 352 increments at 288 bits.
- [Arm run](certificates/arm64.log) and [first](certificates/x86-a.log) and [second](certificates/x86-b.log) x86 runs contain the complete numerical outputs for both implementations at 256 and 512 bits. The first x86 transcript continues with the lower calculation. The second continues with eight intentional failures. Installation messages and temporary path prefixes have been removed.
- [Formal transcript](certificates/proofs.log) gives the kernel version, library revision, source hashes and axiom inventory for every named theorem, followed by intentional failures. The 41 declarations of the first file include conditional estimates and decimal arithmetic. The 12 in the second file culminate in the entropy integral from the occupation definition for every positive spectral level. No project axioms or unfinished proofs are used. The quantum reduction, optimizer argument, analytic bounds on discretization, finite atlas and time assumptions are outside Lean.
- [Diagnostics](certificates/diagnostics.log) contains the pair plot samples, directional tests and the two undercharged variants that would pass the final ceiling alone. The operative regression tests are in [negative.sh](code/negative.sh). The tests require the intended failure, including the position and mean-level assertions inside the row builder. The six other numerical mutations and 21 joint and isolated formal mutations plus the additional entropy-integral mutation are documented in the paper.
- The comparison directory preserves an exploratory earlier design with one worker. Its [transcript](certificates/comparison.log) is provided for context. Float-defined endpoints and historical trial allowances make it unsuitable as a standalone proof. The earlier uniform-input information interval in the scalar comparison is supplied explicitly. The independent computation integrates the actual density. No principal result depends on the exploratory calculation.

## Reproduction

Run in a fresh extracted directory. Verify the internal manifest before generating files. The numerical scripts require Python with assertions enabled and python-flint 0.9.0. The recorded systems used Python 3.12 and 3.13. The primary primitive raises its working precision to at least 420 bits. The formal scripts require a Linux shell with GNU time, awk, sed, sha256sum, Lean 4.37.1 and a built Mathlib checkout at revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Set MATHLIB_PACKAGES to the absolute packages directory containing that checkout and its built dependencies. Generated files stay in the working copy. A nonzero status of any of the drivers means the check failed.

~~~sh
shasum -a 256 -c SHA256SUMS
cd code
export PYTHON=python3
sh numerical.sh
"$PYTHON" -B witness.py
sh negative.sh
"$PYTHON" -B controls.py
"$PYTHON" -B profile.py
~~~

Run the formal checks from a fresh copy of the code directory on the Lean system. The first driver rejects a count other than 53. The second requires all 21 modified declarations to fail. The third checks each independently and tests the final integral.

~~~sh
sh formal.sh
sh break.sh
sh singles.sh
~~~

To reproduce only the historical comparison, enter the comparison directory and run the following commands on a Linux numerical system.

~~~sh
python3 -B seed.py seed.json 256 3.768230
python3 -B seed_checks.py
~~~

## Figures, paper and printed numbers

The figures directory holds self-contained vector drawing sources for pdfLaTeX with TikZ and mathpazo, plus the raw extracted labels. The separation plot uses samples from profile.py for illustration. The bound itself uses all the nodes and chord allowances described in the paper. The disk markers follow the parity rule in the lower calculation. The angular curves use the stated projection allowance.

Build the separate source archive in a clean directory with REVTeX 4.2, Palatino, mathpazo and the packages in the preamble. A complete TeX Live installation is recommended. The reference build uses pdfTeX from TeX Live 2022 and BibTeX, with the supplied bibliography style. Run pdfLaTeX, BibTeX, then pdfLaTeX twice on the manuscript job. The compiled bibliography is also supplied. Byte equality is tested for the same TeX environment. Other installations may differ in font or PDF serialization.

[The printed-number ledger](certificates/numbers.tsv) lists every numeric token of the raw PDF text, including figure ticks, references and page numbers. The checker verifies the ordered bibliography, citation sequence, equation inventory, extracted figure labels and section-by-section numeric multisets against TeX. Joined superscripts are mapped explicitly. It checks decimal parameters, directional inequalities, rounded witnesses, design counts and coefficient calculations against the replay outputs and the input design. Formula integers are checked for transcription. This is a consistency test of printed quantities, not a formal proof of every formula. The parser targets this edition and the raw text order of the reference Poppler extraction. An extraction with different line breaks can change ledger locations.

From the root of this collection, set SOURCE to the directory of the unpacked paper and PDF to the released document.

~~~sh
pdftotext -raw "$PDF" paper.txt
python3 -B check_numbers.py paper.txt "$SOURCE" > numbers.tsv
cmp numbers.tsv certificates/numbers.tsv
~~~

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
