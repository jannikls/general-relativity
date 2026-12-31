# Quantum-Vacuum Universe-Creation Trilogy: Optical Trapping, Species-Length Breakdown, and 15-Digit Rotating Kerr Flux Reversal

**Jannik Schilling**  
Companion calculations, proofs and verification records · December 30, 2026

The common question is whether a contracting light front can reverse at positive area. The three experiments have different hypotheses. They cannot be concatenated to construct a spacetime.

## Start here

Unpack the archive into an empty directory. From its root, with Python 3.12 and SymPy 1.14.0, run

    python3 -B verify.py

The calculation needs no network, compiler or external data. It first verifies the contents and exact inventory against SHA256SUMS. Use an unmodified extraction with assertions enabled. The optional builds below belong in separate copies since they generate files. For an independent check of just the digests use

    shasum -a 256 -c SHA256SUMS

The driver checks the proof transcript, cross-platform records and symbolic identities, then recomputes the finite reductions. It compares all 96 lines of the polar calculation against [the reference output](polar/verification.log). The final test checks the numeric ledger and key bounds from the paper. A successful run ends with “PASS all offline checks”.

## What each calculation establishes

1. **Spherical radiation and seed constraints.** [The change of fields](seed/GEOMETRY.md), [continuation](seed/GLOBAL.md) and [radiation subtraction](seed/RADIATION.md) give the constrained result. Section 4 of the radiation calculation integrates the geodesic energy bound to prove future affine completeness in the invariant sector. The [quartic defect](seed/BREAKER.md) explains why the change of null label matters. The [seed bounds](seed/SEED.md) distinguish an inadmissible launch from an infimum over a different set of initial plateaus. Future trapping is permitted in the latter problem. See [the finite estimates](seed/CERT.md) for the 55 scalar enclosures checked by a separate 130-digit Decimal calculation.
2. **Trapping, sampler and scale.** The [centered family](strip/CENTER.md) has a continuous [collar cover](strip/center_cert/README.md) extending below the homogeneous cut. Each pass covers 14 overlapping parameter slabs in 209,939 cells. The [strict optical cost](strip/OPTICS.md), [timelike inequality](strip/SAMPLING.md), [coupled sources](strip/SOURCE.md) and [scale proof](strip/SCALE.md) require a positive-radius segment, regular geometry, causal room and a specified subtraction prescription. In the stated regime the derivative length must be smaller than $\sqrt{256\pi C_*/27}\sqrt{NG}$. The control constant $C_*$ is undetermined. Neither the trapped solution nor an arbitrary quantum state is assumed to furnish this regime.
3. **Stationary polar flux and optical comparison.** [Zilberman, Casals, Ori and Ottewill, arXiv:2203.08502, p. 4](https://arxiv.org/pdf/2203.08502#page=4) reported the polar $vv$ crossing near 0.862 and the separate $uu$ crossing near 0.870. Their values do not enter the calculation. The [stationary result](polar/REPORT.md) encloses the dimensionless spin of the $vv$ crossing between 0.861969859524786588 and 0.861969859524786802. It rounds to **0.861969859524787**. Uniqueness is local on [0.861969859496, 0.861969859554] for the specified mode functional. The central value straddles zero. Additional crossings elsewhere and identification with an absolute point-split stress remain open.

At the distinct calibration spin 0.90, [the comparison](polar/OPTICS.md) assumes the frame cap and early inverse-square bound. For every real $N\ge1$ it precludes a turn on each valid positive prefix at $A\epsilon\le250.98407$. An optical envelope turns at 250.98408. The infimum lies between 250.98407555917 and 250.98407555928. The [compact example](polar/COMPACT.md) and [local squeezed state](polar/REACTING.md) illustrate why the early bound needs independent input. With the specified cap the latter requires a product above 204458.51, while optimization of that cap only establishes a lower bound of 15000. Its engineered classical stress and shrinking domain leave the incoming-state problem unresolved.

## Numerical evidence

The computation uses exact rational reductions and directed enclosures. The [independent checks](crosscheck/identities.py) also test geometric identities. The labels arm, x86a and x86b denote one ARM64 system with FLINT 3.6.0 and two x86-64 systems with FLINT 3.0.1. Machine identifiers and transport paths are omitted.

- New scalar runs at 256 and 512 bits agreed with [the seed ledger](seed/cert/ledger.tsv). The [strip calculation](strip/cert/README.md) checks 67 balls and 53 inequalities including both operands at each precision. The new JSON traces and all six passes of the same trapping cover appear in [the evidence directory](crosscheck/evidence). The older dual-build records are retained separately.
- [Integer reduction](crosscheck/reduce.py) reconstructs the five spin enclosures and the calibration, in units of $10^{-32}$, together with the central angular sums. The [original inputs](polar/inputs/FLUX.md) contain 9,822 tabulated rows including the wide grid. Verification checks their digests, keys and reductions. Of 1,341 additional paired keys, 1,338 have identical intervals across architectures and all overlap. The reduction takes the hull of each pair. The [source digest map](polar/provenance.py) links public titles and portable build paths to the historical digests in the records. The tabulated integer endpoints are unchanged.
- The fresh computation covers twelve selected integration panels on each system. Each overlaps its stored interval. At each precision, an independent calculation checks 1,024 derivative boxes and 1,024 exterior sign boxes. The additional seed and mode integrations are floating-point diagnostics. Full spectral integrations and sanitizer campaigns outside that sample are represented by archived evidence. Analytic remainder estimates, inclusion arguments and the physical choice of state require the accompanying derivations.

To rerun the serial workers in a disposable copy with Clang and FLINT 3 on the compiler search path, use the following commands. The examples assume the usual GMP and MPFR development libraries.

    clang++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math seed/cert/engine.cpp -lflint -lmpfr -lgmp -o seed-check
    ./seed-check 256 > scalar.tsv
    cmp scalar.tsv seed/cert/ledger.tsv
    ./seed-check 512 > scalar.tsv
    cmp scalar.tsv seed/cert/ledger.tsv
    clang++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math -Istrip/cert/include strip/cert/engine.cpp -lflint -lmpfr -lgmpxx -lgmp -o strip-check
    ./strip-check > strip.json
    clang++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math strip/center_cert/tube.cpp -lflint -lmpfr -lgmp -o cover
    ./cover
    (cd crosscheck && for name in intervals modes seed
     do
        clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math "$name.cpp" -lflint -lmpfr -lgmp -o "$name" && "./$name" || exit 1
     done)
    (cd polar && sh build.sh sample sample && ./sample-release '0.8619698595247867 1 54 1')

The sample worker takes one quoted string with spin, angular degree, initial panel index and count. The first three fields of the numerical rows in each sample log give the twelve input triples. Use count 1 for each. The two build modes use identical panel arguments. Host-dependent last bits can vary.

## Formal results

| Subject | Theorems | Rejected proof edits |
|---|---:|---:|
| Radiation and seeds | 47 | 47 |
| Optics and scale | 24 | 24 |
| Polar comparison | 67 | 77 |
| Total | 138 | 148 |

The [Lean 4.37.1 transcript](formal/results.log) records fresh compilation, kernel replay of ten modules, dependency inspection and live rejection of each changed proof at a line in its specified range. Six additional definitions were inspected separately. The [driver](formal/replay.py) checks the revision of each dependency. To repeat this in a fresh copy, enter formal, use the specified toolchain and prepare the dependencies pinned in lake-manifest.json, including the Mathlib build. Then run

    python3 -B replay.py

The offline driver verifies hashes, dependencies and error locations in the recorded run. Re-execution needs Lean and its dependencies. The theorems establish implications under explicit hypotheses. They do not formalize the entire field evolution, spectral integration or quantum field theory. Rejection of an edited proof measures sensitivity to the change.

## Publication checks

The separate source archive contains the manuscript, bibliography, style and three vector figures. With REVTeX 4.2, Palatino and the standard LaTeX packages installed, run pdfLaTeX, BibTeX, then pdfLaTeX three more times on the basename manuscript. Two isolated builds with pdfTeX 1.40.24 and BibTeX 0.99d in TeX Live 2022 reproduced the same 35-page PDF. The [plot generator](figures/make.py) uses TikZ and pdfLaTeX and writes in its current directory.

The [number ledger](numbers/occurrences.tsv) records all 2,577 tokens containing 4,455 digits. Run the following from the root of an unpacked copy, with the PDF and extracted source directory beside it.

    python3 -B numbers/check.py ../manuscript.pdf
    python3 -B numbers/trace.py ../source ../manuscript.pdf

Poppler pdftotext 26.12.0 was used. The first command compares the default and layout extraction as pagewise multisets using the pattern `[0-9]+(?:\.[0-9]+)?|\.[0-9]+`. It checks every layout position and the raw digit histogram on each page. The second command uses four temporary typesettings. A unique sequence of four nonzero shifts modulo ten identifies each literal digit. All 4,124 literal digits must occur exactly once. Ledger locations use one-based line and character offsets. Each source digit has a file type, line and column. The remaining entries are figure labels and resolved counters, including page numbers and citations. Powers can appear joined in plain text. The source locations resolve their individual digits. This procedure checks transcription. The numerical and symbolic calculations separately check the mathematical estimates.
