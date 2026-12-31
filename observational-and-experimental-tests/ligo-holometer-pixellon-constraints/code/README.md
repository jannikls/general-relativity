# Conditional LIGO S5 and Holometer Constraints on Pixellon Fluctuations and Exact Theory Audits of Published Models

Jannik Schilling · Research data and computational supplement · 31 December 2026

The joint one-sided 95% upper endpoints are **0.031911688** without an infrared cutoff and **0.533978002** with the reference smooth power cutoff. The safe five-decimal statement in the first case is **α < 0.03192**. The first result depends on common H1–H2 fluctuations. In the second, interpreting the plotted Holometer spectrum as two-sided would give 1.065541. Neither result is an official collaboration limit.

Only the numerical S5 release and 71 real cross powers reconstructed from the 704-hour Holometer figure enter the joint fit. It assumes independent Gaussian experiments, a common amplitude, a fixed environmental enlargement in S5, a one-sided plot convention and no additional gain uncertainty. O4 auto powers, the overlapping 145-hour file and astronomical budgets carry no joint weight.

| Observable | No IR | Smooth IR |
|---|---:|---:|
| S5 enlarged direct endpoint | 0.031993 | 13.729568 |
| Holometer endpoint | 0.448807 | 0.534382 |
| Holometer tension at unity | 4.094σ | 3.339σ |
| O4b H1 per-file simultaneous endpoint | 1.024158 | 7.348480 |

The negative sign in Lee, Zurek and Chen was acknowledged by the authors. A negative finite part cannot be the variance of a difference from a common positive window. The free scalar density of Li, Lee, Chen and Zurek is −2 times the restricted Einstein–Hilbert bulk density. The lapse equation removes finite-wavelength vacuum scalars. No physical GR ghost follows. A PDS 456 visibility budget gives 6.15007 × 10⁻⁴ for filled support through 17 MHz and 1.16738 for a rectangular 20 kHz band at 17.6 MHz under the stated assumptions. Neither is a calibrated exclusion.

## Reading the evidence

[Overview](OVERVIEW.md) links the technical notes. [Data and fits](HOLOMETER_LIGO_FIT.md) gives the response and statistical choices. [Theory notes](AUDIT_2312_06757.md) and [action calculation](PIXELLON_ACTION_SIGN.md) separate algebra from propagation assumptions. [Methods](PROOF.md) states the boundaries of each certificate. [Prior work](PRIORITY.md) gives the relevant literature. [Interpretation](DISCOVERY.md), [summary](SUMMARY.md), [sensitivity tests](BREAKER.md) and [further calculations](SCOPE.md) give additional checks. Legacy section numbers in the scope notes refer to the order of the exploratory calculations.

The TSV files under results contain the new C++ outputs. Each has one RUN256 and one RUN512 block. The evidence directory holds the earlier numerical reference tables and the second extraction of the real and imaginary bars. The three run labels identify a Darwin arm64 build and two separate Linux x86-64 builds. The logs omit individual machine names and temporary paths. The original C++ and Lean sources are unchanged. The public comparison program differs from its corrected input only by the three run labels. The [revision record](verification/revisions.tsv) maps the ten corrected notes and comparison program to their public names and records the input content digests. Editorial changes replace private references, correct links, and describe this distribution. The manifest is regenerated for its exact membership.

## Checking the release

Run these commands from the unpacked package root in an environment with Python 3.12 and the packages in requirements.txt. Use Python with assertions enabled. Check the manifest before generating any new files.

    shasum -a 256 -c SHA256SUMS
    python3 -B verification/membership.py
    python3 -B src/compare.py
    python3 -B checks/mutate.py

The checker reparses every ball, requires 814 distinct finite keys per block, rejects repeated headers, compares every pair and checks eleven quantities against results/independent.log. The [corruption trials](logs/mutations.log) change only temporary copies. The stored proof transcript records the core four theorem edits. The [full run](logs/lean_extended.log) records all seven edits, the source hashes and the expected failure locations. A theorem change failing type checking does not prove its logical negation.

## Recomputing quantities

On a numerical compute host, use the following offline checks. The first command includes a separate Gauss–Legendre ball calculation at 320 bits, symbolic tensor checks, sensitivity analyses and optical tests. The C++ build needs C++17, FLINT 3 with Arb, MPFR, GMP and POSIX threads. It uses three worker threads. Supply CXXFLAGS and LDFLAGS for a nonstandard installation. The tested Linux FLINT release is 3.0.1 and the Darwin release is 3.6.0.

    bash checks/core.sh
    bash checks/build.sh > computed.tsv
    cmp computed.tsv results/linux_b.tsv

The last line tests exact printed output on the matching build. Across versions the interval-overlap comparison is more informative. The [independent quadrature log](logs/balls.log) compares twelve precision tables in all. It separately checks 24 selected values. The cross-fit rows with suffix 0 have no IR suppression. Suffix 1 selects the reference smooth response. S5 suffixes 2, 3 and 4 denote independent amplitude filters, a common 2 km scale and a common 4 km scale. The full Holometer result uses HoloShift. The joint values are S5.0.joint.floor95 and S5.1.joint.floor95.

On a proof host configured with Lean 4.37.1 and matching prebuilt Mathlib in LEAN_PATH, invoke the following command. No dependency tree or compiler output is distributed.

    python3 -B proof/verify.py

## Source data and attribution

[Input inventory](search/sources.tsv) records release URLs, byte lengths and SHA-256 digests for eight numerical releases and 125 paper files including different versions. It inventories sources consulted, not the contents of the ZIP. [Screening table](search/screen.tsv) and [literature index](search/index.txt) record the search. No third-party paper collection or raw strain archive is bundled. The smaller numerical releases, reconstructed plot coordinates, spectra, grids, masks implicit in the original S5 file and both GWOSC release checksum lists are included. The optional mirror reductions in data are a representation check of the same Livingston exposure. The mirror and original extraction logs under logs/mirror_check.log and logs/replay.log are historical checks.

Credit the LIGO Scientific Collaboration, Virgo Collaboration, KAGRA, Gravitational Wave Open Science Center, Fermilab Holometer and GRAVITY Collaboration for their respective observations and publications. The analysis and interpretations are the author's. Source data retain their providers' terms.

For a new reduction, run the following in a disposable copy with network access for the first command. Retrieval verifies the four GWOSC HDF5 files and five plot PDFs against the recorded hashes. A changed web version fails verification. In that case the exact archived version identified by the digest is required. The optional input set requires about 0.9 GB before working storage. The replay uses the independent estimator and the original periodogram implementation, including the 89-point grids.

    python3 -B src/retrieve.py
    bash checks/replay.sh

## Figures and manuscript checks

The three TikZ sources under figures compile directly with pdfLaTeX, Palatino and mathpazo. The plot generator recreates the TeX files under out from the released decimal arrays.

    python3 -B panels.py
    cd figures
    pdflatex bands.tex
    pdflatex spectrum.tex
    pdflatex weights.tex

The [verification record](verification/README.md) describes the extraction ledger, display checks and the isolated manuscript builds. Arithmetic precision cannot account for selection, calibration, plot covariance or the model of cosmological transport.

### Cross-platform reproducibility

The [new input replay](logs/input_replay.log) verified all five source plots and all four strain files. Of the 29 input and reduced files, 21 matched byte for byte. The four FFT power tables and four derived grids agreed within a relative tolerance of 2 × 10⁻¹⁰. The independent reductions in [power.log](logs/power.log) compare the nonzero-frequency powers to the stored decimals. The interval calculation always starts with those stored values. All six primary interval tables agree, and a new build using the public script also reproduced the second Linux table byte for byte.
