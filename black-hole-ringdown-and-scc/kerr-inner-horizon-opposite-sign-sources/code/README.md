# Optical shear and the quadratic metric source at the Kerr inner horizon

**Jannik Schilling** · Numerical and formal supplement · 31 December 2026

At the north pole and spin 4/5 the optical coefficient lies in [0.511849130, 0.511896000]. The soft shift lies in [1.792755578459745811, 1.792755578459745829]. The difference lies in [−1.280906449, −1.280859579]. The [screen hypotheses](SCOPE.md) are necessary to identify this difference with an unaveraged ingoing-radiation-gauge metric source.

The difference increases strictly on [0.94921177946, 0.94921177955]. Its spin derivative lies in [7.247313623, 7.284426233]. The open interval (0.9492117795055, 0.9492117795065) contains its unique zero in that bracket. The rounded spin is **0.949211779506**. No global root count is inferred.

## What to read

* [The measurement](DISCOVERY.md), [sign implications](OPPOSITE_SIGN_THEOREM.md), [gauge cancellation and horizon current](GAUGE_CANCELLATION.md) and [antecedents](PRIORITY.md) describe the observable. The article explains the signed covariance and exterior conventions. A generator rate requires a separate shear input.
* [Numerical proof](PROOF.md) gives the analytic reductions and [limits](limits.md) records the deliberately wider primary intervals. The one-sided estimate of the shift already suffices for the sign given the optical ceiling. The two-sided estimate uses the soft density.
* [Local crossing](CRITICAL_SPIN_CERT.md), [soft derivative](SOFT_DERIVATIVE.md) and [uniform optical derivative](MONOTONICITY.md) give the primary proof. The separate [smoothness argument](OPTICAL_REGULARITY.md) includes the imaginary term of order frequency squared on the vertical legs. Its final integral is checked by qualitative.py.
* [Negative controls](BREAKER.md) and [validation output](logs/validation.log) record the scope of the checks. The independent solver tightens the primary intervals. In the output, ALT denotes its directed values, INDEPENDENT the ten-piece derivative and PASS followed by a spin the remaining six survey rows.

## Verify the published evidence

Use an unmodified unpacked directory with Bash and Python 3.10 or later. Run all commands from its root. Keep Python assertions enabled. The following commands need no compiled numerical program or proof assistant.

```sh
shasum -a 256 -c SHA256SUMS
bash check.sh
```

The check reads the logs, reruns the exact rational reconstructions and applies all 31 evidence changes in memory. It expects intact controls, every altered record to fail, and common intersections at all sixteen near-root arguments. The validation log includes 14 primary and 17 additional rejections. Printed overlap is a consistency test. The internal balls, exact coverage and analytic inequalities require inspection of the proof and replay of the programs.

To compare the article with the data, supply the published PDF as an argument to the following program. It uses Poppler pdftotext in raw order. The alternative input is its UTF-8 raw extraction.

```sh
python3 -B printcheck.py manuscript.pdf
```

The [numeric ledger](numeric-tokens.tsv) indexes each digit string with an optional fractional part by page and ordinal. Minus signs and scales are checked separately in the interval rows. The program compares directed survey values, the two brackets, primary and independent derivatives, tails, rates, test counts and publication fields. Structural numbers, reference numbers, indices and mathematical constants are classified separately from numerical results. The joined-math category records superscripts or adjacent symbols that extraction joins to a base. The ledger is specific to the published typesetting and extraction order. A different extractor can change token boundaries. Coverage of the print record is distinct from a formal proof of every formula.

## Repeat the calculations

Use disposable working copies on numerical machines. Replay writes into logs and can change order, resource statistics and last-place rounding. Keep a clean copy of this archive for comparison. No machine addresses or remote access configuration are required. The platform labels distinguish a Darwin arm64 run with FLINT 3.6.0 and two x86-64 Linux runs with FLINT 3.0.1. Use a C++17 compiler (clang++), FLINT with Arb, MPFR, GMP and Python. Linux also uses GNU time. The primary numerical sources combine the nine headers at the archive root and the files in src. The fine driver is composed by src/refine.py. For each matching platform run one of the following commands on that machine.

```sh
bash run.sh darwin
bash run.sh linux-A
bash run.sh linux-B
```

The Darwin branch expects Homebrew libraries. All numerical workers use serial FLINT with C++ threads. The commands choose four workers. A different permitted worker count can alter row order. The Linux limit is 1,800,000 KiB of virtual memory for the main runs and 700,000 KiB for guard and monoreplay. Collect the resulting platform-labelled logs in one directory. The Linux-B 256-bit prefix is retained for a supplementary consistency check. Both full Linux node and rounding records are also checked.

For the second calculation run the command below in a fresh Linux copy with SymPy and python-flint in addition to the numerical dependencies. It compiles the alternate C++ solver and the guard, slope and mutation programs. It also recomputes the signed tail charges, survey, symbolic identities and scalar margins. This calculation can take considerable time.

```sh
bash independent.sh
```

The independent compact program shares only the generic ball wrappers and external numerical libraries with the primary implementation. The mathematical inputs and state convention are common. The primary interpolation uses six pieces and the second uses ten. The derivative replays that use a common node array are distinguished from direct integrations. The second method recomputes the 14 nodes and the two rounding boundaries using its own partitions. The survey generator modifies the frequency cover and allowance for the six other spins.

For the proof replay set LEAN_PATH for a built Mathlib environment and put Lean 4.37.1 on PATH. With the working directory at this archive root, run

```sh
python3 -B src/checklean.py > logs/lean.log
python3 -B lean-extra.py > logs/lean-extra.log
bash check.sh
```

Diagnostics in the altered declarations are intentional. The original source has 64 theorems with only the three standard axioms printed in the transcript. The first 24 changes and the additional six must each fail inside the corresponding declaration. The numerical estimates, geometric identifications and quantum hypotheses are external to these implications. The 20 changes in numerical.py are ten source changes at two precisions with unmodified controls. The 29 primary symbolic checks are in src/symbolic.py.

Generate the three vector illustrations from the recorded data with Python and Matplotlib using `python3 -B figures.py`. The PDFs in the article source are the fixed versions for reproduction. To rebuild the paper in that source directory use pdfLaTeX, BibTeX on manuscript, then pdfLaTeX three more times with REVTeX 4.2, Palatino and mathpazo installed. The reference build uses TeX Live 2022 and the supplied bibliography style.

## File identity

[Source fingerprints](provenance.tsv) are the original 65 checksums, 18 external input checksums and 65 revised checksums in their original order. The last column is a public descriptive label. The first five inputs concern the metric and area, the next ten the interval method, the next two the signed current and comparison, and the last the summability estimate. These are historical fingerprints. The public source layout has self-contained headers, a portable build wrapper, platform labels and newly generated evidence. Use SHA256SUMS to check the actual files in this archive.
