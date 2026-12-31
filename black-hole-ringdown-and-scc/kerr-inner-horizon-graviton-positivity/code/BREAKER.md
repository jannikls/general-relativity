# Verification and failure record

## Accepted numerical jobs

The three numerical hosts divide work. Both precisions cover the entire bridge. Individual hosts have different assignments. All numerical compilation and execution was remote. The drivers use C++17, std::thread, no OpenMP and disabled floating-point contraction.

| Calculation | 256 bits | 512 bits |
|---|---|---|
| Direct field | linux-a, [field](logs/field.log) | darwin, [west](logs/west.log) and [east](logs/east.log). linux-a, [north](logs/north.log) and [south](logs/south.log) |
| Sectorals from 165 | darwin, [peaks](logs/peaks.log) and [summit](logs/summit.log) | Same two decks on darwin |
| Zero azimuth replacement | linux-b, [axis](logs/axis.log) | Same deck on linux-b |
| Grouped | linux-b, [fine](logs/fine.log) | linux-a, [fine512](logs/fine512.log) |
| Low positive, remainder, exteriors | linux-b, [low](logs/low.log), [rest](logs/rest.log), [wings](logs/wings.log) | Same three decks on linux-b |

The Darwin jobs ran sequentially with four worker threads each. The linux-a jobs ran in sequence with virtual memory limits of 1,600,000, 980,000, 980,000 and 1,150,000 KiB. The largest measured resident set was 556,632 KiB.

**Rejects are visible.** The compact sectoral basis failed the upper inertia test on 158 attempts at each precision. Only 165–557 are used from peaks. Summit replaces the entire range 558–720, including the few otherwise successful compact attempts. At zero azimuth, degree 5 failed the lower inertia test in field and north. Both 4 and 5 are removed from the original decks. Axis replaces them with eight bands. The [verifier](src/verify.py) enforces these choices and rejects missing or failed accepted rows. A driver PASS line means process completion. The accepted tiling requires the additional checks.

Each grouped transcript contains one complete precision. An archived [repeat of east](logs/repeat.log) on linux-b matched all 380 keys. [Cross-check](logs/verify.log) found 377 identical printed records and the same outward millionth budgets for all 380. This extra comparison supplies no gain or debit.

## Checks and boundaries

* [verify.log](logs/verify.log) checks worker identities, thread counts, source and deck digests, rejection locations, mode partitions, exterior ratios, angular cutoffs and both precisions. It reconstructs the six exterior costs independently. The sums of printed decimal ball endpoints in exact rational arithmetic agree after outward rounding with python-flint 0.9.0. Shared analytic or implementation errors could survive this test.
* [Numerical tests](logs/verify.log) records 16 rejected changes in memory including dropped bands, gaps, duplicated coverage and failure of infinite decay.
* [Base modules](logs/base.log), [regional proof](logs/barrier.log), [comparisons](logs/comparison.log), [union](logs/lean.log) and [one third](logs/third.log) compiled on lean-host with Lean 4.37.1. No local Lean build or local copy of the package cache was used. The axiom reports for kernel arithmetic are empty. The real proofs use at most propext, Classical.choice and Quot.sound.
* [mutate.py](src/mutate.py) compiled 30 distinct changed Lean sources, each against the actual imports. All 30 produced proof errors. Tests cover eight row fields, regional estimates, raised floors, chart endpoints, sizes, interval arithmetic, a seam gap, lost cap, inclusion of extremality and broken reflection. Compiler timeouts and missing imports do not count. [Report](logs/verify.log) checks source hashes, mutant digests, standard axiom reports, latitude data and prior rows.

* The [full declaration scan](logs/declarations.log) counts 369 constants including definitions and generated declarations. It also checks the zone assignment in reverse order, equivalence of the witness premise to the row inequality and reflection at one third. Five additional changes in the target sources and one in the supplementary lemma failed, bringing the total to 36. The log includes the expected compiler diagnostics for these six rejected sources. A repeated declaration scan inside a failing example is counted only once.
* The [independent reader](controls/budget.py) reconstructs all ten budgets from printed endpoints, then joins them to the older ledgers. Both this reader and the [regeneration tests](controls/attacks.py) reject both signs of a displacement of one part in ten to the hundredth at all 309 joins. These are 618 distinct edits. The latter program also exercises 17 additional numerical and input changes.
* The [angular comparison](logs/angle.log), [radial checks](logs/loop.log) and [symbolic calculations](logs/math.log) have separate transcripts. Shared components include the ball library, the angular energy for the spectral comparison and the contour calculation for the reverse inertia test.

## Reproduction

Run `shasum -a 256 -c SHA256SUMS` at the extracted root. Preserve that extraction and perform each of the following experiments in its own disposable copy. The negative controls temporarily change CSV files. Keep Python assertions enabled. Use Python 3.12 with python-flint 0.9.0. SymPy is also required for the symbolic checks.

1. Run `python3 -B controls/compare.py` to compare each keyed numerical record against the reference digest list, including rejected trials. Run `bash src/validate.sh` to check the stored numerical and formal transcripts, reconstruct the tables, compare the plot and exercise the numerical changes. The additional cross-platform check runs if the optional repeat transcript is present.
2. On Linux set `MATHLIB_DIR` to a Lake project with Mathlib at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. With Lean 4.37.1 installed via elan, run `bash src/prove.sh` from the package root. The script puts compiled modules in temporary storage and replaces the formal logs. The supplied revision is recorded in the build output.
3. For the independent controls, run `bash controls/extra.sh` on Linux with Clang, GNU time and FLINT 3, MPFR and GMP development libraries. The instrumented translation unit is generated in the disposable working tree. This run uses eight C++ worker threads for the angular comparison.
4. For a full distributed replay, place copies of `src`, `controls`, `records`, `prior`, `lean`, `data` and `COVER_TABLE.md` together in an empty directory and run `bash src/replay.sh`. Provide SSH aliases `darwin` for macOS arm64 with Homebrew libraries, `linux-a` and `linux-b` for Linux numerical machines, and `lean-host` for the formal environment above. The latter must export `MATHLIB_DIR` in the noninteractive SSH environment. The Linux machines need GNU time and Clang. The numerical transcripts give the compiler and FLINT builds. The verification step uses a temporary Python environment on linux-a. Each remote numerical command merges its error stream before transport so timing text cannot split a completion marker. The reference payloads apply to the reported toolchains. On other platforms compare enclosures and rounded budgets as well.
5. For the three vector plots, run `python3 figures/draw.py` with pdfLaTeX, TikZ and Palatino installed. To check the paper, extract the arXiv sources, run pdfLaTeX, BibTeX and three further pdfLaTeX passes on `manuscript`, then use `pdftotext -layout manuscript.pdf extracted.txt`. From the certificate root run `python3 controls/pdf_tokens.py PATH/extracted.txt PATH/references.bib` with the actual paths. The checker uses the published layout. Its per-token report is [archived here](records/numbers.tsv). It checks the complete appendix against the CSV and reconstructs the numerical tables. The formula parameters, reference identifiers, structural numbers and superscripts have separate checks. This is a transcription check. It cannot certify the derivations.

## Traceability

The [input inventories](records/inventories.tsv) count the original package once among fourteen linked packages. The [historical input digests](records/input-digests.txt) retain the 62 recorded references using descriptive names. They refer to the earlier source tree before public renaming. The twenty [public inputs](data/inputs.sha256) bind the eight older ledger files, the previous cover and eleven inherited formal modules as distributed here. The other archival source trees are not part of this deposit.

The public numerical transcripts replace machine names with roles. Their original worker digests are retained. The [source map](records/source-map.txt) lists the original digest, public digest and path for four comment-only changes in headers and four changes from machine names to role output in driver scripts. No numerical expression changed. The new formal logs were rebuilt from the renamed public sources. The [record comparison](logs/verify.log) tests the two precisions against independently indexed archived payloads. The [binding-row excerpt](records/minimum.txt) records the separate earlier rebuild of row 251.
