# Gravitational-wave propagation in public GWTC-4.0 data

Jannik Schilling, December 31, 2026

This deposit accompanies the paper on conformal running and distance propagation, cumulative graviton-mass bounds, modified dispersion scales and O4a anisotropic birefringence. It contains original reductions, analytical and arithmetic proof sources, interval certificates, derived tables and verification receipts. It omits strain, posterior arrays, third-party papers, observational archives and prebuilt dependencies.

## Start with the deposited results

Use a fresh extraction. From its root, with Python 3.12 and no optimization, run the commands below. The first checks the complete file inventory before generating other files. The second reconstructs the six-way intersections and verifies that the generated arithmetic proof source agrees byte for byte with the deposit.

    python3 -B src/seal.py
    bash src/reproduce.sh tables

The seal intentionally rejects extra files. Use disposable working copies for further runs. Keep virtual environments and dependency caches outside the deposit. The programs in src explicitly stop if Python disables assertions.

## Source files and retrieval

`sources.csv` identifies every one of the 37 captured inputs by local filename, byte count, SHA-256, retrieval URL, and where applicable publisher MD5, record DOI and arXiv version. The unversioned PDF URLs record the original requests. For later arXiv revisions, use the indicated version suffix and keep the digest check. Dynamic HTML pages can change, including the download statistics on the version 2 Zenodo page. The default complete inventory check requires exact bytes for all 37 files. The 14 numerical files are sufficient for both observational reductions. A separate nine-file mode suffices for the deposited C++ arithmetic.

    python3 -B src/inputs.py --numerical --fetch-missing
    python3 -B src/inputs.py --numerical

To fetch the nine cosmology files alone use `--sirens --fetch-missing`. For the complete historical collection including the references, use `--fetch-missing` alone. Remove the fetch option to check a local collection under data/. Retry rate-limited transfers later. Never substitute changed bytes under an old digest. The paper and the deposited reports use the captured files.

Data credit goes to the LIGO Scientific, Virgo and KAGRA Collaborations. Consult ACKNOWLEDGMENTS.md for provider funding acknowledgments. The cited products and applicable license terms remain with the providers. The reductions are independent transformations of public measurements.

* [GWTC-4.0 cosmology](https://arxiv.org/abs/2509.04348v3), [Zenodo v2](https://doi.org/10.5281/zenodo.22284039) and [GWTC-3 cosmology](https://doi.org/10.5281/zenodo.5645777) supply the propagation posteriors and Hubble controls.
* [GW170817 Extended Data Fig. 2](https://dcc.ligo.org/LIGO-P1700296/public) supplies Hubble samples. The distance quotient uses [the original measurement](https://arxiv.org/abs/1710.05835v1) and [Cantiello et al.](https://arxiv.org/abs/1801.06080v2).
* [Legacy GWTC-3 Table VII](https://arxiv.org/abs/2112.06861v3) uses [P2100456 v2](https://dcc.ligo.org/LIGO-P2100456/public). [Part II Tables 5 and 6](https://arxiv.org/abs/2603.19020v2) use [P2600129 v2](https://dcc.ligo.org/LIGO-P2600129/public), sections 3.1 and 3.2. The two releases identify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) terms unless otherwise stated. The programs read only regular members and parse event lists as data. They do not execute downloaded programs.
* The revised analysis follows [Baka et al.](https://arxiv.org/abs/2511.00497v2), [separate release](https://doi.org/10.5281/zenodo.18789951), and the [group velocity analysis](https://arxiv.org/abs/2203.13252v2). The revised LVK value is 2.23. The separate paper gives 2.21. Inserting a zero mass node yields about 2.21 and 1.90 as sensitivity tests. These do not identify the cause of the difference.
* The distance law and derivative follow [Belgacem, Dirian, Foffa and Maggiore](https://arxiv.org/abs/1805.08731v3). The histories table gives the fixed inputs from J. Schilling, *DESI DR2 Conformal Scalar-Tensor Minimax Bounds, NASA MESSENGER Screening Clash, Sign Non-Uniqueness, and Joint Lensing Fits*, Theorem 4, Tables I and III. The peak and lensing thresholds are conditional premises. No joint inference or new strain fit is made.

## Replay routes

Install the pinned dependencies in an activated environment with `python3 -m pip install -r requirements.txt`. Set one numerical library thread. Use a separate extraction for each of the following routes.

* `bash src/reproduce.sh reduce` recomputes the cosmology, mass, dispersion and SVD results from the 14 numerical inputs. It writes the resulting tables under results/. The siren program preserves row pairing and assigns half the total probability to each pipeline. It writes the decimal draw file and the bright grid needed by the C++ program.
* `bash src/reproduce.sh independent` starts with deposited summaries and the 14 numerical inputs. It generates the two text files, checks their hashes and runs the separate stream, QR and grid calculations under checks/. The final comparison checks the operand lists of the 239 closed statements and evaluates all 592 quantities independently. See out/ and standard output. Use this on the original summaries.
* `bash src/reproduce.sh arb` uses the nine cosmology files plus the deposited compact tables. Use Clang with C++20 and FLINT 3 including Arb, MPFR and GMP. The driver builds release and instrumented executables in temporary space and runs both precisions and ten negative controls per configuration. Only the resulting four CSVs and transcript are copied into run/. For a byte comparison use `cmp run/Release-256.csv results/a-256.csv` and repeat for 512 bits and the appropriate system. The original host labels a, b and c denote arm64 macOS and two x86-64 Linux systems. Library changes can affect interval text. Compare exact rational intersections when bytes differ.
* `bash src/reproduce.sh lean` requires Lean 4.37.1 on Linux, GNU time and an existing matching mathlib build. Set LEAN to the Lean executable and PKGS to the absolute path of the directory containing the built mathlib package and its dependencies. The driver uses prebuilt libraries only. It queries every theorem's axioms and checks rejection of all 15 mutations in temporary storage. Expected diagnostics belong only to negative cases.
* `python3 -B src/figure.py` recreates the three vector plots using pdfLaTeX, TikZ and Palatino. The figures are also supplied with the manuscript source.

For a new reduction that changes floating-point inputs, run the arithmetic route separately on three copies of that reduction, collect the release CSVs as `results/{a,b,c}-{256,512}.csv` and their transcripts as `receipts/{a,b,c}.log`. Then run `python3 -B src/validate.py` and check the new proof files with the Lean route. Keep regenerated results separate from the deposited comparison. The printed-mantissa difference in the cubic folded input is discussed in the paper. Do not mix reductions and certificates.

## Reading the evidence

The original3 table contains negative and positive conditional magnitude limits. The updated table contains signed central intervals and the physical mass rows. The folded table uses full untrimmed magnitude distributions. Catalog 3 in the latter two tables denotes the revised 43-event selection. Catalog 4 is cumulative. The magnitudes table is the independent calculation and includes the resulting energies. The ssb and polarization tables use SVD and QR respectively and refer to 40 O4a events only. The common table gives exact rational endpoints, while the six named precision reports retain the formatted balls.

The tables retain arithmetic digits for comparison. Finite posterior sampling, population assumptions, grid support and waveform choices are separate uncertainties. The forecast widths and the explicitly chosen Gaussian experiments are different comparisons. The paper's bibliography gives the individual studies, including the earlier anisotropic and helicity analyses and the distinct photon convention. See receipts/summary.md for the verification scope.
