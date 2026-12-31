# Squeezing Postquantum Classical Gravity with Direct Eot-Wash 2020 Torque Likelihoods and Super-Kamiokande I / LVK Constraints

**Jannik Schilling · Code and certificates · 30 December 2026**

A fit to all **285 measured torques** gives **χ² = 275.110** at Newton, close to the collaboration's 274.99. The fitted Gaussian width reaches Δχ² = 3.84 at **37.06 µm**. The conditional 4.9–37 µm band follows under white noise, full positivity, fixed couplings and the adopted detector model. **It is not a joint 95% confidence region.** The separate fixed-width CLs test retains 37 µm. Its 39–40 µm crossing interpolates to 39.4 µm on the archived grid. The last decimal is sensitive to simulation and grid choice. A finer independent normalized check gives about 39.2 µm.

[Torque profiles](figures/torques.pdf) · [Calibration](figures/calibration.pdf) · [Noise scales](figures/scales.pdf) · [Measured torques](data/torque.csv) · [Lower endpoints](results/lower.csv) · [Toy counts](results/toys.csv) · [Verification summary](logs/summary.txt)

The independent response gives Newtonian χ² = 275.110151. The supplied polynomial fits give 275.110154. Both give 37.063855 µm at ΔQ = 3.84. The reference lower endpoint of 4.927838 µm gives a numerical ratio of 7.52132. The heat-driven alternative gives 64.43219 nm. The unrounded O1–O4c1 uniform-prior substitution gives 5.23373 µm and 68.43094 nm. See [the numerical comparisons](logs/noise.txt).

## How the upper limit changes

All widths are single-body, per-axis standard deviations in µm. The first column reproduces the Lee-style score with reconstructed centring. The next two columns include the variance normalization. The final column interpolates the first downward crossing of CLs = 0.05 for the normalized diagonal fixed-width versus Newton contrast. The intervals in Fig. 2(b) describe pointwise simulation uncertainty. Figure 3 uses 377 only for the white estimates. The cutoff points come from the X-ray and heating proxies below.

| Density | Δχ² = 3.84 | Profile Δ = 3.84 | Profile Δ = 2.706 | Toy CLs |
|---|---:|---:|---:|---:|
| Gaussian | 37.06 | 37.30 | 35.45 | ≈39.4 |
| Exponential | 34.90 | 35.14 | 33.20 | ≈37.4 |
| Yukawa | 33.39 | 33.63 | 31.65 | ≈35.7 |

The 3.84 threshold is the usual two-sided one-parameter 95% convention. The asymptotic one-sided convention uses 2.706. At Gaussian 37 µm, the normalized toy signal p-value is 0.0180 and CLs is 0.124. This distinction matters for a downward fluctuation. No single calibration is forced by the public data. The [Lee thesis](https://digital.lib.washington.edu/researchworks/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download) lacks per-run lateral positions, so the four-group fit is a reconstruction. The numerical 28× comparison is to [Braccini et al.'s 1.05 mm sphere benchmark](https://arxiv.org/abs/2611.38148).

## How the lower limit changes

| Class | White through 80 MeV | Lorentzian, ωc = c/R₀ |
|---|---:|---:|
| Diósi–Penrose | 6.38 nm | 0.0446 nm |
| Ultra-local with LISA Pathfinder | 26.2 nm | 0.505 nm |
| Scale-free full positivity with LVK | 4.93 µm | 64.4 nm |

For the white SK-I calculation, count every displayed candidate as possible signal. [Super-K I Fig. 12](https://arxiv.org/abs/1111.5031) shows **376 events in 17 complete markers plus evidence for one clipped event**. The table uses 377. Both counts give 4.93 µm and 26.2 nm. The DP results round to 6.39 and 6.38 nm respectively. The photon response is inferred from a positron selection. The two smaller cutoff results use a proxy based on [XENONnT](https://arxiv.org/abs/2506.05507v2). The 64 nm result is driven by approximate cryogenic heating and LVK. The SK-I envelope is only 16.12 nm in this case. All LVK rows replicate the O1–O4a convention. [The later O1–O4c1 data](https://arxiv.org/abs/2608.23477) tighten the input.

At the 37.06 µm reference endpoint the covariant ratios are **7.52** for white noise and **575** for the cutoff. [Oppenheim and Sajjad](https://arxiv.org/abs/2605.05375v2) supply the conditional scalar constraint. Neither ratio settles the quantum nature of gravity. An earlier [non-peer-reviewed Super-K note](https://github.com/OpenRSI-Foundation/physics-commons/issues/11742) and [Informatico.ai’s T.05 Gaussian projection onto Lee Table 11.4](https://informatico.ai/timegravity/t05/) limit broader novelty claims.

## Evidence map

| File | Question addressed |
|---|---|
| [DATA_PROVENANCE.md](DATA_PROVENANCE.md) | Which bytes, tables, figure marks and external summaries entered the calculation? |
| [EOTWASH_FIT.md](EOTWASH_FIT.md) | How are the wedge model, nuisance fits and 12.416 million simulated datasets constructed? |
| [SUPERK_TRADEOFF.md](SUPERK_TRADEOFF.md) | Which assumptions give each of the six endpoints? |
| [PROOF.md](PROOF.md) | What did Arb and Lean prove, and what was checked numerically? |
| [BREAKER.md](BREAKER.md) | Which tests weaken the claim, and which live mutations failed? |
| [PRIORITY.md](PRIORITY.md) | What overlaps with indexed work and earlier public notes? |
| [SCOPE.md](SCOPE.md) | What would a stronger experimental or theoretical claim require? |

## Verification record

Twelve Arb combinations of system, precision and build passed. Each checked 14 local stations with supplied polynomial inputs, 12 direct torque integrals at one short gap and six lower rows. The normalized fits, generation of the full response, global minimization and simulations are numerical. Lean 4.37.1 checked 16 declarations and rejected 12 false variants. The separate transverse implication and its negative control passed their respective tests. Recovery axioms printed during deliberate compiler failures occur only after the clean axiom report. Four altered physical inputs and 14 altered statistical tables failed in sealed mode.

The three platform logs use generic labels. The published runners accept environment settings in place of site-specific launch commands. The logs retain the actual digests of the original launch scripts, the checker sources and the data. The summary checks the executable inputs against the released sources and pins the historical launcher digests separately. The machine names, private paths and temporary locations have been removed. The independent normalized grids use the corrected solver only. The rejected curvature rule is retained as a small negative control.

## Reproduction

Verify the untouched archive first with `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. Use a second copy for reruns, which create working files and replace tables. Keep Python assertions enabled. The reference environment used Python 3.12, NumPy 2.1.3, SciPy 1.15.3, python-flint 0.9.0, Poppler 26.12.0, Clang and FLINT 3.0.1 or 3.6.0. Run commands from the archive root. The following offline checks use the shipped numerical inputs.

```sh
sh src/py src/summarize.py --check-seal
sh src/py independent/calibration.py
sh src/py src/statistical_tests.py arithmetic
sh src/py src/statistical_tests.py sealed
sh src/py independent/prepare.py
sh src/py independent/interval.py
```

For exact comparisons the seal must come from a trusted copy. The summary binds the recorded trials, profiles and likelihood tables, tests counts and grid identity, recomputes probabilities and checks the normalized observed score at every simulated width. Omit the seal comparison for an independent numerical fit with different floating-point results. A consistent alternative hit count can pass arithmetic alone.

Regenerate the primary profiles, then the separate Bessel and heat calculations. The initial extraction is optional because the CSV inputs are included. The independent noise calculation reads the upper endpoint written by the independent balance calculation.

```sh
sh src/py src/profile.py
sh src/py src/likelihood.py
sh src/py independent/prepare.py
sh src/py independent/balance.py
sh src/py independent/noise.py
sh src/py independent/balance.py fine
clang++ -O3 -std=c++17 -pthread independent/bootstrap.cpp -o .work/independent
.work/independent 256000 10
.work/independent 384000 10 fine
sh src/py independent/unstable.py
bash src/replay.sh toys
```

The main threaded simulation compares its output to the archived 97 rows. Exact draws depend on the C++ standard library. The reference used Apple Clang and libc++ with 18 workers for the main run and 10 for the independent runs. To check new independent runs, save their standard output in the working copy as logs/independent-toys.txt and logs/fine.txt, then run independent/calibration.py. It reads lines starting with “test”. The released fine log also includes its response-generation output.

For FLINT installed outside the compiler search path set `FLINT_FLAGS` to the required include and linker options. The proof script expects Lean on PATH and LEAN_PATH set to absolute compiled Mathlib and dependency directories at the revisions in proof/versions.txt. It compiles the original files and fresh negative controls in temporary storage. The replay script builds locally on the chosen platform.

```sh
bash src/replay.sh arb
sh src/py src/mutate.py
bash proof/verify.sh
sh src/py figures/render.py
```

The figure generator uses pdfLaTeX, TikZ, Palatino and Pazo Math. The manuscript sources are in the separate submission archive. Rebuild there using pdfLaTeX, BibTeX on manuscript and three further pdfLaTeX passes. The reference uses TeX Live 2022 and the distributed vector figures. Byte identity depends on the toolchain and fonts.

## Reconstructing the input tables

The numerical inputs are sufficient for offline fits. For optional re-extraction use `sh src/py src/fetch.py` to retrieve the thesis and two original article source archives and check their hashes. Then run `sh src/py src/extract.py` followed by `sh src/py src/crosscheck.py`. On macOS an independent PDFKit and whisker extraction is available with `swift independent/read.swift data/raw/lee.pdf > .work/kit.txt` and `sh src/py independent/extract.py` after extraction. The shipped XCOM file contains only the eight numeric rows. The POST in src/xcom.sh retrieves the complete page in a working copy. A changed web script can alter its digest without changing any cross sections.

The 29 literature query records in data/search are dated snapshots. The optional network scripts src/priority.py and src/related.py replace them. The 22 GETs in data/urls.tsv and the additional literature in data/additional.tsv distinguish source identification from redistribution. A later retrieval may differ. No network access is required for verification of the released tables, interval calculations or proof sources.

## Printed numbers

[The token register](validation/numbers.tsv) lists all 1,864 numeric occurrences in page order with extraction coordinates and relevant evidence. [The accompanying note](validation/README.md) explains the distinction between an extraction check and a numerical replication. Run the independent benchmark comparisons from the archive root with the manuscript PDF as argument to validation/benchmarks.py.
