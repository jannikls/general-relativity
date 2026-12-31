# Optical graviton flux on two fixed Kerr polar caps

**Jannik Schilling** · Research data and code accompanying *Conditional all-spin positivity of the optical graviton flux at the inner horizon of four-dimensional Kerr black holes on two fixed polar caps*.

## What is certified

Set the mass to one. For every $0<a<1$, take either closed cap of angular radius $1/4$ radian, including its pole and rim. Under the hypotheses in the paper the bounds are $C_{\rm opt}\ge 0.013296$ and $a^3 C_{\rm opt}>0.000013295$. Neither limiting spin is included. This statement gives no low-spin conclusion for the open belt between the caps.

For $N=a^3(\cos^2\theta+a^2)^{3/2} C_{\rm opt}$, the small-spin calculation gives the following minima of the certified lower bounds. The observable need not attain either minimum.

| Spin interval | Bound on $N$ | Minimizing row |
|---|---:|---:|
| $(0,1/20]$ | 0.02255039928 | 1 |
| $[1/500,1/20]$ | 0.04626351864 | 16 |

Row 2 applies at the left endpoint of the second interval. Both calculations apply at $1/20$. The state, comparison subtraction, scattering representation, convergence and optical identification remain assumptions. The numerical estimates also require the analytic comparisons and correct enclosure arithmetic. The higher-spin modules expose inherited panel hypotheses. This release checks their composition and supplies the new small-spin enclosures. It does not regenerate the older panel integrations or establish a backreaction result.

The cap geometry, rescaling and numerical strategies build on an earlier unpublished fixed-cap calculation. The paper gives the full attribution and distinguishes the bosonic state construction by [Häfner and Klein](https://arxiv.org/abs/2602.09796), whose domain stops short of the inner horizon, from the optical hypothesis. Related scalar work includes [Zilberman, Casals, Levi, Ori and Ottewill](https://arxiv.org/abs/2409.17464) and [Alberti, Zilberman, Casals and Ottewill](https://arxiv.org/abs/2606.27859).

## First check

Use a fresh writable extraction on Linux. The numerical replay used Python 3.12 with python-flint 0.9.0, FLINT 3.6.0 and SymPy 1.14.0. Use ordinary Python execution throughout. The eleven primary Python programs refuse both optimization switches. The shell scripts require Bash and GNU utilities. The check below reads the saved proof transcripts, without invoking Lean. It works in a temporary copy and compares regenerated summaries and loss tables byte for byte.

```sh
bash verify.sh
```

To include the paper, extract the source archive separately. Use the supplied compiled bibliography and Poppler with raw reading order. The following example places the paper and the source directory beside this extraction.

```sh
pdftotext -raw ../manuscript.pdf ../raw.txt
bash verify.sh ../raw.txt ../source/manuscript.bbl
```

`check_print.py` verifies the ordered 16-row table, all six pairs per row, the directed rounding of both independent columns, exterior bounds, rational joins, counts and the 21-reference numerical sequence. It indexes every extracted numeric occurrence against the accompanying catalogue and compares the output with `receipts/print.tsv`. Page numbers, formula indices and input parameters are transcription checks. The index cannot establish a mathematical identity or justify a physical assumption. A different PDF extractor may change tokenization. To regenerate the three vector figures, run `(cd plots && bash draw.sh)` with pdfLaTeX, TikZ, Palatino and Poppler.

## Reading the evidence

* `data/all.csv` gives left and right spin endpoints in millionths and six gain–loss pairs in hundred-thousandths. In `data/verified.txt` each row is `l h g d`. The exact floor is $909(968g-1000d)/10^{11}$. The final column of `data/rows.md` uses the earlier, weaker comparator `data/final.txt`. Every comparator row must be present.
* `logs/alpha`, `logs/beta` and `logs/gamma` denote three runs at both 256 and 512 bits. The first uses arm64 and the other two use x86-64. The first two share the gain table in `data`. The third uses the second full calculation in `unshared`. The disjoint loss shards together give one full calculation per precision. `ledger.py` parses interval endpoints as fractions, reintegrates 34 frequency intervals per cell, checks loss rounding and compares the results with the CSV and Lean rows.
* `angular.py` uses the minimum of all four gain tables and verifies all 16 lower bounds. For each precision, 339 of 1,282 prices differ by at most $10^{-14}$. `heat.py` reads `schedule` as proposed parameters only and independently checks the 16 loss ceilings. Both paths use the common radial enclosures. The base loss array has ten fallback entries. In the upper array 704 entries are computed and 176 receive the thermal bound by design.
* `src/exterior.py` gives $\Gamma>0.98792242$ on the credited rectangle. The reciprocal-coordinate Riccati calculation in `reciprocal.py` gives $\Gamma>0.98958032$. The tangent estimate in `lean/Exterior.lean` yields at least 0.9878 and the gain uses only 0.968. The flux normalization uses [Teukolsky, Eq. (4.9)](https://doi.org/10.1086/152444) with $Q-6$ and [Teukolsky and Press, Eqs. (4.12b), (4.30), (4.44) and (5.8)](https://doi.org/10.1086/153180).
* `frobenius.py` matches two series for the linear **interior** equation. The 33 points include 21 comparisons with finite prices and 12 diagnostics in fallback boxes. They sample the radial solver. A single point does not certify a box.
* `receipts` contains the independent enclosures, compilation records, numerical and mutation tests. Intentional failures in the negative tests must be followed by the corresponding rejections. Machine names have been replaced by run labels.

## Independent reconstructions

Run each command from the archive root. The programs fail on a violated bound. Expect small variations in the printed radii with the arithmetic library and architecture.

```sh
python3 angular.py
python3 heat.py
python3 reciprocal.py 512
python3 frobenius.py
python3 src/exterior.py 256
python3 src/exterior.py 512
```

The following operations write into the extraction. Use a disposable copy for each test. `bash negative-tests.sh` also recomputes symbolic residuals, the integration plan, trial inequalities and both assemblies. It changes the comparator and three other records one at a time to test rejection. `bash src/bench.sh` is a short order comparison. It is separate from the proof run.

## Rebuilding the numerical evidence

Use FLINT development headers and a C++17 compiler. The commands below run the full layer calculations, then the radial tables, then both assemblies. Set `LD_LIBRARY_PATH` or the compiler search paths if FLINT is installed outside the system directories. In a separate fresh extraction run the following Bash commands.

```bash
set -euo pipefail
source env.sh
bash src/prepare.sh
for t in gaintm dtab; do
  c++ -std=c++17 -O3 -DNDEBUG -pthread -DND=4 $extra "src/$t.cpp" -lflint -o "$t"4
done
bash src/layers.sh
bash src/guard.sh
bash cppcheck.sh
mkdir original
cp data/{gain,d,x}{256,512}.txt original/
names=(alpha beta gamma)
for part in 0 1 2; do
  bash src/boxes.sh "$part"
  cp results/{d,x}{256,512}.txt "logs/${names[$part]}/"
done
for p in 256 512; do
  ./gaintm4 "$p" 0 1 <data/gain.rows >"data/gain$p.txt"
  bash src/cross.sh "$p" >"results/cross$p.log"
  bash src/run.sh "$p" >"results/run$p.log"
done
python3 ledger.py results
python3 compare.py
```

The three parts select disjoint row indices. To distribute them, return the four output files from each part to its indicated directory before assembling. `src/collect.py` restores the original order. `compare.py` measures price differences against `original`. The strict acceptance test for the published integers is `ledger.py results`. The sanitizer comparison covers samples of each expensive stream and the complete small-parameter tail. The separate guard build tests denominators and fallback paths. `bash heat-inputs.sh` regenerates the proposed schedule from the 256-bit calculation. The optional queue scripts in `src` use existing progress logs and are unnecessary with the sequential commands above.

## Lean

Use Lean 4.37.1 (commit `6be762c4573d467cf3159beda61a8e74cc269a36`) and a Lake project with prebuilt mathlib at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf` and its dependencies under `.lake/packages`. Set `MATHLIB_PROJECT` to the absolute path of that project. Use a path without spaces. The archive contains only sources and transcripts for this part. In a fresh copy run

```bash
(cd lean && bash replay.sh)
python3 leanlog.py lean
```

The 28 inherited modules precede `Analytic`, `Exterior`, `Budget`, `Certificate` and `Unified`. Inspect `Polar.Evidence` for the premises, `Polar.fromPanels` for the upper input, `Polar.sharpened` for the two exact floors and `Polar.positiveThroughout` for the global result. Among 122 additional theorems, five have no axiom dependencies and the rest use only propositional extensionality, classical choice and quotient soundness. Three linter warnings remain in the inherited sources. The mutation checks compile positive controls, require errors within all 52 changed theorem spans and reject ten further changes and four injected proof defects. The tests do not formalize the physics or the interval arithmetic implementation.

