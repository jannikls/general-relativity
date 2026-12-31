# Computational supplement

Jannik Schilling, *Tail-bounded continuum sign changes and the near-extremal inner-horizon limit for coupled graviton–photon perturbations of four-dimensional Reissner–Nordström black holes*.

## Read the evidence

Start in the extracted directory containing src, data, logs and checks. The core manifest lists 180 files. The supplementary manifest covers the core manifest and the contents of checks, excluding its own digest file. Obtain the ZIP digest independently of the extracted tree. These commands use Python 3.12 with python-flint 0.9.0. The optional symbolic check also needs SymPy.

```sh
shasum -a 256 -c SHA256SUMS
shasum -a 256 -c checks/SHA256SUMS
python3 -B src/verify.py
python3 -B checks/compare.py
python3 -B checks/symbolic.py
```

Compare with logs/verified.log, checks/compare.log and checks/symbolic.log. Use assertions. The reduction verifies saved enclosures. The independent comparison reads the replay files, checks all raw overlaps, recomputes both interval columns from decimal rationals, checks coverage and compares direct and reduced point quadratures. The [enclosures](enclosures.md) use the complete decimal strings before rounding. The short output of the ball reduction is coarser.

The [provenance table](provenance.tsv) maps each public core path to its three digests in order of preparation. The input and corrected manifests have SHA-256 digests `930d68891b49741b08e5bbe5e5273fe1bbd97aa76db2867f6e00e378dc3325c2` and `f31d60b5d9426d148ca79e90d5d09c0c09dbf439e6224a877f394de62c19c54b`. Eleven files and the manifest changed in the correction. Public presentation then used neutral series labels, portable formal-library paths, a descriptive single-peak routine name, revised instructions and additional real-step justification. All 144 numerical data files retain their original bytes. The release includes the corrected logic directly.

## Regenerate separately

The shell drivers assume a fresh disposable working copy per invocation. Several create executables, temporary input lists and output directories. Use Bash, GNU C++17, FLINT with Arb, and for the independent checks libquadmath, MPFR and GMP with development headers. Run the scripts from the extracted root. Store stdout outside that copy. The partitioned calculation uses multiple processes on Linux and a three-worker standard-thread driver for series A. Reduce worker counts for smaller machines. Never replace the reference files until comparisons have been made.

* Run `bash checks/replay.sh seriesA`, and repeat in fresh copies with arguments seriesB and seriesC. The A configuration accepts the package manager's standard include and library directories on macOS. A line starting with @ introduces a named group in the corresponding raw file. The job computes the two angular precisions and both moment tests for each series, distributing the panel files among them. Run `bash checks/edgesA.sh` separately to obtain matchedges.raw for the three broad samples.
* Run `bash checks/strong.sh` for strong.raw. The higher-degree 512-bit variant shares the main solver. All 885 intervals overlap the originals, and 883 have smaller radii.
* Run the scripts reciprocal.sh, refine.sh, octave.sh and mp.sh in checks for the corresponding raw files. Each row gives charge, angular index, channel, octave, Gauss order, reduced and direct estimates, maximum weighted density discrepancy and maximum absolute current residual. The early point runs miss some small target intervals. The final comparison uses 112 nodes outside octave 11 and 160 nodes with 224-bit MPFR for all 90 retained panels on octave 11. All 882 point comparisons pass. These are diagnostics without an independent radial truncation bound.
* Generate the independent angular and finite-mode estimates with the following command and save stdout as budgets.raw. The order of charge groups is immaterial.

```sh
cat src/charges.txt src/more.txt | LC_ALL=C sort | while read -r q n
do
  python3 -B checks/budgets.py "$q" "$n"
done
```

* Run `bash checks/limit.sh` to reproduce limit.log. The first six columns give the negative base-ten logarithm of the gap variable d, multipole, Gauss order, reflected intensity, scaled transmission at unit scaled frequency and partial scaled component. The summary combines the two leading modes over scaled frequencies from zero to twelve. This diagnostic cannot fix an onset charge.
* To reproduce the negative tests, make a disposable copy of the release using a directory created by `mktemp -d /tmp/rnpress.XXXXXXXX`. The two drivers require this scratch prefix. Run `python3 -B checks/mutants.py patched` and `python3 -B checks/solverfaults.py` in separate disposable copies. Remove each scratch copy afterwards. The first driver restores files between tests. It records both the trusted-manifest result (20 of 20 rejected) and the experiment with a rewritten digest (18 of 20). The second recompiles one panel for a control and seven faults. The clean interval overlaps and the seven altered intervals are disjoint. See corruptions.log and solverfaults.log. Formal driver instructions and coverage are in [the verification record](../BREAKER.md).

## Printed numbers and figures

The expected manuscript PDF digest is `844aa3db538925b03a368d6aac8d4cec9b7715ffc9afec17a87cf10c4efe7925`. With the paper and extracted typesetting source alongside this release, adapt these relative paths to their locations.

```sh
pdftotext -raw ../manuscript.pdf ../print.txt
python3 -B checks/verify_print.py ../print.txt ../paper/manuscript.tex ../paper/references.bib
```

The ledger records all 2,321 numeric occurrences (260 distinct tokens) in raw Poppler 26.12.0 reading order, with one-based page, line and character column. A token is a maximal digit string with any internal dot-separated digit groups. Exponents that extraction joins to their bases remain joined in the ledger. Arithmetic checks parse the signs and exponents separately for the reported intervals and costs. The program checks the bracket orientations, widths, plotted endpoints, 18 enclosures and 36 cost inequalities against the underlying files. It also checks the moment and exterior-power identities, test counts, rounded examples, comparison thresholds and reference digits. Ordinary equation constants, indices, page numbers and literature values are checked as typesetting and source data. The ledger is a transcription check and does not formalize the analysis. Poppler versions with different spacing or reading order may give a different positional ledger.

For the three figures use pdfLaTeX on signs.tex, paths.tex and spectrum.tex from checks/figures with an external output directory. The other two TeX files are common inputs. The spectrum is sampled from the two closed formulas in the paper at spacing 1/50 in scaled frequency. The sign plot uses primary enclosures. All figures use vector paths and embedded type. The paper was built with pdfTeX 1.40.24, TeX Live 2022, REVTeX 4.2, Palatino and Math Pazo. The source bundle includes the bibliography style, bibliography database, generated bibliography and figure PDFs. Run pdfLaTeX, BibTeX on manuscript, and pdfLaTeX until references settle.
