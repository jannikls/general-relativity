# Inner-horizon fluxes of four-dimensional Kerr–Newman black holes

**Jannik Schilling** · Research data and programs for *Near-extremal critical cones, latitude-dependent focusing and defocusing, and two-parameter inner-horizon quantum fluxes of four-dimensional Kerr–Newman black holes*.

## What is certified

The exact statements apply to a leading matched Einstein–Maxwell system with specified canonical weights, helicity averaging and a comparison prescription. With mass one, put d² = 1 − Q² − a², α = a/d, x = ω/d − mα, y = α², t = (3 cos²θ − 1)/2. The cone coordinate is λ = a/√(1 − Q²). The rotation-induced factor is (4/9)(4 − m²). For m = 1 the even product of the two spin-one harmonics is −√15 P₂/2. For |m| = 1 the interference is −3mαx P₂. The stationary twist contains −2aε²s(1 − c²). The equatorial polynomial at y = 1 equals −23/62370.

The four 55-place lower endpoints are stored as integers in cone/lean/Bounds.lean. Divide by 10^55 and add 10^−55 for the upper endpoints. Both inequalities are strict. The 66- and 100-place tests are in independent/data. The three numerical environments are identified by architecture and a run label. Numerical replication across environments shares physical assumptions and arithmetic libraries.

Two questions remain open for the full quantum flux. They are the construction of the coupled asymptotically flat comparison state and a uniform remainder estimate as d tends to zero. The finite-gap survey gives numerical evidence. Its finite balls omit discretization errors and infinite tails. The scalar pole and equator, the coupled sphere average and the neutral Weyl field have distinct observables.

## Contents

| Location | Role |
|---|---|
| phase/formal | 71 mean and connection statements, five scalar current statements, 34 edits |
| cone/lean | 135 statements, 44 passing controls and 44 altered declarations |
| independent/Bridge.lean | Four agreements between the two descriptions and four exact negations of altered coefficient equalities |
| phase/src | Scalar, separated spin and axial ball solver, coupled propagation, column contractions, slow-rotation drivers and mean coefficient calculation |
| cone/src | Angular and radial algebra, latitude and neutral-field polynomials, stationary metric, projected columns and finite spherical tests |
| phase/evidence and cone/evidence | Kernel transcripts, signed brackets, finite data, convergence and failure records |
| independent | Compact-radius derivation, lowered curvature, differentiated thermal moments, integer signs, direct Arb search, direct integration and a second finite solver |
| independent/data | Reproduction outputs, including numbers.tsv and paper-values.txt |
| figures.py | Vector figures for the paper. The two SVG files elsewhere are additional diagnostic plots. |

A plain-text SHA256SUMS covers every other file in this directory. Use a fresh extraction for any program that produces files. The archive has no compiled dependencies. The following commands assume Bash and a Python environment with Python 3.12, python-flint 0.9.0 with FLINT 3.6.0, SymPy and mpmath. Compiled calculations use C++17. The direct Arb program needs the FLINT, GMP and MPFR headers and libraries. The driver tests use a Linux toolchain and GNU sed. Some calculations are expensive.

## Verification

Run the following from the extraction root. The first two commands check the manifest against the files and the complete collection, respectively. The second command assumes a tar stream of ordinary files and directories only.

```sh
shasum -a 256 -c SHA256SUMS
tar cf - . | python3 -B -O phase/src/seal.py --verify
bash check.sh
bash replay.sh
bash test_guards.sh
bash test_drivers.sh
```

The check script joins the source and transcript files in temporary directories, tests the paired grids, regenerates the formal bracket source and the control modules, and checks the signed endpoints. The replay script computes the leading roots and stationary tensor tests at both precisions and compares an independent digit search. The last two scripts test deliberate corruptions and invalid driver inputs. Failures inside the negative tests are expected. Successful scripts return zero. Some direct transcript comparisons depend on the indicated software versions.

To repeat the proofs use an existing build of Mathlib compatible with Lean 4.37.1. Set MATHLIB_HOME to its absolute project directory. Install the matching toolchain with elan and run the following in a disposable copy.

```sh
bash proofs.sh
cp output/{base.log,broken.log,mut.txt,scalar-lean.log,spans,p-negative.log} phase/evidence/
cp output/{lean-*.log,controls.log,mutants.log,c-negative.log} cone/evidence/
cp output/bridge.log independent/data/
bash check.sh
```

The proof harness writes results to output and creates temporary modules near their imports. The accepted sources use only propext, Classical.choice and Quot.sound. All 211 named results have axiom reports. The eight joint declarations are additional. Of 82 rejected edits, 78 come from the two mutation lists and four from direct changes in proofs.sh. Individual failures in the negative transcripts must be read with their declaration spans. A proof failure by itself does not establish a negation.

## Independent reconstructions

In a fresh copy run the following. The last two commands compile and run the numerical connection and axial derivative controls. The latter uses phase-dependent steps. The operator implementation uses three C++ threads.

```sh
cd independent
python3 -B -O leading.py
python3 -B -O metric.py
python3 -B -O independent.py
c++ -O2 -std=c++17 arb.cpp -o evaluate -lflint -lmpfr -lgmp
./evaluate <coeffs
python3 -B -O direct.py
bash control.sh
bash adaptive.sh
```

The four columns in data/coeffs use increasing powers, preceded by a sector label and length. For any proposed rational endpoint A/B evaluate the degree-N homogeneous polynomial with terms c_j A^(2j) (B² − A²)^(N−j). This integer sign check is independent of root approximation. The unfurled thermal quadrature in direct.py reads the 66-place endpoints in data/arb.txt and tests both signs.

## Finite data

In phase/src use “bash grid.sh 1”, “bash repeat.sh 1 python3”, “bash revival.sh” and “bash extra.sh” to reproduce the finite ball series. A row is keyed by precision, field or angle, charge, spin, angular cutoff, Gauss nodes, Taylor order and azimuthal cutoff. The following fields give the mode count, C, estimated arithmetic accuracy and elapsed time. The order and timing of rows can change. One set of grids was replayed in preparing this edition. The other two grid sets are comparison records. All three leading cone and stationary runs were repeated.

The main 37 settings have 36 resolved pairs. The equator at (Q,a) = (0.98,0.1989) is nonfinite at 256 bits and positive at 512 bits. The enlarged grid also fails at 256 bits at (0.965,0.262) and resolves positive at 512 bits. Both failures are retained and neither point enters a revival pair. The unstable extended-tail neutral results and low-resolution rotating runs are sensitivity tests only.

For the other finite calculations use the shell drivers beside their sources. In phase/src build.sh creates the separated and coupled executables. portable.sh prepares the radial header for the column and survey variants. In cone/src the input lists modes.tsv and projected.tsv provide the parameters for finite.py and projected.py. These comparisons use finite projections. The two spin derivatives share a radial propagator. Individual high-precision propagation paths that recenter their values give numerical results only.

## Typesetting and numerical ledger

The separate source archive includes the finished figures and bibliography. Use pdfLaTeX, BibTeX, then pdfLaTeX until references stabilize. The release was built with TeX Live 2022, REVTeX 4.2, Palatino and MathPazo. The three graphics can be regenerated by running figures.py from an empty directory with TikZ available.

For an extraction check set PAPER to the directory containing the unpacked sources and the corresponding manuscript.pdf. From this data root run the following in a disposable copy.

```sh
pdftotext -raw "$PAPER/manuscript.pdf" "$PAPER/raw.txt"
for f in latitude phase steps
do
  pdftotext -raw "$PAPER/figures/$f.pdf" "$PAPER/$f.txt"
done
python3 -B -O paper_values.py "$PAPER"
cmp numbers.tsv independent/data/numbers.tsv
```

The ledger records each sequence of digits with an optional fractional part, by page and ordinal. Poppler can join adjacent indices or superscripts. Whole signed table rows, directed bounds, exponent-bearing entries, exact rational vectors and independent numerical reductions are checked before token accounting. Figure labels are compared with the separate vector files. Formula indices, protocol constants, reference numbers, page numbers and bibliographic metadata are checked as structural content. The ledger checks printing and data consistency. It cannot certify an unproved physical input.

## Attribution

The phantom-gauge starting equations follow Mark, Yang, Zimmerman and Chen (arXiv 1409.5800, Appendix, Eqs. 9–14), with reversed frequency polynomial convention. Brown, Iliesiu, Penington and Usatyuk (arXiv 2411.03447, Eqs. 3.6–3.8) give the spherical 4/9, 4/45 and 16/45 factors. Perjés (1971) and Israel and Wilson (1972) introduced the stationary electrovac family. The scalar axis crossings were reported by Zilberman, Levi and Ori (arXiv 1906.11303) and Zilberman, Casals, Ori and Ottewill (arXiv 2203.08502). The spherical sign test concerns a specific use of the Dudley–Finley equations (1977, 1979). For separation and mode calculations see Hintz (arXiv 2609.33661), Destounis, Cardoso and Hintz (arXiv 2610.07142) and Saha and Silva (arXiv 2510.05354). The accompanying paper gives the full bibliography.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
