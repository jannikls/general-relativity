# Static quantum decoherence near Kerr black holes

**Jannik Schilling · Code and certificates · January 1, 2027**

This companion to *Static quantum decoherence near Kerr black holes* contains the calculations for the stationary radiative model, the table bodies used in the paper and the records of the checks. The paper states the physical assumptions in Sec. I B. A spin labeled 1 means a limit from below after extracting the stationary response.

## Reading the evidence

| Files | Content |
|---|---|
| `src/Cert.lean`, `src/mutants.psv`, `src/check-lean.sh` | 80 algebraic, inequality and limit theorems with paired controls and altered statements |
| `evidence/lean.log` | Dependency report for each named theorem, control result and expected diagnostics for the 28 rejected targets |
| `src/symbolic.py`, `src/algebra.py` | Transfer, projection, Green current, STF Hessian, sector strengths and minimum |
| `evidence/algebra-a.log`, `evidence/algebra-c.log` | Matching symbolic transcripts, including 34 independent groups with 109 residuals |
| `src/coefficients.py`, `evidence/coefficients.log` | Additional coefficient checks for the radial estimates, small-spin series, axial check and latitude polynomial |
| `src/arb_check.py`, `evidence/series-*.log` | Recurrence with ball bounds for both tails, two precisions per execution |
| `src/compare.py`, `src/newsum.py` | Strict record parser and independent hypergeometric sum with explicit Legendre polynomials |
| `src/poles.py`, `src/negative.py`, `evidence/verification.log` | Both pole amplitudes and reflected tensors, pairwise and independent comparisons, rounding tests and optimization tests |
| `tables.tex` | Identical copy of the input for Tables III, IV and V |
| `src/typeset.py`, `src/printed.py` | PDF numeral reconciliation and interval tests on the rendered values |
| `evidence/numerals.tsv`, `evidence/printed.log`, `evidence/build.txt` | Line-indexed numeral record, comparison results and document build record |

The series labels identify separate runs. Each record retains the system family, architecture, interpreter, arithmetic library versions, precision and thread count. Numbers in brackets are midpoints with outward error bounds. The row order is enforced by `compare.py`. In particular

- `modes` gives the axial and transverse dipole weights, then the three gravitational weights in increasing azimuthal order.
- `splits` gives the five rows of Table II followed by the oblique control in Sec. X B.
- `mid` gives the radial, polar, azimuthal and radial-polar entries at cosine 3/5.
- `absolute`, `ratios` and `SI` give pole axial, pole transverse, equator radial, equator azimuthal and equator vertical values. The absolute tensor is dimensionless.
- `floor` gives the two scaled quantities in Table IV. Each `tail` record bounds the absolute contribution of all omitted degrees to one tensor entry.

## Reproducing the numerical results

Use a fresh extraction. Check its files before writing any new data with `shasum -a 256 -c SHA256SUMS`. Python 3.12 with the versions in `requirements.txt` was used with FLINT 3.6.0. Use a binary wheel of python-flint. From the extraction root the following commands use an installed environment and a separate output directory. The supplied records remain untouched.

```bash
set -euo pipefail
py="$(command -v python3)"
mkdir replay
cp -R src tables.tex replay/
cd replay
mkdir evidence
for id in series-a series-b series-c; do
  for bits in 256 512; do
    RUN_ID="$id" "$py" -B -OO src/arb_check.py "$bits" >> "evidence/$id.log"
  done
done
"$py" -B -O src/symbolic.py
"$py" -B -OO src/algebra.py
"$py" -B -OO src/coefficients.py
bash src/reproduce.sh "$py"
```

For platform comparisons, perform each series on a separate system with its indicated identifier and collect the three resulting files. Repeating a calculation on a single system tests deterministic replay. Run labels alone cannot attest to distinct hardware. To compare the supplied data directly, copy the three original series into a fresh replay directory in place of the series loop. The negative tests write modified copies in the replay directory. The nine controls and 45 deliberate failures cover ordinary Python, `-O` and `-OO`. The unmodified programs use explicit checks in all three modes. At either pole the order-one angular limit includes the sign of the latitude cosine.

## Reproducing the formal checks

Use Lean 4.37.1, release commit `6be762c4573d467cf3159beda61a8e74cc269a36`, installed with elan. The script expects a built Mathlib checkout at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Set `MATHLIB_PKGS` to the absolute packages directory of the Lake project containing Mathlib and its built dependencies. From the extraction root run

```bash
set -euo pipefail
mkdir proof
cp src/Cert.lean src/mutants.psv src/check-lean.sh proof/
cd proof
export MATHLIB_PKGS
bash check-lean.sh
```

The runner reads the library objects, creates a new verification module and checks the ordered theorem names and dependency lists. It accepts exactly 28 positive controls and requires 28 compilation errors on the corresponding altered lines, including 26 false goals and two type mismatches. The expected failures appear in the transcript. The last line records overall success. Only the standard principles `propext`, `Classical.choice` and `Quot.sound` occur. The dependency package itself was prebuilt.

## Checking the paper

Build the companion source archive as described in the release README. Set `PAPER` to its absolute build directory, including the PDF, auxiliary file and source files. From the code extraction root run

```bash
set -euo pipefail
python3 -B src/typeset.py "$PAPER" > checked.tsv
cmp checked.tsv evidence/numerals.tsv
pdftotext -raw "$PAPER/manuscript.pdf" printed.txt
python3 -B -OO src/printed.py printed.txt > printed.log
cmp printed.log evidence/printed.log
```

The reference extraction uses Poppler 26.12.0. Other versions may group exponents or place line breaks differently. The inventory includes every decimal digit group, including page counters, equation labels, mathematical indices and bibliographic numbers. The typesetting check expands the source inputs, table macros and references, derives equation counts from the numbered displays, checks figure labels, and reconciles token multiplicities by section. The bibliographic record is checked in citation order. The per-line sequence is then compared exactly.

The scientific checks have a different scope. The rendered rate, ratio and scaled values are compared to the full serialized intervals in all six records. The independent computation checks the table source at both precisions. Exact zeros and units use the analytical symmetry or normalization together with containment. Tables I and II are reconstructed by arithmetic and tensor contraction. Cutoffs and verification counts use the execution logs. Parameters and reference locators are prescribed inputs. Algebraic identities use the symbolic and formal checks described in Sec. X. Token agreement alone cannot establish a physical premise.

## Figures

To regenerate the three included PDF figures, run `python3 src/plots.py` in a fresh copy of the extraction and then `pdflatex` on each of `sectors.tex`, `weights.tex` and `latitude.tex`. These drawings use TikZ and Palatino. The plotting coordinates are for display. The optional command `python3 src/figure.py > orientation.svg` produces a separate overview of the same analytic functions. Its reference digest is in the build record.

## Interpretation

The formal minimization begins with the specified second-order expression. The horizon state, constrained gravitational reduction, Maxwell completeness, interchange of the switched limit with an infinite sum and analytic error estimates are outside the kernel proof. Both numerical routes rely on FLINT. The SI examples assume a supported test charge, fixed inputs and asymptotic Killing time. They include no experimental uncertainty or environmental model.
