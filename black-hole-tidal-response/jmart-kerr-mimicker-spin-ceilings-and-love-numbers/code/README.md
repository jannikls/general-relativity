# Sharp Spin Ceilings, Multipolar Dichotomies, and Enhanced Gravitational Tidal Love Numbers of Four-Dimensional Horizonless JMaRT Solitons

Jannik Schilling · 31 December 2026

This companion contains the mathematical inputs, source code, Lean proofs, numerical enclosures, negative controls and print checks for the paper. The separate source distribution includes the typeset figures and bibliography. The signed conventions and scope of the computations are in [CONVENTIONS.md](CONVENTIONS.md).

## Map of the calculations

| Question | Computation | Archived results |
|---|---|---|
| Spin suprema and smooth approach paths | [Spin](lift/lean/Spin.lean), [second derivation](independent/algebra.py) | [formal queries](records/proofs/combined.log), [limits](records/alternate/algebra.log) |
| Translation, scalar tail, lattice and floor | [metric and series](multipoles/src/exact.py), [binary.py](multipoles/src/binary.py), [reductions](multipoles/src/reduce.py), [extensions](multipoles/src/extensions.py), [Crown](multipoles/lean/Crown.lean) | [exact](records/symbolic/scalar-exact.log), [binary](records/symbolic/scalar-binary.log), [floor](records/symbolic/scalar-extensions.log), [series](multipoles/src/pairs.csv) |
| Charge orbit and tidal weights | [orbit](tides/src/orbit.py), [bounds](tides/src/envelope.py), [Maxwell seed](tides/src/bolt.py), [Cert](tides/lean/Cert.lean) | [projection](records/symbolic/tidal-orbit.log), [brackets](records/alpha/moments-512.log), [tidal enclosures](records/alpha/tides.log) |
| Three boundary problems | [seed extraction](lift/src/seed.py), [linear systems](lift/src/love.py), [readout](lift/src/readout.py), [ambient solve](independent/boundary.py) | [systems](lift/data/systems.json), [ranks](records/symbolic/love.log), [ambient solution](records/alternate/boundary.log) |
| Field equations | [rational identities](lift/src/identities.py), [local reconstruction](lift/src/lift.py), [coefficient arithmetic](lift/src/taylor.py), [component calculations](lift/src/check.py), [second calculation](independent/field.py) | [exact](records/symbolic/exact.log), [balls](records/alpha/fields.log), [two bases](records/alternate/field.log) |
| Phase | [source tensors](tides/src/flux.py), [phase comparison](lift/src/phase.py), [harmonic polynomials](independent/radiation.py), [Numbers](lift/lean/Numbers.lean) | [flux](records/symbolic/tidal-flux.log), [phase](records/alternate/radiation.log) |
| Sensitivity and consistency | [proof controls](records/proofs/), [assertion controls](records/controls/run.log), [interval intersections](records/reconcile/compare.log) | [summary](records/reconcile/run.log), [print ledger](publication/tokens.tsv) |

## Reproduction

The commands below assume Bash, a case-sensitive filesystem and fresh, disposable extractions. Start at the top level. Use a separate extraction for each computational job. Jobs write to their working trees, including the directory named `results`. The shipped `records` directories are retained observations. Use `sha256sum -c SHA256SUMS` before making any changes. The manifest covers every other file in this distribution.

### Numerical and symbolic jobs

Use Python 3.12 with the versions in [requirements.txt](requirements.txt) for the full symbolic environment. The ball-only job requires python-flint 0.9.0 with FLINT 3.6.0. The stored numerical runs used single-threaded ball arithmetic on one arm64 and two x86-64 machines. Each directory name in `records` is a platform label or a calculation. The interpreter versions are recorded in the corresponding logs. No native build is required with matching wheels.

Run one job per fresh extraction. Redirect standard output and error into the results directory as `run.log`. For example, on a numerical worker run

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p results
bash numerical.sh > results/run.log 2>&1
```

| Command | Destination for the contents of results in a collection copy | Purpose |
|---|---|---|
| `bash numerical.sh` | `records/arm`, `records/alpha`, `records/beta` from three runs | Run all three precisions, solve all minors, check containment and altered fields |
| `bash symbolic.sh` | `records/symbolic` | Rebuild series, reductions, channels, flux, seed coefficients and systems. Check exact fields |
| `bash alternate.sh` | `records/alternate` | Reconstruct the constraints and field equations with separate routines and compare the phase |
| `bash controls.sh` | `records/controls` | Test all 22 primary modules under three optimization settings. Rebuild and compare the tidal proof fixtures |
| `bash proofs.sh` | `records/proofs` | Check the Lean modules and intentional failures with the environment below |

For a fresh collection replace each named result directory in a separate disposable copy with its new contents, including `run.log`. Run `bash reconcile.sh` there and inspect `results`. Running that last command directly on an extraction checks the shipped observations. It verifies the 42 changed tidal statements against the corresponding diagnostic ranges, intersects 199 sets of nine enclosures and checks field inventories. Actual timings and memory numbers vary. Use the original records to reproduce the publication ledger.

The 15 files matching `lift/data/seed*.json` are polynomial inputs. Their hashes are in `lift/SEEDS`. The regenerated files are `coef0.json`, `coef1.json`, `coef2.json` and `systems.json`. Both field implementations share the seed polynomials and transformation. The second boundary solve derives its own row selection. The historical [ancillary transcript](lift/log/ancillary.log) is retained as supporting material. Its exploratory scans are outside the replay targets. In particular a candidate dyonic inequality failed in 303 of 400 examples and is not used. The transcript checker checks the presence of the historical completion line. The separate seed hash check is against the distributed inputs.

### Lean job

Use Lean 4.37.1 installed through elan, GNU command-line tools and a prebuilt Lake project whose Mathlib dependency is at commit `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. Set `MATHLIB_PROJECT` to its absolute directory and leave `MATHLIB_PACKAGES` unset for the standard layout. The job uses the project's existing dependencies and compiles the positive modules in a fresh working directory.

```bash
mkdir -p results
bash proofs.sh > results/run.log 2>&1
```

The four positive files contain 111, 113, 71 and 49 theorems. One joint import asks for all 344 axiom lists. Only `propext`, `Classical.choice` and `Quot.sound` occur. The extra declaration inventory in the tidal suite repeats the positive declarations for standalone diagnostics. Count them only once. The changed statements and six additional challenges are supposed to fail. The release includes the corresponding diagnostics. The other changes split into 40 scalar and geometric, 42 tidal and phase, and 41 arithmetic examples. Formalization covers the listed statements under their explicit hypotheses. It does not derive all physical equations from an action or prove a global matching theorem.

### Manuscript and figures

Run pdfLaTeX, BibTeX on `manuscript`, then pdfLaTeX three more times in a fresh extraction of the source distribution. TeX Live 2022, REVTeX 4.2, Palatino and mathpazo were used. The sources in [figures](figures/) are standalone pdfLaTeX jobs using TikZ. The paper consumes the three resulting vector PDFs directly. Two isolated builds of the submitted sources gave identical bytes, including one regenerating the bibliography without the supplied typeset file. [File hashes](publication/files.sha256) identify the manuscript and its source archive.

For the printed numbers use Poppler 26.12.0 and the unmodified records. With the PDF one level above the extraction, run

```bash
pdftotext -raw ../manuscript.pdf extracted.txt
python3 -B publication/check_print.py extracted.txt
```

The token ledger uses page, line and one-based character column after Unicode compatibility normalization. Digit groups joined by decimal points form one token. A sign, a power of ten and the mantissa are also checked together for the reported field bounds. The checker recomputes headline values, checks signed groups, reconciles the bibliography and compares the entire ledger. Entries marked as corpus tokens confirm the exact occurrence of an integer in the mathematical sources or results. They include formula indices, small constants and superscripts joined by extraction. This lexical check is distinct from a proof of an equation. Pagination, labels, external observations and literature coordinates are separate categories. Other text extractors or versions may segment a formula differently.
