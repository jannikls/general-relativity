# Quadrupole signs and tidal heating in gravitational-wave data

Jannik Schilling · Independent researcher · janniklschilling@gmail.com

These files support a conditional test of the twisted Bianchi–Dibitetto–Morales–Ruipérez rotating family ([construction](https://arxiv.org/abs/2504.12235), [Bianchi–Lochet–Panella moments](https://arxiv.org/abs/2611.39975)). The reduced frame, positive mass, nonzero angular momentum and positive rotation scale squared are essential. In the formal fixed-gap slow limit, D = κ_Q − 1 = −(1+3x)/(4x³) < −1. The image of this function need not be realized at fixed global identifications. [Heidmann, Pani and Santos](https://arxiv.org/abs/2510.05200) give a different construction with a regime of opposite mass-quadrupole sign.

## Reproduction

Unpack in a clean, writable Linux directory. Verify the ZIP against the companion checksums first. Use Bash, GNU core utilities and Python 3.12.3. All commands below run from the unpacked root. The first two only require checksums and the Python standard library.

```sh
bash replay.sh verify
bash replay.sh check
```

For numerical replay, install the packages in requirements.txt in an isolated environment. The reference platform is x86-64 Linux. The LALSuite distribution supplies both waveform and detector functions. Use one numerical thread throughout.

```sh
python -m pip install -r requirements.txt
bash replay.sh science
PYTHONOPTIMIZE=1 bash replay.sh science
PYTHONOPTIMIZE=2 bash replay.sh science
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLINT_NUM_THREADS=1
python -B src/controls.py
```

Science regenerates the algebra, interval and detector calculations, compares their bytes, and regenerates the SVG from the supplied integer histogram. The separate controls run ordinary, optimized and doubly optimized interpreters in disposable copies. Expect 84 rejected alterations and 18 clean controls, followed by 18 targeted input rejections. Mock metadata in the latter exercise only the checks preceding rejection of a deliberately wrong first archive. Evidence includes the original successful rejection transcript and input receipt with portable file names. Some faults fail immediately on a digest. The guards cover the declared files and environment. Differences in builds or formatting can also trigger a mismatch. Review the inputs before interpreting such a failure. The PSD routines always run before their return codes are checked.

For an optional full posterior replay use `bash replay.sh data` with curl, network access and room for over 8 GB of external files. It also runs science. To use a cache, place the first nine files listed in evidence/sources.tsv beside replay.sh under the names in its first column. If rate-limited, use the corresponding record's Files tab for the same payload. URLs, sizes, SHA-256, record IDs and Zenodo MD5 values are checked as applicable. Current API metadata must agree on the payloads. The three historical JSON byte strings are unavailable. Bibliographic PDFs are pinned for reference and skipped by the posterior reader. No third-party notebook, pickle or script is executed. New outputs are written at the root, leaving evidence unchanged. Use a fresh extraction for each independent run.

For a separate formal replay, use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36). Set MATHLIB_PACKAGES to the parent of the built mathlib checkout at 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf and its built package dependencies, with Lean on PATH. Run `bash replay.sh lean`. The driver compiles Gap.lean afresh, checks 79 distinct axiom reports, then demands unsolved False goals for all 20 specified counterclaims collectively and separately. The temporary proof directory is removed on exit. No compiled proof objects are distributed.

## Reading the evidence

- evidence/lean.log and lean-isolated.log record the collective and individual runs. The only dependencies reported are propext, Classical.choice and Quot.sound. The proofs concern algebra, inequalities, continuity and consequences of specified inputs. The metric, identification lattice, static Love inputs, retarded response, waveform, measurements and statistical inference lie outside them.
- exact.log records 1,023 rational points, symbolic checks and inverse brackets. Three arb-*.log transcripts each cover 8,036 finite checks at 256 and 512 bits. Interval overlap tests consistency. Continuum claims use analytic arguments. inputs.txt identifies the inherited theoretical notes by digest and subject. Their assumptions are stated in the paper.
- highspin.log gives GW241011 counts, exact stored-weight sums, marginal summaries and related resamples. In the precessing two-parameter array 212/6,827 rows have D₁ < −1 and all have D₂ ≥ 42.74958081. Their primary spins run from 0.6415921460496714 to 0.876082359035029. The joint count is zero. hist.tsv and diagnostic.svg show unweighted bins, with the secondary threshold inside a bin. Use the original columns for that cut.
- events.tsv has 34 analyses, including overlapping events. population.tsv separates population and hypermean draws. common.tsv gives 15 common-value fits and slice.tsv gives 30 restrictions. catalog.log records the estimators. Samples use four-dimensional Kerr-parameterized waveforms and a flat event prior on [−500,500], missing 0 < x < 0.0856574714876… in the formal inverse. The catalogs have different effective-spin and inspiral cuts. Keep the 13 GWTC-3, 15 Phenom and 6 EOB analyses separate. All sample results depend on selection, priors and waveform. They yield no calibrated exclusion or abundance.
- fisher.tsv contains all 51 local detector designs. rational_fisher.tsv contains the exact projected entries for three finite binary64 designs. A zero spin pair makes D unidentifiable. Infinite errors and undefined entries are deliberate. fisher.log gives noise hashes and numerical comparisons. No forecast supplies a source-independent exclusion. The off-resonance conservative cap proof and a zero binary absorption prescription are distinct.

## Public inputs and changes

The LIGO Scientific Collaboration, Virgo Collaboration and KAGRA Collaboration (LVK) produced the data. Use the version-specific records [GWTC-3](https://doi.org/10.5281/zenodo.7007370), [GWTC-4.0 II](https://doi.org/10.5281/zenodo.21403342) and [GW241011 and GW241110](https://doi.org/10.5281/zenodo.17343574), with [LIGO DCC P2100456-v2](https://dcc.ligo.org/LIGO-P2100456/public) and [P2600129-v2](https://dcc.ligo.org/LIGO-P2600129/public). See also [design curves P1600143](https://dcc.ligo.org/P1600143/public). LVK data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) subject to individual exceptions. Third-party material retains its own terms. Only derived summaries, checks and newly drawn graphics are included. Changes include column selection, weighting, binning, smoothing, prior transformations, counts, quantiles and reformatting. There is no new strain analysis or implied endorsement.

evidence/sources.tsv lists 25 immutable SHA-256 pins (four Zenodo data files, two DCC files and nineteen paper PDFs). The three Zenodo API JSON digests are **historical snapshots** of mutable metadata. Do not use them to attest current bytes. The two HDF5 member hashes are in highspin.log. No original data archive or journal PDF is redistributed.

## Independent checks

After science, use the same numerical environment and thread limits for the following checks.

    python src/math_ref.py
    python src/design.py

The symbolic cross-check uses mpmath (a dependency of SymPy) for inverse comparisons. The design check rebuilds the whitened arrays, uses QR on their original columns and eliminates nuisance directions by exact rational Schur complements on a common dyadic lattice. See evidence/math_ref.log and evidence/design.log. After data, run the second posterior reader with

    python src/posterior.py catalog spin

It checks the input archives, all 34 event summaries, six hierarchy rows, 15 products, 30 slices and the GW241011 component histogram against the stored results. See evidence/posterior.log. These checks use the same scientific assumptions and external data as the main calculations.

## Provider acknowledgments

This research has made use of data, software and/or web tools obtained from the Gravitational Wave Open Science Center (https://www.gw-openscience.org/), a service of the LIGO Laboratory, the LIGO Scientific Collaboration and the Virgo Collaboration. LIGO is funded by the U.S. National Science Foundation. Virgo is funded, through the European Gravitational Observatory (EGO), by the French Centre National de Recherche Scientifique (CNRS), the Italian Istituto Nazionale della Fisica Nucleare (INFN) and the Dutch Nikhef, with contributions by institutions from Belgium, Germany, Greece, Hungary, Ireland, Japan, Monaco, Poland, Portugal, Spain.

LIGO Laboratory and Advanced LIGO are funded by the United States National Science Foundation (NSF) as well as the Science and Technology Facilities Council (STFC) of the United Kingdom, the Max-Planck-Society (MPS), and the State of Niedersachsen/Germany for support of the construction of Advanced LIGO and construction and operation of the GEO600 detector. Additional support for Advanced LIGO was provided by the Australian Research Council. Virgo is funded, through the European Gravitational Observatory (EGO), by the French Centre National de Recherche Scientifique (CNRS), the Italian Istituto Nazionale di Fisica Nucleare (INFN) and the Dutch Nikhef, with contributions by institutions from Belgium, Germany, Greece, Hungary, Ireland, Japan, Monaco, Poland, Portugal, Spain. The construction and operation of KAGRA are funded by Ministry of Education, Culture, Sports, Science and Technology (MEXT), and Japan Society for the Promotion of Science (JSPS), National Research Foundation (NRF) and Ministry of Science and ICT (MSIT) in Korea, Academia Sinica (AS) and the Ministry of Science and Technology (MoST) in Taiwan.

This material is based upon work supported by NSF's LIGO Laboratory which is a major facility fully funded by the National Science Foundation, as well as the Science and Technology Facilities Council (STFC) of the United Kingdom, the Max-Planck-Society (MPS), and the State of Niedersachsen/Germany for support of the construction of Advanced LIGO and construction and operation of the GEO600 detector. Additional support for Advanced LIGO was provided by the Australian Research Council. Virgo is funded, through the European Gravitational Observatory (EGO), by the French Centre National de Recherche Scientifique (CNRS), the Italian Istituto Nazionale di Fisica Nucleare (INFN) and the Dutch Nikhef, with contributions by institutions from Belgium, Germany, Greece, Hungary, Ireland, Japan, Monaco, Poland, Portugal, Spain. KAGRA is supported by Ministry of Education, Culture, Sports, Science and Technology (MEXT), Japan Society for the Promotion of Science (JSPS) in Japan, National Research Foundation (NRF) and Ministry of Science and ICT (MSIT) in Korea, Academia Sinica (AS) and National Science and Technology Council (NSTC) in Taiwan.


