# Static tides of topological stars and relativistic fluids

Jannik Schilling · 31 December 2026

This archive accompanies *Exact electric tidal zeros and magnetic running on five-dimensional topological stars and a causal lower bound for four-dimensional fluids*. The main text contains the proofs and bibliography. The notes here link the mathematics to the programs.

- [Scope and exclusions](SCOPE.md)
- [Five-dimensional electric solutions](TOPOLOGICAL_STAR_5D_GRAVITY.md)
- [Axial logarithms and finite part](MAGNETIC_RUNNING.md)
- [Fluid comparison and the three examples](FLUID_VS_ANISOTROPY.md)
- [Verification map and negative tests](PROOF.md)

The neutral scalar result is due to [Bianchi, Di Russo, Grillo, Morales and Sudano](https://arxiv.org/abs/2305.15105). [Dima, Melis and Pani](https://arxiv.org/abs/2406.19327) developed the coupled framework, including the later [nonradial analysis](https://arxiv.org/abs/2502.04444). The electric result here selects a smooth five-dimensional cap in the static sector and separates the independent decaying branch by radial continuation. It implies no dynamical stability. For a numerical study of the fluid gap using a particular stiff sequence see [Russo and Urbano](https://arxiv.org/abs/2512.19519).

## Reproduction

Use an unpacked, fresh working copy. Verify the internal manifest before generating new files. All paths below are relative to the archive root. The manifest covers every distributed file except the manifest itself. Only source and plain-text records are distributed. Use Bash, Python with SymPy 1.14.0 and python-flint 0.9.0, and a Lean 4.37.1 Mathlib environment for the formal components. The numerical calculations require Python assertions. There is no need to run calculations concurrently.

~~~sh
shasum -a 256 -c SHA256SUMS
export PYTHONDONTWRITEBYTECODE=1
python verify_records.py
python negative_tests.py
~~~

The record checker validates the run plan, outer intervals, counts, scales, overlap and root signs. Its plan is specific to these six runs. Matching the archived output is a consistency test. The complete result also requires the analytic majorants and the live calculations.

### Symbolic identities

~~~sh
set -e
python tensor.py electric
python tensor.py odd
for program in frame running fluid matter independent
do
  python "$program.py"
done
python make_jets.py > regenerated.lean
cmp regenerated.lean Resonance.lean
~~~

The tensor run can take several minutes. The symbolic residual calculation in independent.py also compares the matrices with logs/running.log. Run only on a trusted, verified copy. The files in logs/ use the corresponding program or sector names.

### Real balls

~~~sh
set -e
for bits in 256 512
do
  python cover.py "$bits"
  python roots.py "$bits"
done
python continuous.py
python cross.py
~~~

The historical execution labels A, B and C distinguish an arm64 machine and two x86_64 machines. For the two primary programs an optional second argument sets the label printed in the header. The cover obtains the architecture from the platform. Each run uses one FLINT thread. Compare the body of each result with the record at the corresponding precision. The combined [replay record](logs/replay.log) summarizes exact comparisons including headers, followed by the SymPy version and the symbolic output comparisons.

The decimal balls in the logs include printing uncertainty. The units are the cap radius for the magnetic entry and the stellar radius for the two four-dimensional zeros. The scale is a length in the logarithm. The two ordinary source coefficients at resonance are set to zero. A repeated match at twelve ratios uses one displaced matching radius. The grid calculation supplies the continuum proof.

For reproducible negative testing the root transcripts retain a numerical control at compactness 177/500. The field called old evaluates the exterior formula on a prescribed test deficit (8/2349)(9C/4)^29. The field called new evaluates the analytic floor in the paper. Their ratio is a regression test only. It has no interpretation as a comparison with an extremal equation of state. The independent computation uses a positive exterior integral series.

### Lean

The recorded compiler commit is 6be762c4573d467cf3159beda61a8e74cc269a36 and the Mathlib revision is 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. In a clean directory containing the two Lean files and three shell scripts, set MATHLIB_DIR to the path of a built matching Mathlib working tree.

~~~sh
set -e
export ELAN_TOOLCHAIN=leanprover/lean4:v4.37.1
export LEAN_PATH="$(cd "$MATHLIB_DIR" && lake env printenv LEAN_PATH)"
bash check_lean.sh
bash mutate.sh
bash jets.sh
~~~

Use a new working directory for another mutation run. The scripts generate intermediate files there. The kernel checks 80 component theorems with only the three standard axioms listed in logs/lean.log. The generator, tensor reduction, regularity arguments and interval programs are external to the kernel.

### Printed numbers and figures

The figures directory contains editable vector paths and labels in TikZ. From that directory run pdflatex on cap.tex, magnetic.tex and fluid.tex individually. The plots illustrate the Killing norms and normalized associated solutions, flux tile bounds with twelve samples and three scale traces, and the barrier derivative and anisotropic pressures. The plotted vertices are for visualization. Use the records for numerical values.

For the article unpack the separate submission source archive. The reference build uses pdfTeX 1.40.24 from TeX Live 2022 with REVTeX 4.2, mathpazo, Palatino and FPL. Run the following in the article directory.

~~~sh
set -e
pdflatex -halt-on-error manuscript.tex
bibtex manuscript
for pass in 2 3 4
do
  pdflatex -halt-on-error manuscript.tex
done
pdftotext -raw manuscript.pdf raw
~~~

From the certificate directory run the following with ARTICLE_DIR set to that build directory.

~~~sh
python verify_print.py "$ARTICLE_DIR"
~~~

The print check counts every occurrence of a digit run with optional dotted groups, including versions, page numbers, figure labels and bibliographic numbers. It reconciles body numbers in extraction order against the typeset source, treating floats separately and checking the full multiset of equation labels and references. It checks the printed coefficients and determinants against symbolic results, the tables and brackets against the interval records, and the constants, stress bounds and test counts against proof sources and logs. A formatting change or different text extraction order may require adapting this print-specific check. It measures numerical transcription and agreement with the records. It does not formalize the mathematics.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
