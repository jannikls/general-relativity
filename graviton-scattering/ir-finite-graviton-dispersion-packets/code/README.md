# Infrared-Finite Four-Dimensional Graviton Dispersion Packets, Cutoff Positivity Obstruction at Spin 64, Conditional Spin-Four Ceilings, and a Pole-Free Continuum Witness

Jannik Schilling · 31 December 2026

## What the record establishes

The signed kernel is the wide profile minus its narrow copy. Its Einstein pole response is exactly log(M/M_IR). At equal helicity, J = 64, y = 1, h = 1/2 and width ratio 1/16, the response on the cut is −1.744288593892444… × 10⁻⁵. The exact fraction is in evidence/exact.log. The moment projections in Sections IX and X of the paper use different hypotheses. The seven moving-threshold tests use the capped forward problem only.

The continuous band meets the two tested transfer identities and the forward equations. The stored rho0 is the equal density divided by its cap 2. The stored rho4 is the opposite density divided by its cap 1. The higher crossing condition fails strictly, with residual −1177.3451297679… in the paper’s normalization. The band is a witness about a restricted inference. The universal four-dimensional particle-tower theorem, the exact physical gravitational EFT island and a physical string kink remain open.

The four-dimensional pole logarithm, helicity waves and cutoff sign problem are due to Caron-Huot, Li, Parra-Martinez and Simmons-Duffin [Sections 2–4](https://arxiv.org/abs/2201.06602). Their [higher-dimensional paper](https://arxiv.org/abs/2205.01495) treats D ≥ 5. The capped two-channel geometry and zero-cubic maximum in this normalization, 0.33663653… rounded to 0.337, are those of Chiang, Huang, Li, Rodina and Weng [Section 4.3](https://arxiv.org/abs/2201.07177).

## Integrity and replay

Work from the root of a fresh disposable copy on a suitable compute machine for each command group. The perturbation suite temporarily changes files in that copy, restores them and verifies the checksums again. The package contains source and evidence only. No cluster access, external service or hardware identification is needed. The labels runA, runB and runC distinguish archived runs.

~~~sh
sha256sum -c SHA256SUMS
python3 -B src/check.py
python3 -B src/check_extra.py
~~~

Both standalone checks require enabled Python assertions. They validate common intervals and selected exact quantities, unique keys, precision blocks, log bounds, slice inequalities, threshold endpoints, both band solutions and proof records. Use the independent suite below to test all 308 quantities.

### Real balls

Install a C++17 compiler and development headers and libraries for FLINT 3 with Arb, MPFR and GMP. The driver compiles all three translation units and compares the output at both 256 and 512 bits, including the concatenated continuum records. It uses one FLINT thread. Choose the run matching your environment.

~~~sh
WORKER=runC bash tests/arb.sh
~~~

Runs B and C used GCC 13.3 and FLINT 3.0.1 on Linux. The B profile imposes a virtual memory limit of 1250000 KiB. Run A used Apple Clang 21 and FLINT 3.6.0 with Homebrew libraries. Exact byte comparisons depend on the indicated versions. Each run has 296 main values, seven thresholds and five band quantities at each precision. All 1848 comparisons passed. See evidence/replication.log.

### Independent suite

Use Python 3.12 with SymPy 1.14.0 and mpmath 1.3.0 and the Linux compiler environment of run C. The perturbation test uses GNU sha256sum. The following commands assume the dependencies are installed in the active environment.

~~~sh
bash tests/numerics.sh
python3 -B tests/stress.py
~~~

The main transcript is evidence/verification.log. The implementation in tests/independent.py uses exact Jacobi expansions, rational intervals, checked integer roots, Euler–Maclaurin remainders and direct integration. It checks 301 inclusions and seven pairs of threshold endpoints. The band equations vanish by symbolic substitution. The separate tests/escape_test.py proves positivity of barycentric weights for the finite two-profile example. The additional angular quadratures in evidence/stress.log are diagnostic.

The perturbation suite rejected 14 of 14 data changes independently of the manifest. Ten single changes to compiled code at two precisions produced 16 internal failures and four differences from reference outputs. This tests the specified changes only.

### Formal material

Use Lean 4.37.1 with leanchecker, GNU command-line tools and a Lake project containing a matching compiled mathlib dependency. Set MATHLIB_CACHE to the project root containing the dependency directory. The script checks the exact version and uses the existing imports. It writes intermediate modules to the working copy.

~~~sh
bash tests/formal.sh
~~~

The two modules have 52 and 11 checked theorems. All 63 were replayed without proof holes and used only propext, Classical.choice and Quot.sound. All 28 live statement changes failed in the affected proofs. See evidence/lean.log, evidence/extra.log and evidence/formal-extra.log. Section XV of the paper describes which implications were formalized. Dispersion hypotheses, the analytic sign and convergence arguments, full optimization and physical interpretation require the written proofs.

### Figures, paper and printed values

Running the drawing generator from this root creates three TeX files. Use the numerical Python environment and a TeX installation with TikZ, T1 Palatino and mathpazo. The source submission already includes the three finished vector PDFs.

~~~sh
python3 -B figures/draw.py
for drawing in cutoff regions continuum; do
  pdflatex -interaction=nonstopmode -halt-on-error "$drawing.tex"
done
~~~

For the companion source archive, extract the files to an empty directory and run the following there.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdftotext -layout manuscript.pdf manuscript.txt
pdfimages -list manuscript.pdf
~~~

Back in the code record, set PAPER to the path of that directory. The print register is specific to the reference extraction and retains all occurrences including duplicated numbers. It checks signs and exponents of the witnesses, exact or outward rounding as applicable, the active threshold conditions, and all displayed decimal data. It separately identifies structural numbers and fused glyphs. Look up the page, line and column in evidence/print-values.tsv. The matching Poppler version and document digests are recorded in evidence/publication.txt.

~~~sh
python3 -B tests/print_values.py "$PAPER/manuscript.txt" "$PAPER" > checked-values.tsv
cmp checked-values.tsv evidence/print-values.tsv
~~~
