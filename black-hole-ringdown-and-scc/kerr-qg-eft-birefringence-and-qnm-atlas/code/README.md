# Graviton birefringence and Kerr quasinormal modes

Jannik Schilling, independent researcher · janniklschilling@gmail.com

The numerical catalog, exact calculations and proof sources accompany the paper. All commands below assume a fresh unpacking, a trusted environment and the package root as starting directory. Verify the outer archive digest separately. The internal checksums identify bytes and do not authenticate their publisher.

## Check the data

Use x86-64 Linux with the GCC 13 library directory used in the link command, Bash, coreutils, GCC 13.3 (C++), Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. The scripts use one numerical thread and a 990000 KiB virtual memory limit per process. Run the scripts sequentially. No network service or external mode tables are needed.

```sh
sha256sum -c SHA256SUMS
bash check.sh
```

The check compares 25 certificate files against fixed digests, independently reconciles the catalog and analytic identities, and rebuilds the summary, CSV and companion SVG from the inputs in temporary storage. It requires identical products and rejection of an altered input in standard, -O and -OO modes. It compiles the native kernel for the imported solver and checks 433 real overlaps and 180 finite spectral inclusions from the serialized centers with 800-bit working precision. The last line begins with PASS. This check uses the supplied numerical inputs. The proof check is separate.

To regenerate the numerical evidence from scratch, run `bash reproduce.sh ../kerr-results` with a new destination. This much longer run copies three formal records, builds the native library and recomputes all numerical trials. To evaluate the independent contour sample, copy the resulting curv.so and src/*.py into a fresh directory, copy cert there as a subdirectory and run `python -B spot.py` there with the same resource limits. The C++ interface expects the array layouts in calculate.py. Only use it through that interface.

Reproduction is deliberately strict. `python -I -B src/verify.py sealed cert` uses byte identity. The replay mode accepts canonical JSON for selected machine-dependent runs, allowing peak memory variation and omission of auxiliary odd_response fields in survey rows. The outgoing response, summary, catalog and plot remain fixed. A different numerical environment can fail exact comparisons even for small differences. Retain the supplied files for comparison and inspect any discrepancy. To draw the four paper figures, create an empty directory, run `python -B src/plates.py DIRECTORY` and typeset each generated TeX file there with pdfLaTeX, TikZ and mathpazo.

## Check the proof

Use Lean 4.37.1 (6be762c4573d467cf3159beda61a8e74cc269a36), Mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf, Bash and Perl with JSON::PP and Digest::SHA. Put the matching lean executable on PATH and set LEAN_PATH to the built Mathlib and dependency library directories. Use a fresh copy each time.

```sh
cp -R lean ../kerr-proofs
(cd ../kerr-proofs && bash test.sh)
for f in axioms.log errors.log lean.json; do cmp "cert/$f" "../kerr-proofs/$f"; done
```

KerrOptics.lean supplies the 142 named theorems. The permitted dependencies are propext, Classical.choice and Quot.sound. The enhancementQuartic theorem only uses propext. The scripts test 89 changed statements, preserving proof bodies, collectively and separately, with unchanged positive controls. Errors in errors.log are expected. Rejection means that the proof failed for that statement. It does not prove its negation. The formal scope is reduced algebra. Kerr geometry, geometric optics, numerical integrations and the resonance problem require separate arguments.

## Reading the evidence

* cert/modes.csv contains 366 fundamental rows. The first columns are spin, angular indices and complex GR frequency in mass units, with time factor exp(−iωt). For each of half, plus and minus there are five complex derivatives of Mω at fixed M,J. The operator order C3, C2dual, AA, BB, AB means cyclic cubic, its half-dual partner, A², B², AB with A = C·C and B = C·dual C. Multiply by a dimensionless coupling using M⁴ for cubics and M⁶ for quartics. The mixed column multiplies AB once.
* Half is (plus − minus)/2. Even plus means reflection even. Odd pairs use a principal square root and require sign alignment. For symmetric initial data use the projected response in outgoing.json, with the handedness in observable.py. Do not sum unordered eigenvalues to predict mixed couplings.
* The source field is the selected JSON stem. At a shared key the order of preference is tight, final99, analytic, grid, allm. The repeat_max_abs column records a selected cross-run spread and is blank without such a test. All 12 rows with spin 0.99 and m ≤ 0 are marked sensitive and have low precision. Inspect stress, sharp, check, verify99 and tighter before using them. There are no rigorous continuum error bars for the catalog.
* In summary.json, roots 1–6 give two real cubic half crossings each for 220, 330, 440. Entries 7–8 give the local high-spin real and imaginary even 220 shifts. Entries 9–12 give additional real half crossings for odd cubic (twice), BB and AB. The brackets are numerical. The weighted statistic uses fractional errors (0.02, 0.10). The GW250114 and hypothetical LISA numbers are illustrative toy translations only. No strain was analyzed.
* carter.json records the 308 component tests. In beam.json the polynomial variable x denotes the number √3 + i, with x³/8 = i. The two rows contain the Einstein normalization and five operator channels for direct and reflected input. rays.json records 65 complex geodesic tests and five flat vertices. arb256 and arb512 contain roots, circular residues and two-leg integrals. poles256 and poles512 refer only to finite GR systems. Their enclosures exclude truncation tails, the EFT background and the contour calculation from their scope.
* The scripts in src/ use unconditional checks. The spot comparisons and the survey repeat diagnostics test selected sensitivities. The paper describes the endpoint, charge, branch and regularity assumptions. No global causal theorem or observational constraint follows from these files.
