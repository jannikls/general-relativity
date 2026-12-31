# Rotating Penrose inequalities, spinning punctures and angular twist

Jannik Schilling · Code and certificates

30 December 2026 · geometric units · [scope and limitations](SCOPE.md) · [source record](data/provenance.tsv)

## Results

| Claim | Outcome |
|---|---|
| [Xu v4, Theorem 1.1, equation (2)](https://arxiv.org/pdf/2512.06918v4#page=5) with raw outermost MOTS area | The complete DEC construction contradicts the stated inequality at zero spin with vacuum in the exterior. The three certified excesses over \(16\pi M^2\) are about **0.196465%, 1.762630% and 2.263537%**. |
| Pure one-hole Bowen–York | **\(M^2\ge R^2/4+J^2/R^2+(46/55)J^4/R^6\)**, improving the earlier local bound 0.7736 to 0.83636… without Dain–Reiris. |
| Strict local minimum | \(286.5196936426<j_{\rm loc}<286.5196936578\). The value is **0.83892774527081091657** to 20 decimal places. See [the tighter derivation](checks/local.py) and [full enclosure](logs/local.log). |
| Endpoint comparison | \(\min C<0.838927745270811<C(\infty)\approx0.83894165197741<C(0)=106/125\). Global attainment follows. Uniqueness beyond the certified interval remains open. |
| Arbitrary smooth twist potential | The inequality holds in the x-independent mixed-tensor class. Equality is Schwarzschild. The 0.303 remainder requires \(y\le1/4\). Two genuinely non-axisymmetric examples have PDE certificates. |

**Scope of the refutation.** The exact vacuum construction includes a compact inner boundary behind the horizon. A separate complete boundaryless construction uses a dominant-energy fill and preserves exterior vacuum. The Cauchy and matching qualifications are spelled out in the [geometric argument](REFUTATION_2512_06918.md). The join has finite regularity. Neither construction challenges the minimal-enclosure version.

## Reading guide

* [DISCOVERY.md](DISCOVERY.md) explains the improvements and illustrates the dip.
* [REFUTATION_2512_06918.md](REFUTATION_2512_06918.md) checks H1–H4, both stability operators, the choice of end and the interior.
* [BREAKER.md](BREAKER.md) separates the cylindrical contradiction from the Schwarzschild monotonicity test, checks the remaining objections and corrects the orbital-area claim.
* [PROOF.md](PROOF.md) derives the constraint reduction, horizon comparison and residual bounds.
* [BOWEN_YORK_NONMONOTONE.md](BOWEN_YORK_NONMONOTONE.md) proves the uniform bound and the local derivative enclosure.
* [NONAXISYM_THEOREM.md](NONAXISYM_THEOREM.md) gives the twist proof, examples and limitations of localized-wave numerics.
* [PRIORITY.md](PRIORITY.md) and [SCOPE.md](SCOPE.md) record prior results, discrepancies and open items.

## Reproduction

Start in the root of a fresh extraction. Use Python with assertions enabled. Check the manifest first. Leave the distributed records under `data`, `previous` and `logs` intact when comparing new results. For regenerating logs or testing changes use a separate working copy. No compiled verifier or Mathlib tree is distributed.

The primary checks use Python 3.12 with SymPy 1.14, a C++17 compiler, FLINT 3 with Arb, MPFR and GMP. The independent calculations additionally use python-flint 0.9.0. Two builds used FLINT 3.0.1 on x86-64 and one used FLINT 3.6.0 on ARM64. Each used 256 and 512 bits. The programs use standard C++ threads.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B src/check.py
python3 -B src/symbolic.py
python3 -B src/upstream.py
python3 -B src/subsolution.py
python3 -B src/bounds.py --check
sh src/build.sh
./verify 256 3
./verify 512 3
python3 -B src/negative.py
python3 -B checks/substitutions.py
```

The exact check in [bounds.py](src/bounds.py) derives all eight polynomials and compares their complete byte representation with [the input](inputs/bern.in). Omitting the flag regenerates the file. The C++ checks cover signs, polynomial degrees and intervals, the identity and area box of each marginal cut, the wider local box, and the absence of trailing records. Full coefficient identity requires the exact check. A successful executable run covers only its programmed assertions. The displayed intervals additionally depend on the supplied data and the comparison of the printed balls.

The current [ARM](data/arm.log) and [two](data/x86a.log) [x86](data/x86b.log) logs retain the numerical output, precision, worker count and completion status. Earlier runs with the original input checks are in [previous](previous). Machine-specific paths and shell diagnostics are omitted. Each stream has 198 balls for each precision. These include the three cuts, extreme limit, 27 pure finite spins, local test, two angular witnesses and three conditional orbital bounds. Polynomial checks are additional. See [summary](logs/summary.log) and [cross-comparison](logs/comparison.log).

### Independent calculations

```sh
python3 -B checks/geometry.py
python3 -B checks/rational.py
python3 -B checks/sphere.py
python3 -B checks/finite.py > finite-new.txt
cmp finite-new.txt logs/finite.log
python3 -B checks/compare.py
python3 -B checks/local.py
python3 -B checks/attacks.py
```

The last comparison and local minimum scripts read `logs/finite.log`. To base both on regenerated values, replace that log with the new complete output in a working copy. The local script checks the narrow location, curvature and value bounds as exact rationals. A difference of printed radii between library versions can be tested by interval intersection. For an extra degree-52 proposal run `python3 -B checks/fresh.py` in a working copy. This optional step writes `logs/picard.dat` and requires Clang, GMP and its C++ interface. The portable input checks use the shipped decimal proposals directly.

### Lean

Use Lean 4.37.1 and Mathlib at the revisions in [dependencies.tsv](lean/dependencies.tsv). In an existing environment with the indicated Mathlib build, set LEAN_PATH to the output of `lake env printenv LEAN_PATH` from that project. In a working copy run the following from the archive root.

```sh
cd lean
lean --version
python3 -B lean_controls.py
python3 -B mutate.py
```

The first harness compiles [Certificate.lean](lean/Certificate.lean), validates the 24 printed axiom lists and tests one change per declaration. The second runs 12 overlapping controls. Errors within changed declarations in the [record](data/lean.log) are expected. The formalized results are scalar implications. The geometric, analytic, exact algebra and interval arguments have separate evidence. A failed altered proof does not in itself refute the new statement.

### Optional computations and publication checks

The proposal generators use NumPy and SciPy in addition to the packages above. The tested versions were NumPy 2.1.3 and SciPy 1.15.3. In a disposable copy run `python3 src/propose.py` to replace the cut and extreme proposals. For a finite array pass its first line as arguments, for example `python3 src/propose.py 286.51970 141 31`. The two angular proposals use `python3 src/waves.py 1 24 16 5` and `python3 src/waves.py 2 26 18 6`. The output can vary with platform and must be checked afresh. [The floating survey](src/survey.py) and [results](logs/survey.log) are exploratory.

The three vector figures can be regenerated with `python3 figures.py` using NumPy and pdfLaTeX with TikZ and Palatino. The figures illustrate the results and play no role in the proofs. See [publication checks](publication/README.md) for reproduction of the numerical text and its relationship to the enclosures.

[Source fingerprints](data/provenance.tsv) identify the external documents without redistributing them. For the target use the [versioned source](https://arxiv.org/src/2512.06918v4) and [versioned PDF](https://arxiv.org/pdf/2512.06918v4#page=5). Number the TeX member from line one including the last line without a newline.
