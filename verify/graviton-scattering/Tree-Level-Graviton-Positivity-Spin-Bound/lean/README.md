# Tree-level graviton positivity in Lean

This directory contains a source distribution of the formal part of Jannik Schilling's work. The starting objects are measures, spins, polynomial kernels and their means. Theorems in the project do not construct scattering amplitudes or prove physical dispersion relations.

## Rebuild

Use a 64-bit machine with Git, elan and a C toolchain. The first run needs network access. Run from this directory. The toolchain file selects Lean 4.37.1 (commit `6be762c4573d467cf3159beda61a8e74cc269a36`). The Lake configuration pins Mathlib at `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The included manifest locks the other eight Git dependencies. Preserve the manifest during reproduction.

```sh
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
export LEAN_NUM_THREADS=2
lean --version
lake exe cache get $(grep -h '^import Mathlib' *.lean Joint/*.lean | cut -d' ' -f2 | sort -u)
lake --wfail build
lake env lean -DwarningAsError=true -s131072 -j1 Axioms.lean > reproduced.txt
cmp axioms.txt reproduced.txt
```

The cache command obtains the Mathlib dependencies of the imports. The proofs in this package are checked from source. The build uses the traditional Lean import convention (`allowNonModules`), a larger thread stack and one Lean worker per source file. Each of the largest degree-32 computations can use about 9 GiB. Lower `LEAN_NUM_THREADS` to 1 if memory is limited. For a smaller initial test, run `lake --wfail build +ICb8` after obtaining dependencies. For a staged build, build the three targets `+ICb32 +ICs32 +ICg32`, repeat with the degree replaced by 28, 22, 10 and 8, then run the default build and the two axiom commands above. Lake reuses completed targets.

The default library has 83 modules. Its last import is `Transport`. The separate file `Axioms.lean` imports it and requests the dependencies of all 923 explicitly named theorems. The expected output in `axioms.txt` lists 361 using `propext` alone and 562 using `propext`, `Classical.choice` and `Quot.sound`. No additional axiom, placeholder proof or native decision procedure is used. The output is a comparison file, never an input to a theorem.

For additional kernel checks after the build, examples on Linux are

```sh
ulimit -s 262144
lake env leanchecker -v Transport
lake env leanchecker --fresh -v Cb8A
lake env leanchecker --fresh -v Joint.Complete
```

Ordinary replay checks a module against its imported environment. The two commands with `--fresh` also replay the imports of those two modules in empty environments and can take considerably longer. Neither command checks the full project in an empty environment.

The verification record for the proofs includes 68 ordinary module replays (the theorem modules outside `Joint`) and fresh replays of `Cb8A` and `Joint.Complete`. Those separate replays preceded packaging. The sole change in the 83 proof modules for distribution is a comment in `Joint/Core.lean`. The axiom comparison above covers the entire dependency graph of `Transport`.

## Guide to the proofs

* [Joint/Core.lean](Joint/Core.lean) defines the product `jac`, the ordered coefficients, their antisymmetric difference `diff`, exchange kernel `K`, admissibility and integrable means. The identification with angular functions and the derivation from crossing belong to the paper.
* [Bern.lean](Bern.lean) proves `Cert.sound` for integer coefficient lists. Reversal and translation compute the controls. Both subintervals must pass if a subdivision is used. [Tensor.lean](Tensor.lean) proves the analogous bivariate test on an interval times a half-line by substituting `Y = 128 (1-u)/u`. [Waves.lean](Waves.lean) covers the finite progressions, the special B wave at spin 4 and the unbounded spin tail.
* [Rows.lean](Rows.lean) derives integer coefficients from the product with the square of the degree factorial as a common factor. [Integration.lean](Integration.lean) proves the array identities imply the required mean and integrates the pointwise inequality. In `Cert.support`, strictness requires positive exchange and no threshold mass on the spin-4 B wave.
* For every degree in 8, 10, 22, 28 and 32 there are three costs, labelled `b` (unit), `s` (channel B) and `g` (spin-4 B wave). For example [Cb32A](Cb32A.lean) and [Cb32B](Cb32B.lean) check positivity, [LCb32](LCb32.lean) checks both polynomial identities and [ICb32](ICb32.lean) assembles the support theorem. The arrays and multipliers are included as exact integers.
* [Joint/Data.lean](Joint/Data.lean) adds density caps, trace, balance and a sign projection. [Joint/Complete.lean](Joint/Complete.lean) gives consequences and an example at degree 22. Some compatibility parameters are chosen by definition. [Example32.lean](Example32.lean) gives a second example via 63 spin sites and an interval distribution in the mass coordinate. These examples verify consistency of moment constraints.
* [Seal.lean](Seal.lean) collects the degree-32 results. In `QG.reduced32` the width uses a rational comparator. The independent all-order lower construction and finite-dimensional attainment arguments are external to Lean.
* [Transport.lean](Transport.lean) proves the necessity of B spin at least `n+3` under `Joint` for `3 ≤ n ≤ N`. Its separate theorem `QG.Transport.tower` assumes the matched row means and a strict root-liminf inequality. The file supplies no physical dressed example. The helicity test, replacement amplitude including the residue tail, and infrared analysis remain outside Lean.

## What the count measures

| Theorem declarations | Number |
| --- | ---: |
| Generated channel checks and assemblies | 652 |
| Polynomial identities | 30 |
| Certificate and integration wrappers | 60 |
| Degree-32 example | 34 |
| Other modules, including the degree-22 example | 147 |
| Total | 923 |

The first row contains 291 finite-spin batches, 30 range assemblies, 15 threshold tests, 173 tensor leaves and 143 tensor splits. The count measures named declarations, including generated work. It does not measure independent physical conclusions.
