# A partial formalization of spin-two mode stability on Kerr–de Sitter

This directory is a standalone Lake package. The project libraries are source only. The files under `evidence/` are plain text from a Linux build and kernel replay.

## Reproduction

For an offline check of sources and supplied transcripts, use Python 3.10 or later with assertions enabled.

```sh
python3 -B check_evidence.py
```

This checks source digests, independently enumerates the theorem statements, compares two queries of the Lean environment, traverses the proof dependency graph and checks the module inventories. It does not execute Lean or authenticate the machine that produced the logs.

For an independent kernel replay, start from this directory in a fresh checkout on a disposable Linux host with Elan, Git, Bash, Python 3 and GNU coreutils on the path. Allow disk and memory for Mathlib and the large polynomial identity. The driver expects no pre-existing `.lake` in the project directory.

```sh
bash replay.sh
```

The driver fetches the dependencies pinned in `lake-manifest.json` and uses the ordinary Mathlib binary cache for dependencies. It checks the nine Git revisions and clean working trees, compiles all four libraries with Lean 4.37.1, then runs the kernel checker over each module's own imports. It runs the axiom queries and controls and checks the new transcripts in `results/`. No project object file is supplied. The compiler commit is `6be762c4573d467cf3159beda61a8e74cc269a36` and the Mathlib commit is `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`.

The workflow in [`.github/workflows/replay.yml`](.github/workflows/replay.yml) uses this directory as the repository root. It installs Elan on an ephemeral Linux runner, runs the same driver and retains the text logs. It is supplied for independent use. The archived replay ran on a separate Linux host. No public workflow run is claimed.

The initial clean build in `evidence/build.log` preceded one documentation change. Line 10 of `KdsAll/RightBentPhase.lean` now points to Section IV of the article. Its previous file digest was `db9f9c86050584f3ed8ab50cb2b449fc97a94ce22ba6b5a1e6995d5e69389670`. No definition or proof changed. The release manifest contains the revised file digest. The release check [rebuilds the affected modules](evidence/incremental.log), replays all project modules and compares the environment and axiom queries with the original transcripts.

The normal checker trusts the imported environments for each module. To replay the entire transitive import closure from an empty environment as a further test, run the following command after the standard build. The manual workflow trigger also offers this test. This extra command has a substantially larger cost and is outside the combined replay archived here.

```sh
lake env leanchecker --fresh --verbose KdsNonlinear
```

## What the proof checks

| Library | Named lemmas and theorems | Scope |
| --- | ---: | --- |
| `GRLean` | 33 | Reusable interval arithmetic and polynomial facts, including private helpers |
| `KdsAll` | 308 | Root geometry, trace currents, angular inequalities, integer identities, pointwise escape and auxiliary coverage results |
| `KdsKernelSeal` | 22 | Dual-number pole data, rank, elimination of the two extra charges and abstract sign conventions |
| `KdsNonlinear` | 26 | Recentered axis and horizon matrices, algebraic identities and conditional implications for generalized modes |

The 389 names count support lemmas, including short identities. The environment audit includes all 1,913 loaded project constants, which also comprise definitions, constructors and compiler-generated declarations. Auxiliary query files and the test example do not enter this count. The dependency graph of [`Window.exclusion`](KdsAll/Matching.lean) visits 193 of these names including the conclusion. Its dependencies include the [rational multiplier expansion](KdsAll/Riccati.lean) and [five chart identities](KdsAll/ChartPolynomials.lean). They exclude the octrees. The octree lemmas give a coverage implication with local validity as a premise. The interval checks on the 107,047 leaves are separate.

At a strict real window the theorem assumes two values in the form closure and an admissible deformation parameter. It selects a bend with positive endpoint potential and rules out every pair of matched traces for that bend. The [flux theorem](KdsAll/Flux.lean) assumes the two endpoint limits. The [escape estimate](KdsAll/Escape.lean) is pointwise. The geometric inequalities include an example with rotation parameter larger than mass in [Physical.lean](KdsAll/Physical.lean). Threshold ordering is strict only for positive inner root.

The analytic derivation of the radial equation after exchange, physical form closure, endpoint regularity, integration by parts, contour arguments and completeness are outside these declarations. In [`KdsNonlinear.Inputs`](KdsNonlinear.lean), `reduction` assumes the analytic passage from nonzero curvature to a forbidden boundary witness. The `classification` field assumes the geometric implication from curvature vanishing and the rank conditions to tangent plus gauge. Lean proves the rank conditions and the ensuing abstract implication. No theorem here establishes the global geometric classification or nonlinear existence and decay on spaces of tensors.

## Evidence map

* [Compiler](evidence/lean.log), [dependency revisions](evidence/commits.log), [build](evidence/build.log) and [module replay](evidence/replay.log).
* [API probe](CheckNames.lean) and [its output](evidence/CheckNames.log) check `Mathlib.Basic.Real.Basic` and `continuous_IccExtend_iff` at the pinned revision.
* The four `#print axioms` lists are [interval](CheckGRLean.lean), [mode](CheckAxioms.lean), [pole](CheckSeal.lean) and [generalized mode](CheckNew.lean). [Everything.lean](Everything.lean) queries all loaded project constants, including generated ones. [Dependency.lean](Dependency.lean) lists their kinds and direct project dependencies. The allowed axioms are `propext`, `Classical.choice` and `Quot.sound`.
* [Specialization.lean](Specialization.lean) gives simultaneous normalized form inputs at the midpoint of the strict window. It tests the hypotheses without asserting a physical eigenstate. [controls.py](controls.py) verifies the unchanged module and requires a diagnostic within the target proof after reversing one sign at a time in the disk matrix, radial correction and gauge lift.
