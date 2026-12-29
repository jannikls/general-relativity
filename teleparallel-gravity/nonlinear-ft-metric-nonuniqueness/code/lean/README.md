# Kernel replay for the spherical exterior

The 17 project modules contain 161 named theorems. All project sources, a pinned Lake dependency, the query generator, and a recorded kernel run are included. Lean 4.37.1 and the specified mathlib checkout are external dependencies. No compiled modules are distributed.

## New kernel run

With Git, Python 3.12 and elan on the search path, run these commands in this directory. The first setup needs network access if the toolchain and dependencies are missing.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GRPROOF_LOCAL_MAX_THREADS=2
export MODAL_PROFILE=personal LEAN_NUM_THREADS=2
lake update
lake exe cache get
lake env python3 -Bu replay.py > fresh.txt
~~~

The output file is separate from the recorded run. From the companion root, the flag `--lean` on its replay driver runs the last step after setup. An existing pinned mathlib environment may instead supply `MATHLIB_DIR`, its complete built library search path in `LEAN_PATH`, and the matching Lean binaries on `PATH`. In that environment run `python3 -Bu replay.py` here.

The driver checks the git revision and compiler version, orders the sources by imports and builds the project in a new temporary directory. It submits a generated file of axiom queries for every theorem. It checks the source hashes, query hash, names, axiom dependencies and successful replay of each project module by `leanchecker --verbose`. Module replay order can depend on the environment. The compiler, kernel and imported environments are trusted.

## Recorded run

~~~sh
python3 -B replay.py --recorded
~~~

This command needs only the Python standard library. It checks the correspondence of the recorded text with the supplied sources and generated queries. Only a fresh run executes Lean.

## Scope

| Modules | Names | Reach |
| --- | ---: | --- |
| Exterior, Front, Turn, Warped, Joined, ReturnPath, Junction | 82 | Profile, curvature and lapse calculations from the encoded data, signed solution witnesses including the inverse return speed, conditional division |
| Inverse, Reflection, Joint, Atlas, Coordinates | 35 | Quadratic integral bridge with both restrictions, joint smoothness at the turn and determinant sign |
| Spherical, Branches, FastEnd | 26 | Spherical algebra and selected static, rotated and endpoint identities |
| Extension | 3 | Conditional normalization and endpoint statements |
| Characteristics | 15 | Algebra for the even and odd blocks, signs, momentum and growing state |

The integral bridge concerns interior turns of the original quadratic solution. Read each declaration for its precise inputs. Global gluing, causal coverage, the rotating past inversion, the general smooth-action estimates, the horizon argument, completeness of the classification, the wave quotient and growth for the differential equations use the manuscript's analytic proofs.
