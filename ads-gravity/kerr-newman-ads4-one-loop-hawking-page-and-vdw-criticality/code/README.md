# Local logarithms in Kerr–Newman–AdS thermodynamics

Jannik Schilling · 1 January 2027

[Technical notes](TECHNICAL_NOTES.md) explain the assumptions, equations, field content, normalizations and rigorous bounds. This distribution tests the local part of the one-loop saddle potential. It leaves the full partition function and the absolute soft-mode measure open.

## Integrity and replay

Check the digest of SHA256SUMS against the separate release README before running any code. From this directory use the following commands. The first is a local check. The others take your own SSH destinations and absolute remote paths as arguments. A single math host can serve both roles. Use simple paths without spaces. The math environment must contain an executable named python.

```bash
bash replay_remote.sh verify
bash replay_remote.sh math "$MATH256" "$PYTHON_BIN_DIR" "$MATH512"
bash replay_remote.sh lean "$LEAN_HOST" "$LAKE_PACKAGES_DIR"
bash replay_remote.sh sources "$MATH256" "$PYTHON_BIN_DIR"
```

The driver uses Bash, shasum, tar, cmp and OpenSSH. The remote systems require Linux x86-64, Bash, GNU core utilities and tar. Configure SSH in advance for noninteractive authentication. Each job uses a new private temporary directory. The driver checks the 30 payload hashes before transfer and removes each temporary directory on exit. Only verifier sources are transferred. The optional last command downloads five versioned arXiv source archives as data, computes hashes in memory and verifies the recorded provenance. Numbering and physical interpretation require reading the equations.

* Math uses Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0. Use the same environment path on both hosts. The worker limits virtual memory to 1,000,000 KiB and uses one thread. Optimized Python is rejected. Each run compares four exact JSON outputs and two precision-specific outputs. Resource peaks in the historical math logs can vary.
* Lean uses 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) on PATH or in the standard elan toolchain directory. Set LAKE_PACKAGES_DIR to the parent of the prebuilt mathlib checkout (commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf) and its sibling packages. Git and Perl with JSON::PP, Digest::SHA and Encode are required. The driver checks the checkout and assumes the prebuilt objects correspond to it. It compares lean.json, the empty control log, Inspect.log, Mutants.lean.txt and Mutants.log. The 117 archived rejections retain their proof bodies. Twelve further tests are generated and checked directly in replay.pl, with four simplified proof endings. Only the original positive file contributes the 203 theorems.
* To run without SSH, copy the seven offline Python modules and replay_math.sh into a clean Linux directory and run bash replay_math.sh 256 and bash replay_math.sh 512 with the specified Python on PATH. For Lean copy KNAdS4OneLoop.lean and replay.pl into another clean directory, export LEAN_PATH and MATHLIB_COMMIT as in the driver, and run perl replay.pl. Compare outputs with the certificates directory, using Mutants.lean.txt as the reference for Mutants.lean. Standalone workers generate evidence. The outer driver supplies the byte comparisons.

## Contents

The geometry, operators, integrals and thermo modules check 69, 26, 22 and 46 exact residuals. The curve module covers the classical critical arc with 4,096 closed intervals at each precision. The stress module tests quadratures, Hawking–Page signs, the Euler–Heisenberg series and illustrative electron scales. The independent subdivision and tensor quadrature described in the paper are separate cross-checks. The distributed scripts implement the primary covers and direct quadratures.

The manifest covers every regular payload file except itself. The public Lean namespace and corresponding source digests are consistent throughout. No network access beyond SSH is required for the two offline replay modes.
