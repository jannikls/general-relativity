# Reproducing the certificates

Run from the root of a fresh unpacked copy on a compute host. Keep one pristine copy for checksums. The negative tests edit temporary copies of source and data files. Run them sequentially in a disposable copy and remove the working copy afterwards. The empirical tests are independent of the two theorem proofs.

## Integrity and text checks

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verification/records.py
```

The second command checks the recorded output counts and strings, the theorem names in the source and transcript, the documented axiom lists and the digests of the two sorted sets of complete simulation rows. It does not execute the proofs or integrations. The [typesetting checks](verification/NUMBERS.md) use the separate manuscript source distribution.

## Profile, range and comparison programs

Use Python 3.12 with assertions enabled and python-flint 0.9.0. Keep the numerical jobs single threaded. Run the following in sequence.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
for bits in 256 512
do
  for n in 2 3
  do
    python3 -B code/certify.py "$bits" "$n" su
    python3 -B code/certify.py "$bits" "$n" short
  done
  python3 -B code/floor.py "$bits"
  python3 -B code/toron.py "$bits"
done
python3 -B code/entropy_check.py
python3 -B code/independent.py
python3 -B code/bounds.py
python3 -B code/mutate.py
```

The two 384-bit programs are `independent.py` (physical matrix rows and alternate moments) and `bounds.py` (controls, spectral budget, scalar and periodic comparisons). Compare with [matrix.txt](logs/matrix.txt) and [bounds.txt](logs/bounds.txt). Machine identification, execution time and the last digits of printed ball radii can depend on the environment. The acceptance tests compare enclosures before display rounding. The [twelve numerical controls](logs/numerical-mutations.txt) require an assertion on a specific source line. A failure from a missing dependency is insufficient.

The proposal programs `grad.cpp`, `opt.py` and `core.py` are optional. To explore them use NumPy and SciPy in another disposable copy. The following example overwrites two witnesses in that copy.

```sh
c++ -O3 -std=c++17 -fPIC -shared code/grad.cpp -o grad.so
python3 -B code/opt.py 3 6 18 450 data/su3.json
python3 -B code/core.py 3 su
python3 -B code/opt.py 3 6 12 350 data/short3.json 1.5
python3 -B code/core.py 3 short
```

For two colors use the rank argument 2, the matching filenames and short radius 1. The optimization can depend on numerical libraries. Only the supplied exact witness arrays are covered by the released certificates.

## Lean

The recorded run used Lean 4.37.1 (commit `6be762c4573d467cf3159beda61a8e74cc269a36`) with prebuilt Mathlib revision `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. On the machine containing that installation set `BASE` to the absolute path of the parent of the Mathlib project `m` and toolchain directory `elan`. The wrapper uses that project's existing library paths. No library tree is distributed. From a disposable copy of the archive root run

```sh
bash lean/test.sh
```

The wrapper uses `-j1 -M 2450`. Expect 25 dependency reports and eight rejected changes. The diagnostics following the rejection labels in [lean.txt](logs/lean.txt) are intentional. See [the proof map](PROOF.md) for all assumptions needed to apply the formal implications.

## Finite-box sample

```sh
python3 -B code/summary.py
bash code/sample.sh
clang++ -std=c++17 -O3 -mcpu=native -pthread code/kernel.cpp -o kernel
./kernel
```

The sample recipe targets an arm64 machine with Apple Clang. It uses three C++ standard-library worker threads plus the main thread. The lower-coupling sample changes the coupling, seed base and model filter as specified in the script. It runs one entire ladder per selected model and size. Sorted rows with replica index zero are compared byte for byte with the archived subset. Exact agreement can be platform dependent. The remaining seeds were checked from stored rows. The kernel transcript includes a compiler warning from renaming the uncalled simulator entry point when including it in the test translation unit.

For the full original design use `./primary 12 600 2000 32` and `./secondary 8 500 1500 20` after the sample script builds the executables. The historical data used 18 workers. Only the worker loop bound has changed in the simulation source for the three-worker replay. The archived tables retain the historical hardware count of 18 in the second header line. The first header line is anonymized. The summary program expects these historical headers. Its estimates and sampling limitations are described in [the measurement note](MEASUREMENTS.md).

## Provenance of this edition

The release uses previously completed, digest-checked computations. It preserves the exact eight JSON files, the four Lean theorem files, the selected numerical source and the complete 208 simulation rows. In the public copy private machine labels, filenames and references to unpublished notes were normalized. Run-specific setup, elapsed build logs, temporary directories and transport diagnostics are omitted. The public Lean wrapper requires an explicit installation root. The programs for the independent checks and numerical failures are included. No bound was recomputed from rounded display values.

| Source identifier | SHA-256 |
|---|---|
| Original data and proof manifest, 69 entries | `1757cdd73893dcf42833785f05cfbed79eb5e014711f56fe6a0192bc403939e2` |
| Supplementary verification manifest, 29 entries | `c5be16f691f870bdcbcd57efb0a88312b9ae226890e9c8ecce5e6fc23ff2ed07` |
| Documentation correction set | `bf4f9d76120884e162e401369dd86c320c4d16d1e5ebda00092fb2cf16492a3f` |
| Revised manifest before public editing, 69 entries | `79d2067f37973910264896497058008e4106db31c8f395f0f360eb80961c0786` |

All ten revised scientific notes were used for this edition. The provenance identifiers describe the input stages. The included `SHA256SUMS` applies to the actual publication files. The [lineage record](logs/lineage.txt) identifies the two earlier research notes without including private copies.
