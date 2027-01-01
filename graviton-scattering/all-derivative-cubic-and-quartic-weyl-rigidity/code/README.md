# Formal metric degree and Weyl interactions

Jannik Schilling, independent researcher  
janniklschilling@gmail.com

These files support the conditional exclusion of independent cubic and quartic Weyl vertices under equal flat and generic formal metric degree four. They contain finite tensor and spinor calculations and separately checked algebraic lemmas. The proof of the transport bound, the construction of the free jets and the passage to the conserved spatial dual are in the paper. No smooth initial value theorem is claimed.

## Reproduction on Linux

Extract into an empty directory. Authenticate the downloaded archive against the published checksum. From the extracted root run the following commands. The first requires only Bash and standard GNU utilities. The last two have independent prerequisites.

    bash verify.sh files
    bash verify.sh symbolic
    bash verify.sh formal

Each command checks file coverage and SHA-256 digests. The two computations use private temporary directories, remove generated files on exit and compare their output byte for byte with the corresponding text in results. Use an absolute writable TMPDIR if overriding the system default. No external input files are read by the calculations beyond installed dependencies. The checks assume trusted interpreters and libraries.

### Symbolic calculations

Use a 64-bit Linux environment with Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0. Activate the environment or set PYTHON to its absolute interpreter path. Leave PYTHONOPTIMIZE unset. The runner uses a single arithmetic job at a time with a virtual memory ceiling of 1,100,000 KiB and one library thread. Each of the 16 source files rejects both optimization modes before evaluating anything.

The twenty entries in engine/jobs.txt specify the job order. The auxiliary run_class.py is included for context and adds no job. Some controls print False by design. The five-leg and growth jobs end in floating logarithm estimates. The subsequent exact checks replace those estimates as evidence. The code directory contains independent graph, geometry and bivector tests and an interpolation calculation that shares the original contraction evaluator. The independent directory supplies a second ordered-tensor calculation, polynomial tests and a Laurent implementation using oriented chains and cycles.

The file results/growth.tsv indexes all 428 draws. Its rows are checked against the transcript. In results/symbolic.txt the draw rows give the leading exponent in P and the rational coefficient. Each SAMPLE row gives its draw number followed by values for z from 1 to 9 + 4r, then at 2^40, with P equal to z squared. The two evaluators agree at all 6,388 values for 428 draws, 60 of which are nonzero. Finite tests of ranks do not prove the all-order span.

### Algebraic formalization

Use Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36) with Mathlib at 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf and its dependencies already built. Set LEAN to the compiler executable if needed. Set LEAN_PATH to the colon-separated absolute library directories of Mathlib and its dependencies, for example by running the formal command under lake env with an appropriate project environment. Use a UTF-8 locale.

Rigidity.lean contains 148 theorems. Each change directive gives a single substitution in a universal statement and explicit arguments refuting it. The generator produces a batch, individual tests and named proofs of the negations. The expected errors in results/formal.txt refer exclusively to altered statements. The runner requires one allowed proof diagnostic per altered statement both collectively and separately. It checks every name and axiom report in both positive compilations. The 42 negations are counted separately. The formalization checks algebraic consequences under specified premises. It does not formalize the gravitational theorem as a whole.
