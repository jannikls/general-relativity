# Kernel replay

Use Lean 4.37.1 and Mathlib at commit 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. The original source is Certificates.lean. Endpoint.lean is an additional check of the slope of the affine regular field at six. Its proof requires a nonzero TT denominator. The generic mean value theorem in Certificates.lean applies if the limiting field hypotheses have been established by analysis.

With the matching Mathlib dependencies already built, set LEAN_PATH to their compiled library directories. Use a disposable working copy of the lean directory, add that directory to LEAN_PATH and run the following commands there.

~~~sh
export LEAN_PATH=".:$LEAN_PATH"
lean -j2 -o Certificates.olean Certificates.lean
lean -j2 Endpoint.lean
lean -j2 Controls.lean
lean -j2 Mutations.lean
~~~

Only the final command is expected to fail. The receipt includes diagnostic line ranges for each of the thirteen intentionally modified statements. Controls.lean repeats the unchanged statements and their proofs in separate namespaces. The receipt binds the inputs by SHA-256 and includes the kernel axiom reports, compiler version and Mathlib revision. No compiled Lean modules or dependency caches are distributed.
