# Five-dimensional topological stars
## Code and certificates for the companion monograph by Jannik Schilling

The package contains the symbolic tensor and recurrence calculations, two Lean sources, a single-threaded C++17 FLINT/Arb driver, exact data and execution records. Begin with the [static equations](SL2R_AND_SUGRA.md), [dynamical and rotation conventions](DYNAMICAL_AND_QUADRUPOLE.md) and [proof ledger](PROOF.md).

The slow-spin ratio in the rotation note follows directly from the formulas of Bianchi, Lochet and Panella, [arXiv:2611.39975v1, pp. 7–8, Eqs. (1.12)–(1.23)](https://arxiv.org/pdf/2611.39975v1#page=8). Their Eq. (1.22) gives the moment. The fixed-gap expansion gives the ratio. This branch has a twisted identification. [Heidmann, Pani and Santos](https://arxiv.org/abs/2510.05200) treat another family allowing both signs. The charged Weyl construction is due to [Bah and Heidmann](https://arxiv.org/abs/2012.13407). [Dima, Melis and Pani](https://arxiv.org/abs/2406.19327) studied spectroscopy and [Bena, Di Russo, Morales and Ruipérez](https://arxiv.org/abs/2406.19330) developed the coupled odd perturbation problem. Scalar string symmetries and charged response have precedents in [2502.02694](https://arxiv.org/abs/2502.02694), [2112.08400](https://arxiv.org/abs/2112.08400) and [2602.00349](https://arxiv.org/abs/2602.00349).

## Reproduce

Extract into an empty directory on the intended compute machine. Run each command from the directory containing the manifest. Each calculation uses private scratch storage and removes it on exit. Use Bash, shasum and a writable absolute temporary path. A manifest verifies contents relative to a trusted archive digest.

* `bash replay.sh check` verifies the 52-file payload, theorem names, exact axiom reports, unit-source chains, quotient positions and precision records. Use Python 3 with assertions enabled. The checker and calculations reject optimized interpreters, including -O, -OO and nonzero PYTHONOPTIMIZE. Avoid creating bytecode or other files in the release tree.
* `bash replay.sh exact` runs the eight calculations, regenerates the source of the Lean witnesses and compares the five exact products. Use a virtual environment with both python and python3 on PATH. The [recorded versions](evidence/exact.log) are Python 3.12.3, SymPy 1.14.0 and python-flint 0.9.0. Transient serialized data are created and consumed within the same private job.
* `bash replay.sh lean` requires Lean 4.37.1 and an existing compiled Mathlib checkout at the revision in [the proof log](evidence/lean.log). Set LEAN_PACKAGES to the absolute directory holding mathlib and its sibling dependencies, each with a built .lake/build/lib/lean subtree. The runner compares the full ordered axiom lists and rejects any mismatch. The [30 changed statements](src/mutations.tsv) are tested separately. The [diagnostics](evidence/diagnostics.txt) belong to those deliberately false statements only.
* `bash replay.sh arb` uses a C++17 compiler with FLINT 3, GMP, MPFR and the compiler sanitizers. The arithmetic uses one thread. On Darwin the default include and library locations are under the arm64 Homebrew prefix. The runner compares Release and ASan/UBSan output and all [seven coefficient changes](evidence/breakdata.log). Use `bash replay.sh release` for the Release build alone. The instrumented records for [arm64](evidence/darwin-sanitized.log) and [x86-64](evidence/linux-sanitized.log) contain both precisions.
* `bash replay.sh all` runs the three suites in sequence on a machine with all dependencies. The [numerical verification record](evidence/numbers.txt) describes the separate comparison with the typeset article.

For every matrix entry the polynomial in [quotients.tsv](evidence/quotients.tsv) must be multiplied by one minus the squared coupling to recover the logarithmic coefficient. No statement beyond degree five is made. The free homogeneous constant is a different datum. The conservative star and ingoing string are compared only after the common real subtraction in the article.

## Printed numbers

The optional [transcription check](src/printed.py) uses a separate directory for the compiled article. It is specific to the released pagination and the raw text produced by Poppler 26.12.0. Prepare that directory from the arXiv sources, compile with pdfLaTeX, BibTeX and repeated pdfLaTeX, and retain manuscript.tex and manuscript.aux there. Run the following in that article directory.

```sh
pdftotext -raw manuscript.pdf raw
for f in weights magnetic response; do
    pdftotext -raw "figures/$f.pdf" "$f.labels"
done
```

From the certificate directory run `python3 -B src/printed.py "$ARTICLE"`, setting ARTICLE to the prepared directory. Use the same environment as the exact calculation. The check compares all numeric tokens by section with the typesetting sources and checks structural counts separately. It also recomputes table values from the data, compares signed numerical rows with the reported enclosures and tests the displayed example and limiting values. This verifies transcription. The proofs and separate calculations supply the physics.

# Scope of the certificate

| Statement | Quantifiers and assumptions | Boundary of the result |
|---|---|---|
| Zero static electric response | Integer \(\ell\ge2\), \(b>s>0\), smooth fundamental cap, stationary circle-independent linear tides. All three electric sources. | Coefficient of the independent decaying branch. The auxiliary \(SL(2,\mathbb R)\) acts on the completed harmonic space. The three physical channels alone are generally not invariant. |
| Magnetic cancellation | Four rescaled fields, all sixteen source-response pairs at each degree \(1,\ldots,5\), symbolic parameters and \(\lambda=\pm1\) for cancellation. | Degree one contains frame and gauge directions. Polynomial identities at zero charge are continuations in a rescaled basis. Higher degrees, general finite counterterms and a full \(G_2\) derivation remain open here. |
| Real dynamical response | Real frequencies away from singularities, regular conservative inner boundary data, invertible source normalization, no open dissipation channel at the cap. | The real-boundary proof is analytic. Arb checks numerical identities at isolated inputs. The result is not a statement of zero scattering, zero quasinormal-mode damping or zero radiative phase at infinity. |
| Fixed sign | Coefficient of \(\omega^2\) in the difference of radial finite parts. Real continuation of the string polynomial to the star side with one common subtraction. | No sign theorem for the individual real response. Changing the two schemes independently spoils the comparison. The degeneracy \(s=b\) is outside the boundary analysis. |
| Quadratic electric zero | Axisymmetric harmonic map and its rotationally covariant reduced tidal coefficients. Local regular polynomial branch and the independent decaying master convention. | Excludes claims about monopole renormalization, gauge-dependent tails, global conical balance in a distorted spacetime, nonlinear worldline coefficients, magnetic tides and cubic response. |
| Absence of infinitesimal spin at \(\lambda=0\) | Smooth first-order dipole with asymptotically decaying potentials, no imposed external torque or rotating frame. | Other perturbation sectors, nonperturbative branches or boundary sources need separate analyses. The twist law is necessary, with no arbitrary-\(\lambda\) existence theorem. |
| Positive quadrupole | Slow expansion about the static branch of the twisted RTS family, \(b>s>0\), \(G_4=1\). | Published moment. The ratio is a formal coefficient limit. Quantization can obstruct a continuous family at fixed global identifications. Other families admit either sign. |

## Levels of evidence

The symbolic calculations start from explicit field equations or the displayed metric block. The ordinary mathematical arguments cover smoothness, representation theory, boundary conditions and source interpretation. The Lean files prove selected algebraic and differential identities, including explicit recurrence witnesses. No single Lean theorem formalizes the Einstein–Maxwell boundary value problem or the physical interpretation of Love numbers. The 256- and 512-bit runs exercise the same implementation across two hardware architectures. Agreement checks portability, not independence of the underlying model.

The calculation never treats stability as automatic. The uncharged limits are algebraic checks, and no stability claim follows for either object.
