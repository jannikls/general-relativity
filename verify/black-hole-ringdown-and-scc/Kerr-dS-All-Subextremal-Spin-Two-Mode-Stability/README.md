# Spin-two mode stability and the metric kernel for all subextremal Kerr–de Sitter black holes

Jannik Schilling, 29 December 2026

This supplement contains proofs, calculation programs, data and text transcripts. Numerical diagnostics are independent checks. The analytic passage from smooth fields to the hypotheses in Lean and the global geometric argument are in the article. The nonlinear application is conditional.

## Replay

Use Python 3.12 with the versions in [checks/requirements.txt](checks/requirements.txt). The full numerical run also requires C++20 with FLINT 3, MPFR and GMP headers and libraries. After installation, run from the extracted archive root.

```sh
python3 -B verify_all.py --cover --native
```

This checks the manifest, archived Lean transcript and proof dependencies, integer tables, geometry, symbolic identities, radial root comparisons, angular fits, both precisions of the independent interval cover and the native tests. Omitting both options skips the two long interval computations. See [the calculation notes](checks/README.md) for individual commands, interpretation and dependencies.

The source-only [Lean package](lean/README.md) includes the complete lockfile. On a clean disposable Linux host with Elan, run the following for a new build, kernel replay, axiom and mutation checks.

```sh
cd lean
bash replay.sh
```

The included GitHub Actions workflow uses the contents of the lean directory as its repository root. The supplied logs come from a fresh Linux build. The check of these text logs runs offline and is distinct from rerunning Lean.

## Article evidence

- The files under [figures](figures) include the selectable vector originals and label data. Run `python3 -B make_figures.py --check` with the matching TeX Live installation to regenerate and compare the two plates.
- [audit/numerals.csv](audit/numerals.csv) lists every printed numeral in Poppler content order and its origin. [audit/README.md](audit/README.md) gives the scope. The article TeX, bibliography, PDF and the numeral checker are included for reproduction.
- The [comparison sources](comparison-sources.md) give the deposit digest and exact public commit for the earlier full-range claim. External repository code is not required.
- The analytic obstruction uses integer coefficients. The interval calculation is an optional cross-check. Global analytic arguments and the nonlinear theory remain outside the proof assistant.
