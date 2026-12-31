# Corrected slow-spin Kerr inner-horizon flux profiles

Jannik Schilling · 31 December 2026

This collection accompanies *Corrected Slow-Spin Kerr Inner-Horizon Flux Profiles for Gravitons and Standard Model Fields, Uniform Positivity Through Five Weyl Flavors, and the 34-Digit Asymptotic Weyl-Flavor Threshold*.

## Reading the results

The paper defines three massless reduced profiles. The central arguments are ±b/y. The squared-density Jacobian is √y. Both latitude charts use this rule. The displaced-well sites are unchanged. Earlier positive-latitude results using b√y are superseded. The correction and common row targets come from the author's preceding calculation. The archive keeps an earlier set of rows for the comparison only.

For ξ ≥ 0 let W = (1 + ξ²)^(3/2). One Weyl unit includes the prescribed particle and antiparticle pair.

| Quantity | Certified uniform lower bound |
| --- | ---: |
| W F₂ | 0.016712 |
| W (F₂ + F₁ + F½) | 0.010930 |
| W (F₂ + F₁ + 3 F½) | 0.005838 |
| W (F₂ + F₁ + N F½), all real 0 ≤ N ≤ 5 | 0.000746 |

The six-flavor row comparison is inconclusive. The limiting coefficient at large ξ changes sign at 575.674714380960735851961983758602625 ± 3 × 10⁻³⁴. The limiting sign is positive for integers through 575 and negative from 576 on. The same integer signs hold for every ξ ≥ 10¹⁵⁶. A finite-spin physical statement would require radial state and transmission convergence, control of the physical high modes and justification of the joint angular limit. These remain open.

## Check the archived evidence

The commands below assume an unpacked copy on a computational worker. Run from its root. The top-level manifest covers all other files. The first Python command uses only the standard library. The full check uses a temporary copy, compares ordinary and optimized execution of the seven core programs, and runs negative controls on that copy. The two programs that intentionally alter inputs, checks/attack.py and checks/invalid.py, are invoked inside the copy by run.sh.

    sha256sum -c SHA256SUMS
    python3 -B checks/verify.py
    bash run.sh

The tested environment used Python 3.12.3, NumPy, SciPy 1.18.1, SymPy 1.14.0, mpmath 1.3.0 and python-flint 0.9.0. The expected last line is “PASS publication checks”. A failed check exits nonzero. On systems with shasum use shasum -a 256 -c SHA256SUMS.

- data/rows.txt contains the chart number, left and right endpoints in thousandths, and five net floors in millionths for gravity, photon, Weyl, one flavor and three flavors. Chart zero is ξ, chart one is γ = 1/√ξ. The latter bounds ξ³F. Use the paper's weight rule on a positive mixture. The SVG shows the lower estimates alone.
- data/ledger.tsv has one row for each of 84 intervals and each of three spins. The twice-spin label is 4, 2 or 1. The last six columns give the net lower endpoints rounded down in trillionths. Each calculation must support the common integers on its own.
- logs/arm, logs/linuxA and logs/linuxB identify three numerical runs at each precision. The first used arm64 with FLINT 3.6.0 and the other two used x86-64 with FLINT 3.0.1. In B.J.cover, B is precision and J is twice spin. Each numerical record gives a lower gain, three loss ceilings and a pre-exterior lower sum. Subtract the exterior cost once per field. The translated charge includes the clipped frequency strip. The .time files and stage summaries provide run information.
- checks/verify.py reconstructs signed rational endpoints, tests both methods of rounding, compares the Lean table and ledger, and checks spectral, cone, contour, quadrature and limit records. checks/reject.py challenges the verifier with twelve in-memory corruptions. The independent conversion in extended/rows.py also recalculates the exterior and matching budgets.
- The first ladder uses 323 levels including a scalar comparison, 992 high samples and infinite progression weights. The .sum files record levels, samples and aggregates. The .path, .complex, .extra and .join files cover the real tail, complex extension, thermal checks and quantitative matching. checks/tower.py is a midpoint comparison. The interval version in extended/towers.py evaluates exact polynomial moments over the whole progression.
- extended/arm-osc.log contains both the large and ordinary domains. extended/linux-osc.log covers the ordinary domain. The recomputed files at 256 and 512 bits and expanded512-osc.log are fresh calculations from extended/osc.cpp. The latter uses 387 finite levels and 1260 high samples. The separate series and summation share the mathematical connection problem with the first calculation. The larger contour test adapts the same ray implementation. The extended quotient uses internal balls before display rounding.
- evidence/validation.log contains the numerical replay. evidence/components.log records a new outer accumulation on 30 field intervals. It shares the cell bounds with the main code. evidence/contours.log includes both intentional Fermi-bound failures in the optimized and sanitizer tests of checks/extra.cpp. The independent angular witness uses a floating trial vector followed by interval verification. The spot and differential comparisons are diagnostics. Neither their sample values nor interpolation between samples enters the proof.

## Recompute numerical records

Use a distinct disposable working copy for each command group. These calculations are substantial. The sources require a C++17 compiler, POSIX threads, FLINT with Arb, MPFR and GMP. Parallel work uses standard C++ threads. The commands below target Linux with GNU time. The full calculation regenerates node and mesh files, which are excluded from the archive. The result directory must be new.

    bash src/start.sh linuxB
    bash src/run.sh linuxB
    bash landau/run.sh linuxB
    bash checks/run.sh linuxB
    bash checks/site.sh linuxB

The linuxB preset uses eight threads in the main calculation. The alternative arm preset uses four and assumes the Homebrew compiler paths shown in the scripts. The linuxA preset describes the memory-limited historical configuration. The stage logs, runtimes and original fingerprints are archival evidence. Compare new enclosures by chart, endpoints, field and precision. Execution order and timings can differ. These commands do not overwrite the supplied logs. To check a new cover file in isolation, substitute its path and the appropriate component index in this example.

    PYTHONPATH=checks python3 -B - <<'PY'
    from verify import Path, ROWS, parse, require
    for bits in (256,512):
        for index,j in enumerate((4,2,1)):
            data=parse(Path(f'result/{bits}.{j}.cover').read_text())
            for key,(rounded,net,parts) in data.items():
                target=ROWS[key][index]
                require(rounded>=target and net*1000000>=target,key,j)
    print('All new component bounds verified')
    PY

Remove the four Markdown indentation spaces when copying the shell example. For a separate selected-cell replay use bash extended/component.sh. For both tower precisions, the enlarged domain, the real and complex paths and the two builds of the auxiliary verifier use bash extended/rebuild.sh. Each script runs from the archive root in its own new working copy. To run the optional finite spectral comparison use the following in a fresh copy.

    g++ -O3 -std=c++17 -DNDEBUG -pthread extended/spot.cpp -lflint -lmpfr -lgmp -o spot
    OPENBLAS_NUM_THREADS=1 python3 -B extended/spot.py

## Formal proof boundary

Use Lean 4.37.1 and the corresponding Mathlib installation. In a separate copy, with that toolchain active, set LEAN_PATH to the absolute import path printed by lake env printenv LEAN_PATH in the configured Mathlib project. Then run the following.

    cd lean
    bash check.sh

The two positive modules are SMProfile.lean and Derivation.lean. Mutations.lean and Extra.lean are expected to fail. The checker validates 100 unique declarations, their dependency lists and the source ranges and types of the 34 and 10 expected failures. The only reported foundational axioms are propext, Classical.choice and Quot.sound. The archived reports are logs/lean.log, logs/extra-lean.log and evidence/formal.txt.

The formal implication assumes the analytical and interval evidence described by DirectEvidence, TranslatedEvidence, Limits and the individual convergence and comparison hypotheses. The ODE estimates, heat-kernel arguments, implementation and interval executions require separate examination. The extended quotient is checked by interval arithmetic outside Lean.

## Reproducing the figures and printed checks

From the figures directory run pdfLaTeX on sites.tex, bounds.tex and ladder.tex. They use TikZ and Palatino. The companion source archive already contains the three vector PDFs. For the paper, run pdfLaTeX, BibTeX and two further pdfLaTeX passes on manuscript in the unpacked source directory. The supplied bibliography file also permits a build without regenerating the bibliography.

With the article and submission sources available, run the following from the data archive root, adjusting the paths to those files.

    pdftotext -raw manuscript.pdf article.txt
    python3 -B checks/printed.py article.txt manuscript.tex manuscript.bbl

The check compares signed printed rows, minima, numerical enclosures, rounding directions and visible reference numbers. It counts every decimal or integer token, including indices, labels and page numbers. The remaining analytic constants and typesetting tokens are checked against the source, figure labels and an explicit register. A merged base and superscript in plain text is recorded as one token. The result depends on the text extractor. This consistency check does not prove analytic inequalities. See evidence/printed.txt.

## Provenance

The root manifest covers the public distribution. The per-run source lists under data preserve historical fingerprints. data/renaming.txt binds the historical and distributed digests for files with edited comments, worker labels or portable launch settings. Two revised symbolic helpers have an additional old-to-revised binding in checks/verify.py. The overlap data, interval endpoints, level weights, rounded ledger values and numerical solver expressions are retained. The comparison rows and diagnostic table are historical inputs only. The paper explains which estimates support each conclusion.
