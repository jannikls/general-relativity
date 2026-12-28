# Verification

## Checksums

```sh
# macOS
shasum -a 256 -c SHA256SUMS

# Linux
sha256sum -c SHA256SUMS
```

## Dependencies

Ubuntu 24.04:

```sh
sudo apt-get update
sudo apt-get install -y build-essential g++ libflint-dev libgmp-dev libmpfr-dev python3-venv python3-dev unzip
python3 -m venv .venv && source .venv/bin/activate
pip install python-flint sympy numpy scipy
```

macOS (Homebrew):

```sh
brew install flint gmp mpfr
python3 -m venv .venv && source .venv/bin/activate
pip install python-flint sympy numpy scipy
```

## Running a verifier

Unzip any code archive into a temporary directory and run its driver with assertions enabled (do not pass `-O` or `-OO`, which the drivers reject):

```sh
unzip -q verify/kerr-geodesics/Kerr-Resonance-Code.zip -d /tmp/verify-kerr
(cd /tmp/verify-kerr && python3 -B run_all.py)
```

Each archive includes a `README` with its entry point, expected runtime, and memory requirements.

## Rebuilding a PDF

```sh
unzip -q preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-source.zip -d /tmp/build-paper
(cd /tmp/build-paper && for pass in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex; done)
```

## Computational dependencies and scope notes

- **`Kerr-Resonance-Multiplicity.pdf`**: C++20 outward-rounded binary64 interval/affine arithmetic with 170-bit Arb tables, 760-bit Arb root isolation, and FLINT polynomial factorization. Covers exterior regular bound timelike tori ($0 \le a < 1, 0 < E < 1$); excludes exact extremality and zero-amplitude boundary orbits.
- **`Fourfold-Kerr-Isofrequency.pdf`**: FLINT/Arb interval Newton contractions at $a/M = 0.99999$ on a nonresonant frequency cube of radius $10^{-108}$, cross-checked with Boyer–Lindquist geodesic ODE integrations.
- **`Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf`**: C++20 FLINT/Arb and outward-rounded binary64 radial transport, 256-bit Arb Bernstein-ellipse Rouché patches, and fixed-charge concavity checks. Scope is neutral ($q = 0$) massive separated test Klein–Gordon fields on subextremal Kerr–Newman ($a^2 + Q^2 < M^2$); excludes charged fields, backreaction, transients, and exact extremality.
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`**: C++20 FLINT/Arb Taylor-model contractions linking Leaver continued fractions across $0 \le a < 1$ to extremal double-confluent Heun matching as $\sqrt{1-a^2} \to 0^+$. Tracks 12 gravitational quadrupole branches ($m=2, n=0\ldots 7$; $m=1, n=0\ldots 3$); makes no claim about untracked overtones.
- **`Kerr-dS-Real-EP3-SCC.pdf`**: 400-bit `python-flint`/Arb Taylor transport and Rouché winding proofs for the two real-parameter cubic exceptional points ($EP_3$). The global high-$m$ proof of $\beta < 1/2$ on rotating Kerr–dS is analytic prose, not machine-checked.
- **`Choptuik-All-Ell-Mode-Stability.pdf`**: Conditional on the published Reiterer–Trubowitz (2019, *CMP* 368; `arXiv:1203.3766`) background enclosure imported via `RefAplusB.dat` (which should be checked against the ancillary archive of `arXiv:1203.3766`). Uses C++20 FLINT/Arb, bounded binary64 finite-product kernels, energy currents, and weighted-$\ell^1$ right inverses. Establishes linear Floquet mode stability in the stated analytic profile spaces, not nonlinear 3+1D evolution.
- **`Christodoulou-3D-Polar-Instability.pdf`**: Small-$k$ instability theorem is analytic; finite-$k$ enclosures use 448-bit FLINT/Arb Picard/Taylor ODE bounds. Linear separated polar modes in the past cone only; no nonlinear evolution claim.
- **`Hirschmann-Eardley-Polar-Instability.pdf`**: Analytic past-cone matching with Arb remainder bounds for $\ell=1,2$ polar modes, and interval Cholesky checks for all-$\ell \ge 2$ axial energy currents on Hirschmann–Eardley and Evans–Coleman backgrounds.
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`**: Exact rational arithmetic (FLINT/SymPy) and Arb bounds for the 4-wave resonant tensor and 5th-order splitting. Perturbative/formal statement; nonlinear periodic existence and Banach Floquet stability remain open.
