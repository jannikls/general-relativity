# Verification

## Checking archive hashes

Run the SHA-256 check from the root of the repository. On macOS:

```sh
shasum -a 256 -c SHA256SUMS
```

On Linux:

```sh
sha256sum -c SHA256SUMS
```

## Installing dependencies

On Ubuntu 24.04, install FLINT, GMP, MPFR, a C++20 compiler, and the Python packages:

```sh
sudo apt-get update
sudo apt-get install -y build-essential g++ libflint-dev libgmp-dev libmpfr-dev python3-venv python3-dev unzip
python3 -m venv .venv
source .venv/bin/activate
pip install python-flint sympy numpy scipy
```

On macOS with Homebrew:

```sh
brew install flint gmp mpfr
python3 -m venv .venv
source .venv/bin/activate
pip install python-flint sympy numpy scipy
```

## Running a verification suite

Extract any code archive into a temporary directory and run its entry-point script with Python assertions enabled. Do not pass `-O` or `-OO`, because the drivers intentionally exit if optimization strips assertions.

For example, to replay the Kerr resonance multiplicity suite:

```sh
unzip -q verify/kerr-geodesics/Kerr-Resonance-Code.zip -d /tmp/verify-kerr
(cd /tmp/verify-kerr && python3 -B run_all.py)
```

Each archive contains its own README listing the entry point, command-line options, expected runtime, and memory usage.

## Rebuilding a manuscript PDF

Each preprint in `preprints/` has a matching source archive that builds with `pdflatex`:

```sh
unzip -q preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-source.zip -d /tmp/build-paper
(cd /tmp/build-paper && for pass in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex; done)
```

## Computational assumptions and scope limits

- **`Kerr-Resonance-Multiplicity.pdf`**: Uses C++20 outward-rounded binary64 interval and affine arithmetic with 170-bit Arb lookup tables, 760-bit Arb root isolation, and exact FLINT polynomial factorization. The theorem covers exterior regular bound timelike tori with $0 \le a < 1$ and $0 < E < 1$, excluding exact extremality and zero-amplitude boundary orbits.
- **`Fourfold-Kerr-Isofrequency.pdf`**: Uses FLINT and Arb interval Newton contractions at $a/M = 0.99999$ over a nonresonant frequency cube of radius $10^{-108}$, cross-checked against Boyer–Lindquist geodesic ODE integrations.
- **`Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf`**: Combines C++20 FLINT and Arb code with outward-rounded binary64 radial transport, 256-bit Arb Bernstein-ellipse Rouché patches, and fixed-charge concavity checks. The scope is restricted to neutral ($q = 0$) massive separated test Klein–Gordon fields on subextremal Kerr–Newman black holes ($a^2 + Q^2 < M^2$), excluding charged fields, backreaction, transients, and exact extremality.
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`**: Uses C++20 FLINT and Arb Taylor-model contractions linking Leaver continued fractions across $0 \le a < 1$ to extremal double-confluent Heun matching as $\sqrt{1 - a^2} \to 0^+$. It tracks twelve gravitational quadrupole branches ($m = 2, n = 0 \ldots 7$ and $m = 1, n = 0 \ldots 3$) and makes no claim about untracked overtones.
- **`Kerr-dS-Real-EP3-SCC.pdf`**: Uses 400-bit `python-flint` and Arb Taylor transport with Rouché winding proofs for the two real-parameter cubic exceptional points. The global high-$m$ proof that $\beta < 1/2$ on rotating Kerr–dS black holes is an analytic prose proof rather than a machine-checked certificate.
- **`Choptuik-All-Ell-Mode-Stability.pdf`**: Conditional on the published Reiterer and Trubowitz background enclosure (2019, *Communications in Mathematical Physics* 368; `arXiv:1203.3766`), which is imported via `RefAplusB.dat`. Independent auditors should verify that `RefAplusB.dat` matches the ancillary archive on arXiv. The code uses C++20 FLINT and Arb, bounded binary64 finite-product kernels, energy currents, and weighted-$\ell^1$ right inverses to establish linear Floquet mode stability in the stated analytic profile spaces, not nonlinear 3+1D evolution.
- **`Christodoulou-3D-Polar-Instability.pdf`**: The small-$k$ instability theorem is analytic, while the thirty finite-$k$ enclosures use 448-bit FLINT and Arb Picard and Taylor ODE bounds. The results address linear separated polar modes in the past cone and make no claim about nonlinear evolution.
- **`Hirschmann-Eardley-Polar-Instability.pdf`**: Uses analytic past-cone matching with Arb remainder bounds for the $\ell = 1$ and $\ell = 2$ polar modes, and interval Cholesky checks for the all-$\ell \ge 2$ axial energy currents on the Hirschmann–Eardley and Evans–Coleman backgrounds.
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`**: Uses exact rational arithmetic in FLINT and SymPy together with Arb bounds for the four-wave resonant tensor and fifth-order splitting. The statements are perturbative and formal; nonlinear periodic existence and Banach Floquet stability remain open.
