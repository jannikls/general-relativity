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
- **`Certified-Global-Bounds-And-Spin-Continuation-For-Massive-Spin-Two-On-Kerr.pdf`**: Uses C++20 FLINT and Arb bounds for the Fierz–Pauli separated system on Kerr and Schwarzschild, together with 131-slab spin continuation of the axisymmetric Gregory–Laflamme branch to its extremal limit. The global maximum is proved at $a = 0$, while the unrestricted rotating global maximum remains open.
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`**: Uses C++20 FLINT and Arb Taylor-model contractions linking Leaver continued fractions across $0 \le a < 1$ to extremal double-confluent Heun matching as $\sqrt{1 - a^2} \to 0^+$. It tracks twelve gravitational quadrupole branches ($m = 2, n = 0 \ldots 7$ and $m = 1, n = 0 \ldots 3$) and makes no claim about untracked overtones.
- **`Kerr-dS-Real-EP3-SCC.pdf`**: Uses 400-bit `python-flint` and Arb Taylor transport with Rouché winding proofs for the two real-parameter cubic exceptional points. The global high-$m$ proof that $\beta < 1/2$ on rotating Kerr–dS black holes is an analytic prose proof rather than a machine-checked certificate.
- **`Massive-Scalar-Strong-Cosmic-Censorship-Phase-Transition.pdf`**: Uses C++20 FLINT and Arb connection enclosures, 256-bit Arb angular inequalities, and 26,624 validated rectangles for the all-mode phase transition on near-extremal Reissner–Nordström–de Sitter black holes, paired with empirical double-null simulations. The full rotating all-mode gap and the extremal limit remain open.
- **`Quantitative-Gravitational-Interior-Scattering-Of-Rotating-Kerr-Black-Holes.pdf`**: Uses C++20 FLINT and Arb interval enclosures for linear $s = \pm 2$ gravitational scattering across $0 < |a|/M < 1$, paired with 81 numerical double-null vacuum evolutions. The rigorous theorem addresses linear scattering; nonlinear mass inflation and Kasner transitions remain open.
- **`Second-Order-Horizon-Charge-Balance-On-Extremal-Kerr.pdf`**: Uses symbolic algebra and 50-digit FLINT and Arb quadrature to certify the null-rotation gauge obstruction, compensated finite-cut balance law, and 105 quadratic couplings on extremal Kerr ($|a| = M$), together with coupled Teukolsky numerical evolutions. General nonlinear vacuum instability and the late-time event-horizon limit remain open.
- **`Certified-Four-Dimensional-Hawking-Page-Times-And-Spin-Up-Threshold.pdf`**: Uses C++20 FLINT and Arb enclosures with analytic WKB and Volterra tail bounds for Teukolsky greybody factors to certify the Schwarzschild Page-time fractions, the linearized $O(a)$ scalar spin-up threshold $N_{\mathrm{crit}} = 32$, and the lower bound excluding Table I of Taylor, Chambers, and Hiscock (1998). The global nonlinear spin-up attractor and full four-dimensional quantum extremal surfaces remain open.
- **`Choptuik-All-Ell-Mode-Stability.pdf`**: Conditional on the published Reiterer and Trubowitz background enclosure (2019, *Communications in Mathematical Physics* 368; `arXiv:1203.3766`), which is imported via `RefAplusB.dat`. Independent auditors should verify that `RefAplusB.dat` matches the ancillary archive on arXiv. The code uses C++20 FLINT and Arb, bounded binary64 finite-product kernels, energy currents, and weighted-$\ell^1$ right inverses to establish linear Floquet mode stability in the stated analytic profile spaces, not nonlinear 3+1D evolution.
- **`Choptuik-Decay-and-Linear-Spectral-Gap.pdf`**: Builds on the Reiterer and Trubowitz background enclosure (`arXiv:1203.3766`, omitted from the redistributed code archive due to licensing; needed only to repeat the original table comparison) and a separate local quadrupole disk enclosure. Uses Python with `python-flint`, archived interval certificates, energy currents, and integer and ball arithmetic to certify physical-space Sobolev decay for smooth solution traces (without assuming perturbation analyticity), linear-in-$\ell$ spectral gap growth, and the widened polar quadrupole strip. Neither the linear mode count nor the envelope matching establishes nonlinear threshold evolution.
- **`Christodoulou-3D-Polar-Instability.pdf`**: The small-$k$ instability theorem is analytic, while the thirty finite-$k$ enclosures use 448-bit FLINT and Arb Picard and Taylor ODE bounds. The results address linear separated polar modes in the past cone and make no claim about nonlinear evolution.
- **`Hirschmann-Eardley-Polar-Instability.pdf`**: Uses analytic past-cone matching with Arb remainder bounds for the $\ell = 1$ and $\ell = 2$ polar modes, and interval Cholesky checks for the all-$\ell \ge 2$ axial energy currents on the Hirschmann–Eardley and Evans–Coleman backgrounds.
- **`Relativistic-Fluid-Self-Similar-Quadrupole-Instability.pdf`**: Uses C++20 FLINT and Arb Taylor enclosures with infinite remainder bounds and invariant exterior trapping sets across 48 panels covering $0 < \kappa \le 0.0106$. The theorem establishes linear polar $\ell = 2$ mode existence inside the past light cone and leaves uniqueness of the root, exterior matching, and nonlinear evolution open.
- **`Gravitational-Mode-Stability-Of-Kerr-AdS-Up-To-The-Hawking-Reall-Bound.pdf`**: Uses C++20 FLINT and Arb interval enclosures, 4,096 parameter tiles, and contour winding integrals to establish gravitational ($s = \pm 2$) mode stability on $1/2 \le R \le 2$ and $0 \le a \le \min(R^2, 3/4)$ including $\Omega_H L = 1$. Extending the proof across $R < 1/2$, $R > 2$, and $a > 3/4$ remains outside the scope of this manuscript.
- **`Smooth-Non-Analytic-Kerr-dS-Uniqueness.pdf`**: Combines analytic geometric PDE proofs with FLINT, Arb, and SymPy checks and 82 Lean 4.37.1 declarations covering specified algebraic, differential, and maximum-principle implications. Neither complete classification theorem is formalized end-to-end in Lean; the local $C^3$-marked uniqueness theorems rely on the analytic arguments in the manuscript.
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`**: Uses exact rational arithmetic in FLINT and SymPy together with Arb bounds for the four-wave resonant tensor and fifth-order splitting. The statements are perturbative and formal; nonlinear periodic existence and Banach Floquet stability remain open.
- **`Unconditional-3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf`**: Uses C++20 FLINT and Arb interval enclosures (1,012 starting boxes, 2,128 shooting leaves, 1,730 strip columns, and a certified Stokes constant $K_3$) combined with analytic core classification and imaginary-axis boundary-value estimates. The nonexistence theorem covers real classical radial finite-energy solutions with amplitude-to-detuning ratio up to $23.7$ and subharmonic periods $2\pi m/\omega$ under the stated smallness threshold, leaving unrestricted amplitude ratios and nonradial fields open.
- **`Radial-Breathers-Sine-Gordon-and-Phi4.pdf`**: Uses FLINT and Arb interval enclosures for the 3D ground state, complex singularity height, and thirty-digit $\phi^4$ second-harmonic coefficient $K_2$, paired with an elementary alternating-series proof that $K_\mu < -1118/945$ for 3+1D sine-Gordon. The exclusions apply to small time-even radial breathers near the positive nodeless branch and leave nodal branches, two space dimensions, and outgoing radiation lifetimes open.
