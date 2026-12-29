# Verification

## Checking digests

Run the top-level SHA-256 check from the root of the repository. On macOS:

```sh
shasum -a 256 -c SHA256SUMS
```

On Linux:

```sh
sha256sum -c SHA256SUMS
```

Most subdirectories under `verify/` also contain their own `SHA256SUMS` or `MANIFEST.sha256` files covering every local input, script, and reference log.

## Tested dependencies

The verification suites were tested primarily with Python 3.12, FLINT 3.6.0, `python-flint` 0.9.0, SymPy 1.14.0, NumPy, SciPy, and a C++17/C++20 compiler (`g++` or `clang++`). Specific papers require additional tools:

- **Choptuik suites (`v1.1.0` release assets):** LAPACKE, OpenMP, and an x86-64 or Apple Silicon C++20 toolchain, plus Reiterer and Trubowitz's `RefAplusB.dat` fetched separately from `arXiv:1203.3766` (expected SHA-256: `db50272899ebff4a20bb916a3f488a72fff60fa28c0db2c221765fa150efdea9`).
- **Smooth non-analytic Kerr–dS uniqueness:** Lean 4.37.1 (`elan` / `lake`) for replaying the 82 auxiliary Lean declarations.
- **Fourfold Kerr isofrequency:** GMP C++ development headers (`libgmp-dev` / `gmpxx`).

On Ubuntu 24.04:

```sh
sudo apt-get update
sudo apt-get install -y build-essential g++ libflint-dev libgmp-dev libmpfr-dev python3-venv python3-dev
python3 -m venv .venv
source .venv/bin/activate
pip install python-flint==0.9.0 sympy==1.14.0 numpy scipy mpmath
```

On macOS with Homebrew:

```sh
brew install flint gmp mpfr
python3 -m venv .venv
source .venv/bin/activate
pip install python-flint==0.9.0 sympy==1.14.0 numpy scipy mpmath
```

## Running a verification suite

Run each suite from its directory under `verify/` with Python assertions enabled (`python3 -B`). Do not pass `-O` or `-OO`, because the drivers intentionally exit if optimization strips assertions.

For example, to replay the Kerr resonance multiplicity suite directly from the repository tree:

```sh
(cd verify/kerr-geodesics/Kerr-Resonance/code && python3 -B run_all.py)
```

Each verification directory includes its own instructions file (`README.md`, `code/README.md`, or `supplement/README.md`) naming the entry-point script and command-line options. Runtimes range from a few seconds for standalone rational checks to several hours for full parameter-grid replays; not every suite README records exact wall-clock time or peak memory.

## Rebuilding a manuscript PDF

Each preprint in `preprints/` has an unpacked source directory (`*-source/`) that builds with `pdflatex`:

```sh
(cd preprints/critical-collapse-and-censorship/Christodoulou-3D-Polar-Instability-source && for pass in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex; done)
```

## Computational assumptions and scope limits

- **`Kerr-Resonance-Multiplicity.pdf`**: Uses C++17 outward-rounded binary64 interval and affine arithmetic with 170-bit Arb lookup tables, 760-bit Arb root isolation, and exact FLINT polynomial factorization. The theorem covers exterior regular bound timelike tori with $0 \le a < 1$ and $0 < E < 1$, excluding exact extremality and zero-amplitude boundary orbits.
- **`Fourfold-Kerr-Isofrequency.pdf`**: Uses FLINT and Arb interval Newton contractions at $a/M = 0.99999$ over a nonresonant frequency cube of radius $10^{-108}$, cross-checked against Boyer–Lindquist geodesic ODE integrations.
- **`Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf`**: Combines C++20 FLINT and Arb code with outward-rounded binary64 radial transport, 256-bit Arb Bernstein-ellipse Rouché patches, and fixed-charge concavity checks. The scope is restricted to neutral ($q = 0$) massive separated test Klein–Gordon fields on subextremal Kerr–Newman black holes ($a^2 + Q^2 < M^2$), excluding charged fields, backreaction, transients, and exact extremality.
- **`Certified-Global-Bounds-And-Spin-Continuation-For-Massive-Spin-Two-On-Kerr.pdf`**: Uses C++20 FLINT and Arb bounds for the Fierz–Pauli separated system on Kerr and Schwarzschild, together with 131-slab spin continuation of the axisymmetric Gregory–Laflamme branch to its extremal limit. The global maximum is proved at $a = 0$, while the unrestricted rotating global maximum remains open.
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`**: Uses C++17 and Python FLINT/Arb Taylor-model contractions linking Leaver continued fractions across $0 \le a < 1$ to extremal double-confluent Heun matching as $\sqrt{1 - a^2} \to 0^+$. It tracks twelve gravitational quadrupole branches ($m = 2, n = 0 \ldots 7$ and $m = 1, n = 0 \ldots 3$) and makes no claim about untracked overtones.
- **`Kerr-dS-Real-EP3-SCC.pdf`**: Uses 400-bit `python-flint` and Arb Taylor transport with Rouché winding proofs for the two real-parameter cubic exceptional points. The global high-$m$ argument that $\beta < 1/2$ on rotating Kerr–dS black holes is an analytic prose proof rather than a machine-checked certificate.
- **`Massive-Scalar-Strong-Cosmic-Censorship-Phase-Transition.pdf`**: Uses C++20 FLINT and Arb connection enclosures, 256-bit Arb angular inequalities, and 26,624 validated rectangles for the all-mode linear $H^1_{\mathrm{loc}}$ phase transition on a fixed near-extremal Reissner–Nordström–de Sitter black hole (horizon radii $63/64, 1, 3$; $M\mu_{\mathrm{crit}} \approx 0.0486636$, proved through $M\mu = M\sqrt{0.009}$), paired with empirical floating-point double-null simulations. The full rotating all-mode gap and the extremal limit remain open.
- **`Quantitative-Gravitational-Interior-Scattering-Of-Rotating-Kerr-Black-Holes.pdf`**: Uses C++20 FLINT and Arb interval enclosures for linear $s = \pm 2$ gravitational scattering across $0 < |a|/M < 1$, paired with 81 floating-point double-null vacuum evolutions. The rigorous theorem addresses linear scattering; nonlinear mass inflation and Kasner transitions remain open.
- **`Second-Order-Horizon-Charge-Balance-On-Extremal-Kerr.pdf`**: Uses symbolic algebra and 50-digit FLINT and Arb quadrature together with coupled Teukolsky floating-point evolutions on extremal Kerr ($|a| = M$). **Known draft issue:** Theorem 3 and the abstract in this draft certify the uncompensated frame-dependent rate (adding the compensator flips 6 of 25 diagonal signs and shrinks $\ell = m$ entries by 86–94%), and the dynamical check missed its preset tolerance. A compensated revision is pending. General nonlinear vacuum instability and the late-time event-horizon limit remain open.
- **`Certified-Four-Dimensional-Hawking-Page-Times-And-Spin-Up-Threshold.pdf`**: Uses C++20 FLINT and Arb enclosures with analytic WKB and Volterra tail bounds for Teukolsky greybody factors to certify the Schwarzschild Page-time fractions and the linearized $O(a)$ scalar spin-up threshold $N_{\mathrm{crit}} = 32$. The global nonlinear spin-up attractor and full four-dimensional quantum extremal surfaces remain open.
- **`Choptuik-All-Ell-Mode-Stability.pdf`**: Conditional on the published Reiterer and Trubowitz background enclosure (2019, *Communications in Mathematical Physics* 368; `arXiv:1203.3766`), whose `RefAplusB.dat` file is omitted from the redistributed release archive due to arXiv's non-exclusive license and must be fetched and hash-checked by the user. Decisive sectors (`spherical`, `dipole`, and `quadrupole` / finite-product kernels) rely on IEEE 754 binary64/x87 arithmetic with explicit hand-counted rounding budgets rather than pure Arb interval arithmetic throughout. The result addresses linear Floquet mode stability in the stated analytic profile spaces, not nonlinear 3+1D evolution.
- **`Choptuik-Decay-and-Linear-Spectral-Gap.pdf`**: Depends on the `Choptuik-All-Ell-Mode-Stability.pdf` companion manuscript and the Reiterer and Trubowitz background enclosure (`arXiv:1203.3766`, omitted from the redistributed archive due to licensing) together with a local quadrupole disk enclosure. Uses Python with `python-flint`, archived interval certificates, energy currents, and integer and ball arithmetic to derive physical-space Sobolev decay for smooth solution traces (without assuming perturbation analyticity), linear-in-$\ell$ spectral gap growth, and the widened polar quadrupole strip. Neither the linear mode count nor the envelope matching establishes nonlinear threshold evolution.
- **`Christodoulou-3D-Polar-Instability.pdf`**: The small-$k$ instability theorem is analytic, while the thirty finite-$k$ enclosures use 448-bit FLINT and Arb Picard and Taylor ODE bounds. The results address linear separated polar modes in the past cone and make no claim about nonlinear evolution.
- **`Hirschmann-Eardley-Polar-Instability.pdf`**: Uses analytic past-cone matching with Arb remainder bounds for the $\ell = 1$ and $\ell = 2$ polar modes, and interval Cholesky checks for the all-$\ell \ge 2$ axial energy currents on the Hirschmann–Eardley and Evans–Coleman backgrounds.
- **`Relativistic-Fluid-Self-Similar-Quadrupole-Instability.pdf`**: Uses C++20 FLINT and Arb Taylor enclosures with infinite remainder bounds and invariant exterior trapping sets across 48 panels covering $0 < \kappa \le 0.0106$. The theorem establishes existence by sign change of a linear polar $\ell = 2$ mode inside the past light cone and leaves uniqueness of the root, exterior matching, and nonlinear evolution open.
- **`Gravitational-Mode-Stability-Of-Kerr-AdS-Up-To-The-Hawking-Reall-Bound.pdf`**: Uses C++20 FLINT and Arb interval enclosures, 4,096 parameter tiles, and contour winding integrals to establish gravitational ($s = \pm 2$) mode stability on $1/2 \le R \le 2$ and $0 \le a \le \min(R^2, 3/4)$ including $\Omega_H L = 1$. Extending the proof across $R < 1/2$, $R > 2$, and $a > 3/4$ remains outside the scope of this manuscript.
- **`Smooth-Non-Analytic-Kerr-dS-Uniqueness.pdf`**: Combines analytic geometric PDE proofs with FLINT, Arb, and SymPy checks and 82 Lean 4.37.1 declarations covering specified algebraic, differential, and maximum-principle implications. Neither complete classification theorem (Theorem A or Theorem B) is formalized end-to-end in Lean; the local $C^3$-marked uniqueness theorems rely on the analytic arguments in the manuscript. Note also the substantial overlap of conclusions with Kuang's Theorem G (Physics Commons `#8852`, 27 December 2026), discussed in Section I.D of the manuscript.
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`**: Uses exact rational arithmetic in FLINT and SymPy together with Arb bounds for the four-wave resonant tensor and fifth-order splitting. The statements are perturbative and formal; nonlinear periodic existence and Banach Floquet stability remain open.
- **`3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf`**: Uses C++20 FLINT and Arb interval enclosures (1,012 starting boxes, 2,128 shooting leaves, 1,730 strip columns, and a certified Stokes constant $K_3$) combined with analytic core classification and imaginary-axis boundary-value estimates. The nonexistence theorem covers real classical radial finite-energy solutions with amplitude-to-detuning ratio up to $23.7$ and subharmonic periods $2\pi m/\omega$ under an explicit small-amplitude threshold $\varepsilon$, leaving unrestricted amplitude ratios and nonradial fields open.
- **`Radial-Breathers-Sine-Gordon-and-Phi4.pdf`**: Uses FLINT and Arb interval enclosures for the 3D ground state, complex singularity height, and thirty-digit $\phi^4$ second-harmonic coefficient $K_2$, paired with an elementary alternating-series proof that $K_\mu < -1118/945$ for 3+1D sine-Gordon. The exclusions apply to small time-even radial breathers near the positive nodeless branch and leave nodal branches, two space dimensions, and outgoing radiation lifetimes open.
