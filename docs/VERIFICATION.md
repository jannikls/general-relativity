# Verification

## Checking digests

Run the top-level SHA-256 check from the root of the repository. On macOS:

```sh
shasum -a 256 -c docs/SHA256SUMS
```

On Linux:

```sh
sha256sum -c docs/SHA256SUMS
```

Most paper `code/` directories also contain their own `SHA256SUMS` or `MANIFEST.sha256` files covering every local input, script, and reference log.

## Tested dependencies

The verification suites were tested primarily with Python 3.12, FLINT 3.6.0, `python-flint` 0.9.0, SymPy 1.14.0, NumPy, SciPy, and a C++17/C++20 compiler (`g++` or `clang++`). Specific papers require additional tools:

- **Choptuik suites (`v1.1.0` release assets):** LAPACKE, OpenMP, and an x86-64 or Apple Silicon C++20 toolchain, plus Reiterer and Trubowitz's `RefAplusB.dat` fetched separately from `arXiv:1203.3766` (expected SHA-256: `db50272899ebff4a20bb916a3f488a72fff60fa28c0db2c221765fa150efdea9`).
- **Lean 4 suites:** Suites containing a `lean/` or `formal/` directory target Lean 4.37.1 (`elan` / `lake`) for replaying their auxiliary Lean declarations.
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

Run each suite from its `code/` directory with Python assertions enabled (`python3 -B`). Do not pass `-O` or `-OO`, because the drivers intentionally exit if optimization strips assertions.

For example, to replay the Kerr resonance multiplicity suite directly from the repository tree:

```sh
(cd kerr-geodesics/kerr-resonance-multiplicity/code && python3 -B run_all.py)
```

Each `code/` directory includes its own instructions file (`README.md` or `supplement/README.md`) naming the entry-point script and command-line options. Runtimes range from a few seconds for standalone rational checks to several hours for full parameter-grid replays; not every suite README records exact wall-clock time or peak memory.

## Rebuilding a manuscript PDF

Each paper folder contains an unpacked `source/` directory that builds with `pdflatex`:

```sh
(cd critical-collapse-and-censorship/christodoulou-3d-polar-instability/source && for pass in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex; done)
```

## Computational assumptions and scope limits

- **`Kerr-Resonance-Multiplicity.pdf`**: Uses C++17 outward-rounded binary64 interval and affine arithmetic with 170-bit Arb lookup tables, 760-bit Arb root isolation, and exact FLINT polynomial factorization. The theorem covers exterior regular bound timelike tori with $0 \le a < 1$ and $0 < E < 1$, excluding exact extremality and zero-amplitude boundary orbits.
- **`Fourfold-Kerr-Isofrequency.pdf`**: Uses FLINT and Arb interval Newton contractions at $a/M = 0.99999$ over a nonresonant frequency cube of radius $10^{-108}$, cross-checked against Boyer–Lindquist geodesic ODE integrations.
- **`Kerr-Newman-Global-Superradiance-Exact-Maximum.pdf`**: Combines C++20 FLINT and Arb code with outward-rounded binary64 radial transport, 256-bit Arb Bernstein-ellipse Rouché patches, and fixed-charge concavity checks. The scope is restricted to neutral ($q = 0$) massive separated test Klein–Gordon fields on subextremal Kerr–Newman black holes ($a^2 + Q^2 < M^2$), excluding charged fields, backreaction, transients, and exact extremality.
- **`Certified-Global-Bounds-And-Spin-Continuation-For-Massive-Spin-Two-On-Kerr.pdf`**: Uses C++20 FLINT and Arb bounds for the Fierz–Pauli separated system on Kerr and Schwarzschild, together with 131-slab spin continuation of the axisymmetric Gregory–Laflamme branch to its extremal limit. The global maximum is proved at $a = 0$, while the unrestricted rotating global maximum remains open.
- **`Kerr-Extremal-Ringdown-Bifurcation.pdf`**: Uses C++17 and Python FLINT/Arb Taylor-model contractions linking Leaver continued fractions across $0 \le a < 1$ to extremal double-confluent Heun matching as $\sqrt{1 - a^2} \to 0^+$. It tracks twelve gravitational quadrupole branches ($m = 2, n = 0 \ldots 7$ and $m = 1, n = 0 \ldots 3$) and makes no claim about untracked overtones.
- **`Rotating-Kerr-Quadratic-Quasinormal-Modes.pdf`**: Uses FLINT and Arb enclosures (width $\le 2 \times 10^{-34}$) for the minimal solution of the forced infinite recurrence for $22 \times 22 \to 44$ across 96 signed spins ($-0.96 \le a \le 0.999$) plus two-chart near-extremal continuation to $1 - a = 10^{-12}$. Near-extremal finite-system truncation error, continuous all-spin monotonicity, and identification with physical retarded strain remain open.
- **`Kerr-dS-Real-EP3-SCC.pdf`**: Uses 400-bit `python-flint` and Arb Taylor transport with Rouché winding proofs for the two real-parameter cubic exceptional points. The global high-$m$ argument that $\beta < 1/2$ on rotating Kerr–dS black holes is an analytic prose proof rather than a machine-checked certificate.
- **`Massive-Scalar-Strong-Cosmic-Censorship-Phase-Transition.pdf`**: Uses C++20 FLINT and Arb connection enclosures, 256-bit Arb angular inequalities, and 26,624 validated rectangles for the all-mode linear $H^1_{\mathrm{loc}}$ phase transition on a fixed near-extremal Reissner–Nordström–de Sitter black hole (horizon radii $63/64, 1, 3$; $M\mu_{\mathrm{crit}} \approx 0.0486636$, proved through $M\mu = M\sqrt{0.009}$), paired with empirical floating-point double-null simulations. The full rotating all-mode gap and the extremal limit remain open.
- **`Kerr-Newman-dS-Separated-Mode-Exclusions.pdf`**: Uses FLINT and Arb enclosures (1,692 Arb pairs) and 137 Lean 4.37.1 declarations covering auxiliary lemmas for separated-mode exclusions on the $63/64:1:3$ Kerr–Newman–de Sitter slice and the coupled radiative $m = 2$ branch enclosure on $0.434 \le a \le 0.435$. Existence above $a_{\mathrm{ps}}$, physical metric reconstruction, general-data excitation, and nonlinear evolution remain open.
- **`Kerr-dS-All-Subextremal-Spin-Two-Mode-Stability.pdf`**: Combines analytic ODE/Teukolsky arguments (building on Padhi's dual potential and bent phase) with FLINT/Arb checks and 389 Lean 4.37.1 declarations verifying the real-window obstruction for matched traces and auxiliary algebraic steps across all subextremal Kerr–dS spins including $a/M > 1$. The nonlinear consequence is stated conditionally on the metric classification and the Hintz–Petersen–Vasy theorem.
- **`Quantitative-Gravitational-Interior-Scattering-Of-Rotating-Kerr-Black-Holes.pdf`**: Uses C++20 FLINT and Arb interval enclosures for linear $s = \pm 2$ gravitational scattering across $0 < |a|/M < 1$, paired with 81 floating-point double-null vacuum evolutions. The rigorous theorem addresses linear scattering; nonlinear mass inflation and Kasner transitions remain open.
- **`Kerr-Inner-Horizon-Quantum-Flux.pdf`**: Combines integer interval data, FLINT/Arb transmission and monodromy enclosures, thermal omitted-mode loss bounds, and 183 auxiliary Lean 4.37.1 theorems (266 declarations) to prove opposite polar and equatorial signs and open colatitude zero intervals for the stationary subtracted Unruh scalar mode sum on eternal 4D Kerr at spins $0.90$, $0.95$, and $0.99$. Identification with a one-sided local stress limit is stated conditionally on the open-state, wave-propagation, and Hadamard subtraction hypotheses in the manuscript.
- **`Inner-Extremal-Regular-BH-Quantum-Flux-Blowup.pdf`**: Uses FLINT/Arb spectral enclosures and 291 auxiliary Lean 4 theorems (305 declarations) separated from the local point-splitting argument to prove strictly positive incoming Unruh flux and $V^{-6}$ affine stress blowup (faster than any power for infinite-order zeros) for a massless minimal scalar on two spherical and eight rotating cubic inner-extremal regular black holes, assuming the full matched Unruh covariance on the open trapped strip. Backreaction and nonlinear horizon evolution remain open.
- **`Second-Order-Horizon-Charge-Balance-On-Extremal-Kerr.pdf`**: Uses symbolic algebra and FLINT and Arb quadrature to certify the null-rotation gauge obstruction, compensated finite-cut horizon-charge balance law, and all 210 compensated quadratic coefficients to 54 decimal places on extremal Kerr ($|a| = M$), together with coupled Teukolsky floating-point evolutions passing 8/8 grid tolerance checks ($< 0.01\%$). General nonlinear vacuum instability and the late-time event-horizon limit remain open.
- **`Certified-Four-Dimensional-Hawking-Page-Times-And-Spin-Up-Threshold.pdf`**: Uses C++20 FLINT and Arb enclosures with analytic WKB and Volterra tail bounds for Teukolsky greybody factors to certify the Schwarzschild Page-time fractions and the linearized $O(a)$ scalar spin-up threshold $N_{\mathrm{crit}} = 32$. The global nonlinear spin-up attractor and full four-dimensional quantum extremal surfaces remain open.
- **`Near-Horizon-Kerr-Newman-One-Loop-Spectral-Crossings.pdf`**: Uses FLINT and Arb interval arithmetic (2,716 intervals) to certify the 68-digit synchronous radiative crossings, exact $a/M \ge 1/2$ unbounded-below onset, and 14-field local one-loop heat-kernel coefficient $a_4$ on near-horizon extremal Kerr–Newman. The complete Euclidean one-loop determinant and negative-mode quantum stability theorem remain open.
- **`Near-Extremal-Kerr-Efimov-And-Quadratic-Throats.pdf`**: Combines C++/Arb (256-bit and 512-bit) multi-machine reproduction logs, SymPy exact Bach tensor derivations, and 56 auxiliary Lean 4.37.1 theorems (63 declarations) to compute parameter-free near-extremal Kerr spin-two Efimov connection phases, correct Eq. (12) of Giacchini and Kolář (v1), and continue extremal throats in quadratic gravity. Nonlinear stability and global uniqueness of the continued throats remain open.
- **`Black-Hole-Gyroscopic-Tidal-Exchange.pdf`**: Combines exact spherical-harmonic and Stokes-flow symbolic derivations, numerical rational/metric crosswalks, and 48 auxiliary Lean 4.37.1 theorems (61 declarations) to compute the all-multipole antisymmetric horizon Einstein current on slowly driven 4D vacuum black holes. The result is a local horizon projection at specified charges; nonlinear dynamical evolution and strong-frequency regimes remain open.
- **`Black-Hole-Cubic-Love-DimReg-Scheme-Conversion.pdf`**: Combines exact rational field solvers, angular reductions, dimensional-regularization matching tables, and 241 auxiliary Lean 4.37.1 theorems (297 declarations) to derive the all-rank scheme-conversion rule and evanescent exchange shifts for stationary 4D Schwarzschild cubic Love numbers. The all-rank relation assumes the regularity, flux, and projection hypotheses in the manuscript; unrestricted growing branches and low-charge identifications remain open.
- **`Choptuik-All-Ell-Mode-Stability.pdf`**: Conditional on the published Reiterer and Trubowitz background enclosure (2019, *Communications in Mathematical Physics* 368; `arXiv:1203.3766`), whose `RefAplusB.dat` file is omitted from the redistributed release archive due to arXiv's non-exclusive license and must be fetched and hash-checked by the user. Decisive sectors (`spherical`, `dipole`, and `quadrupole` / finite-product kernels) rely on IEEE 754 binary64/x87 arithmetic with explicit hand-counted rounding budgets rather than pure Arb interval arithmetic throughout. The result addresses linear Floquet mode stability in the stated analytic profile spaces, not nonlinear 3+1D evolution.
- **`Choptuik-Decay-and-Linear-Spectral-Gap.pdf`**: Depends on the `Choptuik-All-Ell-Mode-Stability.pdf` companion manuscript and the Reiterer and Trubowitz background enclosure (`arXiv:1203.3766`, omitted from the redistributed archive due to licensing) together with a local quadrupole disk enclosure. Uses Python with `python-flint`, archived interval certificates, energy currents, and integer and ball arithmetic to derive physical-space Sobolev decay for smooth solution traces (without assuming perturbation analyticity), linear-in-$\ell$ spectral gap growth, and the widened polar quadrupole strip. Neither the linear mode count nor the envelope matching establishes nonlinear threshold evolution.
- **`Christodoulou-3D-Polar-Instability.pdf`**: The small-$k$ instability theorem is analytic, while the thirty finite-$k$ enclosures use 448-bit FLINT and Arb Picard and Taylor ODE bounds. The results address linear separated polar modes in the past cone and make no claim about nonlinear evolution.
- **`Hirschmann-Eardley-Polar-Instability.pdf`**: Uses analytic past-cone matching with Arb remainder bounds for the $\ell = 1$ and $\ell = 2$ polar modes, and interval Cholesky checks for the all-$\ell \ge 2$ axial energy currents on the Hirschmann–Eardley and Evans–Coleman backgrounds.
- **`Relativistic-Fluid-Self-Similar-Quadrupole-Instability.pdf`**: Uses C++20 FLINT and Arb validated shooting, convex-minimum bounds, and moving frequency disks across $0 < \kappa \le 0.0106$ to enclose the 41-digit Ori–Piran local visibility threshold, prove strict quadrupole growth-rate monotonicity $s'(\kappa) \ge 23191/6675$, count one simple real zero per moving disk, and derive Lipschitz-to-analytic sonic regularity under a continuous matched-state hypothesis. Exterior nonlinear evolution remains open.
- **`Evans-Coleman-Existence-Monopole-And-Transfer.pdf`**: Combines high-precision FLINT/Arb power-series and contour enclosures, frequency-cover grids, and 821 auxiliary Lean 4.37.1 theorems (1,453 declarations across 132 files) to construct the 4D radiation-fluid ($w = 1/3$) Evans–Coleman spacetime with real-analytic sonic crossing, certify the unique simple right-half-plane spherical exponent near $2.81055254882715$ and all-degree axial exclusion modulo gauge, and transfer the background to complex coefficient disks. Physical classification of positive-degree polar perturbations remains open.
- **`Kerr-AdS-Hawking-Reall-Mode-Stability-Threshold.pdf`**: Combines analytic Teukolsky arguments with FLINT/Arb enclosures (certifying 14 stationary intersections at $r_+/L = 3/5$) and 161 Lean 4.37.1 theorems (305 declarations) covering auxiliary algebraic and analytic steps for the sharp $|\Omega_H| L \le 1$ mode-stability dichotomy on 4D subextremal Kerr–AdS black holes. The statements concern the coupled spin-two curvature equations; metric reconstruction requires additional compatibility conditions.
- **`Smooth-Non-Analytic-Kerr-dS-Uniqueness.pdf`**: Combines analytic geometric PDE proofs with FLINT, Arb, and SymPy checks and 82 Lean 4.37.1 declarations covering specified algebraic, differential, and maximum-principle implications. Neither complete classification theorem (Theorem A or Theorem B) is formalized end-to-end in Lean; the local $C^3$-marked uniqueness theorems rely on the analytic arguments in the manuscript. Note also the substantial overlap of conclusions with Kuang's Theorem G (Physics Commons `#8852`, 27 December 2026), discussed in Section I.D of the manuscript.
- **`Vacuum-AdS4-Standing-Geon-Splitting.pdf`**: Uses exact rational arithmetic in FLINT and SymPy together with Arb bounds for the four-wave resonant tensor and fifth-order splitting. The statements are perturbative and formal; nonlinear periodic existence and Banach Floquet stability remain open.
- **`Tree-Level-Graviton-Positivity-Spin-Bound.pdf`**: Uses 923 Lean 4.37.1 declarations to verify the upper crossing inequalities through degree 32 (271 constraints) and separate exact elimination for sharpness of $J \ge n + 3$ ($3 \le n \le 32$). All certified graviton coupling bounds hold at tree level in the reduced elastic moment problem; the physical all-helicity edge remains open.
- **`Nonlinear-fT-Asymptotically-Flat-Metric-Nonuniqueness.pdf`**: Combines analytic teleparallel PDE constructions with 1,632 Euler–Lagrange residual checks, 912 Arb enclosures, and 161 Lean 4.37.1 theorems across 17 modules covering auxiliary algebraic and ODE identities. The full manifold PDE constructions and linearized instability arguments are analytic prose rather than end-to-end Lean formalizations; the inner end is incomplete and comparisons cross a past horizon.
- **`DSZ-fR-Fixed-Point-Smoothness-Obstruction.pdf`**: Uses C++/Arb interval enclosures, independent C++ checks, and 40 auxiliary Lean 4.37.1 theorems (43 declarations) to prove the $C^4$ obstruction ($8.7680 < A < 10.1774$ vs. $A = 0$) at $18/13$ across the printed Demmel–Saueressig–Zanusso origin rounding box and certify a locally isolated analytic crossing near $2.60615256142636$. Numerical continuation of the flow beyond $R = 9$ carries no interval guarantee.
- **`3D-Cubic-Klein-Gordon-Breather-Nonexistence.pdf`**: Uses C++20 FLINT and Arb interval enclosures (1,012 starting boxes, 2,128 shooting leaves, 1,730 strip columns, and a certified Stokes constant $K_3$) combined with analytic core classification and imaginary-axis boundary-value estimates. The nonexistence theorem covers real classical radial finite-energy solutions with amplitude-to-detuning ratio up to $23.7$ and subharmonic periods $2\pi m/\omega$ under an explicit small-amplitude threshold $\varepsilon$, leaving unrestricted amplitude ratios and nonradial fields open.
- **`Radial-Breathers-Sine-Gordon-and-Phi4.pdf`**: Uses FLINT and Arb interval enclosures and 90 Lean 4.37.1 theorems (112 declarations) covering auxiliary identities to extend 3+1D radial sine-Gordon and $\phi^4$ breather nonexistence through $45\varepsilon/\sqrt{\lambda}$ (including the two-node profile) under an existential smallness threshold, plus nonradial detuning and $2\varepsilon/\sqrt{\lambda}$ bounded-rescaled-mass restrictions. Unrestricted nonradial breathers through $45\varepsilon/\sqrt{\lambda}$ remain open.
- **`4D-SU3-SU2-Strong-Coupling-Mass-Gap-Area-Law.pdf`**: Uses integer and FLINT/Arb interval arithmetic together with 41 auxiliary Lean 4.37.1 theorems (44 declarations) to certify the transfer-matrix mass gap and asymptotic fundamental Wilson-loop area law for pure 4D Wilson lattice gauge theory in finite and infinite free spatial boxes at fixed lattice spacing — at least $\log(1.0001)$ for $SU(3)$ on $0 \le \beta \le 1.150$ and $\log(1.00005)$ for $SU(2)$ on $0 \le \beta \le 0.8232$ — with an explicit return barrier showing why the unrestricted $SU(2)$ memory estimate fails at $\beta = 0.850$. Representation theory, induction proofs, and infinite-volume reconstructions are analytic prose; no continuum limit is taken.
- **`3D-SU3-SU2-Strong-Coupling-Mass-Gap-Area-Law.pdf`**: Uses integer and FLINT/Arb interval arithmetic together with 26 auxiliary Lean 4.37.1 theorems (29 declarations) to certify the transfer-matrix mass gap and asymptotic fundamental Wilson-loop area law for pure 3D Wilson lattice gauge theory at fixed lattice spacing — at least $\log(1.0005)$ for $SU(3)$ on $0 \le \beta \le 2.000$ and $\log(1.0002)$ for $SU(2)$ on $0 \le \beta \le 1.362$ — along with explicit finite-size perimeter costs. Representation theory and infinite-volume reconstructions are analytic prose; no continuum limit is taken.
- **`Uniform-SU2-Yang-Mills-Matrix-Mass-Gap.pdf`**: Uses integer and FLINT/Arb interval enclosures through $N = 60$, a six-moment centred-Hamiltonian polynomial bound for $N \ge 61$, and 43 auxiliary Lean 4.37.1 theorems (66 declarations) to prove $E_1 - E_0 \ge 1.100\,((N - 1) g^2)^{1/3}$ for every finite $N \ge 2$ and $g > 0$ in colour-singlet bosonic $SU(2)$ matrix quantum mechanics (retaining all flavour representations), plus the two-matrix enclosure $1.2441455 < (E_1 - E_0)/F < 1.2441503$. The result concerns finite-dimensional matrix quantum mechanics rather than continuum field theory; sensitivity tests are documented in `code/BREAKER.md` and `code/SCOPE.md`.
