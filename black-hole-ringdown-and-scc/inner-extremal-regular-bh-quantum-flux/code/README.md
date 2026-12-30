# Quantum Unruh Flux Blowup on Spherical, Rotating, and Ultra-Flat Inner-Extremal Regular Black Holes, Exact Bessel Focusing Clock, and Large-Separation Scaling

Jannik Schilling  
Computational companion and mathematical supplement

## Which results can be reproduced?

The observable is the renormalized contraction on the contracting outgoing principal ray with remaining affine distance \(V=r-r_-\). The benchmarks set \(r_-=1\). The field is one real massless minimally coupled scalar. The input specifies both outer banks with matched phases, empty incoming infinity, the full Gaussian covariance and commutator, open Hadamard regularity and no additional threshold or zero-frequency data. See [the spherical counterexample](proofs/sphere/LOCAL.md) and [the rotating one](proofs/rotation/LOCAL.md). A smooth covariance addition on the open strip can shift the answer.

* [Spherical bounds](proofs/sphere/BOUNDS.md) and [monopole integration](proofs/optics/SPECTRUM.md) give the first table. The calculation reads the coarser [comparison table](numerics/sphere/partial.csv) to check its outward inequalities and computes the improved estimates separately. Replace the old monopole term once. The historical estimates \(6.70\) and \(4.99\), in units of \(10^{-6}\), are compatible with a one-percent error allowance. Neither is accurate to the three displayed significant digits.
* [Geometry](proofs/rotation/GEOMETRY.md), [signed spectrum](proofs/rotation/SPECTRUM.md) and [refined bands](proofs/rotation/BANDS.md) give the second table. Each rotating center has a flat Minkowski cut and a Cartesian filling. The new uniform band raises the all-latitude floors by factors of about 248.3 to 254.7 relative to the small comparison band. Each continuum is counted once. The superradiant dipole strengthens the bound away from the poles. The additional checks for \(2\le m=\ell\le20\) at spin 0.90 use deliberately conservative frequency bands. The alternate central cut and blend preserve these bounds analytically. No numerical equality of the complete fluxes is asserted.
* [Flat zeros](proofs/rotation/ULTRAFLAT.md) uses the unchanged spherical exteriors. The explicit estimates are for the incoming limit. The regular affine component also contains the exponential Jacobian. Agrawal and collaborators [§3.4](https://arxiv.org/abs/2604.15260) treat classical perturbations. Ezzaki and collaborators [p. 21](https://arxiv.org/abs/2612.43868) leave semiclassical inner-horizon backreaction open after studying an exterior instability.
* [Free fall, conformal control and focusing](proofs/optics/LAWS.md) explains the separate measurements. The third table uses [decimal brackets](checks/zeros.tsv) in order \(p=2,\ldots,6\). Column one is a lower endpoint of width \(10^{-46}\), column two the rounded dimensionless time. The affine equation is evaluated at two phases a distance \(10^{-36}\) either side of the numerical midpoint. Static data at infinity and a prescribed power-law total source are essential. The [annular test](proofs/optics/ANNULUS.md) requires an evolving source bound. Neither calculation predicts a physical lifetime or excludes a later bounce.
* [Matching](proofs/optics/SCALING.md) proves the large-separation equivalent for the monopole with \(2M=b,\ d=4\). [The uniform lower bound](proofs/optics/FINITE_FLOOR.md) uses \(18<\log(10^8)<19\) and the upper estimate \(4.36\) in the rational checks. The stronger coefficient \(9\times10^{-7}\) follows from the separately enclosed Riccati and exit costs. This bound holds even where the limiting profile is inaccurate.
* The [fourth table](checks/exploratory_uncertified.tsv) is a transcription of exploratory floating-point estimates. It has no interval status. The original per-mode data are unavailable here. No certificate uses these numbers. The exponential occupation tail in the paper belongs to the limiting oscillator only. A uniform estimate for the actual scattering problem would be needed to use it as an error bar.

## Offline verification

Extract the ZIP to an empty directory and run the following there with Python 3.10 or later, without optimization.

~~~sh
python3 -B verify.py
~~~

This checks the exact file inventory against SHA256SUMS, inspects the formal evidence, reduces saved numerical enclosures at 256 and 512 bits and checks the recorded numeric crosswalk. No network, external data, installed theorem prover or C++ compiler is needed for this step. The internal hashes test consistency. The separately published archive digest identifies the bundle.

For a fresh calculation with a C++20 compiler, FLINT with Arb and Acb, MPFR and GMP, including their development headers, run

~~~sh
python3 -B verify.py --rebuild
~~~

The reference computations used FLINT 3.6.0 with one library thread. CXX selects the compiler executable. CPPFLAGS and LDFLAGS can supply search paths. Three executables are built in a temporary directory, queried and removed. The saved files remain unchanged. The comparison uses mathematical inequalities because the radii of directed enclosures may differ by implementation. The spherical and rotating logs encode endpoint integers with binary exponents. The optical record uses decimal exponents. The logs are plain text and include both precisions.

## Formal scope

The five directories under formal are separate modules. They contain 24, 16, 27, 29 and 1 declarations for jets, sphere, rotation, optics and the mixed channel, respectively, including some related implications in different modules. [The transcript](checks/lean.txt) records fresh compilation with Lean 4.37.1 and mathlib revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. The final module has its own toolchain header. No package cache or compiled objects are included.

For an independent replay on a provisioned build host use a fresh working directory per module with that mathlib on LEAN_PATH. Compile the main source (Horizon, Laws or Sign) with the matching output name and add its directory to LEAN_PATH. Check Inventory.lean and Control.lean with warnings treated as errors. Attack.lean is a negative test expected to fail. The checker verifies source hashes, standard axiom lists and error coverage in every interval of ranges.tsv, and compares altered statements with the unchanged proof texts. These tests establish sensitivity of particular proofs. They do not prove the negations of the modified statements.

The formal results are implications. The spectral constructions, evolution and microlocal arguments are [written mathematics](proofs/rotation/LOCAL.md). So are [the small-spin limit](proofs/rotation/SMALL_SPIN.md), [the reference Kerr data](proofs/kerr/ADVANCED.md) and [Cauchy mass estimates](proofs/kerr/MATCHING.md). The simple Kerr inner end in the background notes is used only for comparison. The scalar field equation, interval algorithms, trace inequality and physical identification of the state require independent scrutiny.

## Typesetting and numerals

The three vector plates are included with a TikZ generator. A matching installation of pdfTeX, mathpazo, Palatino and TikZ can check their bytes with the following command.

~~~sh
python3 -B make_figures.py --check
~~~

For the optional publication check, extract the separate source archive in a different directory. The reference build uses pdfTeX 1.40.24, TeX Live 2022, REVTeX 4.2, BibTeX, the supplied bibliography style, and the same font packages. Run in that source directory.

~~~sh
export TZ=UTC SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1
pdflatex -no-shell-escape -halt-on-error manuscript.tex
bibtex manuscript
pdflatex -no-shell-escape -halt-on-error manuscript.tex
pdflatex -no-shell-escape -halt-on-error manuscript.tex
pdflatex -no-shell-escape -halt-on-error manuscript.tex
~~~

Then run the following from the companion directory with the path to the built source tree as the argument.

~~~sh
python3 -B crosswalk.py /path/to/built/paper
~~~

The check uses Poppler pdftotext (reference version 26.12.0). It accounts for every extracted numeral in stream order, including display counters, bibliography, page headers, labels and joined superscripts. It checks all four printed tables against the interval reductions or the designated transcription, and checks the bibliography URLs against [reference metadata](checks/references.tsv). Extraction order and spacing can vary between Poppler versions. Matching a numeral to its source does not prove a mathematical assertion.

## Conventions and provenance

Equation numbers are local to the individual notes. In the geometry note the leading coefficient of F is signed. The manuscript writes its magnitude after extracting the minus sign. The rotating spectral notes use lowercase p for a signed frequency where the manuscript uses uppercase P. The optical notes use p for the order of the zero. In the flat profile the amplitude is denoted b in the notes and \(b_f\) in the paper, independently of the radius ratio. The [projection](proofs/jets/QUANTUM.md) uses the conjugate incident column relative to the [spherical sum](proofs/sphere/SPECTRUM.md).

[Revision fingerprints](checks/revisions.tsv) identify the three sets of corrections and the four resulting source manifests. The first correction covers both the jets and the spherical sum. These are provenance identifiers for the source material before selection and editing. The distributed records have their own checksums. The notes incorporate the corrected state, current, regularity, branch, annulus and scale conditions. The stronger enclosures come from the separate interval computations in this archive.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.

