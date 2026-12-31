# Axial Quadrupole Instability of Einstein 1939 Relativistic Star Clusters: Cold Continuum, Complex Zero, and Five-Mode Warm Ladder

Jannik Schilling • 30 December 2026

This supplement contains editable proof and solver sources, analytic notes, numerical records and checks for the accompanying paper. The PDF and its submission sources are distributed separately. All radii are areal unless stated otherwise. The inner radius of the cold shell is one and time is normalized at infinity.

## Checking a clean extraction

Use Python 3.12 with the versions in [requirements.txt](requirements.txt) for the numerical checks. The C++ experiments use C++20. The reference arithmetic used FLINT 3.0.1 and 3.6.0 with Arb at 640 bits. Use ordinary Python with assertions enabled. Keep the unmodified extraction for checking hashes and work in a separate copy for programs that write results.

~~~sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
~~~

The verifier checks the complete file set and reruns the two extremizations, symbolic reductions, negative symbolic tests, rational inequalities, square bounds, trace fits, sign checks and sampled determinant index. It reconstructs the exact Lean mutation inputs and checks the recorded failure locations and dependencies. A check of a transcript is not a new kernel run. The records are unsigned. The checksums establish file identity, without authenticating the origin of the records. Generating new material in this tree changes its manifest.

With the two publication files one directory above the unmodified extraction, the following also checks the PDF against the token ledger and source.

~~~sh
python3 -B verify.py ../manuscript.pdf ../arxiv-submission.tar.gz
~~~

The archival PDF uses pdfTeX 1.40.24, TeX Live 2022, REVTeX 4.2 and the standard PSNFSS, URW Palatino and Pazo fonts. Unpack the source archive into a new directory. Run pdflatex on manuscript.tex, bibtex on manuscript, then pdflatex on manuscript.tex three more times. The source includes the bibliography output and style file. Other TeX releases can change line breaking, font subsets or object ordering.

## What the files establish

| Result | Main source and records | Scope |
|---|---|---|
| Local algebra and one rational sample | [Formal guide](notes/formal.md), [proof transcript](evidence/lean.txt) | Theorems with the hypotheses in the declarations |
| Branch endpoints and maximum | [Sturm calculation](cold/edge.py), [second elimination](cold/maximum.py), [first](evidence/edge.txt) and [second](evidence/maximum.txt) records | Certified computation for the specified mass |
| Complex zero | [Transfer](notes/transfer.md), [matching](notes/matching.md), [first](evidence/shot.txt) and [second](evidence/winding.txt) enclosures | Certified local scalar count, one angular column |
| Domain and exclusions | [Twelve steps](notes/operator.md), [flux and boundary arguments](notes/matching.md) | Analytical proposals, with certain interval inequalities checked |
| Warm response | [Legendre](orbits/warm.py), [splines](orbits/spectrum.py), [refinement](evidence/refine.txt), [widths](evidence/widths.txt), [controls](evidence/controls.txt), [contour](orbits/contour.csv) | Numerical experiments at fixed widths |
| Time evolution | [Canonical records](evidence/reintegration.txt), [mechanical records](evidence/measurements.txt), raw CSV files in orbits/evidence and transport | Numerical experiments on specified windows |

The positive real cold interval is an essential spectral obstruction in the proposed realization. No sharp group bound is established. The interpretation of the matching zero as an energy eigenvalue uses the unverified domain and reconstruction arguments. Human specialist review of these steps and the flux arguments remains outstanding. The 40 places after the decimal point in the cold edge are a check on exact-input arithmetic. They are unrelated to the precision of the astrophysical model.

The comparison uses
\[
 q-C_0=C_0(B-Q)/Q,\quad Q>B,\quad Q>0.
\]
Thus the strict inequality \(q<C_0\) holds only for positive \(C_0\). There is equality at zero and the order reverses for negative \(C_0\). At \(11/3\), \(B=1/32\) and \(C_0=-1/768\). The other radial regions use a direct pole bound or handle both residue signs.

## Repeating the cold calculations

Run in the cold directory of the working copy. The C++ build links FLINT, GMP and MPFR. Set CXX and CXXFLAGS if the compiler, include or library directories require adjustment. The program builds temporary executables, checks their exits and removes them.

~~~sh
python3 -B build.py
python3 -B winding.py
python3 -B newton.py
EC_CTRL=flip python3 -B sensitivity.py
EC_CTRL=nocurrent python3 -B sensitivity.py
~~~

The build runs the real cone, sheared flux, edge strip, redundant wider flux and first matching transfer. Its two controls change the outgoing derivative sign and move the wider arc inward. See [the replay](evidence/ball-replay.txt) and four archived pairs in evidence/paired. Pair equality is tested within a build environment. The two transfer schemes use different radial steps, different exterior variables and different secant increments. Both must include the infinite tail. The second method can take substantially longer than the quick checks. The unreduced Newton solver and its sensitivity tests use finite Taylor truncations without a certified remainder. Their numbers provide a separate numerical comparison.

For the proof replay, use Lean 4.37.1 and a built mathlib checkout at revision 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf. Obtain the search path from that checkout with the first command. Change into a working copy of formal before running the remaining commands.

~~~sh
export MATHLIB_PATH="$(lake env printenv LEAN_PATH)"
~~~

~~~sh
export LEAN_PATH="$PWD:$MATHLIB_PATH"
python3 -B replay.py
~~~

The script compiles 11 modules with two Lean workers, queries 86 theorem dependencies and tries 78 faulty variants. The first 17 tests form the principal suite. The subsequent 46 and 15 are additional tests, including related perturbations. Some variants stop at the target proof. Rejection means that the proof no longer checks at the predicted location. It does not show that the modified proposition is false. Mode and Flux are conditional. Contact, Cuts, Midpoint, Moments and Visits are separate auxiliary results. No compiled Lean dependencies are distributed.

## Repeating the warm frequency experiment

Run the following inside orbits. The Legendre matrices can be large, so run the configurations sequentially. Width arguments to spectrum.py are in thousandths. The remaining arguments are the static refinement, field cells per unit radius, centers per cell, energy order, largest absolute harmonic and angular resolution.

~~~sh
python3 -B star.py
python3 -B ladder.py refine
python3 -B ladder.py controls
python3 -B ladder.py widths
python3 -B count.py
python3 -B profiles.py
python3 -B spectrum.py 10 1 16 4 5 5 96
python3 -B spectrum.py 10 2 32 4 7 8 128
python3 -B spectrum.py 10 2 48 4 8 9 160
python3 -B spectrum.py 30 1 24 4 7 10 128
python3 -B spectrum.py 3 4 56 4 6 4 96
~~~

The regular core ratio at zero frequency is \(r_1^3/\alpha\). The command for refinement also tests the effect of replacing this by \(r_1/\alpha\), which changes the finest leading rate from 0.00289216731 to 0.00289215898. Only the corrected result is used. The [finest spline calculation](evidence/spline-run-48.txt) avoids the quotient and gives 0.00289216736. The orbit projections share the same physical reduction. The measured phase count of five is sampled and cannot exclude poles, missed crossings or slower modes outside the rectangle. The selected roots and static fields have no continuum enclosure.

## Repeating the time experiment

Inside orbits, fit.py uses only the saved canonical records. The live option to compare.py integrates 31 cases without replacing those files.

~~~sh
python3 -B fit.py
python3 -B compare.py --live
~~~

The columns in the space-separated files are time, curl norm, shear norm, signed projection and signed node value. For the primary unweighted generator use orbits/evidence/packet. Records directly under orbits/evidence contain the alternate angular-momentum weighting and the cold graph. The altered packet is a sensitivity test. In the feedback control, the metric still receives particle moments.

Inside transport, the following commands regenerate the mechanical runs. The compiler defaults to clang++. The two build types require the address and undefined-behavior sanitizer runtimes. File labels w, n, c, q and dt specify width in thousandths, spatial resolution, carrier, base quadrature refinement and step. Directory-specific refinements are defined by the respective drivers.

~~~sh
python3 -B run.py release
python3 -B run.py san
python3 -B run.py extra
python3 -B batch.py high
python3 -B batch.py long
python3 -B batch.py free
python3 -B fine.py
python3 -B refine.py hot
python3 -B refine.py longer
python3 -B short.py
python3 -B initial.py
python3 -B static_check.py
python3 -B -c 'from static_check import test; test(.003,4); test(.001,4)'
python3 -B check.py
~~~

The 57 archived comparisons use the release and san subdirectories of series/data, high/data, long/data and free/data. The main release and san commands regenerate the 45 standard cases in data. To repeat the archived comparison with those regenerated cases, copy the new pair of output directories into series/data in a working copy. The other three groups are produced directly in their respective directories. Supplementary meshes include single-build runs.

Carrier 5 uses 801 samples from 1600 through 8000, spaced by eight, out of 1001 recorded samples. The reported monotonicity of the coupled signed observables concerns only those 801 samples. The carrier-14 short fits use 201 samples from 1600 through 3200. The expected coarse shear warning at width 0.03 and 16 cells records a failed absolute spread check of 0.00001. The observed spread of about 0.0000298 is kept as a separate exception. Late oscillations have no uniform convergence guarantee. The off control has phase-dependent sign changes and supplies no damping constant.

## Figures and printed numbers

Run the following inside figures in a working copy. The generated graphics are single-page vector PDFs. The plotted mode shapes come from grid D.

~~~sh
python3 -B draw.py
pdflatex branch.tex
pdflatex modes.tex
pdflatex signals.tex
~~~

[The token ledger](numbers/tokens.tsv) contains all 2,079 numeric tokens of the 35-page PDF with their locations, adjacent signs, verification basis and full line hashes. [The extraction check](numbers/check.py) uses Poppler 26.12.0 with layout preservation. Its token grammar is a maximal digit string with optional dot-separated digit strings, including the toolchain version. It includes the reference list, equation and page numbers, figure labels and mathematical indices. Powers and subscripts may be adjacent in plain text. For example, 6116 in the second exterior scheme on page 17 denotes six raised to power 116. The order and position of all tokens are fixed by the ledger. Checks include recomputation of the fitted slopes and gains, table-by-table comparisons, the two extrema records, analytic parameters and reference numbers. Alternative extraction layouts can move tokens between lines.

[The independent count](numbers/source.py) expands this edition's counters, labels, cross-references, bibliography and figure labels from the submission sources and picture programs. The ten digit frequencies agree with the 4,786 printed digits in layout, raw and bounding-box extraction. This is a transcription check. It cannot certify the underlying equations or validate the observational precision of any measurement.

## Additional mathematical material

The [selected-family notes](notes/selected/sequence.md) are segregated from the simulated band. They introduce a separate central seed and a choice of targets. The [logarithmic packet bound](notes/selected/bounds.md) assumes the stated background tests and star-dependent data. Its extreme sufficient width does not apply to a simulated width. It supplies neither an onset index nor a power-law time window. The separate [persistence conjecture](notes/selected/persistence.md) uses two limiting operations and a free tangent resolvent for selected stars near the slow oscillatory frequency. It supplies no numerical threshold or explanation of the fast measured slope. The two small rational programs in that directory check constants only.

The historical comparison in the paper concerns kinetic odd-parity quadrupoles. In particular isotropy in the Semenzato and Ipser argument, the scalar Newtonian boundary test of Böhmer and Harko, the nearly circular models of Palmer, Papaloizou and Allen and the post-Newtonian toroidal currents of Sobouti and Rezania describe distinct hypotheses or observables. The latter comparison includes the criticism by Agón, Pedraza and Ramos-Caro. The separate nonarchival spherical record by C. M. Hong is Hexagon 2612.10650v1. It is not evidence for the axial spectrum. No coherent-shell speed is used as a gas threshold.

**AI Assistance Disclosure.** Symbolic computations, FLINT/Arb verification code, and manuscript drafting were produced with AI assistance. Quantitative bounds are checked by the accompanying code, but this preprint has not undergone formal peer review and is released as research data.
