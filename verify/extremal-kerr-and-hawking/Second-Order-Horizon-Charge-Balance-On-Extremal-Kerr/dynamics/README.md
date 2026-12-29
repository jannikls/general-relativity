# Coupled Teukolsky pulse and projected horizon charge

The calculation evolves a spin −2 Hertz potential with azimuthal index 2 on hyperboloidal slices. Its real metric lift supplies both signs of the Fourier index. Their products drive the zero mode of the second-order horizon charge. The computation uses the closed projected equation for that charge. It supplies no second-order bulk solution or reconstructed nonlinear event horizon.

## Offline check

Run the following command from this directory with Python 3.10 or later. It uses only the standard library.

```sh
python3 -B -I verify.py
```

The check reads all 16 histories, compares three repeated runs, checks the time differentiation moments, recomputes the endpoint and convergence tables, and repeats Simpson quadrature on the saved even steps of the fine run. It evaluates 70 fitted curves, including ten held-out predictions, and refits the three complex amplitudes for each of ten recorded free-frequency solutions. The offline check uses the stored nonlinear fit parameters. A fresh PDE solve and new optimization require the steps below.

## Reading the data

Each `data/wide-n-k-rate-200.csv` or `data/narrow-n-k-rate-200.csv` records every other time step. Here `n` is the radial degree, `k` counts spherical degrees 2 through `k+1`, and `rate` counts steps per mass unit. The primary sequence uses the wide stencil at (192,8,16), (240,10,24), (300,12,36). The remaining runs test the stencil, time resolution and spatial resolution. Three histories in `data/repeat/` were obtained on a second x86-64 Linux system with like arithmetic.

| Fields | Meaning |
| --- | --- |
| `v` | Advanced time in units of mass |
| `shear,psi0,F1` | Angular norms of generator shear, ingoing extreme curvature and rescaled outgoing extreme curvature |
| `curv,err,bi` | Combined angular norms of the five Weyl variations, 13 unused curvature equations and two Bianchi residuals |
| `Sre,Sim` | Complex projected quadratic source |
| `Hre,Him` | Cumulative Simpson integral of the source using every time step |
| `Cre,Cim` | Transverse endpoint term evaluated with the radial Bianchi equation |
| `Dre,Dim` | Endpoint term evaluated by direct product differentiation |
| `Gre,Gim` | Additional endpoint contribution for the affine-ray comparison |

The increment in the ingoing radiation gauge lift (`irg`) is `H + C - C(0)`. The affine-ray increment (`gnc`) adds `G - G(0)`. The gap is `abs(C - D)` at a cut. Both endpoint formulas use the same wave. The curvature and Bianchi ratios in `diagnostics.csv` use root sums of squares over saved cuts through the stated endpoint, divided by the corresponding norm for `curv`.

The relative comparison is `abs(candidate - reference) / abs(reference)` with complex moduli in the same frame at the same cut. Two historical bulk histories (`earlier-original.csv` and `earlier-replay.csv`) document a failed comparison at 10 mass units. Their compensated endpoints differ by 0.0238811621% of the original magnitude, above 0.01%. The two records are retained only to reproduce that comparison. For the present projected calculation all eight coarse or middle comparisons with the fine grid at 10 and 200 mass units pass the same 0.01% criterion. For each grid pair and frame, the maximum over common saved cuts from 10 through 200 occurs at 10. This comparison excludes the early transient when the denominator can be very small.

In `richardson.csv`, only the time sequence holds spatial resolution fixed. The joint rows give difference ratios expressed using the time refinement factor 1.5. They cannot isolate the order of the time method. The `observed_error` and `fourth_order_error` columns give the magnitudes inferred using the measured order and order four. These estimates depend on an error model. For example, the final affine change between the two fine stencils is about 6.84e−7, much larger than either time estimate.

The fits use integer cuts, `x = v/100` and unweighted complex least squares with an overall factor `x^p`. The real phase is in radians. Complex coefficients in `fits.csv` are ordered as constant for `power`, common amplitude for `cosine`, cosine and sine for `quadrature`, and mean, cosine and sine for the two mean models. The log frequency is 2.050928966177988, doubled for `mean_double`. Only the 40–150 fits predict 151–200. The free-frequency scans in `frequency.csv` vary both the exponent and frequency for the mean model.

## Numerical replay

Use x86-64 Linux, a C++20 compiler named `g++`, Python 3.12, NumPy and SciPy. The recorded histories used GCC 13 and extended precision with at least 64 significand bits. Floating-point output can depend on the toolchain. All commands below run from this directory. Choose fresh output directories outside the archive.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B replay.py --case short ../../short-run
python3 -B replay.py --case wide-300-12-36-200 ../../fine-run
python3 -B replay.py ../../all-runs
python3 -B reduce.py ../../all-runs
```

The short run compares an optimized build with an address- and undefined-behavior-sanitized build using signed overflow trapping. The reference `jets-192-8-16-10.txt` contains 195 samples including 34 padding steps. Each line contains the real and imaginary parts of the potential times radius and its first two compact radial derivatives, ordered by increasing spherical degree. The short check also reconstructs both stencils against prefixes of the stored histories.

The full replay compiles `wave.cpp` once in temporary storage and solves each grid sequentially. The solver advances Chebyshev coefficients and writes horizon jets. Then `horizon.py` uses `../angular/connection.py` to reconstruct the metric and curvature variations, assemble the source and integrate the charge. The wide stencil uses 37 nodes, degree 12, 108 padding samples per side and a tile length of 320. Its exact slope weights are computed in `stencil.py`. The narrow stencil uses 11 nodes, degree 10, 34 padding samples per side and a tile length of 160. The Python implementation selects the stencil directly. The two earlier bulk histories and the second-host repeats are comparison records outside the scope of the full replay.
