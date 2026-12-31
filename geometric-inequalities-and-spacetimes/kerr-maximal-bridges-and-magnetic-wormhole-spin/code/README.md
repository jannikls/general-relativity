# Kerr maximal bridges and magnetic wormhole spin

Jannik Schilling

This archive accompanies *Four-Dimensional Vacuum Kerr Maximal Einstein–Rosen Bridges and the Conditional No-Spin Obstruction for Rotating Magnetic Traversable Wormholes*.

## Reproduction

Use a fresh environment with Python 3.12.3. The tested dependency versions are in requirements.txt. Run from the extracted archive root.

```sh
python -m pip install -r requirements.txt
python -B -W error verify.py
```

The driver runs 13 programs in order, including both verification suites. The two suites also exercise modules run separately. No internet access is needed after dependency installation. Use ordinary Python with assertions enabled. Expected final output is “PASS 13 of 13 programs including byte-for-byte regeneration”. The generator runs on a temporary copy and must reproduce the distributed CSV and SVG exactly. The standalone command “python kerr/solve_slice.py” replaces those files in its own directory. The optional switch “--record” on verify.py replaces the text records and profile CSV in certificates/. Floating-point diagnostics can vary in their last digits with library builds. The assertions use the tolerances in the calculation modules.

Check the extracted files against SHA256SUMS before regenerating records. Each record name corresponds to a program path with the slash replaced by a hyphen. The figures in the paper use the Kerr table, the interval output of checks/uniform_rate.py and the two separate magnetic profiles in certificates/magnetic-profiles.csv.

## Kerr data and error budget

The table kerr/kerr_bridge_table.csv contains 108 rows. The spin a is nonnegative, epsilon is sqrt(1-a²), d=epsilon² and x=cos(theta). All radii are in units of geometric mass. The five angular samples are at the pole, pi/6, pi/4, pi/3 and the equator. Vdot is the full rate per unit sum of the two future clocks. dVdot_dq differentiates in q=a². The final 41 coefficients multiply T_j(2x²-1) in w=(r-1)/d. The minimum of C and the two sampled residuals are diagnostics. They are separate from the rational all-angle checks.

* kerr/derive_kerr_slice.py verifies the vacuum field, geometry, variations, horizon formulas and series. kerr/tables.md gives the exact normalized series and two numerical comparisons. kerr/verify_all.py verifies those blocks, the saved angular profiles and the solver. It bounds the polynomial residual by less than 10^(-30) on every row using rational Chebyshev coefficients. The stored radius and derivative columns are also checked by recomputation.
* checks/geometry.py derives the Boyer–Lindquist pullback, normal divergence and Schur complement, checks the unmultiplied flux through fifth order in squared spin, and encloses the extremal cubic coefficient by exact arithmetic.
* checks/uniform_rate.py uses coefficient interpolation linear in d, with the last profile continued constantly to zero. For C ≥ c and residual norm ≤ eta, the supporting plane at the trial gives a loss of at most 8 pi d eta²/c³ in volume divided by epsilon. The script relies on the proved row residual bounds from kerr/verify_all.py. It bounds derivatives in the segment parameter by rational triples, checks c > 0.74 and eta < 0.00215, and bounds the largest segment loss by 9 × 10^(-6). Decimal lines in the record are display values of rational estimates. The bound concerns the variational gap before quadrature.
* checks/volume.py uses python-flint ball integration at 200 bits with analyticity checks, after the rational row tests. It adds the row variational allowance 64 pi d epsilon × 10^(-60) to the unscaled rate enclosure and verifies all 108 Vdot entries at 32 significant figures. Each output row gives spin, an enclosure and the absolute discrepancy in units of the last place. This rounding claim pertains to Vdot only.

The normal equation and profile through fourth order in spin were given by M. Meiers, M. Saravani and N. Afshordi, [Cosmic censorship in Lorentz-violating theories of gravity](https://doi.org/10.1103/PhysRevD.93.104008), Phys. Rev. D **93**, 104008 (2016), following Eq. (41) of arXiv:1511.08969. J. Couch, S. Eccles, T. Jacobson and P. Nguyen, [Holographic complexity and volume](https://doi.org/10.1007/JHEP11(2018)044), JHEP **11** (2018) 044, gave the volume sorting inequality in Sec. IV and the Kerr functional and leading extremal slope in Sec. V.C of arXiv:1807.02186. Both analytic comparisons are implemented in checks/geometry.py. The growth proof concerns one-sided slopes of the supremum in a fixed-cutoff axisymmetric one-bridge sector. Causal admissibility and the supporting-plane argument are proved in the paper.

## Magnetic calculation

Here q denotes integer flux. The static normalization follows J. Maldacena, A. Milekhin and F. Popov, [Traversable wormholes in four dimensions](https://doi.org/10.1088/1361-6382/acde30), Class. Quantum Grav. **40**, 155016 (2023). The exceptional dipole and drift conventions are compared to A. Sadhukhan, [Axial-metric/polar-gauge perturbations of the Maldacena–Milekhin–Popov wormhole](https://arxiv.org/abs/2610.09847v2), version 2.

* magnetic/axial_l1_solve.py checks the charge, stationary action, neutral sea and driven odd dipole with finite angular width. magnetic/order_chi2_binding.py verifies the full tensor coefficients, magnetic current, same-spin subtraction, focusing and clock response. magnetic/verify_all.py runs both and checks the assertion guards.
* checks/drift_check.py uses the orientation A_phi=P x and a=-P x v. Equations (5.20) and (5.22) of Sadhukhan give the action current j^tau=-J^tau. Integration gives **+q(2 rho²-1)(v-w)²/(36 pi f²)** with f=1+rho². The v=0, w=1 test gives -q/(36 pi) at the center. The most negative ratio to the classical angular electric square is -Gq/(24 pi R_e²). The global identity still forces both classical squares to vanish if the net negative remainder is bounded by a fraction strictly below one of classical work.
* checks/tensors.py uses two Killing fields to compute all four-dimensional equations independently. Its deliberate removal of the reciprocal magnetic source must produce the specified nonzero time residual. checks/numerics.py uses independent Legendre and Chebyshev discretizations.
* magnetic/profiles.py tabulates the finite-flux angular charge J/J_R and the large-flux derivative of k0 for each plotted flux at coupling one and cut five. The large-flux model is recomputed at both orders. It has a different odd solution. The data are numerical tests on a driven segment.

The no-spin statement assumes a smooth static handle, fixed holonomy and filling, circular stationary perturbations, no independent matter drive, vanishing boundary work and the stated passive response bound. The calculations do not supply a renormalized susceptibility for the whole return or a matched spinning solution. The energy comparison fixes the separated reference and identifies unknown matching data. No universal spin-squared binding energy or transit coefficient is inferred.
