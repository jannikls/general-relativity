# Fixed-volume computations for Appendices A and B

All four slices are free SU(2) rectangles. Sizes count plaquettes. Set k equal to the ceiling of the positive Wilson coupling b and let rho be the norm of the vacuum-normalized step off the vacuum. The loss is rho raised to 2k. Epsilon is one minus this loss. At zero a single step has rank one.

## Interval estimates

* For one and two plaquettes, mesh.cpp covers (0,4] by 130 cells per slice. The first band uses 100 equal cells and each other unit band uses ten. At the right endpoint form the Gram matrix on electric eigenvalues at least 10^-8. Compress away one trial direction, take a trace power, and add the norm of the discarded tail. On a cell of width delta with F faces inflate the bound on the second eigenvalue by exp(2 F delta). Positivity in the electric basis, a spatial multiplication bound and the min-max principle give this inflation. The leading eigenvalue is at least one. The bound is raised to 2k with k fixed on the band. The ball tests give epsilon above 0.99999 for both grids. The eight printed rows are band summaries.
* For 2 by 2 and 3 by 2 plaquettes, rectangles.cpp uses the checkerboard integral. The proof of monotonicity in Appendix A applies to the difference of the upper and lower logarithmic estimates. Use the one-step estimate at b = 3 up to that point and the four-step estimate at b = 4 above it. This gives epsilon above 0.00332782 and 0.00000265724 respectively. The rational moment calculation in starcheck.py verifies the comparisons by positive series.

The checkerboard lower guarantee for epsilon decays exponentially with cross-sectional area at fixed b. The additional 4 by 4 and 6 by 6 examples in printed.py put upper bounds on this guarantee. The actual epsilon can be considerably larger.

## Five separate nodes

The binary decomposition in slab.cpp uses the event that the left plaquette has negative trace. Its five couplings are 1, 1.5, 2, 3 and 4 for each of the small slices. The independent double-precision calculation in diagonalize.py is a diagnostic. For the larger slices the last column of the rectangular table gives the test from revealing faces successively. These two types of row test apply only at the specified nodes.

The Gaussian calculation in gaussian.cpp concerns the fixed-grid limit with growing b. The limits of the normalized blocks depend on the order in which the variables are revealed. The mass in this order of limits tends to twice the lowest frequency, which goes to zero on expanding squares. No estimate here supplies a uniform gap for growing spatial volumes through b = 4.

## Ratio

The rows marked floor and ceiling in bridge256.log and bridge512.log contain enclosures at the couplings in Appendix B, in thousandths. Each final two-color column bounds b times the square root of the corresponding tension estimate divided by four. At b = 1.362 the common outward interval is [0.004815, 0.432160]. Its inclusion of both reference values provides no test of either. The comparison uses bare lattice units.
