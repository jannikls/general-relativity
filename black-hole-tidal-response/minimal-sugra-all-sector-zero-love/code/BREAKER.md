# Tests that separate the claims

## Changing the Chern–Simons coupling

Let \(t=1/r\) and substitute \(r^n c\) for the normalized unknowns \((w/r,v,z/r,q)\). Order the equations as \(w,v,z,-q\), stripping their leading radial factors. The exact pencil in [breaker.py](src/breaker.py) is \(B_0(n)+tB_1(n)+t^2 B_2(n)\), where \(B_0=[L-n(n+1)]I\). For the growing series let \(C_0=I\) and \(C_j=0\) at negative indices. For \(1\le j<2\ell+1\),
\[
 j(2\ell+1-j) C_j=-\sum_{k=1}^2 B_k(\ell-j+k) C_{j-k}.
\]
At resonance replace the left side by \((2\ell+1)\beta\) because differentiation of \(r^n\) produces \(\log r\) and \(B'_0(-\ell-1)=(2\ell+1)I\). The free finite coefficient drops out. The [symbolic result](logs/breaker.log) for the quadrupole is
\[
 \beta_{ww}=-3b^3s^2(1-\lambda^2)/20.
\]
At \(s=1,b=2\) it gives \(-6/5\) for zero coupling and \(-9/10\) for half coupling. The complete obstruction has rank four at these two tests, also at degree three. Both degrees give zero matrices for either sign of the supergravity coupling. The quadrupole formula alone disproves universal vanishing at the two control couplings on the entire nondegenerate star branch. It does not assert an all-degree theorem of nonvanishing for every individual entry. [Lean recurrence output](logs/lean_breaker.log) checks the nontrivial unit-\(w\) coefficient identities and both signs.

A distinct test [evaluates 32 independent Laurent columns](src/rank.py) with \(P\) powers from \(-2\) to \(1,0,1,0\) and \(P'\) powers ending one higher. The two independent scalar jets are evaluated at 12 ordinary radii. Exact rank 32 at one specialization precludes a generic rational family in that ansatz, since a minor is nonzero. [Results](logs/rank.log) give this rank at both broken couplings and rank 28 at \(\lambda=1\). Four actual symbolic solutions attain the latter upper bound on generic nullity. These algebraic tests are independent of any integration from a cap.

## Live proof mutations

[mutate.py](src/mutate.py) adds one coupling monomial to each of the 16 field identities while retaining the proof, then changes eight source identities by \(r^3\ell\). All ten positive files passed and all five negative files failed on the same Lean executable. There were 16 distinct unequal-ring errors and eight unsolved goals. [The transcript](logs/results.txt) identifies each location. [The inputs](logs/rejected) have a final text extension to keep them out of the accepted Lean sources. These tests establish sensitivity to the particular changes. They cannot detect a convention shared by a generator and its formulas.

## Other ways a zero can be misread

- The magnetic determinant vanishes at \(\ell=1\). Neither the monopole nor the spin dipole follows by substituting into the generic result.
- A nonzero circle Fourier mode or frequency spoils the GH divergence cancellation used here. A field charged under the background gauge field uses a different operator.
- The supersymmetric pole shift survives despite zero test-scalar response. Using an intrinsic quadrupole in the midpoint formula fails the explicit \(t=2\) centring check. Comparing raw metric powers fails the fixed-pole test in [metric_tail.log](logs/metric_tail.log).
- For the neutral rods the proof of a diagonal zero uses regular solutions of fixed radial parity. The odd modes have finite-energy corrections with a nonzero response. Parity of the **coefficients of the differential equation** alone cannot prove a zero.

[fp_check.py](src/fp_check.py) gives exact finite parts \(0,-23/11520,-2673/224000,151/2016000\) for (1,1), (2,1), (3,3), (3,1) in that order. In particular (3,1) is positive even before adding its nonnegative energy. A separate 100-dimensional trial space bounds the (2,1) energy below \(0.000059\), verifies two coarser inequalities and gives \(k_2^{(1)}\simeq-0.02325599353447\) in mass units. See [the second trial run](logs/fp.log).
