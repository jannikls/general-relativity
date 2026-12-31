# A multiscale jet ensemble and a necessary occupancy law

The construction proves
\[
 C_{1/3}\ge 1.33862654124477526\ldots >1.33862654.
\]
The middle number denotes the value of the specified construction rounded down. Global optimality is open.

## Why neighboring sites can share a disk

In a clamped planar square let \(v_i\) be the Riesz representative of evaluation at \(x_i\) in the Laplacian norm. Draw independent nonnegative masses \(m_i\). For any ordering use the classical-quantum chain rule
\[
 S(\rho)=I(m_1,\ldots,m_n;Q)
 =\sum_i I(m_i;Q\mid m_{<i}).
\]
Conditioned on earlier masses, subtract their known coherent displacement. Project to the direction of \(v_i\) orthogonalized against **all later** \(v_j\). This removes the unknown later masses exactly. Pure-state data processing bounds the summand below by the one-mode entropy with amplitudes \(m_i d_i\), where \(d_i\) is the distance to the later span. A further attenuation to any smaller gain is allowed. Each summand may use its own projection. This is a chain of information inequalities and makes no simultaneous measurement assertion.

A test taking value one at site \(i\) and vanishing at all later sites gives \(d_i\ge1/\|\Delta f\|_2\). The tests for different \(i\) need no mutual orthogonality.

## An explicit 69-point clamped interpolation

For the radius-five disk and points \(x,y\) inside it set
\[
 a=|x-y|^2,\quad b=(25-|x|^2)(25-|y|^2)/25,\quad
 G(x,y)=\frac{b-a\log(1+b/a)}{16\pi}.
\]
Take the continuous diagonal. This is the scaled [Boggio disk Green function, formula (1.20)](https://gazzola.faculty.polimi.it/book_GGS.pdf). Direct verification is short. Both traces vanish at \(b=0\). The function \(\log(a+b)\) is harmonic in the disk since \(a+b=25|1-\bar y x/25|^2\) in complex coordinates. Its product with \(a\) is biharmonic. The singular part is \(|x-y|^2\log|x-y|/(8\pi)\), with unit biharmonic source. The remaining polynomial term is biharmonic too.

Take all 69 integer sites strictly inside that disk. The matrix \(G\) is positive definite by independence of evaluation functionals, also checked by interval Cholesky. With \(e_0\) the center coordinate, the linear combination of Green functions with coefficients \(G^{-1}e_0\) interpolates \(e_0\) and has norm squared \((G^{-1})_{00}\). Zero extension is clamped. Scaling the disk and grid by \(h\) therefore gives gain at least
\[
 h d,\quad d=((G^{-1})_{00})^{-1/2}
 =0.175624702156842901\ldots .
\]

## Nested sites and the certified value

Identify the plane with the complex numbers. Use
\(\Lambda_j=(1+i)^{-j}\mathbb Z[i]\), \(h_j=2^{-j/2}\).
Layer \(j\) consists of \(\Lambda_j\setminus\Lambda_{j-1}\), with density \(1/(2h_j^2)\). The coarser lattice is the even checkerboard in units of the finer one. Retain the layers \(-19\le j\le8\) in a square of side \(T\), omitting sites within \(5h_j\) of its boundary. Order from finest to coarsest. Later sites always lie in the same or a coarser grid, hence each disk test works. The number in each fixed layer is \(T^2/(2h_j^2)+O_j(T)\).

Each row of [alphabet.txt](alphabet.txt) gives \(j,n\) followed by \(n\) amplitude and weight pairs. Normalize the decimal weights by their row sum. Draw \(z\) from this row and put mass \(z/(d h_j)\) at the site. Write \(s_j\) for the von Neumann entropy of
\[
 (G_j)_{ab}=\sqrt{p_a p_b}\exp[-(z_a-z_b)^2/2].
\]
Write \(m_j=\sum p_a z_a\). The entropy lower bound per area and the mean mass per area converge respectively to
\[
 S_d=\sum_j\frac{s_j}{2h_j^2}=2.0815318295345763\ldots,\qquad
 M_d=\sum_j\frac{m_j}{2d h_j^3}=7.7561362263377004\ldots.
\]
Rescale the big square to the unit square. A unit-square test \(f\) becomes \(T f(x/T)\) at unchanged norm. The cell masses therefore multiply by \(T\). The entropy stays unchanged and the cell budget is \(T^3 M_d+O(T^2)\). The cell formula gives
\[
 C_{1/3}\ge S_d(16/M_d^2)^{1/3}.
\]
All eigenvalues of all 28 small Gram matrices are enclosed with `acb_mat_eig_simple` following approximate QR. Positivity, trace, row ordering and the final lower comparison are checked. Rounding and the final probability normalization are included in the verification.

## Return to a spherical ensemble

Fix \(T\) first. Use the independent cell embedding and reserve correction of Section IV, with a vanishing fractional energy slack after the large-\(X\) limit. The earlier entropy loss from conditioning is \(o(Y^{1/3})\) for fixed cell size. At most four reserve jets restore the mass and dipole. Nearest lattice separations scale as \(Y^{-1/6}\), with different fixed factors for the different layers. For this family the nonzero site count divided by \(Y^{1/3}\) tends in probability, in the successive limits, to
\[
 (16/M_d^2)^{1/3}\sum_j\frac{1-p_{j,0}}{2h_j^2}
 =0.45541630257809548\ldots .
\]
This follows from the same scaling and the law of large numbers for independent cells, unchanged by conditioning on events of probability tending to one. The separately added reserve sites need no separation property. The angular scale describes site spacing. Individual ideal null jets are point measures.

## Necessity at the level of powers

There is a converse stronger than the observation that the displayed construction works. Suppose an ensemble of atomic probabilities has mean number of atoms \(J=o(Y^{1/3})\), with zero dipole. Then its entropy is \(o(Y^{1/3})\).

To see this, average the cap marginal bound over centers at each fixed \(t\). Let \(p\) denote the joint probability over center and word that the cap hits the support. Then \(p\le \min(1,Jt/2)\). After the deterministic displacement, a missed cap is vacuum. Splitting on the hit and applying the scalar estimate on that event gives the normalized integrand bound
\[
 h_2(p)+\beta m+p\log Z(\beta)
\]
for every \(\beta>0\). Indeed the binary term comes by Jensen over centers, the hit term uses \(a^2\le D/t\), and the linear cost still uses the unconditional mean. At fixed \(m>0\), \(t\) is a constant times \(Y^{-1/3}\), so \(p\to0\). First hold \(\beta\) fixed, then let it decrease to zero. The unconditional bound from [the cap proof](upper.md) dominates integrably, and the defect is negligible. This proves the assertion. The same argument applies when the area fraction of the critical neighborhood of the random support tends to zero.

Consequently any atomic family with positive limiting normalized entropy needs \(\Omega(Y^{1/3})\) mean sites. There is no matching necessity of an upper count for all optimizers. Adding arbitrarily many tiny jets or smoothing a fixed finite ensemble changes the Gram entropy arbitrarily little. For instance convolve each probability with a shrinking round cap law, which preserves zero dipole, and use continuity at fixed \(X\). The finite-ensemble approximation in Section IV then gives even smooth near-optimizers. A unique angular pattern and a compulsory microscopic jet width do not follow from the information exponent.
