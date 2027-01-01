# Numerical proof obligations and reproducibility

## Trust boundary

The proof of a pole is a local holomorphic contraction for two complex unknowns. The proof of a count uses continuous boundary enclosures, a permutation check, an angular gap and a coercive contour estimate. They are separate computations. Reading the summary JSON checks consistency. Full verification requires running the supplied evaluators. The exact identities, root enclosures and the numerical analytic estimates are external to Lean.

Each host computes from the equations. No reported eigenvalue or winding table is loaded. Coarse starting values select the requested Newton basins. The same new code runs at both precisions, so this is replication and not protection against every common implementation error. The winding and point radial routines use different coordinates, integrators and error models. The scripts use python-flint Arb/Acb with 256 or 512 working bits. This is **working precision**, not a claim of that many correct bits in each result. In winding runs, the auxiliary continuous radial tubes use conservative binary64 disk arithmetic. Angular similarity transforms, interval phase accumulation and the whole spiral exclusion use Arb/Acb. No claim is made of an all-Arb radial winding computation.

## Recessive radial solutions

Let \(j=+1\) on the right, \(-1\) on the left. Divide \(U\) by \(\Delta^{js/2}\exp(ij\int K/\Delta\,dx)\) to obtain \(y\). With \(S=js\) and \(p=1+2S\), integrate
\[
 (x^2+d)y''+(Bx^2+Ax+D)y'+(Fx+G)y=0 ,
\]
where \(B=2ij\omega,\ A=2B+2(S+1),\ D=2ij((2+d)\omega-am),\ F=pB,\ G=F+S(S+1)+2am\omega-a^2\omega^2-E\). exact.py verifies the gauge identity symbolically. Normalize \(x^p y\to1\) at the infinite ends. At the extremal right endpoint use \(t=-1/x\), so the coefficient triple becomes \((D,2-A,B)\), \(p=0\) and the zeroth order term is \(G-F/t\). The Wronskian used for matching the left and right columns \(u,v\) in these gauges is
\[
 \mathcal F=\Delta(uv'-u'v)+(2iK+2sx)uv .
\]
This choice removes all gauge exponentials. Without further rescaling it is independent of the match point. Values initially computed on tilted rays are continued within their outgoing sectors. For the negative-side birth tests, rotate from the corresponding signed real frequency, staying away from zero. The continuation to negative imaginary frequency specifies the resonance convention. On the full line the rays join the real axis on their own sides, with the explicit waypoints in modes.py avoiding the poles at \(\pm i\epsilon\). In the small-frequency case the remote start can lie just past the imaginary axis. The chord to the real waypoint then crosses the imaginary axis at large modulus. It deforms from the outgoing ray through infinity without enclosing a finite pole.

### Why the divergent asymptotic series is safe to truncate

In the ordinary case \(t=x\). After extracting \(t^{-p}\) let \(f=t^py\). In both coordinates its equation is
\[
 (t^2+d)f''+(Bt^2+A_1t+D+L/t)f'+(U_0+V_0/t+W_0/t^2)f=0 .
\]
Here \(A_1=A-2p,\ L=-2pd,\ U_0=G+p(p+1-A),\ V_0=H-pD,\ W_0=p(p+1)d\), with \(H=0\) ordinarily and \(-F\) after inversion. On \(t=T v,\ v\ge1\) use the polynomial in \(1/v\) of order \(N\) from start(). The code bounds the sum \(R\) of absolute values of its three residual coefficients at degrees \(N,N+1,N+2\). All earlier coefficients vanish by construction. Division by the leading coefficient costs at most \(1/(Jv^2)\), \(J=1-|d/T^2|\).

For the divided equation \(e''+P e'+Qe=g\) in \(v\), the program verifies \(\Re P\le-\mu<0,\ |Q|\le B_0/(Jv^2)\) with \(B_0=|U_0|+|V_0/T|+|W_0/T^2|\). This follows by subtracting \(BT\) from \(P\) before taking magnitudes. Solve for \(e'\) by integration backwards from infinity, then for \(e\) by a second integration. The first kernel is bounded by \(\exp[-\mu(u-v)]\), \(u\ge v\). In the norm \(D_*=\sup v^{N+2}|e'(v)|\), one has \(|e(v)|\le D_*v^{-N-1}/(N+1)\), and the Volterra map has bound
\[
 D_*\le\frac{R+B_0D_* /(N+1)}{J\mu}.
\]
The strictly positive denominator \(J\mu-B_0/(N+1)\) proves contraction and gives both starting radii. This uses a residual bound, with no assumption that the infinite formal expansion converges.

### Taylor propagation and angular matching

Each ordinary step uses \(x+h z\). In ascending order, the transformed coefficient arrays for the second, first and zeroth derivatives are \((d_0,2xh,h^2)\), \(h(Bx^2+Ax+D,h(2Bx+A),Bh^2)\) and \(h^2(Fx+G,Fh)\). Solving the coefficient equation at degree \(n\) gives the three-term update in step(). For all future orders the eventual absolute multipliers satisfy
\[
 A_*+B_*/\rho+C_*/\rho^2<\rho,\qquad \rho=4/5 ,
\]
using bounds monotone in the reciprocal order. If the last three magnitudes are at most \(M\), the next ones are at most \(M\rho^j,\ j\ge1\). Summing at the step end gives tails at most \(5M\) and \((5n+40)M\) for the value and scaled derivative. Steps are proposed in binary64, then joined by subtracting the **enclosed actual endpoints**. Transfer matrices are composed by a balanced product.

At each angular pole set \(t=1+j\cos\theta\), divide out the regular endpoint powers \((1+\cos\theta)^{|m-s|/2}(1-\cos\theta)^{|m+s|/2}\). For \(l_0=\max(s,|m|),\ c=a\omega\), the reduced equation has coefficients \(t(2-t)\), \(2(1+|m-js|)-2(l_0+1)t\), \(E-l_0(l_0+1)+c^2(1-t)^2+2jsc(1-t)\). Normalize the power series by value one at zero. The corresponding tail ratio is \(3/4\). The two series meet with opposite derivative signs at 1. Their matching determinant is A. For each post-birth enclosure check.py also tests \(2s|c|+|c|^2<1\) and \(|E-\ell(\ell+1)|<1\). On the unit circle about that spherical level the unperturbed resolvent norm is at most one. Homotopy therefore gives exactly one eigenvalue there, including its label.

For the very narrow throat at the high-growth points, use a real interval \([-H,H]\) with \(H=1/64\). Write \(P=Bx^2+Ax+D,\ Q=Fx+G\). For \(z=y'/y\) evolving **backwards**, the outward derivative of \(|z|\) at radius \(L\) is at most \((\Re(P)L+|Q|+\Delta L^2)/\Delta\). The code checks strict negativity on the entire interval and membership at \(H\). Thus the ratio stays finite. For the subsequent transfer \(M\) from \(-H\) to the match point we check \(b=|M_{00}|-L|M_{01}|>0\). The projective image deviates from \(M_{10}/M_{00}\) by at most \(L|\det M|/(b|M_{00}|)\). This justifies analytic renormalization to value one at the match point. It is not used for the counterexamples. Those pass through the narrow region by direct shooting from both ends.

### Local zero, including uniqueness

Let \(G=B(A,\mathcal F)^t\), where \(B\) is a fixed invertible dyadic approximate inverse of the two-variable forward difference matrix \(D\) with step \(h\). Both the true function values and the finite differences at center \(z_0\) are enclosed. An outer polydisk radius \(R\) provides \(|G_i|\le M_i\). All coordinates are complex and the vector norm is the maximum of the two moduli. With \(r<h<R\), the rows stored in the mode, edge and post JSON are upper estimates for

1. \(M_i\)
2. \(|G_i(z_0)|/r\)
3. the row sum of \(|I-BD|\)
4. \(2 M_i h/[R^2(1-h/R)]\)
5. \(2 M_i[(1-r/R)^{-3}-1]/R\)
6. the combined bound for entries 2 through 5.

The fourth entry bounds both forward-difference errors by Cauchy's estimate. For the fifth, at total degree \(k\) there are \(k+1\) coefficients and each contributes at most \(kM_i r^{k-1}/R^k\) to the derivative row. Sum from \(k=2\). A strict bound below one makes \(z-G(z)\) a contraction into the polydisk. It proves an isolated simple simultaneous zero. The printed rectangular enclosures include conversion error and can be wider than the internal radius \(2^{\mathrm{radius\_exp2}}\). Upper endpoints for the sum and for individual terms are rounded independently. check.py independently recomputes the sufficient bound from the first three upper estimates. An additional relative tolerance \(10^{-7}\) checks consistency of separately rounded summary entries. It never relaxes the strict contraction inequality. Both birth ratios are recomputed from the input labels and the frequency enclosure. At \(m=0\) the center is projected to the symmetry axis before inclusion, so uniqueness implies a purely imaginary frequency and real E.

## Six argument-principle calculations

### The infinite angular operator

In the spherical basis the operator is \(A(c)=\operatorname{diag}(\ell(\ell+1))+2scX-c^2X^2\). Here \(X\) is multiplication by cosine and has norm one. The diagonal is \(-ms/[\ell(\ell+1)]\), the coupling to the previous level is \(\sqrt{(\ell^2-m^2)(\ell^2-s^2)/(4\ell^2-1)}/\ell\). Two extra coordinates retain the exact compressed square and both off-block couplings. NumPy proposes a basis of a finite leading block. Only its dyadic entries are used, with verified Acb inversion and multiplication. A poorly conditioned proposal cannot by itself pass the checks.

Apply this similarity on the finite block and identity on the complement. Use the maximum of finite component magnitudes and the Hilbert norm of the complement. For each row the code sums the magnitude bounds of the off-diagonal entries plus the coupling to the tail. The tail has real numerical range bounded below by \(l(l+1)-u^2-2su\), where \(l\) is its first index and \(u\ge|c|\). Subtract its coupling sum. Taking the largest coordinate of an eigenvector proves the union-of-disks and right-half-plane enclosure. Compact resolvent and homotopy scaling off-diagonal blocks from zero to one prove the multiplicity across a strict vertical gap. A finite-rank projection selected by this gap varies analytically locally. The first seven by real part are thereby specified throughout the box.

For individual boundary roots, rescale one coordinate and check separation again. The radius is the checked off-diagonal sum divided by the scale, plus the diagonal enclosure error. The diagonal's affine shift is retained, and the quadratic remainder is bounded on the cell. The row estimates in isolated() dominate the entire homotopy, so each rescaled disk contains the single root from that row. At junctions a unique overlap matches the endpoint eigenvalues. The traces verify a permutation at every join. Interior collisions within the selected group pose no obstacle since the product of the analytic radial determinant over that group is a symmetric analytic function, for example by finite-dimensional holomorphic functional calculus.

### Continuous radial tubes and winding

tube.cpp uses \(z=1/x\) on the left with \(y=z^{1-2s} f\), and \(z=x\) on the right. The common equation is \(z^2 f''+(b+cz+dz^2)f'+(U+Vz)f=0\), where the local letters in the code denote coefficients. Inverting \(z\) reduces the initial estimate to the preceding Volterra proof with leading coefficient \(v^2\) and only two residual terms. The two start rays and all straight chords lie in the left half-plane and join at \(-1\). The negative real ray and each tilted initial ray are in the same recessive sector by the positive gap test. The step estimate uses the same ratio \(4/5\). The series and transfers are evaluated on disks in both frequency and angular parameter, including the displacement of the angular center.

The binary64 proof assumes ordinary IEEE round-to-nearest arithmetic, correctly rounded square root, no reassociation or fast math and no fused contraction. Norms use square, sum and square root. Nonzero norms outside \([10^{-110},10^{80}]\) and radii at or above \(10^{80}\) cause failure. Disk addition and multiplication add \(10^{-14}\) times a sum or product of central magnitudes, respectively, and inflate all nonnegative error sums by \(1+10^{-12}\) with an absolute floor. For division the center is formed via conjugation and squared norm. The residual is bounded by the input radius plus the output-center magnitude times the divisor radius and \(10^{-14}\) times the central product, divided by a lower bound for the divisor modulus. These slack factors dominate the elementary roundoff estimates with unit roundoff \(2^{-53}\) for the short expressions. The Volterra denominator subtracts a further \(10^{-6}\) with leading magnitude capped at \(10^5\), and the geometric step check uses 0.799 in place of 0.8. Transcendentals only propose path coordinates. The actual endpoints are treated as exact dyadics, including their enclosed differences. This code and the analytical estimates remain part of the trusted computing base.

For each accepted arc the radial image lies in a disk of radius below 0.976 times its central modulus. This is verified in Arb. Neighboring disks on a continued sheet contain a common endpoint value. The lifted change between centers is the principal argument since each center differs from the common value in angle by less than \(\pi/2\). All such argument increments, including the last permutation, are accumulated by Acb counterclockwise. Dividing by \(2\pi\) encloses exactly one integer. The trace stores, for each angular cell and each incoming row, the next row index, the number of radial arcs, and a rounded interval of turns including the join. Summing these less precise intervals again isolates the same integer. The independent point comparisons in anchors.py use modes.py at 168 dyadic frequency and angular-value pairs per host. They test implementation consistency and do not replace the arc enclosures.

### Excluding the other sheets

For \(x=-e^{\tau+i\theta}\), \(v=x^{1/2}U\), put \(\mu=1+i\theta'\). Then \((\mu^{-1}v_\tau)_\tau=\mu(1/4+Q)v\). A continuous piecewise linear angle suffices since the transformed flux is continuous at the corners. The integral identity excludes a solution when \(\Re(1/4+Q)-\theta'\Im Q>0\) everywhere on the smooth pieces. The real kinetic weight is \(1/(1+\theta'^2)\).

exclude.py covers the closed rectangle by four-way splits. On each cell it verifies the seven-level gap, chooses the two decay rays, interpolates the angle linearly about a shifted log radius and bounds this inequality on subdivided real intervals. Beyond the two outer grid points it multiplies by the squared small radius or the inverse squared large radius and checks the compactified intervals through zero. The angular term uses the lower real endpoints and the signed imaginary contribution from each finite disk. The Hilbert tail uses \(|\Im E|\le|\Im(\omega^2)|+2s|\Im\omega|\). The checked rays make the endpoint terms vanish. The total area check uses the exact depths of all accepted leaves. This establishes exclusion for every remaining angular index in the **extremal interior** rectangle.

## Repeating the two additional comparisons

The shifted run in check.py uses the stored centers as proposals. It recomputes the two endpoint series at distances \(1\pm1/8\), with the derivative scaled back to the original variable. It changes the principal radial match to \(-1.125\), other matches to a dyadic approximation of \(+\epsilon/6\), the real waypoints to \(\pm3.25\), and the cone half-width to \(1/72\). It also changes starting orders and step proposals. The parsed midpoint must be within one eighth of the main radius. With target and outer radii halved, the imaginary symmetric difference uses 64 times the new target radius as step. For the new outer radius \(H\) and step magnitude \(h\) the combined correction in the two columns is \(2M(h/H)^2/[H(1-(h/H)^2)]\). The odd orders survive subtraction and the error starts with the cubic term. Both sets of 43 inclusions pass. The modified procedure shares the radial transfer routine and ball library with the main calculation.

The optional 384-bit boundary replay changes the angular dimensions from 16 or 19 to 18 or 21, the angular radius cutoff to 0.030, the radial order and scale to (17,44) or (23,65), and the acceptance ratio to 0.94. The accepted arc totals in increasing sector order are 23,180, 23,662, 25,681, 34,248, 33,065 and 37,569. The six integers agree. This calculation repeats the boundary only. The 256- and 512-bit runs each include the separate exclusion of higher levels on 1,683 leaves.
