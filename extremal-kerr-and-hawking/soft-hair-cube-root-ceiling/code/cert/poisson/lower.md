# Two observations per lattice symbol

The strongest witness here uses a square lattice and multiple amplitudes. The triangular comparison also improves the old endpoint. Their verified coefficients are \(1.4163538742587530\ldots\) and \(1.3455045136861147\ldots\), respectively. The second observation recovers information from a direction discarded by clean interpolation. The resulting ensemble differs from the original one, including its mass distribution.

## 1. Independent labels and local tests

Work on a large square of side \(T\) in the clamped Laplacian norm of the cell problem of Section IV. Place independent masses on a finite list of sites. Output coherent projectors are pure. The chain rule gives the mixture entropy as \(\sum_i I(m_i:Q|m_{<i})\). For each summand remove all earlier displacements and project to any chosen orthogonal set of real modes. Conditional data processing permits different projections for different summands. One need not perform all the measurements on the same copy.

Use a radius-seven disk centered at the current site in units of its mesh \(h\). For the origin and all possible later sites strictly inside that disk let
\[
 a=|x-y|^2,\quad b=(49-|x|^2)(49-|y|^2)/49,\quad
 G(x,y)=\frac{b-a\log(1+b/a)}{16\pi}
\]
with the continuous diagonal. This is the clamped disk Green kernel used in the cap construction. Both boundary traces vanish, \(a+b=49|1-\bar y x/49|^2\), and the singular term is \(|x-y|^2\log|x-y|/(8\pi)\), the unit biharmonic fundamental solution. Away from the source the product of a harmonic logarithm with the quadratic \(a\) is biharmonic, as is \(b\). The functions extend by zero.

Put \(X=G^{-1}\) for the matrix on these sites, ordered with the origin first. The interpolants \(f_i\) taking value \(\delta_{ij}\) have Gram matrix \(X\) for the Laplacian inner product, by the reproducing property. Write \(d=X_{00}^{-1/2}\). The test \(d f_0\) has unit norm. On scaling to the physical disk use \(h f(x/h)\) to preserve the norm. Draw a nonnegative amplitude \(z\) and put mass \(z/(hd)\) at the site. The first mode now has amplitude \(z\) and no later noise. Its mixture entropy is
\[
 H(G_z),\quad (G_z)_{ij}=\sqrt{p_i p_j}\exp[-(z_i-z_j)^2/2],\qquad H(B)=-\operatorname{tr} B\log B .
\]
Here and below the probabilities are the decimal weights divided by their exact row sum. Each file row gives layer, sublayer, alphabet size and then alternating amplitudes and weights.

## 2. Two geometries and the order inside each layer

* **Square.** Take \(\Lambda_j=(1+i)^{-j}\mathbb Z[i]\), \(h=2^{-j/2}\), and use \(\Lambda_j\setminus\Lambda_{j-1}\), density \(1/(2h^2)\). Use layers \(-17\) through \(7\), finest first. Within a layer use increasing second and then first coordinate in the current lattice. In relative integer coordinates \((x,y)\) all odd \(x+y\) are potential later coarser sites. Of the even ones only the forward lexicographic half is later. Counting the origin gives 111 points. The resulting \(d=0.1769206934255553\ldots\).
* **Triangular.** Let \(\zeta=e^{i\pi/3}\). Use \((1+\zeta)^{-j}\mathbb Z[\zeta]\) with \(h=3^{-j/2}\). The coarse coset has \(x-y=0\bmod3\) since \(\zeta=-1\bmod(1+\zeta)\). Visit cosets 2 and 1 in that order, corresponding to file indices 0 and 1. Each has density \(2/(3\sqrt3 h^2)\). Within each use the same coordinate order. For current coset \(p\) include sites where \(x-y+p\bmod3\) is less than \(p\), or equal and forward. The metric is \(x^2+xy+y^2\). The two disks have 139 and 85 points with \(d=0.1684557519920611\ldots,0.1885178333891147\ldots\). Use [the triangular alphabet](tri.txt), layers \(-11\) to \(3\), with just the clean observation.

Keep centers at distance at least \(7h\) from the square boundary. Including fictitious interpolation constraints at missing sites is allowed. The use of a forward half, including the tie rule along a row, improves the original disk test even without the next step.

## 3. A noisy second square mode

Use [new.txt](new.txt) for the square, with a second channel on layers \(j=0,\ldots,6\). The absolute lattice coordinate of the center modulo 4 is one of eight pairs \(o\) of odd coordinate sum. They occur with equal limiting frequency. For each later offset \(i\) let \(k_i\) be the valuation of \(o+i\) at \(1+i\), capped at four. This is determined modulo 4. Each division sends \((x,y)\) to \(((x+y)/2,(y-x)/2)\). For \(k_i=0,1,2,3\) the site carries the distribution of layer \(j-k_i\) with mass \(z_i/(hd\,2^{k_i/2})\). Insist on zero response at all deeper sites. A missing neighbor with \(k_i<4\) can be simulated by independently displacing the second mode with that noise distribution. This only degrades the observation. It makes the finite-square lower bound apply up to the retained boundary.

On the responding indices let \(B=X_{\rm later,later}\), \(v=X_{\rm later,0}\). Choose a real vector \(w\) by solving
\[
 \left(B+\operatorname{diag}\frac{4\,\operatorname{Var}(z_i)}{d^2\,2^{k_i}}\right)w=-v
\]
and zero its entries of magnitude below \(0.0005\). This choice is motivated by linear signal-to-noise optimization. Only the resulting test matters. Write \(F=\sum w_i f_i,\ g=d\sqrt{w^tBw},\ a=-d^2v^tw/g\). A second test
\[
 \frac{F-d^2(v^tw) f_0}{\sqrt{w^tBw}}
\]
is orthogonal to the clean direction and has squared norm \(1-d^2(v^tw)^2/(w^tBw)\) in \([0,1]\). A vacuum attenuation supplies any missing norm. Its coherent amplitude is
\[
 az+\xi,\qquad \xi=\sum_i \frac{w_i z_i}{g\,2^{k_i/2}}.
\]
In particular the noise is independent of \(z\) but is generally far from Gaussian. It is included exactly in the finite calculation.

## 4. Keep eight quantum levels of the noisy observation

A real coherent state of amplitude \(b\) has the isometric representation \(\sqrt{\varphi(t)}e^{itb}\) on the real line with \(\varphi\) the standard normal density. This follows by matching its Gram kernel. Keep the interval \([-3,3)\), flag a miss, and on a hit split the coordinate as \(-3+f\delta+x\), \(f=0,\ldots,7\), \(\delta=6/8\), \(0\le x<\delta\). Trace over \(x\), retaining the eight-dimensional quantum register, including its off-diagonal entries. The discarded event is independent of the amplitude.

Write \(\Phi\) for the normal CDF, \(t_f=f\delta\), \(m_{fl}=(t_f+t_l-6)/2\). Conditional on symbol \(z_i\) the subnormalized hit state is \(D_i P D_i^*\), with \(D_i=\operatorname{diag} e^{it_f a z_i}\) and
\[
 P_{fl}=e^{-(t_f-t_l)^2/8}
 [\Phi(m_{fl}+\delta)-\Phi(m_{fl})]\,
 \mathbb E e^{i(t_f-t_l)\xi}.
\]
The characteristic function is a product over later sites of their finite weighted phase sums. The trace is \(t=2\Phi(3)-1\). On a miss keep just the clean observation.

The nonzero spectrum of the average hit state on both modes equals that of the block matrix with blocks
\[
 B_{ij}=(G_z)_{ij}D_i^*D_j P .
\]
Indeed the column maps \(\sqrt{p_i}|z_i\rangle\otimes D_i\sqrt P\) give the hit mixture by multiplying the concatenated matrix by its adjoint. Reverse the order to get the block Gram matrix with two factors \(\sqrt P\), then cycle one factor. The resulting matrix can be non-Hermitian but its nonzero eigenvalues are real and positive. The average conditional hit entropy in unnormalized notation is \(H(P)\). Thus the extra contribution beyond the first observation is exactly
\[
 \Delta_{j,o}=H(B)-H(P)-t H(G_z).
\]
The entropy of the binary flag cancels. In particular this subtraction prevents counting the clean symbol twice. All 56 extra contributions are verified strictly positive.

## 5. Area rates and certification

Using the layer densities above, sum density times \(H(G_z)+\mathbb E_o\Delta_{j,o}\) and density times \(\mathbb E z/(hd)\) to obtain the entropy lower rate \(A\) and mass rate \(M\), with zero extra term outside the specified rows. [The certificate](cert.cpp) and [second-mode calculation](bonus.inc) give

| Quantity | Square | Triangular |
|---|---:|---:|
| Clean entropy per area | 2.23256806532400 | 0.947515238725127 |
| Noisy-mode increment | 0.135054845385000 | 0 |
| \(A\) | 2.36762291070900 | 0.947515238725127 |
| \(M\) | 8.64512206774967 | 2.36380451527245 |
| \(A(16/M^2)^{1/3}\) | 1.41635387425875 | 1.34550451368611 |

At fixed layers, population errors are \(O(T)\). Changing variables from the large square to the unit square multiplies masses by \(T\) and preserves displacements, so the budget is \(MT^3+O(T^2)\). The cell formula gives the last row as lower witnesses. Section IX treats the finite cell and grid.

The verifier uses Arb Cholesky and interval inversion for the disks, an interval solve with unambiguous threshold comparisons for each second test, and certified simple eigenvalue enclosures for the clean Gram matrices. For the larger block spectra a numerical QR proposes a basis. Take its exact dyadic midpoint, prove invertibility, form the interval similarity, and add the absolute off-diagonal row sum as error to each diagonal. Pairwise disjoint complex rectangles enclosing the Gershgorin disks certify one eigenvalue each. Check real compatibility, strict positivity and trace. The real parts bound the entropy by the Gram argument. No rounding of a negative eigenvalue is used by the verifier.
