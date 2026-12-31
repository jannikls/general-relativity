# An explicit 28-layer law and a normalized second observation

The certified coefficient of the witness is \(1.53795419343387856369905694703\ldots\). Its inputs are the decimal pairs in [new.txt](new.txt). Each line lists \(j,0,n\), then \(n\) amplitude and weight pairs. Divide the weights by their exact sum. Independent site masses have very different laws by scale. The coherent output couples the sites.

## 1. Geometry and chain rule

Work on a large square of side \(T\) with the clamped Laplacian norm. Use \(\Lambda_j=(1+i)^{-j}\mathbb Z[i]\), \(h=2^{-j/2}\), keeping \(\Lambda_j\setminus\Lambda_{j-1}\) for \(-17\le j\le10\). Density is \(1/(2h^2)\). Omit centers less than \(7h\) from the edge. Visit the finest layer first, then in increasing second and first coordinates in that layer's basis. Purity and the chain rule express total entropy as the sum of the information of each symbol conditional on all earlier ones. Subtract the known displacements. Each summand may be bounded using its own output contraction.

In relative lattice coordinates take the origin and every possible later site strictly inside the disk of radius 7. These are all offsets of odd coordinate sum and the forward half of even offsets, with \(y>0\) or \(y=0,x>0\) for the latter. This gives 111 points. Use the clamped disk Gram matrix
\[
 a=|x-y|^2,\quad b=(49-|x|^2)(49-|y|^2)/49,\qquad
 G(x,y)=\frac{b-a\log(1+b/a)}{16\pi}
\]
with continuous diagonal. Both boundary traces vanish. The singular part is the unit biharmonic fundamental solution \(|x-y|^2\log|x-y|/(8\pi)\), and \(\log(a+b)=\log(49|1-\bar y x/49|^2)\) is harmonic inside the disk. Its product with \(a\) is biharmonic, as is \(b\). Zero extension is clamped.

Put \(X=G^{-1}\), with index 0 the origin. The minimal interpolants \(f_i\) taking value \(\delta_{ij}\) have Laplacian Gram matrix \(X\) by reproduction. Write \(d=X_{00}^{-1/2}=0.17692069342555\ldots\). Scale a disk test as \(h f(\cdot/h)\) to preserve its norm. Place mass \(z/(hd)\) at the site for draw \(z\). The unit test \(df_0\) sees exactly \(z\). Its entropy is \(H(G_z)\), where
\[
 (G_z)_{ij}=\sqrt{p_i p_j}e^{-(z_i-z_j)^2/2},\qquad H(A)=-\operatorname{tr} A\log A .
\]

## 2. Recover the perpendicular component

For \(0\le j\le10\) use the center's residue \(o\bmod8\) in its own coordinates. All 32 residues of odd coordinate sum have equal limiting frequency. For an offset \(i\) let \(k_i\) be the valuation of \(o+i\) at \(1+i\), capped at six. Dividing by \(1+i\) sends \((x,y)\) to \(((x+y)/2,(y-x)/2)\). The residue suffices since \((1+i)^6=-8i\). Use only responding offsets with \(k_i<6\). Their masses come from layer \(j-k_i\). A missing offset at the finite boundary can be supplied as independent classical displacement noise after projection, which can only decrease the information. All unused offsets see zero response.

Let \(B=X_{\rm resp,resp},\ v=X_{\rm resp,0}\). With the following factors in order from 0 to 10,
\[
 \alpha=(0.8,0.8,1,1.3,1.8,2,2.5,4,6,8,10),
\]
solve
\[
 \left(B+\operatorname{diag}\frac{4\alpha_j\operatorname{Var}(z_{j-k_i})}
 {d^2 2^{k_i}}\right)w=-v .
\]
Set entries of magnitude below 0.0005 to zero. This is a choice of test, with no assertion of optimality. For \(F=\sum w_i f_i,\ v_0=v^\top w\), the actual squared norm of \(F-d^2v_0 f_0\) is
\[
 q=w^\top B w-d^2v_0^2 .
\]
Use that test divided by \(\sqrt q\). It is unit and orthogonal to \(df_0\). The comparison construction divided by \(\sqrt{w^\top B w}\), leaving attenuation. Removing that attenuation increases the accessible second-mode signal and also its displacement noise. The normalized observation has amplitude
\[
 az+\xi,\qquad g=d\sqrt q,\qquad a=-v_0d^2/g,\qquad
 \xi=\sum_i\frac{w_i z_{j-k_i,i}}{g\,2^{k_i/2}} .
\]
The later draws here are independent and independent of the current draw. The verifier uses their exact finite characteristic functions.

## 3. Finite quantum register

Represent a real coherent state of amplitude \(b\) as \(\sqrt{\varphi(t)}e^{itb}\) with \(\varphi\) standard normal. This preserves all overlaps. Flag a hit in \([-3.5,3.5)\), then on a hit split the coordinate into \(-3.5+f\Delta+x\), with \(0\le f<12,\ \Delta=7/12,\ 0\le x<\Delta\). Trace over \(x\), retaining the quantum index \(f\). On a miss keep the clean mode alone. Write \(t_f=f\Delta,\ m_{fl}=(t_f+t_l-7)/2\), and \(\Phi\) for the standard normal CDF. The subnormalized second-mode matrix conditional on symbol \(z_i\) is \(D_i P D_i^*\), with
\[
 D_i=\operatorname{diag}(e^{it_f a z_i}),\qquad
 P_{fl}=e^{-(t_f-t_l)^2/8}
 [\Phi(m_{fl}+\Delta)-\Phi(m_{fl})]\,\mathbb E e^{i(t_f-t_l)\xi}.
\]
Integration of the products of the two square-root normal densities gives this expression. Its trace \(\tau=2\Phi(3.5)-1\) is independent of the symbol.

The average hit spectrum including the clean observation has the same nonzero eigenvalues as the block matrix \(B'_{ij}=(G_z)_{ij}D_i^*D_jP\). Concatenate the column maps \(\sqrt{p_i}|z_i\rangle\otimes D_i\sqrt P\), reverse the two Gram factors, then cycle one factor of \(\sqrt P\). This explains why the computed block matrix may be non-Hermitian but has real nonnegative eigenvalues. The hit conditional entropy in unnormalized notation is \(H(P)\). Both flag terms cancel, so the increment over the clean observation is
\[
 \Delta_{j,o}=H(B')-H(P)-\tau H(G_z).
\]
The last subtraction matters. All 352 increments were certified positive.

## 4. Rates and finite square

Sum \([H(G_z)+\mathbb E_o\Delta_{j,o}]/(2h^2)\) and \(\mathbb E z/(2dh^3)\) across layers, using zero increment below layer 0. The resulting rates are

| Quantity | Arb value, shortened |
|---|---:|
| Clean entropy per area | 3.613036776884014 |
| Second-mode increment | 1.540564925348321 |
| Entropy lower rate \(A\) | 5.153601702232335 |
| Mass rate \(M\) | 24.53641829314803 |
| \(A(16/M^2)^{1/3}\) | 1.537954193433878 |

Scaling to unit side multiplies masses by \(T\). The limiting coefficient follows from the cell identity. For the specific \(b_*\) let \(D=(b_*/M)^{1/3}>3\cdot10^{14}\), \(T=D-10^6\). Each residue tiles by squares of side \(8h\). Its retained count is between \((T-10^5)^2/(64h^2)\) and \((T+10^5)^2/(64h^2)\) by a tile-diameter enlargement and shrinkage including the \(7h\) margin, since \(h<800\). Each contribution is nonnegative. The scaled mean mass is at most \(TM(T+10^5)^2\le b_*\). Entropy is at least \(A(T-10^5)^2\). The resulting relative loss plus the grid rounding error is below \(10^{-7}\), giving \(r>1.53795\).
