# Why there is a sign-changing zero

A continuous function with opposite endpoint signs has a zero. Continuity alone allows a whole plateau of zeros. The stationary mode function in this problem has additional interior regularity. Here is a proof using the exponential **rates**, with no extrapolation of a partial sum.

## An exponential moment

At any of the three fixed spins,
\[
 \sum_{\ell=0}^\infty\sum_{m=-\ell}^{\ell}\int_0^\infty
 e^{\epsilon(n+\omega)} |I_v|\,d\omega <\infty,\qquad
 n=\ell+1/2,\qquad \epsilon=10^{-15}.                              \tag{1}
\]
The bounds below specify how the four frequency regions overlap.

* For $n\ge10^{17}$ and $0<t=\omega/n\le1/40$ the last estimate of [ANGULAR §5](ANGULAR.md) gives $8000n e^{-1.02n}$. From $1/40$ up to $.4$ or with $q\le .001n$, [MIDDLE §4](MIDDLE.md) gives $2\cdot10^{15}n^3e^{-.03n}$ where $t\ge1/40$.
* For $.4\le t\le2$, $q>.001n$ use [ELLIPSE §4](ELLIPSE.md). The bound is $10^{90}n^{10}e^{-10^{-13}n}+10^7 n e^{-x}$, with $x>.01n$. Thus in these three parts weighting costs at most $e^{3\epsilon n}$, and the number of labels times frequency length per degree is at most $4n^2$.
* When $\omega\ge\max(200,2n)$ use [UV §§1–4](UV.md) with $g=\omega/4$. The proof up to the single-mode bound needs $n\le3\omega$, $0<g\le\omega$, $Kg\ge9$ and $m\le.685(\omega-g)$, all immediate here. In particular $|I_v|\le 20\omega(2233)^2\,4^4 e^{-2.515\omega/4}$. At fixed $\omega$ sum over at most $(\omega+1)^2$ labels. The weight costs at most $e^{1.5\epsilon\omega}$.
* What remains has finitely many labels and bounded frequency. Use the real-axis scattering division, removable thresholds and origin estimates of [DERIVATION §§2,4](DERIVATION.md) and [IR](IR.md). On a fixed compact positive frequency interval away from the thresholds the determinants and angular eigenvalues are continuous, with nonzero incident coefficient. At $p=0$ the determinant columns $pA,p\bar B$ remain bounded, and at $q=0$ the divided numerator has its removable value. At $\omega=0$ the static $m=0$ columns are multiples of the same regular Legendre polynomial, giving $pA,p\bar B=O(\omega)$, while for $m\ne0$ the infrared impedance and barrier give a bound for each label.

These estimates concern $|I_v|$ directly. No division by a possibly vanishing angular harmonic is used. Even the single-label bound $|S|^2\le2(n^2+\omega^2+1)$ from [SMALLQ §1](SMALLQ.md) now implies absolute convergence with a common summable angular majorant. In particular each real angular profile is continuous up to the poles by dominated convergence. This verifies the domination conditions in [Lean](../README.md) with the fixed positive measure prefactor included in the density. Assign values at the isolated thresholds by the continuous limits or a common zero representative.

## Real analyticity on the open interval

Fix an interior angle $\theta_0$. On a sufficiently small complex disk about it, $\cot\theta$, $\sin\theta$ and $1/\sin\theta$ are bounded. Put $D=1+n+\omega$. The first-order equation for $(S,S_\theta/D)$ has matrix
\[
 \begin{pmatrix}0&D\\
 [m^2/\sin^2\theta+a^2\omega^2\sin^2\theta-E]/D&-\cot\theta
 \end{pmatrix}
\]
of norm at most $C D$, uniformly in the labels by min-max. The angular normalization and energy bound control the real integral of the squared vector norm by a constant on this disk's real diameter. On a segment from $\theta_0$ of length $c/D$ inside it, some point has norm at most $C_1\sqrt D$. Propagation to $\theta_0$ costs at most $e^{Cc}$, and propagation along a complex segment of length $\delta$ then costs at most $e^{CD\delta}$. These bounds follow by iterating the first-order integral equation, which also gives holomorphy.

Choose $\delta>0$ with $2C\delta<\epsilon/2$. The holomorphic square $S(\theta)^2$ agrees with the real squared modulus on the diameter and is bounded on the smaller disk by $C_2 D e^{\epsilon D/2}$. The square is independent of the sign choice of the eigenfunction. It depends measurably on frequency by the locally analytic simple eigenprojector and propagation. By (1), integration and summation preserve holomorphy, for example by Morera's theorem and dominated convergence. This proves the claimed real analyticity.

The negative pole and positive sample exclude zeros near each of these endpoints by continuity. The remaining zero set between them is compact and finite by the identity theorem, since the function is nonzero at the sample. At every such zero the first nonzero Taylor coefficient has finite order, and the signs on the two sides differ exactly for odd order. At least one zero has odd order. This written strengthening does not prove a nonzero first derivative, uniqueness or a branch continuing through all spins.
