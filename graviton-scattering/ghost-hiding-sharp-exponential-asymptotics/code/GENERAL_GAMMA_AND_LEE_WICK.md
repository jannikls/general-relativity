# Changing the power, the sign condition or the singularities

Use \(z=p_E^2/k_*^2,\ d=p_E^2G,\ c=\Lambda_g/k_*,\ L=c^2\). Write \(C=C_{\rm dimensional}/k_*^{2\gamma}>0\), held fixed as c increases, and \(0<\gamma\le1\). There are three different questions. Their answers cannot be interchanged.

## 1. Literal upper bound only

Assume a unit pole and finite real signed Stieltjes measure, with positive support in \((0,\infty)\) and the negative part on \([L,\infty)\). On \(z\ge1\) require only \(d(z)\le C z^{-\gamma}\). Even imposing \(d(\infty)=0\), the exact infimum is
\[
 B=\max\{1,\ \sup_{z\ge1}(1-Cz^{-\gamma})(1+L/z)\}.
\]
Indeed \(d\ge1-Wz/(L+z)\). Without a condition at infinity this is sharp with a single negative atom of mass B at L. With zero limit, if \(B=1\) the same atom works. For \(B>1\) take any \(W>B\), \(\mu=-W\delta_L+(W-1)\delta_T\). Then
\[
 d={LT+[WL-(W-1)T]z\over (L+z)(T+z)}.
\]
For T sufficiently large its zero is at most \(2L/(W-1)\). On the compact interval from 1 to that endpoint (if nonempty) the added positive term is uniformly smaller than the slack \((W-B)/(L+1)\). Beyond the zero, d is nonpositive. This proves sharpness with both supports gapped. At a finite maximizing point when \(B>1\), equality would require zero positive mass and all negative mass at L. Hence the zero-limit infimum then has no minimizer.

The leading term is \(B/L\to(1-Cz_0^{-\gamma})/z_0\) with \(z_0=\max(1,[C(1+\gamma)]^{1/\gamma})\), by a uniform \(O(1/L)\) remainder in the supremum. The **exponential rate is zero**. At \(C=1\) the coefficient is \(\gamma/(1+\gamma)^{1+1/\gamma}\). At \(\gamma=C=1,\ L>1\), \(B=(L+1)^2/(4L)\). Negativity of the dressing is essential to this counterexample.

For the Arb grid \(C=1\), if \((\gamma L)^\gamma(1-\gamma)^{1-\gamma}\le1\) with \(\gamma<1\), the single negative atom already satisfies the positive band. This follows by maximizing \(Lz^\gamma/(L+z)\) over positive z. Otherwise the grid has a first critical point in \([1,\gamma L/(1-\gamma)]\), bracketed using
\(L(1+\gamma)+\gamma z-Lz^\gamma=0\). The derivative of the objective has this sign. The function on the left is convex, positive at 1 and negative at the right bracket, so this is the maximum competing with 1. The endpoint \(\gamma=1\) uses the separate formula.

## 2. Positive or absolute UV bands

Now **both** real supports lie in \([L,\infty)\). Impose either
\(0\le d\le Cz^{-\gamma}\) (case +) or \(|d|\le Cz^{-\gamma}\) (case ±) on \(z\ge1\). Let \(T_\gamma(C)\) denote the infimum of exponential types of even entire F, real on the real axis, \(F(0)=1\), satisfying the corresponding band with \(C|x|^{-2\gamma}\) for \(|x|\ge1\). Use the same choice of sign throughout. Type means radial exponential type, with arbitrary positive slack in the exponent. The following is an exact **variational** power dependence. It does not assert an elementary evaluation of all fractional constants.

\[
 \boxed{\lim_{c\to\infty}c^{-1}\log W_{\min}(c;\gamma,C)=\tfrac\pi2 T_\gamma(C)
       =\pi\lim_{n\to\infty} n/R_n.}
\]

For \(n\ge1\), let \(R_n\) be the supremum of \(R\ge1\) for which a real polynomial p of degree at most n, \(p(0)=1\), satisfies the selected band \(Cz^{-\gamma}\) on \(1\le z\le R^2\). The radius 1 is feasible via \(p(z)=1-z\). For rational γ and algebraic C this is a sequence of real polynomial feasibility problems after clearing positive denominators and powers. No spectral measures occur. The constant is positive by the unconditional estimate in [PROOF.md](PROOF.md) and finite by squared sinc trials. The formula uses the cutoff 1. Rescaling C also changes the position of this cutoff.

**Lower proof.** Along any finite limiting rate r, let \(a_c=c\operatorname{arsinh}(1/c)\) and form
\[
 V_c(v)=d\!\left(c^2\sinh^2\big(\sqrt{v^2+a_c^2}/c\big)\right).
\]
The inner expression is entire and \(|\Im\sqrt{v^2+a_c^2}|\le|\Im v|\), by squaring moduli. Thus the closed strip \(|\Im v|\le cH'\), \(H'<\pi/2\), is safe. Its edges are bounded by \(1+O_{H'}(\|\mu\|)\) using the cosh factorization. The real axis lies entirely in the UV region and is bounded by C. The three-lines theorem on each half gives a locally normal family with limit V even and bounded by \(C\exp(r|\Im v|/H')\). In fact
\(d(c^2\sinh^2(x/c))=V_c(\sqrt{x^2-a_c^2})\)
converges locally to \(F(x)=V(\sqrt{x^2-1})\) along the subsequence, independently of root choice. It is entire, normalized, has type at most \(r/H'\), and inherits the band for fixed \(|x|>1\), then at 1 by continuity. Let \(H'\uparrow\pi/2\).

**Upper proof.** Given F of type T and fixed \(\beta>1\), use \(z=c^2\sinh^2 w\) and
\[
 d_c(z)=F(\beta c w)\left({w\over\sinh w}\right)^{2\gamma}.
\]
Take the analytic logarithm zero at the origin on the strip. The lift is even, real on the axis and normalized. On \(z\ge1\), \(\beta c w\ge\beta a_c>1\) for large c. The band holds with factor \(\beta^{-2\gamma}\). A bounded-on-the-line entire function of type T satisfies \(|F(x+iy)|\le\|F\|_\infty e^{T|y|}\) by Bernstein's half-plane estimate. On the cut the remaining factor is bounded by \(((t^2+H^2)^{1/2}/\cosh t)^{2\gamma}\). The slit contour for \(d_c/z\) therefore gives a real signed measure with density \(\Im d_c(-s+i0)/(\pi s)\) and variation \(O_{\gamma,F}(e^{\beta cHT})\), since \(ds/s=2\tanh t\,dt\). Uniform decay on large circles follows from the same bound as \(|\Re w|\to\infty\). Send β to one and take the infimum. For a full positive-axis band use its full-axis entire constraint. The upper proof then works without a cutoff. In the lower proof, keep the same shifted family and pass to the unshifted limit at each fixed nonzero real x, including \(0<|x|<1\). For a full-axis polynomial version, move the left endpoint of the constraint to zero (excluding zero itself), use the same compactness argument on the restricted segment starting at one and inherit the additional bounds pointwise. The positive slack estimate below still applies. In that variant define the radii for sufficiently large n, since \(\sup_{0<z\le1}z^\gamma(1-z)^n\to0\).

**Polynomial characterization.** For a sequence of feasible polynomial radii \(R\to\infty\) with bounded \(2n/R\), put \(V_n(v)=p_n(1+v^2)\). It is bounded by C on \([-S,S]\), \(S=\sqrt{R^2-1}\), and has degree at most \(2n\). Bernstein–Walsh for a segment gives
\[
 |V_n(v)|\le C\exp(2n|\Im\arcsin(v/S)|)
\]
locally for large S. Equivalently use the maximum principle outside the unit circle after the Joukowski substitution. A normal limit as above yields \(T_\gamma(C)\le\liminf 2n/R_n\), taking near supremizers. Each fixed n has finite radius by the same reasoning or compactness of polynomial coefficients.

Conversely take \(2n/R>\beta T\) with a fixed positive margin and approximate \(F(\beta x)\) by its even Chebyshev truncation at degree \(2n\) on \([-R,R]\). On the ellipse of parameter \(e^u\) the bound is \(O_F(e^{\beta TR\sinh u})\). For sufficiently small fixed \(u>0\), the coefficient tail is \(O(e^{\beta TR\sinh u-2nu})\), exponentially small by the fixed margin. In case + add twice a uniform error bound before dividing by the value at zero. This preserves nonnegativity and the divisor is at least one. In case ± the same normalization has negligible error. Replacing x by βx leaves slack at least \((1-\beta^{-2\gamma})C R^{-2\gamma}\) on the required segment. The polynomial is even and therefore a polynomial in \(x^2\). Sending the margin to zero, then β to one, gives the reverse inequality. 

**Endpoint evaluation.** In case + at \(C=\gamma=1\), \(T=2\). Squared sinc attains 2. For a shorter type, set \(h=1-2x^2F(x)\) and choose \(k<2\) above the type. The integral of \((h-\cos kx)/(x^2\sin kx)\) around large squares with real ends at half nodes tends to zero. Since h is bounded on the entire real line and has type at most T, the half-plane estimate applied to h itself bounds its contribution to the integrand on the vertical sides by \(O(|x|^{-2} e^{-(k-T)|\Im x|})\). The cotangent term is \(O(|x|^{-2})\). The same estimates hold on the horizontal sides. At nonzero nodes \(|x|\ge\pi/k>1\) all residues are nonpositive. The residue at zero is \((k^2/2-2)/k<0\), a contradiction. This argument also explains why the UV-only band has the same π endpoint.

**Explicit trial for the grid.** Let \(b=\max_{y>0} y|\sin y/y|^{1/\gamma}\). For γ below one the maximizing y solves \(y\cot y=1-\gamma\) on \((0,\pi/2)\), since beyond \(\pi/2\) the decreasing power bounds the value by that at \(\pi/2\). At γ one use \(b=1\). Then \(F(x)=\operatorname{sinc}^2(bx)\) satisfies the full band with C one. Use the upper lift at β one. On the cut \(|\sin(bcw)|^2\le\cosh^2(bcH)\). Hence
\[
 W\le\tfrac12+ {\cosh^2(bcH)\,H^{2\gamma-2}\over 2\pi\gamma b^2 c^2}.
\]
At γ one the code replaces this estimate by integration of the actual variation. The b values are upper trials for the type divided by two. They are not certified optimizers of the fractional problem.

## 3. Conjugate poles and spectra away from the real line

Write the extra terms as \(r_j z/(s_j+z)\), \(|s_j|\ge L\), conjugate data paired, and \(R=\sum |r_j|\) counting both members. This is a residue budget. There is no Jordan negative norm for complex residues. An arbitrary entire remainder is excluded. No pole on the Euclidean data ray is allowed. The following lower bounds work for finite sums or absolutely summable data with a well-defined dressing on that ray.

* **One-sided UV.** For a single pair \(s=L e^{\pm i\theta},\ 0<\theta<\pi\), take \(r=-1/2+i b_0\) at the upper s and its conjugate, \(b_0=(-L-\cos\theta)/(2\sin\theta)\). Then
\[
 d(z)={L^2-L^2z\over z^2+2L\cos\theta\,z+L^2}.
\]
It is nonpositive on the UV ray and tends to zero. The budget is \(O_\theta(L)\), precluding a positive universal exponential rate under the literal condition.
* **Absolute or positive band.** For pure pole data the disk \(|z|<L\) is free of singularities. For mixed data include the real signed variation in the budget and assume the same gap. Replace sinh by tanh in the lower proof, take \(a_c=c\operatorname{artanh}(1/c)\) for \(c>1\) and \(H'<\pi/4\). The modulus of tanh is below one there, but approaches one at the ends. In fact
\[
 1-|\tanh(x+iy)|^2={\cos(2y)\over|\cosh(x+iy)|^2}.
\]
Thus on the outer strip lines the log bound is \(\log[O_{H'}(1+R)]+2|\Re v|/c+O(1/c)\) for pure poles, with the combined budget in the mixed case. Here \(|\Re\sqrt{v^2+a_c^2}|\le|\Re v|+a_c\). The strip Poisson argument used in the strip argument makes the extra terms \(o(1)\) on compact sets. Write \(R_{\rm tot}=R+\|\mu\|\), with \(\mu=0\) for pure poles. Therefore
\[
 \liminf c^{-1}\log(1+R_{\rm tot})\ \ge\ {\pi\over4}T_\gamma(C).
\]
At the positive unit endpoint this gives **π/2 for every angle**, without a claim of angle-wise sharpness. One pair alone is eventually impossible. For \(s,\bar s\), the real numerator over the common denominator has degree at most two and constant \(|s|^2\). Divide both by \(|s|^2\). Bounds at two fixed distinct UV points bound both remaining coefficients. A subsequential limiting polynomial would equal one at zero and vanish at infinity, which is impossible. For at most m poles alone the normalized denominator \(\prod_j(1+z/s_j)\) tends locally to one. Use m distinct fixed positive UV points and the value at zero to bound the numerator coefficients by interpolation. This includes degree drops and moving angles.
* **Mixed spectra with arbitrary positive real states.** Even if the positive real part has no gap, the elementary dual in [PROOF.md](PROOF.md) bounds \(W+R\) exponentially when all negative real states and complex poles have modulus at least L. Use \(n=\lfloor c/\sqrt{6a}\rfloor\) there. The result cannot force R alone if negative real states already pay the price.
* **Local test.** With the s-plane angle convention of this file, \(4z|s|/|s+z|^2\le\sec^2(\theta/2)\) by \((z-|s|)^2\ge0\). A conjugate pair adds at most \(2|r|\sec^2(\theta/2)\) to the slope budget. The source measures the angle of the z-plane pole \(-s\), explaining its cosecant.

All statements concern the specified first-sheet function. Assigning a pair of resonances to a different sheet or using a nonanalytic prescription changes this representation.
