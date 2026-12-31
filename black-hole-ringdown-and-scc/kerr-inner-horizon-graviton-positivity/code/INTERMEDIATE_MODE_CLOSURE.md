# Reducing the loss from intermediate azimuths

[The earlier diagnostic](PRIORITY.md) on $5.78\le z\le5.84$ charged 4.721477 for the leading sectorals and central infinite block, then 1.084477 for just eight first-offset groups. That already exceeded its retained gain on the polar panel. This package evaluates a new tiling. The cell crossing one third has $5.82\le z\le5.88$. The two experiments differ in domain, so their difference is not a measured improvement at fixed parameters. [The cover table](COVER_TABLE.md) isolates the effect of matching losses to latitude while keeping the new calculations fixed.

## 1. Energy from both ends of a block

Use $k=\ell-m$, $C=c/m$, $c=a\omega$ and $b_i(C)=E_{i,i+k}(iC)-i^2$. The angular potential at signed cosine $x$, after subtracting $m^2$, is
$$
 (mx+2)^2/(1-x^2)+4cx-c^2x^2.
$$
For $j>i\ge8$ and $0\le C<1$, the difference of these shifted potentials at fixed $C$, divided by $j-i$, is bounded below by
$$
 \frac{A x^2-B|x|}{1-x^2},\qquad
 A=(j+i)(1-C^2),\quad B=4(1+C).
$$
Indeed the quadratic coefficient inside the numerator is $(j+i)(1-C^2+C^2x^2)$ and the linear coefficient is at most $4(1+C)$ in magnitude. Under $2i(1-C)>6$ we have $A>B>0$. Completing the square gives the lower bound $-B^2/(2A)$, checked by [transfer](lean/Comparison.lean). Min-max on the common form domain gives
$$
 b_j(C)\ge b_i(C)-\delta_{ij}(C),\qquad
 \delta_{ij}(C)=\frac{8(j-i)(1+C)}{(j+i)(1-C)}.
$$

The case $j=i$ needs no transfer. The lower bound starts at a left index and $C_{\max}$. If its transfer test fails, the worker tests each index separately. **The upper bound runs backward** from the last index $q$ and $C_{\min}$. This retains the low angular energy of sectoral and near-sectoral modes even when the spherical upper bound is loose. The one-sided derivative of the angular potential in $c$ is bounded above by 4 for $c\ge0$. For $b\le i\le q$ and $\Delta C=C_{\max}-C_{\min}$ we may therefore take
$$
 \frac{E_{i,i+K}(iC)}{i^2}\le
 1+\frac{[b_q(C_{\min})+\delta_{bq}(C_{\min})+4q\Delta C]_+}{b^2}.
$$
The positive part allows the common denominator even if the bracket is negative. The [worker](src/fine.cpp) uses this route for finite restricted groups through $K=6$ when the test succeeds. The [backward lemma](lean/Barrier.lean) checks the direction of the transfer. The numerical eigenvalue anchors in this transfer use inertia enclosures. Spherical trial and min-max bounds are separate alternatives. Bracket guesses have no authority over the eigenvalue index.

## 2. A smaller thermal factor

After subtracting $\pi s$ in the exponent, with $s=|t|$, write
$$
 \frac{s}{\sinh(\pi s)}=e^{-\pi s} f(s),\qquad
 f(s)=\frac{2s}{1-e^{-2\pi s}},\quad f(0)=1/\pi .
$$
The derivative is nonnegative by $e^v\ge1+v$. For a panel in $y=t/m$ with $T=\sup |y|$ and first index $b$, use $f(bT)$ instead of $1/\pi+2bT$. For $m\ge b$, $f(mT)\le(m/b)f(bT)$ by [thermalScale](lean/Comparison.lean). Thus the same fourth-power geometric summation remains valid. The improvement applies also to the panels touching zero.

## 3. Paying for angular mass where it can occur

Let $S$ be the normalized spin-positive angular function, $g(x)=|S(x)|^2+|S(-x)|^2$, and write
$$
 D=\int_{-1}^1(1-x^2)|S'|^2 dx,\qquad
 I_X=\int_{|x|\ge X}\frac{|S|^2}{1-x^2}dx.
$$
Here $X$ denotes a cosine cutoff, separate from the frequency exponent. We apply this step only at $m\ge150$. Both endpoint values vanish. Integrate the derivative of each square from its respective pole and use Cauchy–Schwarz on the union of the two outer intervals. At $|x|\ge X>0$ this gives $g(x)\le2\sqrt{D I_X}$.

Let $u=1/b$, $C_*\ge c/m$ with $0<C_*<1$, and $e_1\ge E/m^2$. Set
$$
 L=4u^2(1+C_*)/(1-C_*),\quad
 s_X=1-C_*^2+C_*^2X^2-4u(1+C_*)/X .
$$
The shifted potential divided by $m^2$ is at least $-L$ everywhere. Dropping the reciprocal weight on the nonnegative square and completing the square gives this claim, as checked by [kinetic](lean/Comparison.lean). On $|x|\ge X$ multiply that shifted potential by $1-x^2$. The result is at least
$$
 x^2(1-C_*^2+C_*^2 x^2)-4u(1+C_*)|x|\ge X^2 s_X
$$
when $s_X>0$. The last step is [barrier](lean/Barrier.lean). Adding $L$ everywhere leaves a nonnegative integrand with this same lower bound on the outer intervals. Hence, for $|x|\ge X$ and $s_X>0$,
$$
 D/m^2+X^2 s_X I_X\le e_1-1+L,\qquad
 \boxed{\ g(x)/m\le(e_1-1+L)/(X\sqrt{s_X})\ }.
$$
The second step is the arithmetic-geometric mean inequality, checked in [polarBound](lean/Barrier.lean). If a sign test fails, the worker keeps its global ceiling. Each alternative bounds a complete energy slab. The new estimate only reduces the charge.

## 4. Matching the two sides

| Zone | Closed panels, inclusive indices | Lower bound on absolute cosine |
|---:|---:|---:|
| 0 | 236–255 | 0 |
| 1 | 226–235 | 0.12 |
| 2 | 216–225 | 0.18 |
| 3 | 206–215 | 0.24 |
| 4 | 195–205 | 0.30 |
| 5 | 185–194 | 0.36 |
| 6 | 0–184 | 0.42 |

The [checker](src/verify.py) evaluates $\cos((j+1)\pi/512)$ with Arb at both precisions. This is the least cosine on the whole panel. For each zone $q$, keep the least gain $F_q$ and the grouped upper cost $H_q$. Take the minimum of $F_q-H_q$ before subtracting uniform direct, other finite and exterior costs. There is no latitude average. [Lean](lean/Barrier.lean) verifies that each local pair dominates the chosen difference and that the local real estimates imply the row estimate. This prevents a gain near the equator from being used at the pole.
