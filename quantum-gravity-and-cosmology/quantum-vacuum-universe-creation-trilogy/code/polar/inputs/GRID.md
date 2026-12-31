# Mesh, sign tests and independent calibration

All four tables use the same observable and inclusion proof in [FLUX.md](FLUX.md). A row contains the exact decimal spin, degree, left edge index, number of interpolation points, number of accepted leaves, outward panel interval in $F$, and diagnostics for the exterior error, reflection remainder and two scaled numerator norms. The final four fields do not enter the sum. All interval strings in the spectral tables are closed integer endpoints multiplied by the power of ten following the closing bracket.

Put $e_j=10^{-10}(3/2)^j$ through $j=57$. Use seven equal intervals from there to $e_{64}=2.5$. The grid adds ten intervals of width $.2$ to $4.5$. The other three tables add 27 intervals of width $5.3/27$ to $7.8$. Up to boundary points the omitted large-frequency wedge has $\omega/n>q$ with $q=.45$ on the grid, $.51$ elsewhere. Here $n=\ell+1/2$. The remaining large degrees use the two lower-continuation regions.

| Table | Bits | Degrees | First indices | Last included index | Exterior radius times left edge | Infinity order |
|---|---:|---|---|---:|---|---:|
| [grid](grid.tsv) | 320 | 0–9 | $j,j,j,44,47,49,51,52,53,54$ | 73 | $26+\ell$ | 46 |
| [spin](spin.tsv) | 320 | 0–14 | $J$ | 90 | $34+\ell$ | 60 |
| [refine](refine.tsv) | 512 | 0–14 | $J-4$ | 90 | $42+\ell$ | 76 |
| [reference](reference.tsv) | 512 | 0–14 | $J-4$ | 90 | $42+\ell$ | 76 |

Here $j=26$ through spin $.86$ and $33$ from $.87$ on. The vector $J=(20,20,20,31,38,42,45,48,48,51,51,53,53,55,55)$. Every table discards the exterior match above $2.5$ using the unit reflection bound. The accepted average diameters are below $2\cdot10^{-8},9\cdot10^{-16},9\cdot10^{-18},9\cdot10^{-18}$ respectively. The actual row intervals usually give much smaller errors.

## Positive samples from .80 to .86

[positive.py](positive.py) establishes an omitted loss below $10^{-7}$ in $F$ at each of the seven spins. A loss is a one-sided bound on how much the omitted terms could decrease the sum. The answer for this grid segment uses only lower endpoints. Use $D=d^2,\ A_0=(1-d)/(\pi D),\ H=\alpha_-,\ K=\alpha_+$ and $N=10.5$, with $H,K$ rounded down and $A_0$ up. The exterior potential has the derivative sign structure in TAILS §2. For clarity, write $v=1+d$. For $B_1$ and $B_0$ there, the polynomial coefficients in ascending powers of $r-r_+$, leaving the unrestricted cubic blank, are
\[
\begin{split}
 &(16dv^3,16v^4,8v^2(4+d-2d^2),*, -20dv(2d+3),-12v(3d+1),-2(7d+4),-2),\\
 &(16d^2v^3,16dv^2(3+3d-4d^2),8v^2(3+d(12-22d)+2d^3),*,20d(d-6)v,4(d^2-9d-6),-6).
\end{split}
\]
These follow by multiplying out the two numerators. The signs apply through $d=.6$. The expression for degree two in the second row is positive by $3+d(12-22d)\ge 3-1.2d$. The polynomial identities also have an independent interpolation test in [negative.py](negative.py).

**Low frequencies.** For $\ell=0,1,2$ repeat the real projection at radius 2 in TAILS §6 with intervals $[1.62,2],[2,4]$, drops $>.05$, $\int dr/A>.08$, lengths $<180$, and $\epsilon=e_{26}$. This gives $|Z(2)|\le B_\ell\omega$ with $B_\ell=41,10,4$. The current immediately gives $\tau\le2 B_\ell\omega$. On the static lower semicircle use $36$ in place of $32$ to bound $|L_1|/\omega^2$. The same variation of constants gives $|J-\omega\tau|\le J_\ell\omega^4$ with $36$ throughout $J_\ell$ and $w=\epsilon$. Since $1-zh\le25\omega$, the absolute cost is at most
\[
 \frac{16A_0}{2HK}\sum_{\ell=0}^2\left(J_\ell\epsilon^3/3+25B_\ell\epsilon^2\right).
\]
In particular no small-frequency transmission assumption is needed.

**Barriers.** Apply TAILS §3 with $s=0$, $T=e_{j_\ell}/n$ for each remaining finite degree. Use the seven pairs
\[
 (1.03,20),(.91,12),(.88,9),(.82,6.4),(.79,5.6),(.82,5),(.85,4.8).
\]
For $n\ge N$ and successive ratio intervals of length $.02$ from $0$ to $.18$ use
\[
 (.76,5.6),(.88,4.6),(1.06,4),(1.18,3.8),(1.36,3.6),
 (1.57,3.4),(1.72,3.4),(2.05,3.4),(2.38,3.2).
\]
In the notation there use the exact upper bound $J_u=\pi D/(4B(u)^2)$ instead of $.1$. Multiply $3A_0P_b(T-s)e^{J_u/n_0}$ by $L_2(k)/(HK)$ for $s=0$, otherwise by
\[
 \frac{4T^2 L_4(k+(H+K)s)}{(1-e^{-2Hsn_0})(1-e^{-2Ksn_0})}.
\]
This follows by retaining the exact exponential factors in the two hyperbolic sines. Use a single term for a single degree and the decreasing-ratio bound for the infinite sum.

**Intermediate.** Let $p=.18$. At $u=.75$ one has $(E+3)/m^2<\omega^2/2$. Bound the tortoise length $D_*$ to $u=3$ by 90 equal steps in $u$, each contributing at most the larger endpoint $m$ times $\Delta u/u_{\rm left}$. At 3 take $f_0=(3/(pN)+2D_*)/\sqrt m$, $f_1=|g_\xi/g| f_0+2\sqrt m$. The exterior energy and derivative estimates give $\mathcal E(0)\le n\omega^2[(f_1/N)^2+(1+a^2q^2) f_0^2]/2$. In TAILS §4 use this coefficient in place of 81, widths $.01$ through $q=.45$ and $e^{J_3/N}/.47^2$ in place of 5.

**High frequency.** The completed square gives $I_v\ge-2\omega/(e^{2H\omega}-1)$. Put $W=4.5$ and $\beta=q^{-2}+a^2$. Sum angular weights at common $\omega$ using $2(\beta+a^2+W^{-2})\omega^2$. Since $\omega^3\le W^3e^{3(\omega-W)/W}$, the lost $F$ is bounded by
\[
 \frac{4A_0(\beta+a^2+W^{-2}) W^3}{(e^{2HW}-1)(2H-3/W)} .
\]
Absolute convergence follows separately from TAILS §5. On the arc the rational boxes of width $.01$ give $\Re(1-\beta\Delta/A^2)>1/2$ and $2(1+x)\Re A-\beta x>0$. These inequalities persist for smaller nonnegative $\beta$. The two derivative ratios in §5 are bounded by compactness since $A$ has no zero there. This yields $|B_i|\le C e^{-H\omega/2}$ with a finite constant independent of frequency and degree on the wedge. With the angular bound this is integrable. The one-sided calculation uses no unspecified constant.

## Negative samples and .90 calibration

The grid proof at $.87$ through $.99$ uses [NEGATIVE.md](NEGATIVE.md), with absolute allowance $.0000011$. This suffices for signs, while the optical test needs a finer $.90$ result. The [reference calculation](../calibration.py) takes $d=\sqrt{.19}$, $H=8.12$, $K=20.6$, $D_f=.946$ and $\alpha_-+\alpha_+<29$. Use TAILS §§2–4 unchanged except for the first indices. In §5 replace $4.60$ by $4.7$ and the angular sum bound by $12\omega^2$. The same arc constants and growth exponent $2.52$ pass. In §6 start at $1.455$ with drop $>.06$, use $B_0=34$ and $1-zh\le29\omega$. The five costs in units of $10^{-22}$ are bounded by $3782,357276,36972,1,1$. Charging $4\cdot10^{-17}$ to the fresh finite reference sum gives a subset of
\[
 [-.000195634794739129,-.000195634794739046]
\]
in $F$. This entire outer interval suffices for the [optical comparison](../OPTICS.md).

The refined bracket uses the original spin constants from TAILS.md, changing only the first indices to $J-4$. In particular the barrier heights for the finite strips can be recomputed with smaller $T$, and the infrared cutoff becomes $e_{16}$. The checker charges $6\cdot10^{-16}$ in $F$. Every contribution from the infinite complement is charged once or overestimated. No fitted decay or floating predictor supplies a bound.
