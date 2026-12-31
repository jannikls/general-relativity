# A coarse modulus on the broad spin interval

The following uniform, deliberately conservative **full-sum** estimate gives genuine short sign intervals around certified nonzero samples. The gaps between such intervals still require work. For the stationary $F$ of [DERIVATIVE](DERIVATIVE.md) we obtain

\[
 \sup_{.79999\le a\le .99001}|F'(a)|<10^{69}.
\]

Here are the changes to that proof, retaining its notation, the direction of both Wronskians and the angular change of variables $\chi=a\omega$. [wide.py](wide.py) checks the real scalar ranges and the arc inequalities. Take $K=10^{13}h^3$, $R=1/K$. The real diameters lie inside $[.7999,.9901]$, with $.14<d<.601$.

## Complex estimates

The real exterior still has a single maximum. Indeed the polynomial signs in [GRID](inputs/GRID.md) persist to $d=.601$ by substitution in the displayed coefficients. For example $3+d(12-22d)>2$ on the range. For $x\ge0$, $A=x^2+2(1+d)(1+x)\ge2.28(1+x)$ and $x+2d\le1.202(1+x)$. Thus $V/h^2\le .5x$, $ds/dx\le1.3+11/x$, $\int Vds\le h^2$. For $u=\chi/h$ the active interval lies between $u^2$ and $1.5/u$ using $V/h^2\le a^2/r^2$. Its length times $u$ is at most $1.3\cdot1.5+11u\log(1.5/u^3)<17$. The two omitted sides of $\int \min(V,\chi^2)ds/(h\chi)$ contribute at most one each by $Vds\le a h^2dx/A$. Thus take $C_0=10h$, $I\le200h^2D_0+J$ and $D_0\le18hJ$ for the outgoing response in §§2–3.

At fixed $s$ the implicit derivative in §3 now has $|1/a|\le1.3$, $|\dot d|\le8$, $|\dot g/g|\le60$, $|c|<9$, $|m|<7$, $|\dot c|=|\dot m|<400$. These estimates hold on the spin disks by the explicit square root. With $|\Im t|\le.1$ the denominator still has real part at least $.99|x|+1.99$. Use $|\log(1+x/g)|<2$ for $|x|\le1$ and $|\log(e^{-t}+1/g)|<2$ otherwise, preserving the cancellation of the $t$ coefficient. Hence $|\dot t|\le2000[1+(-\Re t)_+]$. For $L=(-t_0)_+\le10^4$ integration gives $|t-t_0|\le2100R(1+L)<.001$, so this continuation closes. For $L>10^4$ use the same contraction as in §3, with $|(a/c)/(a_0/c_0)-1|<.001$. The implicit derivative again gives $|\dot t|<2100(1+L)$ on that branch.

At fixed $t$ the logarithmic spin derivative of $V$ is below 300 in modulus by the displayed positive polynomials of §3. Coefficient costs are below 8 for $A$, 80 for $G$ and 60 for $x+g$ by the product rule. When $L\le10^4$ all monomial phases through degree eight are below $.01$ in modulus. The log derivative with respect to $t$ is below 9 by the difference-of-degrees bound. For larger $L$, $|x|<e^{-9000}$, so after extracting the leading $x$ the positive constant terms dominate, with the same bounds. Thus $|V_a-V|/|a-a_0|\le30000(1+L)e^{.001L}V$ by integrating $|\dot V_a/V_a|\le25000(1+L)$.

On $1\le x\le2$ the potential measure has mass at least $.0008(E+3)$. For $x=e^{-L}<1$ averaging and integration give $|Z|\le1250I/(E+3)+(11+11L)D_0$. With $Vds\le .5(E+3)dx$, integration of the preceding bound therefore costs at most $10^8(I+h^2 D_0)$ in units of $|a-a_0|$ by the moments $\int_0^\infty(1+L)^j e^{-.999L}dL<3,6$ respectively for $j=1,2$. Indeed $30000+15000\cdot1250\cdot3<10^8$ for $I$, and $15000\cdot11\cdot6<10^8$ for the other term. The forcing contraction is below $.05$ since $10^8(201h^2\cdot18h+1)R<.05$. For the incident solution $D_0\le2\chi$, so the total reflection change is below $10h\cdot10^8\cdot201h^2\cdot2R/.95<1$ by the same Wronskian. The phase conversion costs less than 2 since $|\partial_a(c\log g/a)|<3000$. The converted reflection is bounded by 4.

For the interior of §4 take $T=\log(1000h^2)\le6h$ and the auxiliary frequency threshold $1/(100T)$. Now $|k|\le30$, $|\dot k|\le3000$, with real $k\ge1$ by $k_-=2(1-d)/(ad)$. The formulas in §4 give $|\Im(vk_\pm)|T\le.4$ and tail potential at most $3000h^2\operatorname{sech}^2\eta\le.012h^{-2} e^{-2(|\eta|-T)}$. The stripped Volterra bounds give $|Y(\pm T)|\le2$, $|Y'(\pm T)|\le60\chi_0+2/T$. With the same regularization the perturbation exponent is at most $.5+10^5\chi R T$ or $.5+901/20000$, respectively. Replace $4\chi_0^2$ by $\chi_0^2$ in the denominator of the growth factor. The initial norm is at most $100\sqrt{\chi_0^2+T^{-2}}$. Thus the determinant at zero is at most $300^2\lambda(0)\le3\cdot10^6 h$. The same vanishing at auxiliary frequency zero and the determinant quotient give $|A_i|,|B_i|\le2\cdot10^9 h^2$. With $|z_\pm|\le e^{-3\chi}$, the angular bound and $|(1-d)/(\pi d^2a)|\le21$, the disk majorant $M=10^{29}h^7$ follows.

## Real-axis decay and integration

For $n\ge3.5$ and $\chi\le.51n$ we have $t=\omega/n\le.64$. Apply [TAILS](inputs/TAILS.md) §3 with $H=4$ and $\alpha_-+\alpha_+\ge20.8$. On $t\le.1$ use $u_L=2,u_0=3.5,u_R=6.125$. The checker gives $m_0\le6.5$, barrier fraction $b=.74$, $bn\log(1.75)>1$, and $2b\log(1.75)-C_{3.5}(.1)^2>.5$. In the initial energy bound use $\nu/n\le1.02$, so $P_b<300$. With the extra exponent $.2/n$ instead of $.1/n$ and both linear hyperbolic-sine bounds, $|I_v|\le100e^{-.5n}$.

For $.1\le t\le.64$ start at $x=.001$, where $V<\chi^2/2$. The unscaled tortoise length to $u=3$ is below $2+(1+1/d)\log(2000)<68$. Thus $|Z|\le3+136\omega<150\omega$. At $u=3$ the bounds $4<m<6$ and $|g_\xi/g|<1$ in TAILS give $\mathcal E<10^4n\omega^2$. Concavity gives $(20.8-C_3 t)t>1$ from the endpoints. Both hyperbolic sines exceed $.4$ times the corresponding exponential since $\omega\ge.35$. Hence $|I_v|\le10^5 n^3e^{-n}$.

For $\chi\ge.51n$ and $\chi\ge1$, the upper semicircle of TAILS §5 applies with $\beta\le5$. Use the exact polynomial expansions in [NEGATIVE](inputs/NEGATIVE.md) for $w=y^2,e=x^2+w=d^2$ in those arc variables. Rational rectangle subdivision in [wide.py](wide.py) gives $\Re(1-\beta\Delta/A^2)>.8$ and bounds 4 and 3 for the derivative and geometric ratios. The phase condition follows from $4(1+x)(1+x+x^2-d^2)-\beta x>0$, using $4(2-d^2)>5$ for $x\ge0$. The correction is at most $\pi\cdot.601(5+3)/.8<19$, so $|B_i|\le e^{19-2\omega}$. With $|A_i|\le1+|B_i|$ and reflection modulus at most one, the completed square gives $|I_v|\le10^{20}\omega e^{-4\omega}$.

Thus in all regions the real bound $S=10^{30}h^7 e^{-.1(n+\chi)}$ holds. The remaining compact set $n\le2.5,\chi\le\max(1,.51n)$ uses $M$ directly. Apply the half-disk estimate of DERIVATIVE §6 with $B=2+n+\chi$, radius $1/B$ on the scaled disk, and exponent at most $4/\pi$. This gives
\[
 |f_{n,\chi}'|\le 4 S B K\le 10^{45}(2+n+\chi)^{11} e^{-.1(n+\chi)} .
\]
After $y=n+\chi$ the number of eligible half-integers is at most $1+y$. The sum of integrals of the last polynomial-exponential factor is at most $e^{.2}12!10^{13}<10^{22}$. These majorants justify the differentiation and the claimed looser bound. This proof supplies a quantitative short extension of each sign and leaves the broad intervals between samples unresolved.

The same circle gives $|f_{n,\chi}^{(k)}|\le4k!\,S(BK)^k$ for each fixed $k$. A polynomial times the same exponential is integrable after summation. Thus $F$ is smooth throughout this real interval. For example the second derivative has
\[
 |F''|\le 8\cdot10^{56}\int_0^\infty(2+y)^{16}e^{-.1y}dy
 \le 8\cdot10^{56}e^{.2}16!\,10^{17}<10^{88}.
\]
This very loose absolute estimate is insufficient for the one-sided chord test in [grid.py](grid.py).

## Finite reduction for the missing curvature estimate

One can dispense with the infinite complement in the **second derivative** test at a useful error scale. Define the spin-independent integration domain and finite sum
\[
 F_c(a)=\sum_{\ell=0}^{89}\int_{10^{-100}}^{53} f_{n,\chi}(a)\,d\chi .
\]
Then throughout $[.79999,.99001]$,
\[
 \boxed{|F''-F_c''|<10^{-8}.}
\]
The following proof bounds derivatives at fixed $\chi$, so moving cutoffs do not enter. The finite interior in this formula has yet to be bounded to the precision needed for sign exclusion.

Put $n_0=90.5$. On every real diameter, for $n\ge n_0,\ \chi\le.59n$ we claim $S=10^{24}h^7 e^{-2.34n}$ is a majorant. For $0\le t=\omega/n\le.14$ take successive bands $[s,T]$ of width $.01$ and the following $(u_L,u_0)$ pairs in order.
\[
\begin{gathered}
 (.70,7),(.76,5.95),(.84,5.15),(.92,4.7),(1,4.4),(1.08,4.2),(1.16,4.05),\\
 (1.24,3.95),(1.32,3.85),(1.38,3.8),(1.52,3.7),(1.62,3.65),(1.74,3.6),(1.86,3.55).
\end{gathered}
\]
Use the real barrier in TAILS §3 with $u_R=u_0^2/u_L$. With $\delta=\log(u_0/u_L)$ and $b$ the square root there, [wide.py](wide.py) checks $b>.5$, $bn_0\delta>1$, $P_b<4000$ and
\[
 2b\delta-C_{u_0}T^2+20.8s>2.34
\]
by squaring the positive part after transposition. Bound the hyperbolic sines linearly in the first band and by $.4$ times the exponential elsewhere, since $\omega\ge.905$ there. Thus $|I_v|\le 10^5 n e^{-2.34n}$ by (1) of TAILS §3 with $.2$ in place of $.1$. For $.14\le t\le.59$ the preceding intermediate estimate has $(20.8-C_3t)t>2.34$ by concavity, giving $|I_v|\le10^5 n^3 e^{-2.34n}$. For $t\ge.59$ the upper-arc argument applies directly since $E/\omega^2\le .59^{-2}+a^2<5$ and $\omega>1$, so $4\omega\ge2.36n$. In each case the factor outside $I_v$ is at most $21\cdot4h^2$, proving the majorant. For **any** $n$ when $\chi\ge\max(53,.59n)$ use the upper arc alone to take $S=10^{24}h^7 e^{-4\chi}$.

Apply the half-disk estimate with radius $1/B$ and $B=20$ plus the positive decay exponent ($2.34n$ or $4\chi$). Indeed $20>\log(10^5)$, enough for the ratio to $M$, and the modulus cost is at most $e^{4/\pi}<4$. With $K=10^{13}h^3$ as above the second-derivative majorant becomes $8\cdot10^{50}h^{13} B^2$ times the exponential decay factor.

* For $n\ge n_0,\ \chi\le.59n$ use $h\le1.17n$, $B\le2.6n$ and length $.59n$. The sum is bounded by the first cost $8\cdot10^{50}(1.17)^{13}(2.6)^2(.59)n_0^{16}e^{-2.34n_0}$ divided by $1-(1+1/n_0)^{16}e^{-2.34}$.
* For $\chi\ge\max(53,.59n)$ use $h\le2\chi$, $B\le4.4\chi$ and at most $2\chi$ labels. The integral is bounded by $8\cdot10^{50}2^{14}(4.4)^2\,53^{16}e^{-212}/(4-16/53)$, by the tangent bound for $\log\chi$ at 53.
* For $n<n_0$ and $\chi\le10^{-100}$ return to the original estimate, with $h\le91$, $B=2+n+\chi\le94$. This costs at most $90\cdot10^{-100}\cdot 8\cdot10^{56}\,91^{13}\,94^2$.

Since $.59(n_0-1)<53<.59 n_0$, the three estimates cover the complement. The respective costs are below $6014,2262,2$ in units of $10^{-12}$. This conclusion uses cancellation of the interior determinant at zero frequency in the disk majorant even though the last frequency strip is extremely short.
