# Four different questions about convergence

## A specified polymer test can be optimized exactly

Use the graph of elementary plaquettes sharing links, with degree at most $4(6-1)=20$. For $w=e^{\beta\mathrm{ReTr}/N}/c_0$ the identity and nonnegative character coefficients give $\|w-1\|_\infty=t=e^\beta/c_0-1$. A connected set of $k$ occupied faces in the product of $1+(w-1)$ costs at most $t^k$. Separate components factor by disjoint links. Rooted connected sets inject into ordered neighbor-slot trees by deterministic exploration, allowing repeats in the majorant. Thus their weighted root sum is at most $M$ if the weight per face is at most $M/(1+M)^{20}$.

* For Kotecký–Preiss with weight $ak$, use $21M\le a$ and $t e^a\le M/(1+M)^{20}$. For fixed $M$ take $a=21M$. Differentiation gives the unique optimizer $a=\sqrt{421}-20$.
* For [Fernández–Procacci](https://arxiv.org/abs/math-ph/0605041) take auxiliary activities $[M/(1+M)^{20}]^k$. Incompatible polymers meet a set of at most $21k$ sites. Those containing a given site form a clique. Assign each to its first site. Dropping cross-clique exclusions bounds the independence polynomial by $(1+M)^{21k}$. Hence $t\le M/(1+M)^{41}$ suffices, maximized at $M=1/40$.

[The Arb results](logs/nodeA.pages) give thresholds for $t$ in $[0.009025968618,0.009025968619]$ and $[0.009083673748,0.009083673749]$. Since $(\log(1+t))'=1-\langle\mathrm{ReTr}/N\rangle>0$, the last passing and first failing **millionth grid points** bracket each sufficient boundary.

| Group | KP | FP |
|---|---|---|
| SU(2) | 0.008995 to 0.008996 | 0.009052 to 0.009053 |
| SU(3) | 0.008987 to 0.008988 | 0.009044 to 0.009045 |

These optimize two explicit scalar families. They throw away all link selection rules. They say little about a reorganized polymer gas. No separate Dobrushin–Shlosman optimum or global optimality over arbitrary polymer weights is claimed.

## Exactly connected local tests

Choose a common plaquette and attach up to three elementary cubes in distinct transverse signed directions. Their five-face complements have disjoint links away from the boundary. Haar integration on each disk at boundary holonomy $U$ gives $1+g(U)$ with $g=\sum_{\rho\ne0}d_\rho u_\rho^5\chi_\rho(U)$. Under the central face law $w\,dU$ write $M_j=\int w g^j$. A single cube increment is $M_1=\sum_{\rho\ne0}d_\rho^2u_\rho^6$. Taking connected parts **before** absolute values gives $M_2-M_1^2$ and $M_3-3M_1M_2+2M_1^3$. These are cumulants of the disk factors. In particular the third can have either sign.

[pages.cpp](src/pages.cpp) evaluates products with Clebsch–Gordan or Littlewood–Richardson multiplicities. Degree five per disk generates through degree fifteen. If $T$ is the remaining $d^2u$ sum above degree five and $v$ bounds the largest omitted multiplier, $\epsilon=Tv^4$ bounds the disk error. Use actual multipliers through fifteen and the remaining sum divided by $17^2$ thereafter. With retained sup majorant $H$, the moment error is at most $j\epsilon(H+\epsilon)^{j-1}$. These enclosures include the Wilson coefficient tails.

| Group and coupling | Raw $M_2$ | Connected second | Connected third |
|---|---:|---:|---:|
| SU(2) 1.025049 | 3607746–3607747 | 2832043–2832044 | −2386 to −2385 |
| SU(2) 1.15 | 10552595–10552596 | 7826749–7826750 | −12218 to −12217 |
| SU(3) 2.40 | 309090–309091 | 231346–231347 | 25–26 |
| SU(3) 2.60 | 807163–807164 | 577374–577375 | 82–83 |

Units are $10^{-12}$. The three-cube test has sixteen distinct faces. The remaining connected shapes have no summable bound here at the target couplings. These cancellations are diagnostics. The endpoint proofs use transfer blocks.

## Where the evidence ends

The first failed transfer cell is a limit of the current inequalities and grid. The infinite-volume radius of a chosen strong-coupling series would require control of its coefficient growth or its nearest singularity in a specified complex variable. Even $u(\beta)$ and $\beta$ give different radius questions. A real-coupling decay estimate supplies no complex disk. Finite-volume [Fisher-zero studies](https://arxiv.org/abs/0710.5771) motivate complex analysis but do not locate the infinite-volume radius of this expansion.

Treat the requested 2.2 and 5.5–5.7 as comparison regions. [Engels and Scheideler](https://arxiv.org/abs/hep-lat/9607041) discuss finite-size effects around the SU(2) crossover. [SU(3) thermodynamics](https://arxiv.org/abs/hep-lat/9602007) concerns a thermal limit with fixed temporal extent at each transition. A coupling near 5.69 in a short-time geometry does not specify a singularity when all four periods diverge. Neither a zero-temperature critical point nor the true radius is determined here. No continuum or Clay conclusion follows.
