# Which exterior and which mass?

Work in geometric units. The statements concern a three-dimensional initial slice for a four-dimensional spacetime. The letter $M$ denotes ADM energy in the chosen asymptotic frame. The area $A=4\pi R^2$ belongs to the initial minimal boundary. $J$ is the signed gravitational angular momentum, with the axial generator normalized to period $2\pi$. Set $m=M/R$ and $j=|J|/R^2$.

## Hypotheses used in this package

* Smooth orientable asymptotically flat maximal initial data $(\mathcal M,g,K)$, invariant under an effective isometric circle action with a regular axis. Take one exterior region in the sense of [Huisken and Ilmanen (HI), Lemma 4.1](https://math.jhu.edu/~js/Math646/huisken-ilmanen.pdf). It has one end, connected smooth compact outermost minimal boundary, and no other compact minimal surface in the exterior, including immersed ones. In particular the argument uses the minimizing hull, topology, invariant spherical leaves and HI comparisons specified in [the weak-flow proof](WEAK_IMCF.md).
* Use HI (0.1)–(0.2), finite ADM energy, standard rotations at infinity, and the end conditions of [Bryden, Khuri and Sokolowsky (BKS), (1.5)–(1.6)](https://arxiv.org/pdf/1806.10526) for the boundary mass theorem. A sufficient common decay class in adapted coordinates is $g-\delta=O_5(|X|^{-1})$, $K=O_4(|X|^{-2})$ in vacuum. Subscripts count controlled derivatives with one extra power per derivative. For the blowdown only the standard unit rotation as leading rescaled Killing field is needed.
* Vacuum. In the matter extension assume $\mu\ge0$, momentum density $P(\eta)=0$, no Maxwell fields, the required integrability of the densities, and separately require the same external area and boundary inequalities. Dain–Reiris Theorem 1 is stated for vacuum data. The conditions on $\mu$ and $P(\eta)$ alone do not impose the full dominant energy condition $\mu\ge |P|$. In the maximal constraint convention used here $R_g=16\pi\mu+|K|^2$ and $\operatorname{div}K=8\pi P$. The flux is conserved on homologous enclosing surfaces. No reflection symmetry or vanishing spatial twist is imposed.

Maximality means $\operatorname{tr}_g K=0$. Time symmetry $K=0$ would force $J=0$. Outward minimization follows from the HI exterior hypotheses and is used for stability and the initial flow area. Stability alone is insufficient for the stated argument.

This spells out the exterior interpretation of the earlier weak-flow note. A statement about **all** maximal axisymmetric vacuum data without hypotheses on the horizon, end, or exterior is too broad. A minimal surface has $H=0$ and may have nonzero tangential trace of $K$. A future marginally outer trapped surface instead has $H+\operatorname{tr}_S K=0$ in one common convention. Their areas cannot be exchanged in this argument. Multiple horizon components, general trapped boundaries, exterior angular momentum sources, and the invariant rest mass at nonzero ADM momentum are outside the conclusion.

## Dependency map

| Conclusion | Additional input after HI and the flux identity |
|---|---|
| $m\ge1/2+0.533j^2$ or $1/2+0.5801j^2$ | Weighted growth, [Dain–Reiris](https://arxiv.org/pdf/1102.5215), respective full-range table |
| $m^2\ge1/4+0.6401j^2$ | Same geometric inputs, zero-spin kernel and its explicit loss, without BKS |
| $m\ge1/2+0.622j^2$, mass share at least $0.9503$ | Dain–Reiris, weighted growth, ten time intervals with a fixed weight, and BKS Theorem 1.1(i) |
| Small-spin estimates before extension to larger $j$ | Unweighted graph energy identity, joint evolution and estimates in [Theorem B](THEOREM_B_SMALL_SPIN.md) |
| Convenient global constants in B, combined strict increment | Uses the indicated parts of A |

The calculation on a nonround jumping metric is a test of the **flow identity**. That metric has matter and additional minimal surfaces. The Kerr comparisons use the exact stationary vacuum data, with extremality included as a limit.

## Kind of verification

The new weak-flow passages, geometric reductions and estimates are written mathematical arguments for expert review. Arb certifies finite inequalities and enclosures. Lean checks scalar and integral deductions with explicit premises. No formalization here constructs a manifold, solves the elliptic flow or imports an interval run as a theorem. The work gives no classification of equality, no optimality claim for its constants and no proof of the coefficient-one conjecture by this method.
