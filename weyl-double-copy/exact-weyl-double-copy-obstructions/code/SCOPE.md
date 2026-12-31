# Scope and limits

## Precisely tested proposition

- Four-dimensional Lorentzian Ricci-flat backgrounds, Λ=0. Work locally on an open patch of constant nonzero Petrov type. Smoothness sufficient to perform the displayed differentiations is assumed.
- One pointwise symmetrized product of two independently chosen Maxwell spinors. Both are source-free on the same curved metric, may coincide, and the scalar S is arbitrary, complex and nowhere zero. Null and non-null factors are allowed. A prohibition for this class also applies to the strict subclass with □g S=gᵃᵇ∇ₐ∇ᵦS=0. This optional condition differs from both a flat wave equation and a curvature-sourced equation.
- The Schwarzschild wave statement is perturbative with the regularity and support hypotheses in [the wave calculation](SCHWARZSCHILD.md). Only the Schwarzschild exterior is claimed there. A finite set of angular harmonics permits infinitely many temporal frequencies. Global statements about all vacuum perturbations require further boundary and gauge hypotheses.

## Where the conclusions stop

| Proposed extension | Status |
|---|---|
| All vacuum type III, including twisting | Covered locally for the stated product. No second inequivalent splitting exists. |
| All non-twisting type II | Too broad. Expanding Robinson–Trautman and the indicated non-pp null-Killing family are covered. Other Kundt solutions remain outside the proof. |
| Twisting type II | Open in this formulation. |
| Every nonflat Kasner | False as phrased. The nonflat D points admit a loose square. The no-go is for type I. |
| All vacuum type I | Open. The diagonal invariant-frame reduction and the specific colliding-wave test do not imply this. |
| Nondiagonal homogeneous dynamics or null orbits | Outside the class A reduction. Real non-null timelike and spacelike orbits with the stated diagonal form can be complexified in the coframe calculation. |
| All colliding waves or the impulsive fronts | Only the smooth Khan–Penrose interaction region was tested. |
| Unrestricted smooth angular spectra in Schwarzschild branch A | Open. Uniform approximation by finite sums would not prove the required conclusion. Neither singular dependence on ε nor finite-spin Kerr perturbations were settled. |
| An exact product on a nearby nonlinear spacetime from a linearized test | Requires a regular lift through the specified background. An isolated metric with no such family is outside the wave argument. |
| Flat-background WDC, asymptotic or linearized twistor prescriptions, sums of products, sourced fields, nonabelian or nonlocal copies | Different equations. No exclusion asserted. |

## Evidentiary levels

The mathematical arguments are in the Markdown files. The exact symbolic programs independently compute important curvature, field-equation, differentiation and elimination steps. The Lean file proves finite algebraic implications under its displayed hypotheses. It contains no formal spin manifold, metric classification, global PDE solver, analytic continuation argument or verified resultant implementation. The Arb runs certify specific numerical inclusions and exclusions. They share source and coefficient inputs across hosts. A numerical interval containing zero alone cannot certify exact equality.

Literature coverage is a targeted comparison. A search cannot prove the absence of earlier work. No claim is made of peer review, journal suitability, or resolution of every meaning of the question posed by Han.
