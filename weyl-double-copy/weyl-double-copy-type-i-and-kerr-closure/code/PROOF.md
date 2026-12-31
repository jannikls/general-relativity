# Proof map and verification boundaries

## The type I implication

Suppose a copy exists on an open type I region. Shrink to one labelled partition. Polynomial multiplication on spinors identifies its two factors with disjoint pairs of the four simple roots. Each is non-null and both are subject to Maxwell. Sections 1–2 of [the general calculation](GENERAL_TYPE_I_PROLONGATION.md) show from the first two covariant derivatives of the product that two closed one-forms are proportional and have a non-null generator. This is a statement on an open copy patch, since differentiating an algebraic factorization only at one point would be invalid.

The unprimed spin connection and the primed frame adapted to that generator give the linear curvature calculation in section 3. It forces nonconstant shape and determines the two-variable derivative law. If \(dI\wedge dJ\) vanishes on an open subset, the Hessian equations there imply one of the planar algebraic curves in section 4. Each candidate curve has finite intersection with its derivative, inconsistent with nonconstant shape. Hence the independent-gradient locus is open dense. This rules out, for example, any type I region where all scalar curvature invariants are functions of one local real coordinate, irrespective of how a symmetry group acts.

Section 5 computes the next system, a nonzero minor and additional necessary brackets. The deduction stops at a proper algebraic exceptional locus. The bracket test excludes a nonempty Zariski open subset of the main quadric on a regular chart. An integral manifold could lie entirely in the complement. In particular the real conjugacy conditions might force the image into the exceptional locus.

## The two further results

[The charged and perturbative proofs](LEROY_AND_KERR_CLOSURE.md) are independent of type I elimination. Leroy is settled by a coordinate identity, backed by the full frame curvature calculation. For Kerr, a nonzero extreme allows patch restriction. Either its partner is identically zero there or there is a smaller open set with both nonzero. The one-sided determinant test and two-sided GHP rank and unit-ideal calculations exhaust these cases. No specialization of the physical spin enters the two-sided elimination. Kerr at zero spin lies outside the one-sided argument.

## Evidence layers

| Step | Exact checks | Boundary |
|---|---|---|
| Vacuum spinor reduction | [Bianchi and product arrays](logs/general.log), [unprimed curvature](logs/frame.log), [second system](logs/next.log) | Written spin geometry and frame choices |
| Functional dependence | [Rational elimination and curve gcds](logs/aligned.log) | Finite-set argument in the text |
| Higher brackets | [Rational linear solves](logs/regular.log), [complex ball data](src/balls.dat) | Two evaluation points, no exhaustive elimination |
| Leroy | [Koszul, Maxwell and curvature](logs/leroy.log) | Printed source and ordinary chart limit |
| Kerr | [One-sided algebra](logs/one.log), [rank](logs/check.log), [pullbacks](logs/adapt.log), [table](logs/tower.log), [Gröbner outputs](logs/jac.log) | GHP system and smooth expansion in the written argument |
| Proof assistant | [49 declarations](lean/Checks.lean) and [50 negative tests](results/lean.txt) | Field identities and implications only |

The rational calculations use SymPy, FLINT and Singular. The two retained Singular inputs are stand-alone generators and basis commands. They are replayable computer algebra proofs, with no separately checked Bézout coefficient list. Lean does not verify Singular, the full derivative tables, manifold theory or the final geometric implications. The 49 declarations include auxiliary identities. No earlier theorem counts are included.

The numerical check reads a 25-row block, solves it and its four differentiated right sides in complex balls, and reconstructs the first failed Hessian bracket. It also checks three 20-row Kerr minors, Leroy identities, shape formulas and other polynomial controls. A zero inclusion is only a consistency check. Nonzero exclusions certify the evaluated values. The identities and the unit-ideal tests for empty solution sets use exact arithmetic. Only one linear combination of solution entries enters the failed-bracket test. Two differentiated columns do not enter it at all. The input hashes and exact regeneration check the table as a whole.
