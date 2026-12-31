# Checks most likely to expose a mistake

| Attempt | Check and consequence |
|---|---|
| Treat a truncated expansion as a one-link lower bound | The Note B expression is too high, even at the quoted thresholds. [Section 8](N4_FLOOR_CERT.md) gives the finite-precision counterchecks and a direct chord-density repair. |
| Put the center of SU(2) into an SU(3) block | The image $\mathrm{diag}(-1,-1,1)$ is noncentral in SU(3). The periodic trial uses the extra 34 commutator and the localized trial uses a genuine rank-one SU(3) projector. |
| Treat the 34 flux as free in a control | The 34 minimum is subtracted explicitly. The exact two-dimensional replication argument is needed below $\kappa=1$. |
| Let the small core error integrate to zero | A nonzero constant in $D_iH$ has infinite radial energy. The spectral projection and covariant correction precede integration. The model omits this constant only with a separate perturbation bound. |
| Use a favorable trial position in a rough field | The translation and gauge choices are averaged together in the curvature norm. Only the resulting deterministic completion is used for the Haar balls. |
| Apply a small-cell pressure bound at every scale | The loss is $1+\log N$ from the angular integral and $N^4$ from the entropy budget. Removing either requires new control. |
| Lose a phase when reflecting SU(3) | Each reflected 12 stack inverts. The transverse stack is tangential and unchanged. Reflected repeat tilings have zero total 12 flux. |
| Charge a wall link twice | Only one rounded defect is used per control plane. In the pressure estimate every closed quiet subcell is separated from its neighbors and from coarse walls. |
| Infer exponential smallness of the partition ratio from the classical minimizer | The cold-point estimate counts and deletes entire nontrivial components. It bounds the conditional link moments before summing contours. |
| Interpret identical sign replicas as exact results | The cold sign estimator resolved only the flat orbit. The second control run and kernel test expose what was actually sampled. |

## Live negative controls

[The Lean harness](lean/test.sh) first compiles the clean files. For each edit it checks that the mutant differs and requires a nonzero compiler exit and a reported error. The [recorded run](logs/lean.txt) rejected all eight.

| Change to the source | Observed rejection |
|---|---|
| Replace odd flux by even flux | parity rewrite failed |
| Double the frame lower coefficient | linear arithmetic failed |
| Drop the second plaquette cross term | linear arithmetic failed |
| Substitute 600000 in the SU(2) budget | rational inequality left open |
| Reverse the sign of the projector correction | ring identity left open |
| Double the claimed final floor | conclusion type mismatch |
| Change 4 to 3 in the periodic benchmark | algebraic goal left open |
| Erase the three-unit pressure reserve | arithmetic failed |

Failure of a mutated proof establishes sensitivity of that proof. It need not show that the stronger mathematical statement is false.

## Remaining review targets

The lift averaging estimate in the fibre, mixed-strip counting, analytic core correction, use of a full period of torus translations, and the chessboard normalization are paper arguments. A full formalization would need those steps and a verified implementation of the profile energy. The multiple host runs use one source implementation. A deterministic seed does not bound mixing time.



The [numerical negative controls](code/mutate.py) require a changed input, an assertion failure, and the intended diagnostic source line. All [twelve tests](logs/numerical-mutations.txt) failed as intended. They include data corruption, a reversed commutator, tightened caps, incorrect corner and transverse phases, weaker range hypotheses, an invalid one-link lower bound and an insufficient conditional moment allowance.
