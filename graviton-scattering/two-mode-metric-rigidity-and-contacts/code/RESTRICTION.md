# Coverage of the hard-pair charts

This note specifies the domain on which the ranks in the contact certificate are exact. All spinors below are complex. Multiplicity is at least four. A row is the vector of coefficients of one monomial in the free chart parameters, with one column for each contact basis element. The span of all rows determines the rank. A finite list of vanishing evaluations would not prove invisibility.

## Two open charts

Represent momenta by $p=\lambda\tilde\lambda^T$. On a Ricci-flat pp profile, soft chiral legs have $\lambda=o$ and soft antichiral legs have $\tilde\lambda=\bar o$. Here the two preferred spinors belong to independent spaces. For each possible helicity pair of the hard legs, first assume their angle bracket is nonzero. Put their undotted factors on the two coordinate axes. Their dotted partners are then fixed by the two rows of the negative soft sum. Exchange dotted and undotted variables for the square-bracket chart.

On dense open sets one can use basis transformations and little-group rescalings to put each preferred spinor at $(1,1)^T$. The helicity weight at every leg is the same across all columns. Rescaling cannot change the kernel. Exceptional directions follow by polynomial continuity.

## Proportional null momenta with nonzero sum

Vanishing of both hard brackets says only that the two nonzero momenta are proportional. For instance $\ell t^T$ and $2\ell t^T$ have nonzero sum. Write a general such pair as $a\ell t^T,b\ell t^T$ with $a+b\ne0$. For $w$ independent of $\ell$ take

$$
p_1(\epsilon)=(a\ell+\epsilon w)t^T,\qquad
p_2(\epsilon)=(b\ell-\epsilon w)t^T.
$$

Both remain null. Their sum and every soft leg are fixed. The angle bracket is $\epsilon(a+b)\langle w\ell\rangle$, nonzero off the origin. A polynomial relation valid on the angle chart is valid at $\epsilon=0$ by continuity. Hence the proportional noncancelling locus gives no new independent rows.

## Cancellation

When $a+b=0$ the displayed deformation stays proportional. Use a separate family. Set the hard undotted factors equal and take their dotted partners opposite. The soft sum must vanish. With $A,B$ the two soft helicity sets, solve

$$
\sum_{i\in A}\tilde\lambda_i=c\bar o,\qquad
\sum_{j\in B}\lambda_j=-co.
$$

This follows by equating the two rank-one parts up to sign. Set $c=0$ when one set is empty. Solve for one spinor in each nonempty set. This is the zero-sum chart of the generator.

## Collinear plane restriction

Every soft momentum is proportional to $o\bar o^T$. If the soft sum is zero, the cancellation family applies. Otherwise the hard sum is nonzero and null, so the two hard momenta share one spinor aligned with the corresponding soft direction. All brackets of that type vanish. In particular every monomial involving both bracket types vanishes.

For a polynomial of the other bracket type only, each soft leg has degree four and can pair only with hard legs. The two hard legs supply eight slots, requiring $4(n-2)\le8$. Only four legs remain. At that multiplicity the soft legs exhaust the hard slots. A mutual hard bracket need not vanish, but there is no room to use it. The one-dimensional pure quartic per chirality is already detected on cancellation, so including the nonzero sum cannot increase the plane rank.

## Checks

The generator in code/visibility.py uses the two open sets and cancellation, and its plane calculation uses cancellation. The second implementation in independent/contacts.py chooses another spin frame and includes direct noncancelling proportional and nonzero-sum plane data. It compares coefficient row spaces, including zero ranks, and tests fresh generic points. The resulting real ranks are unchanged.

| Weight | Dimension | pp | Plane | Hard exponent above two |
| --- | --- | --- | --- | --- |
| 8 | 3 | 3 | 3 | 3 |
| 10 | 7 | 1 | 1 | 7 |
| 12 | 19 | 6 | 3 | 19 |
| 14 | 43 | 8 | 1 | 43 |

The last column concerns balanced on-shell contact polynomials with fixed spectators, without the pp restriction. It gives no general frozen-background evolution theorem.
