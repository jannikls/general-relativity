# One half-open cover

Under the [stated hypotheses](SCOPE.md), [arithmetic assumptions](PROOF.md) and imported estimates for the same observable, the conclusion is
$$
 \forall a/M\in[12/37,1),\quad \forall\theta\in[0,\pi],\qquad
 C_{\rm opt}(a,\theta)\ge 0.013296>0.
$$
The new closed interval meets the previous half-open one **exactly at $135/377$**. With the prior chart $\operatorname{spin}(n)=4000000n/(4000000000000+n^2)$, the endpoints are $\operatorname{spin}(12000000)=12/37$ and $\operatorname{spin}(10800000)=135/377$. Thus
$$
 [12/37,135/377]\cup[135/377,1)=[12/37,1).
$$
The extension has length $471/13949$. The resulting interval has length $25/37$. Every left endpoint is included. Extremality is excluded.

| Source | Domain used in the chain | Rows | Uniform floor |
|---|---|---:|---:|
| Bridge | $[12/37,135/377]$ | 10 | 1.187196 |
| Previous | $[135/377,240/601]$ | 10 | 1.139199 |
| Middle | $[240/601,2675/6037]$ | 8 | 1.202113 |
| Lower | $[2675/6037,1/2]$ | 8 | 0.280702 |
| Upper with Cap credits | $[1/2,1300/1301]$ | 270 | 0.013296 |
| Cap cap | $[1300/1301,1)$ | 4 | 0.326035 |

The earlier overlap beginning at $18700/37469$ remains in the formal domain identity. The [consecutive CSV](data/cover.csv) trims it at $1/2$. The [table audit](logs/verify.log) matches all 300 prior budgets and the 16 credited rows, and identifies the same weakest row $[80/89,31800/35281]$.

## Exact scope of Lean

[Barrier.lean](lean/Barrier.lean) defines the regional premise `Local`. For each chart cell, spin and closed latitude panel it requires the existence of five real witnesses subject to inequalities, with the gain and grouped ceiling selected by that panel’s zone. The witnesses have no definitions as integrals in Lean. In fact, for value $v$, `Estimate` is equivalent to the single inequality $g-d-h-p-t\le 10^6 v$ in real arithmetic for the five table entries. One direction follows by transitivity and the converse takes the entries themselves as witnesses. The tables store a representative pair whose difference is no larger than any regional difference. The theorem `localToPanels` uses that difference to construct witnesses for `FiniteSpin.Estimate`. The [latitude union](lean/Frequency.lean) includes the axis, every shared edge and the equator.

[Bridge.lean](lean/Bridge.lean) checks all regional comparisons and the descending chart tiling by kernel reduction. The bridge follows from the numerical premise through `FiniteSpin.uniform`. The theorem `continuum` splits at the exact shared endpoint and applies `Previous.continuum` above it. The prior inputs are `Previous.OnPanels C Previous.rows`, the two earlier finite lists of `Inputs` for the same $C$, and `Endpoint.DataOn O C Endpoint.allRows` including the inherited credits. The ordinary and full functions $O,C$ are unchanged. The theorem `allLatitudes` uses the explicit reflection premise on $C$ for the second hemisphere.

[Third.lean](lean/Third.lean) extracts row 2 with zero-based indexing, checks its own tiling with floor 1.867073 and applies it to exactly $1/3$. The theorem `Bridge.third` gives 1.187196 there. The stronger `Bridge.exactThird` gives 1.867073. Like `bridge`, both conclude on $[0,\pi/2]$. Applying the stated reflection to the supplementary angle gives the same stronger bounds on the other hemisphere. The packaged `allLatitudes` theorem itself states only the uniform 0.013296 floor. The [new algebraic lemmas](lean/Comparison.lean) cover parts of the comparison argument. The spectral analysis, interval engines and their correspondence to the real inequalities are outside the kernel proof.
