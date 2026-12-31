# Transfer purity, strict growth and the one-box test

## Three implications at fixed spacing

Write $T_v$ for the physical transfer with periodic spatial sides $v$ and $Z(t,v)=\operatorname{Tr}T_v^t$. Use the same face normalization in both terms of
$$
 D(t;v)=2\log Z(t,v)-\log Z(2t,v),\quad D_n=D(n;(2n)^3).
$$
It is the negative log purity of $\rho=T_v^t/Z(t,v)$, including neutral excitations and every winding sector. Put
$$
 d(r)=2\log(1+r)-\log(1+r^2),\qquad
 r(D)=\frac{e^D-1}{1+\sqrt{1-(e^D-1)^2}}.
$$

* **Large-box growth.** For either four-dimensional Wilson group, if $n\ge44$ and $0<D_n<d(e^{-3.57})=0.05474109032544\ldots$, set $\Psi_n=-\log r(D_n)-3.57$. Then $\Psi_{2n}\ge2\Psi_n>\Psi_n$. The periodic limit has a gap rate at least $\Psi_n/n$ and a positive fundamental area exponent. The strict input boundary is open. At zero defect use the rank-one conclusion separately.
* **Small-box trigger.** At any $k\ge1$, $D_{2k}\le0.0543$ suffices for a positive rate and an area law. At $k=1$ the computation below gives explicit uniform rates $m\ge0.006$, $s\ge0.000000551358$ for SU(2) and $s\ge0.000001129314$ for SU(3). At larger $k$ use a restart as described below. No strict first doubling for the small seed is needed.
* **Bare intervals.** Combining the new cells with the inherited ones gives these latter rates through $\beta=1.016000$ and $2.385391$ respectively. See [the seed calculations](PROOF.md). The rates already available on earlier subintervals can be much stronger. These interval conclusions depend on the input tables.

On the earlier comparison branch $D\le d(.02745)$ the functional $\Psi$ equals $\Phi$. Above it, earlier comparison uses $\Phi_*-(D-d(.02745))$ for ordering. Extending the inverse branch to $d(e^{-3.57})$ changes numerical values there. The drift sign is the same. The factor-two assertion in the enlarged region is for $\Psi$. The [simulations](CROSSOVER_4THEORY.md) use the original continuation.

## Transfer and update rules

Character convolution with normalized Wilson weight has positive multipliers and summable dimension-weighted spectrum by the series at the identity. Take the tensor product over spatial links and compose with the commuting orthogonal Haar projector on site gauges to obtain $K$. With $W$ the positive spatial weight, $T=\sqrt W K\sqrt W$ is positive trace class. Its strictly positive integral kernel gives a simple positive vacuum by positivity improvement. Equivalently use $\sqrt K W\sqrt K$ for its nonzero spectrum. Integrating temporal links produces exactly the gauge projector and gluing gives the Wilson partition. Permutation of periods is exact. The positive vacuum is cut invariant since each commuting center transformation also preserves positivity. These are the physical hypotheses for the trace calculations.

Normalize by the largest eigenvalue and let $x_i=(\lambda_i/\lambda_0)^t$ for $i>0$, $S_p=\sum x_i^p$. We store $D\le d(r)$, $0<r\le1/4$. Since $e^D=(1+S_1)^2/(1+S_2)$, first $S_2\le S_1$ gives $S_1<1$, then $S_2\le S_1^2$ and monotonicity of $d$ imply $S_1\le r$.

For $q\ge1$, set $p=2q-1$, $C=(1+r^2)/(1+r^{2q})$. From $-\log r\ge1+r^2$ get $r^{1-p}+r^2\ge p(1+r^2)$. Thus $x-Cx^p$ increases up to $r$. Multiply its upper bound by $x_i$ and sum to get $(1+S_2)/(1+S_{2q})\le C$. Three rules follow.

1. For a time change $t\to qt$, use radius $r^q$. Indeed the numerator of $e^D-1$ is twice the sum of distinct pair products including the vacuum. It contracts by at least the factor $r^{q-1}$ in the sense of an upper bound. Combine with the last denominator comparison.
2. Grow a side $2t\to 2tq$ leaving time fixed. Reading the side as time, sequence norm monotonicity bounds the first log partition by $q$ times its old value. In the subtracted box the two old lengths are equal, so the new log is $2qt\log\lambda_0+\log(1+S_{2q})$. Substitute $D\le d(r)$, $S_2\le r^2$ and the comparison above. Use radius $d^{-1}(T_q(r))$ where
$$
 T_q(r)=2q\log(1+r)-\log(1+r^{2q}).
$$
3. Grow any side $a\to aq$ when an auxiliary radius $s$ is known for time $a$ on the rotated slice containing $2t$ and the two untouched sides. Bound the subtracted partition from below by its vacuum term in that reading. The defect is at most $q[d(r)+\log(1+s)]$. This rule requires both input boxes.

Only usable inverse values below the quarter guard are stored. Rule 2 uses the common moment bound with the full old spectrum. A bound on $S_1$ alone does not replace $D\le d(r)$.

## Enlarged large-box region

For $z(s)=d^{-1}(T_s(a))$ up to the first exit at $1/4$, $z\ge a$ and $1/(z d'(z))$ decreases. Its log derivative is $2/(1-z^2)+2z/(1+z^2)-1/z<0$. Evaluate it at $a$ and use $\log(1+a)\le a-a^2/2+a^3/3$. This gives
$$
 (\log z)'(s)\le\frac{1+a}{1-a}
 \left[(1+a^2)(1-a/2+a^2/3)-a\log a\right].
$$
The bracket increases on $(0,.0305]$, since the negative polynomial derivative contribution is at worst $-(1+a^2)/2$ and $-1-\log a>2$. [Arb](logs/nodeA.arb) encloses the right-hand side near $1.161156460049$, hence below $1.161157<1.162$ at .0305. Moreover $e^{-3.57+3(1.162)/44}<.030478$ and $3(1.162)45/44<3.57$.

At time $j$ grow each required side by at most the factor $1+1/j$ using rule 2 and then change time. Clip the desired sides first at $2j$ and release only the sides that were clipped. Every intermediate radius stays below .0305 by integration up to first exit. Thus the next common radius may be taken to be $(r e^{3(1.162)/j})^{1+1/j}$. The shifted negative log grows by a factor at least $1+1/j$. Starting at $n$ gives $S_1(j;v)\le e^{-3.57-(j/n)\Psi_n}$ for every $j\ge n$ and all $2n\le v_i\le2j$. The induction stores $D(j;v)\le d(e^{-3.57-(j/n)\Psi_n})$ at each completed time step. Invert this stored defect inequality on the target cube. A bound on $S_1$ alone would be insufficient for this inversion. This proves strict growth and supplies the large-box trace estimate. No interpolated physical period was invoked.

## Small seed on a larger finite table

[The scheduler](src/lift.cpp) adapts layer construction's whole-box computation. Raise the horizon from 6 to 13. Start at time two with the $4^3$ slice, seed 0.0543. Visit sorted triples with entries in $[4,26]$, times 2 through 13, for up to twelve sweeps. Use the best available rule, rounding proposed radii upward. The value 1 marks missing data and is never a successful input. A shorter auxiliary time may be extended by a power to the requested auxiliary time. Each replacement uses a previously proved entry, so convergence of the minimization is unnecessary. The radii below bound the maximum over every triple in the respective $[4,2j]^3$ window.

| $j$ | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|
| Upper | .027923 | .029346 | .029663 | .029941 | .029789 | .029909 |
| $j$ | 8 | 9 | 10 | 11 | 12 | 13 |
| Upper | .029691 | .029506 | .029453 | .029336 | .029225 | .029102 |

For later times clip as above, use rule 2 three times at $q=1+1/j$, then rule 1. The checks continue through $M\le500$. For the analytic continuation use the looser derivative bound $B(a)=(1+a)(1+a^2-a\log a)/(1-a)$. Put $c_0=0$ here, $u_0=r_M$ and iterate $c_i=c_{i-1}+B(u_{i-1})$, $u_i=r_M\exp(c_i/M)$ three times. The program checks $u_i<1/4$. With $c=c_3$, $g_j=-\log r_j/j$, the inequality $g_{j+1}\ge g_j-c/j^2$ holds whenever $r_j\le r_M$. The positive budget $g_M-c/(M-1)$ closes both assertions inductively, since $g_j\ge g_M-c/(M-1)+c/(j-1)$ and $(j+1)/j^2<1/(j-1)$. The minimum with all finite rates is rounded down. [Six computations](logs/nodeC.lift) agree on 0.006013444058. We use 0.006. Thus
$$
 \tau_t(v)=\sum_{i>0}(\lambda_i(v)/\lambda_0(v))^t
 \le e^{-mt},\qquad 4\le v_i\le 2t,\quad t\ge2.
$$
For $k>1$ first apply the proof in units of $k$, replacing directional transfers by their $k$th powers. At $j=1024$ the bound $2\log(1+e^{-.006j})<d(e^{-3.57})$ gives a large seed at $1024k$. Restart the previous induction in unit increments for the common limit. This costs rate and removes the divisibility restriction.

## Infinite volume and mass

These arguments follow layer construction TRANSFER. In either window write $q=e^{-m}$ for the available rate. Every fixed admissible slice eventually fits, so the trace estimate bounds each excited ratio by $q$ by taking a root. For a bounded insertion spanning $a$ steps the absolute normalized kernel is dominated by $\|A\|_\infty (T/\lambda_0)^a$. Thus its operator norm is at most $\|A\|_\infty$. In a period $L$ the difference from the slice vacuum expectation costs at most $2\|A\|_\infty q^{L-a}$ when the remaining length fits the window. Shorten a longest side by one. Both readings have the same slice vacuum and satisfy the estimate once the shortest period is sufficiently large, since $L\le2(L-1-a)$. Summing geometric errors in the four directions down to any common smaller cube proves the Cauchy property and a common periodic limit as minimum side tends to infinity.

For two slabs at separation $t$, insert vacuum plus remainder on each intervening segment. The long remaining segment has vanishing trace remainder, and the shorter segment has operator remainder of norm at most $q^t$. This bounds limiting connected correlations by $\|A\|_\infty\|B\|_\infty q^t$. Site reflection positivity comes from conditioning on the fixed slices. Link reflection positivity follows by the positive crossing kernel at each cut. They pass to the limit, giving a positive symmetric time shift on the reflected space. Repeated Cauchy–Schwarz bounds its norm on a local vector by the norm of that vector to power $1-2^{-j}$ times a uniformly bounded norm to power $2^{-j}$. Hence it descends through null vectors and extends as a contraction. The centered local spectral moments are bounded by a constant times $q^t$ from the correlation estimate. Any spectral mass above $q$ contradicts these bounds on the dense centered domain. This proves a simple vacuum and support in $[0,q]$ off it, at fixed spacing.

## Why the trace estimate gives an area law

We give details because a mass gap by itself would miss this step. Follow layer construction AREA. Let $\xi_t=\log(1+\tau_t)$. With two lengths $t,w$ and other lengths fixed, the log leading eigenvalue on the slice with side $w$ is $we+\gamma(w)$, $\gamma\ge0$ and $\gamma(w)/w\to0$. Indeed trace submultiplicativity in the other reading gives subadditivity after division by the long time and passage to the limit. The bounded action gives linear bounds, so use Fekete's lemma. Period one can be included with the trace convention. The two readings give $\xi_t(w)=w\gamma(t)-t\gamma(w)+\xi_w(t)$. Iterate at $w=2t$ to get for $w\ge2t$
$$
 \xi_t(w)\le \xi_w(t)+\frac{w}{2t}\sum_{j\ge0}4^{-j}\xi_{2^jt}(2^{j+1}t).
$$
For $l=0,1,2$ possibly long sides of length $h$ and the others in the window, this bounds $\xi_t$ by $(1+2h/(3t))^l e^{-mt}$ by induction. Use $t$ at least the lower side cutoff. In the numerical calculation keep the first three summands, bounding the remainder by $4/3$ times the crude bound at $j=3$ including the weight.

On $(n,n,h,h)$, $h$ even, $h\ge2n$, put $\kappa=(g-1)/g$, $F=-\log(Z_*/Z)$, $z=\kappa(1-e^{-F})$. The vacuum is neutral, so $z\le1-e^{-\xi_n}$. In a transverse time reading the twist changes only the spatial weights on every slice. The twisted transfer is still positive. Interpolate $\log Z_*(h)$ between $h/2,4h$ with weights $6/7,1/7$. From $Z_*\le Z$ and cancellation of the leading logs,
$$
 F(4h)\le7F(h)+6\xi_{h/2}+\xi_{4h}.
$$
Grow both heights in turn, using one long side in the second update. Doubling a width squares each charged trace at most and the denominator is at least the squared vacuum contribution. Thus $z'\le z^2 e^{2\xi_n}/(g-1)$ by charge conjugation. Rotate and repeat. These are the height and width operations in the program.

With $n'=2n,h'=4h,p=e^{-mh/2}$, assume $mn>4$, $(1+8h/(3n))^2 e^{-mn}<.01$, $1000z\le A=e^{-sn^2}$ and $100000p\le A$. Then $\kappa F\le2z$, the two height costs give at most $98z+100p$, and the combined exponential factor on the width steps is below two. Hence
$$
 z'\le 2(98z+100p)^4\le A^4/1000 .
$$
Both $p,A$ take fourth powers, and the polynomial times exponential grows by a factor at most $4e^{-mn}<1$. This proves the infinite recursion. One can start it by taking $n$ large, $h=2n$ and $s>0$ small. The certified rates use seven explicit updates starting at $(1024,2400)$ and then this invariant. The code rounds $s$ down in trillionths.

For fixed $R,T$ read one width as time. Add a representation and its dual at the two endpoints of the spatial segment in the gauge projector, obtaining a positive charged transfer $T_Q$. Multiplication by the open transporter divided by $\sqrt{\dim V}$ is an isometry $J$ from the physical space into the charged space by unitarity and gauge covariance. Contracting indices gives the normalized loop as $\operatorname{Tr}(T_0^{n-T}J^*T_Q^T J)/Z$ and the closed charged partition ratio as the correlator of two **unnormalized** conjugate Polyakov traces. Positivity gives $W\ge0$, and Schatten Hölder bounds it by that ratio to power $T/n$. Reading the other width as time, the normalized Polyakov operator has norm at most one and shifts charge by the center character. Each sector term costs at most $p_j^{1-R/n}p_{j+k}^{R/n}\le z^{R/n}$ when $k\ne0$, $R\le n/2$, because at least one sector is charged. Therefore
$$
 0\le W(R,T)\le ((\dim V)^2g z^{R/n})^{T/n}.
$$
Along the iterated boxes the constant disappears and the common periodic limit obeys $W(R,T)\le e^{-sRT}$. Log convexity separately in each side follows by expanding the charged trace in eigenbases with nonnegative squared overlaps and applying Cauchy–Schwarz. With value one at zero it gives $W(R,T)\ge W(1,1)^{RT}$ and decreasing normalized negative log in both lengths. For positive Wilson coupling the plaquette is positive, also beyond the orientation test by convexity of the unnormalized log from zero and a positive-density family of independent faces. For example take all-even basepoints in one orientation on even cubes, integrate the remaining links by Jensen, and use $C>1$. Thus the fundamental joint limit is finite and positive.

All source dependencies and theorem hypotheses are recorded in [SCOPE](SCOPE.md).
