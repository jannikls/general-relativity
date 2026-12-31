# Fixed-spacing implication and proof dependencies

## Statement

Take normalized Haar measure, one positively oriented link per coordinate at each site, and weight $\exp(\beta\,\mathrm{ReTr}(U_p)/N)$ once per unoriented plaquette. Parallel links on a period-two cycle are distinct. Divide by the one-face integral $c_0$ per plaquette and write $Z$ for this normalized partition. All lengths are in lattice units. The seed is
$$
D_2=2\log Z(2,4,4,4)-\log Z(4,4,4,4)\le 0.0543.
$$
Normalization cancels. The [SU(2)](RECOUPLING_RECORD_SU2.md) and [SU(3)](RECOUPLING_RECORD_SU3.md) arguments bound this quantity on additional closed cells. For the prefix intervals we invoke [transfer analysis §5](../B/PROOF.md) including its dependencies. The [upstream fixed-spacing theorem](../B/TRANSFER_PURITY_GEN2.md) applies to each coupling separately. This file spells out how it is used. It is a computer-assisted argument with the hypotheses in [SCOPE](SCOPE.md).

## Spectral propagation

Site gauge averaging is an orthogonal projector commuting with the product of character convolutions. On the physical slice their positive eigenvalues are products of $u_\rho=c_\rho/(d_\rho c_0)$, summable with multiplicities by the Wilson series at identity. With spatial multiplier $W$, the transfer $\sqrt W K\sqrt W$ has the nonzero spectrum of $M=\sqrt K W\sqrt K$. Temporal link integration identifies the projector, so $Z(t,v)=\operatorname{Tr}T_v^t$. Strict positivity of the original kernel gives a simple vacuum, invariant under center cuts. The action and measure allow any coordinate to be time.

Set $x_i=(\lambda_i/\lambda_0)^t$ for the excited states and $S_p=\sum_{i>0}x_i^p$. Store a bound on $D(t;v)=\log((1+S_1)^2/(1+S_2))$ in the form $d(r)=2\log(1+r)-\log(1+r^2)$ with $r\le1/4$. First $S_2\le S_1$ gives $S_1<1$, then $S_2\le S_1^2$ gives $S_1\le r$. For a factor $q\ge1$ the three operations are

* increasing time to $qt$ with radius $r^q$,
* increasing a side from $2t$ to $2qt$ with defect at most $2q\log(1+r)-\log(1+r^{2q})$,
* increasing a side from $a$ to $qa$ with defect at most $q[d(r)+\log(1+s)]$ given the auxiliary radius $s$ for time $a$ on the rotated slice containing $2t$.

For the first two, $(1+S_2)/(1+S_{2q})\le C=(1+r^2)/(1+r^{2q})$. Indeed $x-Cx^{2q-1}$ increases up to $r$ by $-\log r\ge1+r^2$. Multiply its terminal bound by $x_i$ and sum. For time growth, distinct pair products including vacuum contract by at least the factor $r^{q-1}$ in the upper bound on $\exp(D)-1$. For side growth use trace power monotonicity on the short box read in that direction. In the subtracted box the old sides agree, so the common moment comparison controls the loss. For the auxiliary rule retain just the rotated vacuum in the enlarged denominator. The full substitutions are in the linked transfer analysis theorem.

[The scheduler](src/lift.cpp) starts at $(2;4,4,4)$, uses only already justified entries and covers all sorted triples in $[4,2j]^3$ through $j=13$. It rounds radii up and discards exits from the guard. The maximum at 13 is bounded by 0.029101350628. Clip sides to $2j$, release by factors at most $1+1/j$ and advance time. After finite iteration use
$$
B(a)=\frac{(1+a)(1+a^2-a\log a)}{1-a}.
$$
This bounds the derivative of the logarithm of the second radius update at fixed input $a$ up to first exit, by differentiating $d$ and using that $1/(r d'(r))$ decreases on the guard. At terminal $M$ start $c_0'=0,u_0=r_M$ and take $c_i'=c_{i-1}'+B(u_{i-1}),\,u_i=r_M\exp(c_i'/M)$ three times. With $g_j=-\log r_j/j$, $g_{j+1}\ge g_j-c_3'/j^2$ while $r_j\le r_M$. The checked positive $g_M-c_3'/(M-1)$ closes the induction by telescoping, retaining $c_3'/(j-1)$ in the bound at $j$. The [rounded floor](logs/nodeA.lift) including all finite steps is 0.006013444058. Use $m=0.006$ below. Thus $\tau_t=S_1\le e^{-mt}$ for $4\le v_i\le2t,\ t\ge2$.

## Periodic state and gap

For a fixed slice let $t$ increase. Every excited eigenvalue ratio is at most $e^{-m}$. A bounded insertion spanning $a$ steps has normalized kernel dominated by $\|A\|_\infty(T/\lambda_0)^a$, so its norm is at most $\|A\|_\infty$. The difference of its finite trace expectation and the vacuum expectation costs at most $2\|A\|_\infty e^{-m(L-a)}$ when the remaining length fits the window. Shortening a longest period by one compares both to the same vacuum for large minimum period. The geometric errors sum over four directions down to any common smaller cube. This gives one periodic limit along arbitrary diverging minimum period.

Insert the vacuum and its complement in the two free segments between slabs. The long segment loses its remainder in trace norm, the short one costs $e^{-mt}$ in operator norm for separation $t$. This yields connected decay with the product of sup norms. Site and link reflection positivity pass to the limit by conditioning and positivity of the crossing kernel. On the reflected space the time shift extends to a positive contraction by iterated Cauchy–Schwarz on local vectors. Spectral moments on the dense centered domain decay at rate $m$, excluding any support above $e^{-m}$ there. This is the physical transfer gap in the periodic state.

## From the trace to rectangles

Here the full trace estimate matters. Write $\xi=\log(1+\tau)$. Exchange a time $t$ and a long side $w$. The log vacuum eigenvalue as a function of $w$ has form $we+\gamma(w)$ with $\gamma\ge0$, $\gamma(w)/w\to0$, by trace submultiplicativity and Fekete. Equating the two readings and telescoping along dyadic lengths gives
$$
\xi_t(w)\le \xi_w(t)+\frac{w}{2t}\sum_{j\ge0}4^{-j}\xi_{2^jt}(2^{j+1}t).
$$
For $l\le2$ long sides of length $h$ this gives $(1+2h/(3t))^l e^{-mt}$. The code keeps three terms and majorizes the remaining geometric tail.

On $(n,n,h,h)$ set $F=-\log(Z_*/Z)$ for a unit twist in the width plane, and $z=(N-1)(1-e^{-F})/N$, the nonneutral trace fraction by conjugation. Neutrality of the vacuum gives $z\le1-e^{-\xi_n}$. In each height direction the twisted transfer remains positive. Convexity of its log trace between $h/2$ and $4h$, with weights $6/7,1/7$, gives $F(4h)\le7F(h)+6\xi_{h/2}+\xi_{4h}$. Apply twice. Doubling a width squares the charged traces at most, giving $z'\le z^2 e^{2\xi_n}/(N-1)$. Rotate and repeat. Starting at $(1024,2400)$ the program performs seven double-width and quadruple-height updates. It checks $mn>4$, $(1+8h/(3n))^2e^{-mn}<0.01$, $1000z\le A=e^{-sn^2}$ and $100000p\le A$ with $p=e^{-mh/2}$. These persist since $z'\le2(98z+100p)^4\le A^4/1000$, $p,A$ take fourth powers and the first exponential test contracts.

The charged trace proof inserts the open line as a transporter between vacuum and static-charge Hilbert spaces, applies Schatten Hölder in one width and uses the center cut across the other. It bounds the normalized fundamental rectangle by $(N^3 z^{R/n})^{T/n}$ for fixed $R,T$ on sufficiently large boxes. The common limit therefore satisfies $0\le W(R,T)\le e^{-sRT}$. Separate log convexity from squared overlap expansions gives the joint area exponent by monotonicity of $-\log W/(RT)$ and a positive plaquette lower bound at positive coupling. At zero coupling product Haar gives vanishing rectangles and a rank-one transfer. The inequalities include zero in the extended-rate convention.

## Dependencies of the interval claim

The extension requires upper bounds on the **whole** prefix, including the initial cover low-coupling interval, the layer construction SU(2) layer and trial estimates, the vertex construction SU(3) vertex estimates and the transfer analysis extensions. A receipt proves consistency with a stored input. Its mathematical use still requires completeness of the representation enumeration, the signed contraction error bounds, the omitted-label estimates and the indicated directed rounding. The integer cover in Lean starts only at the two transfer analysis endpoints. Rejection at the next cell concerns the sufficient test alone.
