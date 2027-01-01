# Proof of the numerical enclosures

All assertions here concern the specified effective model. The geometric inequalities and reduction are paper proofs. [Arb](src/cert.cpp) proves the numerical comparisons at their ends. [Lean](src/Extension.lean) checks selected algebraic implications. The derivation below avoids field-line ODE integration and a scan over orbital separations.

## 1. Running and monotonicity

Use [the notation of the model](MODEL.md). At fixed $Q$ the map $g\mapsto g_{\rm run}(P\sqrt{g/(2\pi Q)})$ has log derivative $\eta(g_{\rm out})$. On the regular perturbative branch the root obeys
$$
\frac{d\log g}{d\log Q}=-\frac{\eta}{1-\eta}.
$$
For the sharp fixed point replace $Q$ in the map by the right side $T(g)$ of the sharp edge formula. Its logarithmic slope is
$$
s=\frac{d\log T}{d\log g}=1-\frac{4\eta}{7(1-\eta)}-\frac{2g}{7(g+g_Z)}.
$$
On $0.12\le g\le0.25$, $0<s<1$, so the new map has log derivative $\eta(g_{\rm out})(1-s)<0.02$. The full interval maps strictly inside itself. Iterating **balls** from the entire domain retains every fixed point. The fixed-$Q$ evaluation uses $[0.1,0.3]$ at sampled charges. The age equation solves for $Q$ proportional to $[g^{3/2}(1-\eta)]^{1/2}$ after updating the coupling, another contraction on the stated invariant interval. The even BF update uses $\mu=m_H\sqrt{1-1/(Q+1)}$ and the positive root of $Q^2=z(Q+1)$ with $z=g_{\rm run}(\mu)P^2/(2\pi m_H^2)$. Its log derivative has the extra suppression $1/(Q+1)$. These computations avoid stopping on agreement of rounded iterates.

Normalize the orbit requirement by
$$
K(Q)=\frac{16C}{9Q}\sqrt{4\chi r_e}\left(\frac{m_H}{2\sqrt Q}\right)^{3/2}.
$$
Then $16C\Omega/(9Q)=K/u^{9/4}$. Up to a constant $K=Q^{7/4}g^{-7/4}\sqrt\chi/(1-\eta)$. Its log slope in $g$ at fixed $Q$ is $-7/4+g/[2(g+g_Z)]+\eta/(1-\eta)<0$ over this branch. Thus $K$ and $r_e$ increase with $Q$. This justifies testing the excluded tail at its left endpoint. In particular the entire excluded tail continues to smaller positive $g$, since $1-\eta>0$ there. Using the logarithm below electroweak thresholds is a model extrapolation. We use the running prescription only on the ordinary branch below the Landau pole. No other root is used.

## 2. Dipole geometry without a tracing error

Scale lengths by $d$. Put sources at $z=\pm1/2$, distances $a,b$ to them, $\xi=a+b\ge1$ and $v=a-b\in[0,1]$ in the upper half. Set $t=1-v^2$ and $s=\xi^2-v^2=4ab$. At fixed cylindrical radius the two monopole flux functions are proportional to polar cosines. Their half difference is
$$
h=\frac{\xi t}{s},\quad
\xi=\frac{t+\sqrt{t^2+4h^2v^2}}{2h},\quad
p=h\xi,\qquad t\le p\le1 .
$$
At the midplane $h=1/\sqrt{1+4\rho^2}$. The fraction inside radius $\rho$ is $1-h$, hence integration over all flux has measure $dh$ on $(0,1)$. The focal points and limiting lines have measure zero.

Subtracting the two Coulomb vectors and using their mutual angle gives
$$
b_*=\frac{d^2\mathcal B}{Q}
=\frac{4\sqrt{4\xi^2v^2+st}}{s^2},\qquad
\frac{b_*}{4h^3}=\frac{\sqrt{1+4pv^2/t^2}}{p^{3/2}t}.
$$
In particular $a^4+b^4-ab(a^2+b^2-1)-ab[1-(a-b)^2]=(a^2-b^2)^2$. The ratio decreases with $p$ and increases with $v$ at fixed $p$. At fixed $h$, $p$ decreases with $v$, as follows by differentiating $p^2-tp-h^2v^2=0$. Consequently the minimum is exactly $4h^3$. The two comparison functions are
$$
B_-(v)=\frac{1+v^2}{(1-v^2)^2}\le\frac{b_*}{4h^3}
\le\frac{\sqrt{1+3v^2}}{(1-v^2)^3}=B_+(v).
$$
Requiring $b_*>x^2$ everywhere gives $h>u=(x/2)^{2/3}$, proving $f=(1-u)_+$ exactly for this field.

In prolate coordinates $z=\xi v/2$, $\rho^2=(\xi^2-1)t/4$. Differentiation gives $\xi'=-2v\xi(\xi^2-1)/[t(\xi^2+v^2)]$. Doubling the upper half, the exterior length is $dL(h)$ with
$$
L=\int_0^1 J\,dv,\quad J=\frac{\sqrt p}{h}
\sqrt{1+\frac{4v^2\xi^2(\xi^2-1)}{t(\xi^2+v^2)^2}},\qquad
\sqrt t\le hJ\le\sqrt{\frac{1+3v^2}{t}}.
$$
In particular $1/h\le L\le\pi/h$. The lower bound adds the straight distances from the midplane crossing to each focus. The upper bound integrates $2/\sqrt t$. There is no assumption that $z$ is monotone.

## 3. Convex finite-length test

Write $D_H=1-m_W^2/m_H^2$ and $H(b)=\sqrt{\operatorname{clip}_{[0,1]}((1-b)/D_H)}$. For each of nine species use the optical action and weight
$$
S_i=m_i d\int_0^1 J H(b_*/x^2)\,dv,\qquad
w(S)=a(2-a),\quad a=\frac4\pi\arctan e^{-S}.
$$
Six quarks either use the reference masses or reflect whenever $S_i>0$. Define $W(h)=\sum_i w(S_i)$. Using the strip-subtracted spectrum, the energy and derivative test are
$$
E(y)=Cy^2+\frac{9Qy}{24}
-\frac{Qy}{8}\int_0^1\frac{3+W(h)}{1+dLy/\pi}\,dh,\qquad
R(y)=\int_0^1\left[\frac{3+W}{(1+dLy/\pi)^2}-3\right]dh-\frac{16Cy}{Q}=-8E'(y)/Q.
$$
$E(0)=0$ and $E''\ge2C>0$ for $y>0$. A negative minimum with $y_*\ge y_0>0$ exists iff $R(y_0)\ge0$. Use $y_0=\max(\Omega,\sqrt{9Q}/C)$ at $\kappa=1$. The optional order-one bound-state cut is automatic at the lower witness because $16Cy_*>16\sqrt{9Q}$. Dropping positive length losses and the fluctuation cut gives the necessary test
$$
K(Q)\le u^{9/4}\int_0^1 W(h)\,dh/9. \tag{1}
$$

## 4. A global upper bound without sampling the separation

For blocked lines set $z=h/u\le1$. Then $b_*/x^2=z^3 b_* /(4h^3)$. The dimensionless lower action
$$
F(z)=\frac{1}{z}\int_0^1\sqrt{t}\,H(z^3 B_+(v))\,dv,\quad
S_i\ge\frac{2m_i\sqrt{Qu}}{m_H}F(z)
$$
decreases with $z$. In `continuous`, lower sums take right endpoints of 256 equal $v$ cells, using zero for the last, and right endpoints of 768 equal $z$ cells. Applying decreasing $w$ to these lower bounds gives an **upper** mean blocked contribution $B(Q,u_0)$ for $u\ge u_0$, normalized by nine. Reflected quarks can only decrease it. For $u\le1$ the mean on the right of (1) is at most $1-u+uB$. For $u\ge1$ it is at most $uB$, and also at most $B$ by comparing $F(h/u)\ge F(h)$.

At $Q=5.38\,10^{12}$ for the replay, $K>0.13903$. The bounds $B(Q,0.4)<0.01468$, $B(Q,0.62)<0.01220$, $B(Q,1)<0.00998$ yield the following strict comparisons. The code uses the balls without rounding.

| $u$ | Upper bound on RHS of (1) | Replay rounded up |
|---|---|---:|
| $0$ to $0.4$ | $0.4^{9/4}$ | 0.127244 |
| $0.4$ to $0.62$ | $u^{9/4}(1-u+uB_{.4})$ at $0.62$, still increasing | 0.132721 |
| $0.62$ to $1$ | $(9/[13(1-B_{.62})])^{9/4}4/13$ | 0.138285 |
| $1$ to $2$ | $2^{13/4}B_1$ | 0.094888 |
| $2$ and above | $2^{9/4}4\exp[-0.4m_ed(2)]$ | $9.47\,10^{-9}$ |

For the last row $z\le1/2$ and $B_+(1/2)/8<m_W^2/m_H^2$. The first half in $v$ has $H=1$, and $J\ge\sqrt{3/4}$ there. Thus $S_i\ge0.4m_e d$ and $w\le4e^{-S_i}$. The exponential wins monotonically over $u^{9/4}$ since its exponent grows as $u^{3/2}$ and already exceeds 3. This covers all positive separations. The updated central run passes at the same $Q$, and the rectangular run passes at $5.40\,10^{12}$.

## 5. Lower witness including finite lengths

Take $u=0.696$, $Q=5.31\,10^{12}$. Retain all $h>u$ and just the electron on $3/4\le z\le1$. Bound its action **above** by replacing $\sqrt t$ by $\sqrt{(1+3v^2)/t}$ and $B_+$ by $B_-$ in $F$. For each $v$ cell take the right endpoint for the increasing length factor and the left for the decreasing ramp. From $160/256$ onward the ramp is zero even at $z=3/4$. Use left $z$ endpoints. These choices give a lower sum for the extra electron fraction $I_e$ including the divisor nine.

At $y=\Omega$, the normalized finite-length loss is bounded by
$$
\Delta\le\frac{12\epsilon+24dy\log(1/\epsilon)}9,\qquad \epsilon=10^{-5},
$$
using $1-(1+a)^{-2}\le2a$, the bound on $L$, and the trivial maximum on $h<\epsilon$. The code verifies the fluctuation test and
$u^{9/4}(1-u+u I_e-\Delta)-K>0.000199$ for the reference inputs. It is also positive for the new central run, and for $Q=5.28\,10^{12}$ throughout the input box. These lower and upper proofs do not need a unique optimal separation. The central comparisons are for continuous $Q$. For the kinematic witness the lower charges are also multiples of six. The upper comparisons have strict slack and persist in a neighborhood of each exclusion point.

## 6. An independent speed inequality

Define $s_{\rm app}=d/(\pi\ell)$, a ratio of exterior distance to ideal throat optical time. At equilibrium $0<W\le9$ in the integrated sense, so $R(y_*)=0$ forces
$$
I(s_{\rm app})=\int_0^1(1+s_{\rm app}L(h))^{-2}dh>1/4 .
$$
The chord bound alone gives $I(s)\le1+s/(1+s)-2s\log(1+1/s)$. Its quarter crossing lies between 0.465351770887 and 0.465351770888.

For a tighter result set $v=\sin\theta$, $X=1/\xi$. Then
$$
hJ\,dv=\sqrt{p\left(1-v^2+\frac{4v^2(1-X^2)}{(1+v^2X^2)^2}\right)}\,d\theta.
$$
$p$ increases with $h$ and decreases with $v$ while $X$ increases with both. On each of $384^2$ cells enclose each positive factor in the displayed expression using its appropriate corner, with $p=0$ and $0\le X\le1$ allowed at the singular corner. This bounds $hL$. For $[a,b]$ in $h$, use $a/(a+s\,\overline{hL})$ and $b/(b+s\,\underline{hL})$, square and integrate. The six runs give
$$
I(0.423)>0.25000974,\qquad I(0.430)<0.24956311 .
$$
$I$ is strictly decreasing. Thus **every equilibrium of this finite-path model has $s_{\rm app}<0.430$**. Only the root of the relaxed fully transparent integral is bracketed below by 0.423. The Standard Model family need never reach it. This agrees with the approximate large-separation $\pi\ell/d\simeq2.35$ in [MMP §5.5](https://arxiv.org/pdf/1807.04726#page=20). No local light cone has been changed.
