# Finite constants and interval checks

[engine.cpp](engine.cpp) was built and run twice on each of **x86a** and **x86b** at 256 and 512 working bits. Both machines reported Linux x86-64, GCC 13.3.0 and FLINT 3.0.1. The four JSON traces match byte for byte. Each precision has 67 balls, 53 strict comparisons and 10 rejected mutations. The records include the [primary receipt](x86a-receipt.json), [cross-check receipt](x86b-receipt.json) and raw traces for the [primary release](x86a-release.json), [primary checked](x86a-checked.json), [second release](x86b-release.json) and [second checked](x86b-checked.json).

The checks concern finite numerical inputs and comparisons. Analytic bounds on a spacetime or state require the hypotheses and proofs in the parent directory. The two hosts share a toolchain, so the independent check uses rational arithmetic. Decimal displays below are rounded unless explicitly bracketed.

## Sampler and optical weights

For the [timelike calculation](../SAMPLING.md), take $p=(1-u^2)_+^5/\sqrt{N_p}$, $N_p=\int_{-1}^1(1-u^2)^{10}du$. Integrating the derivative of $u(1-u^2)^n$ gives $m_n=\int_{-1}^1(1-u^2)^ndu=2n\,m_{n-1}/(2n+1)$ for $n>0$, $m_0=2$. With $N_p=m_{10}$ and $p''=10(1-u^2)^3(9u^2-1)/\sqrt{N_p}$ inside the interval this yields
\[
 \|p''\|_2^2=95,\quad \|p'\|_2^2=35/6,\quad
 \|p\|_1^2=4199/4158,\quad \int u^2p^2=1/23,\quad\int up^2=0.
\]
Write $h(m,x)=p(m+x/2)p(m-x/2)$. The proof there gives the finite part divided by $h(m,0)>0$ at most $\log 2-\tfrac12\sum_{j=1}^{10}1/j<0$. Put $a_{2i}=(-1)^i\binom5i$, $a_{2i+1}=0$. On $0\le x\le 2$, integrating the polynomial product in $u$ from $-1$ to $1-x$ gives
\[
 C(x)=\int h(m,x)dm=\sum_{i,j=0}^{10}\frac{a_i a_j}{N_p}
 \sum_{k=0}^j\binom jk x^k
 \frac{(1-x)^{i+j-k+1}-(-1)^{i+j-k+1}}{i+j-k+1}.
\]
Thus the logarithmic weight is
\[
 -\log 2-\sum_{j=1}^{21}2^j[x^j]C(x)/j
 =11913079/7759752-\log 2.
\]
[verify.py](verify.py) reconstructs this fraction and all moments by coefficient arithmetic. Setting each of $A_4,A,B,L,D$ to one gives $Q_b\simeq9.03854106054$. These inputs are illustrative.

For $b=8/3$, $f(0)=1,f(b)=0$, use $M=\int_0^b f^2$, $E=\int_0^b(f')^2$ and $k(f)=(3/2-2E)/(8\pi M)$. In the uniform cost test $NgQ_b>k(f)$ for each admissible tube. The infimum test retains the weak inequality. [The optical proof](../OPTICS.md) gives three weights.

* The linear weight has $M=b/3=8/9$, $E=1/b=3/8$, $3/2-2E=3/4$ and $k=27/(256\pi)$.
* The polynomial $f=(1-s/b)(1-cs/b)$ with $c=(13-\sqrt{94})/5$ gives $k\simeq0.040216858315$.
* For $f_*=\sinh(\mu(b-s))/\sinh(\mu b)$, $\mu\coth(\mu b)=3/4$, $k(f_*)=\mu^2/(4\pi)$ is maximal. Testing the sign of $(3-4x)e^{16x/3}-(3+4x)$ at two rational endpoints proves
\[
 0.71812801805795155550<\mu<0.71812801805795155551,
 \quad 0.04103872678484903347<k(f_*)<0.04103872678484903348 .
\]
The precision controls roundoff in the endpoint tests. The bracket width is a separate choice.

## Scale comparisons

Use the linear $k$ above. The leading term for an inertial timelike sampler of half-width $T$ and unit projection of the affine tangent is $95/(12\pi^2T^4)$. If this is the only cost, the linear test forces $T<(95/(12\pi^2 k))^{1/4}(Ng)^{1/4}$, with multiplier about $2.21089019$. This calculation concerns the cost functional in isolation.

If $C\lambda^{-p}L(\lambda)$ bounds the normalized linear-weight cost, the strict requirement is $Ng>k\lambda^p/[C L(\lambda)]$. At $C=1$, $\lambda=2^{-10}$, the comparisons with $Ng=2^{-40}$ are

| Threshold | Approximate value | Comparison with $2^{-40}$ |
|---|---:|---|
| $k\lambda^8$ | $2.77699\cdot10^{-26}$ | smaller |
| $k\lambda^4$ | $3.05333\cdot10^{-14}$ | smaller |
| $k\lambda^2/(1+\log(1/\lambda))$ | $4.03664\cdot10^{-9}$ | larger |
| $k\lambda^2$ | $3.20165\cdot10^{-8}$ | larger |

The eighth power uses the same prefactor for comparison. The original point estimate has its own undetermined constant. For $d_j=2^j\lambda$ and $T=\sqrt\lambda$, the sum of $(\lambda d_j)^{-1}$ over $j=0,\ldots,m$ is $(2-2^{-m})\lambda^{-2}$. The check uses $m=6$, $d_6=2T$, giving $2\,080\,768<2\lambda^{-2}$. Also $T^{-4}=\lambda^{-2}$ and $\lambda^{-1}(1+\log(1/\lambda))\le\lambda^{-2}$ by integrating $1/t\le1$ from $1$ to $1/\lambda$. Thus the three unit terms $T^{-4}$, the dyadic sum and this last logarithmic cost together give less than $4\lambda^{-2}$. Whether these expressions bound a commutator is an [analytic question](../SCALE.md).

At $\lambda\ge(Ng)^{1/4}$ the last row would require $Ng>(k/C)^2$ by dividing the inequality $Ng>(k/C)\sqrt{Ng}$ by $\sqrt{Ng}$. For the preceding row the elementary log bound gives $Ng>(k/C)\lambda^3$, hence $Ng>(k/C)^4$ in that range. The checks include these comparisons at the stated sample values.

## Initial data, contact and reversal floors

With $\ell=1/2048$, $I(a)=\int_a^1s/\sqrt{4-\ell^2+\ell^2s^6}\,ds$, the v5 expression integrator and an independent binomial expansion verify
\[
 0.25000000558793566<J_\ell=I(0)<0.25000000558793567,\qquad
 I(0.4473)<1/5<I(0.4472).
\]
Since $I$ is strictly decreasing, $I(a)=B$ occurs at $0<a<0.4473$ for $1/5\le B<J_\ell$. The lower bound $a>0.4472$ pertains only to $B=1/5$. The protected trapping test has derivative with sign $4-\ell^2-2\ell^2a^6\ge4-3\ell^2>0$. These scalar checks stop at the incoming layer.

For the specified unchanged initial data, the compactness upper bound $13(J_\ell+1/20)^2/3$ is about $0.390000014529$. The certified [launch estimates and reversal thresholds](../OPTICS.md) at unit initial normal energy include $|v_i|>0.78$ throughout the slice, $|v_i|\ge1$ inside the core and $|v_i|\ge7/5$ at its rim. The stress floor is $|v_i|/(4\pi)$ in units absorbing $G$, before adding the weighted classical term. A mutation tests the distinction between strict reversal and reaching zero final velocity.

## Two controls

In the [fixed background](../foundations/BACKGROUND.md) the early affine derivative is $-C$ with $C=2\sqrt3$ because $R=r$ and $k=C(\partial_\eta-\partial_r)$ there. At the cut $R=r/u$, $u=1/2$, $\partial_\eta u=-1$, $r=1$, so $v_f=C/2$ and the weighted Ricci integral with its minus sign is $3C>2C$. Yet the early coherent rise has integrated shift $C M^2\int_0^1(S_0')^2/T\ge CM^2/T$ by Cauchy–Schwarz. The improvement term is an endpoint derivative with zero boundary values there. The code checks $C/4>0$ at $M=1,T=4$ to demonstrate the mismatch with zero Ricci. The mismatch holds for every $M\ne0,T>2$, independent of the later bump.

In the [closed bounce](../foundations/BOUNCE.md) take $X(1)=384$, $X(2)=256+\sqrt{64264}$ and $v(y)=\sqrt{X(y)-384/y^2}$. The high branch has $NgX(1)=270\pi>180\pi$ and a lower bound $(X(2)-384)/(16\pi\sqrt{512})$ on the magnitude of the half-line deficit, exceeding the original threshold $d_{\min}=\sqrt3(1-4e^{1/4}/27)/(8\pi)$. For the equatorial ray let $\delta(y)=\int_1^y\sqrt{384}\,dz/(z^2v(z))$. The strict increase of $X$ bounds $\delta(y)<\arccos(1/y)$ for $y>1$ by comparison with the derivative of the right side. Use $R=a_b y\cos\delta$, $a_b H_f=1/\sqrt{384}$, $dt/d\lambda_{\rm aff}=1/y$, $\dot y=\mathrm{sgn}(t)H_f yv(y)$. Then
\[
 R'=\mathrm{sgn}(t)\left[\frac{v(y)}{\sqrt{384}}\cos\delta(y)-\frac{\sin\delta(y)}{y}\right].
\]
At $y=2$ on the two sides the velocities are $-w,w$, with
\[
 w>w_0=\tfrac12\left(\sqrt{(X(2)-96)/384}-\sqrt3/2\right)\simeq0.08583985552 .
\]
The negative of the weighted Ricci integral is $4w>2w$. The model demonstrates the sign change in a closed, high-curvature setting.

