# Independent test of the compact cosmology

[The original construction](inputs/COMPACT.md) survives the multiplicative test as a counterexample to **inferring** an early ceiling from additivity and the species curvature bound. It violates the early ceiling, so the no-turn theorem does not apply. This check uses the twisted scalar pairs and the specific finite subtraction of that model. It has a compact direction and no Kerr exterior.

[compact.py](compact.py) uses integers and fractions for the inequalities below. The calibration input is the deliberate widening $1.95634794739045<10^{80}\beta<1.95634794739130$ of the $.90$ enclosure checked by [spin.py](spin.py). The stress estimate is rederived below with a smaller absolute error, independently of the stationary calculation.

## Optical control and attainable product

Use $M=10^{38}$, $N=10^{36}$ real components, $h=.001$, $L=2(1-\sqrt{.19})M/999$, $k=H^2 L^2=.004$, $x=\sqrt k$. Take
\[
 ds^2=-dT^2+H^{-2}\cosh^2(HT)d\Omega_2^2+dz^2,\qquad z\sim z+d .
\]
Writing $a=H^{-1}\cosh(HT)$, the mixed connections are $\Gamma^T_{ij}=a\dot a\,s_{ij}$ and $\Gamma^i_{Tj}=(\dot a/a)\delta^i_j$ with unit sphere metric $s$. Thus the time-angular and spatial sectional curvatures on the three-dimensional block are $\ddot a/a=(1+\dot a^2)/a^2=H^2$, and the circle is flat. Along $\ell=\partial_T+\partial_z$, the orthonormal frame of $\partial_T,\partial_z$ and the two normalized angular vectors is parallel and $\ell$ is affine. The largest absolute frame curvature is exactly $H^2$. The null Ricci contraction is $-2H^2$.

Choose $H\tanh(HT_0)=-h/L$ and $t=(T-T_0)/L$. The sheet $z=T-T_0\bmod d$ has distance
\[
 D(t)=a(T)/a(T_0)=\cosh(xt)-(h/x)\sinh(xt),\qquad f=k .
\]
Both future null normals to the round sections have expansion $2H\tanh(HT)$. The exact first minimum occurs at $T=0$, with
\[
 t_*=\operatorname{atanh}(h/x)/x,\qquad D_*=\sqrt{1-h^2/k}.
\]
It is a positive-area turn. The derivative is negative at $.25$ and positive at $.2501$. By $.25$ the signed excess over a comparator bounded by $B/(1-t)^2$ is at least $.001-B/3$, violating the early and original budgets with $B=N\beta$ and $B=100\beta$ respectively.

For this **specified** frame, $\epsilon_{\min}=Nk/L^2$. The least early inverse-square multiplier is $A_{\min}=k/(N\beta)$ because $(1-t)^2 k$ is maximal at zero. At both minima the cap is $4k$ and the multiplicative crossover time is $1/2$. Any smaller multiplier would already fail at time zero. Hence the least possible product is $k^2/(L^2\beta)$, independent of count at fixed $k$.

| Quantity | Outward enclosure |
|---|---|
| $t_*$ | $[.250020836458891477576762,.250020836458891477576763]$ |
| $D_*$ | $[.999874992186523284885401,.999874992186523284885402]$ |
| $10^{37}\epsilon_{\min}$ | $[3.13619614526826268,3.13619614526826269]$ |
| $10^{-41} A_{\min}$ | $[2.044626062216,2.044626062218]$ |
| $A_{\min}\,10^{-36}$ | $[204462.6062216,204462.6062218]$ |
| $A_{\min}\epsilon_{\min}$ | $[64123.4837483,64123.4837485]$ |

The time series used here is $(h/k)\sum_{j\ge0}(h^2/k)^j/(2j+1)$. After degree twelve bound the positive tail by a geometric series starting at the first missing term. Integer powers test every radical endpoint.

**Sharpness within this family.** Keeping the optical matching, a turn strictly before 1 is equivalent to $\sqrt k\tanh\sqrt k>h$. For $k\le h$ this is impossible, and for $k>.004$ the product exceeds that of the exhibited solution. On $[h,.004]$ the stress calculation below supplies solutions at every $k$, allowing $d$ and $\Lambda$ to change. The critical value is the unique zero of
\[
 \sum_{j=0}^\infty \frac{(2j-h)k^j}{(2j)!}
 =\sqrt k\sinh\sqrt k-h\cosh\sqrt k .
\]
All nonconstant terms are positive and strictly increasing. The tail after $j=8$ is bounded by twice term nine by the consecutive ratio. Rational sign bisection gives
\[
 .00100033342223915456721<k_c<.00100033342223915456722,
 \qquad 4010.39070425<\frac{k_c^2}{L^2\beta}<4010.39070426 .
\]
The product at $k_c$ is an **infimum** for turns before 1. This constant-source family is far from saturating the $250.98407$ optical test. Holding $\Lambda$ fixed would remove this optimization at a given count.

## State and renormalization

Each real pair rotates by $\vartheta=\pi/3$ around the circle. In the complex diagonal basis the two channels have wave numbers $\pm(2\pi j+\vartheta)/d$. Every even spectral sum per component is identical. The fields within a pair may be correlated. The pairs are independent.

Here is a check that a positive Gaussian state underlies the pressure calculation. Continue the three-dimensional block to a sphere with latitude scale factor $a_E=H^{-1}\cos H\tau$. For a circle mass $m=|2\pi j+\vartheta|/d$ and unit sphere angular degree $l$, let $y$ be the solution regular at the north pole of $(a_E^2 y')'=(l(l+1)+m^2a_E^2)y$, normalized by $y(0)=1$. Integration against $y$ on the cap gives
\[
 a_E(0)^2\gamma=\int_{\rm cap} [a_E^2(y')^2+(l(l+1)+m^2a_E^2)y^2]d\tau>0,\quad\gamma=-y'(0).
\]
The same calculation rules out a nonzero regular solution with zero equatorial value. The continued mode has initial data $(1,-i\gamma)/\sqrt{2a_E(0)^2\gamma}$. The Wronskian times $a^2$ equals $i$ and stays constant by the Lorentzian equation. Thus the sum of mode outer products is positive and has the canonical commutator by spatial completeness. The cap integral minimizes the energy at fixed boundary value by integration by parts. A linear ramp of width $(H+m+Hl)^{-1}$ bounds $\gamma$ above by a constant times its reciprocal width. A lower bound follows on a fixed equatorial interval from the positive mass gap while $|y|\ge1/2$ or from Cauchy-Schwarz up to the first half-value crossing. The Lorentzian mode energy $|\dot w|^2+(m^2+l(l+1)/a^2)|w|^2$ has absolute derivative at most $4H$ times itself. This gives polynomial growth on compact times, sufficient on smooth tests. The Euclidean inverse has the matching one-sided data by the unit jump of $-a_E^2 y'$ for the Green function of the two regular cap modes.

For proper time $u>0$ the diagonal heat kernel per component is the product
\[
 K_H=\frac{H^3}{2\pi^2}\sum_{n\ge1} n^2 e^{-(n^2-1)H^2u},
 \qquad K_c=\frac1d\sum_{j\in\mathbb Z} e^{-(2\pi j+\vartheta)^2u/d^2}.
\]
The former spectrum follows by restricting degree $n-1$ harmonic polynomials in four variables to the sphere. The polar Laplacian gives the eigenvalue, and subtracting degree $n-3$ traces gives multiplicity $\binom{n+2}3-\binom n3=n^2$. The radial heat equation multiplied by $\sin H\rho$ reduces to the one-dimensional heat equation with constant potential $H^2$. Summing the Gaussian images at shifts $2\pi j/H$ with prefactors $(H\rho+2\pi j)/\sin H\rho$ gives the smooth kernel at both poles by pairing opposite images, with unit local mass. The circle analog follows by Fourier integration of a Gaussian with the twist. Consequently near coincidence the only singular Green kernel term is
\[
 \frac{H\rho}{\sin H\rho}\int_0^1\frac{e^{H^2u}}{(4\pi u)^2}
       e^{-(\rho^2+Z^2)/(4u)}\,du ,
\]
where $Z$ is circle separation. The other images have exponential suppression at zero and the full spectral sum decays exponentially at infinity. Integrating the Taylor terms in $e^{H^2u}$ gives a unit flat pole and the logarithmic terms. Termwise transport follows from the radial heat equation. More explicitly the continued pole coefficient $P=H\rho/\sin H\rho$ satisfies $\Box P=H^2 P$ by the radial equation. The transports in [REACTING §3](REACTING.md) consequently give $h_j=P H^{2j}/j!$, matching the small-$u$ exponential. The log derivatives follow from $\partial_b\int_0^1u^{-1}e^{-b/u}du=-e^{-b}/b$.

The prescription for the continuation is time difference $s-i0$. Locally $\rho^2+Z^2$ factors as a nonzero smooth analytic factor times $R^2-(s-i0)^2$ since the embedding dot product is $[(1+\alpha)\cosh(Hs)-(1-\alpha)\cosh(H(T+T'))]/2$ with unit sphere dot product $\alpha$. Implicit solution at the zero in $s^2$ gives $R^2$ with positive definite spatial quadratic part. Its Taylor integral remainder and the smooth square root of the resulting matrix give coordinates of radius $R$. The boundary value of the pole equals the integral of $e^{-i\omega(s-i0)}\sin(\omega R)/R$ over $\omega>0$. Smooth spatial testing gives rapid decay by odd extension of radius times the spherical average. This verifies the initial data limit with derivatives. The log follows by differentiation and local integrability. Uniqueness for the two wave equations identifies the continuation with the positive kernel above. Invariance of the Euclidean inverse continues to the de Sitter Killing equations by taking the one-sided equatorial data of each Killing identity and propagating in the two variables. This proves the local Hadamard check and the block symmetry of the stress.

Write $\langle T_{\mu\nu}\rangle_1=p g_{\mu\nu}$ on the three-dimensional block and $\langle T_{zz}\rangle_1=q$. Use $c=(4\pi)^{-2}$ and Euclidean volume $V=2\pi^2d/H^3$. The finite prescription here subtracts the divergent heat terms by adding
\[
 \frac{cV}2\big(1/(2\delta^2)+H^2/\delta-H^4\log(\delta)/2\big)
\]
to $-\tfrac12\int_\delta^\infty VK_H K_c\,du/u$. Varying a positive eigenvalue $\xi$ in the latter gives $e^{-\delta\xi}/(2\xi)$. Varying its normalized Rayleigh quotient gives the usual derivative stress plus the metric contact term $g_{ab}\xi|\psi|^2/2$ per mode before weighting. This retains the local contact term and fixes the finite convention. The continued spatial pressures are minus the log derivatives of the resulting action with respect to $d$ and $1/H$, divided by $V$ and $3V$ respectively. Both metric blocks are parallel, so this stress is conserved. Scaling all lengths shows the bare trace equals $K_H(\delta)K_c(\delta)$, and the counterterm cancels the $\delta^{-2}$ and $H^2/\delta$ terms. Thus $3p+q=cH^4/2$. The Einstein blocks are $-H^2g_{\mu\nu}$ and $-3H^2$. The required difference and cosmological constant are
\[
 q-p=-H^2/(4\pi N), \qquad
 \Lambda=3H^2/2+NH^4/(16\pi).
\]
The cosmological term drops out of the null projection. The vacuum anisotropy has to supply it.

## Finite-curvature pressure and existence

For the uniform trial range $h\le k\le .004$ and $1\le d/(N/H^2)^{1/4}\le2$, set $z=H^2d^2$, $a_0=d^{-2}$ and $y=u/d^2$. Then $10^{-37}<H<10^{-36}$, $0<z<4\cdot10^{-18}$, $1<d^2<10^{56}$ and $\log(1/a_0)<130$. Define
\[
 P(y)=e^{zy}B(zy),\quad
 B(v)=1+2\sum_{n\ge1}(1-2M_n)e^{-M_n},\quad M_n=\pi^2n^2/v,
\]
\[
 C(y)=\sum_{j\in\mathbb Z}\cos(j\vartheta)e^{-j^2/(4y)}
      =\sqrt{4\pi y}\sum_{j\in\mathbb Z}e^{-(2\pi j+\vartheta)^2y}.
\]
These are $K_H(4\pi u)^{3/2}$ and $K_c(4\pi u)^{1/2}$, by taking the sphere image limit at zero separation and the circle transform. Taking the pressure difference leaves the bare integral of $K_c\partial_u K_H/3-K_H\partial_u K_c$ and the local term $-cH^2(1/\delta-H^2\log\delta)/3$. Canceling the explicit power derivatives gives exactly
\[
 d^4(q-p)=c\int_0^\infty y^{-2}\left[
  P'C/3-PC'-z(1+zy\,{\bf1}_{y<a_0})/3\right]dy.
\]
At $z=0$ this is $-\kappa=-4\sum_{j\ge1}\cos(j\pi/3)/(\pi^2j^4)$ by the substitution $s=j^2/(4y)$ and absolute summability of the integrated image derivatives. The periodic polynomial $u^2(1-u)^2-1/30$ has zero mean and nonzero Fourier coefficients $-24/(2\pi n)^4$ by four integrations by parts. Its absolutely convergent series at $u=1/6$ gives $\kappa=91\pi^2/4860$.

Here is an independent error bound. In the following integrals subtract the $z=0$ expression, keeping the factor $c$ outside.

* For $0<v\le1$, $|B-1|+|vB'|\le4v^4$. Each pair costs at most $2(1+5M_n+2M_n^2)e^{-M_n}\le6M_n^2\,6!/M_n^6$ since $M_n>9$, and $\sum n^{-8}<2$. With $v=zy$ this yields $|P-1|\le14v$, $|P'-z-z^2 y|\le20zv^2$, $|P'|\le22z$ by the series for $e^v$. On $0<y\le1$, using $e^{-s}\le j!/s^j$ with $j=2,3$ on the circle images gives $|C-1|\le128y^2$, $|C'|\le384y$. Expanding $P'C=P'+P'(C-1)$, the integral error here is bounded by
\[
 z(20/3+22\cdot128/3+14\cdot384)+z^2\log(1/a_0)<6400z .
\]
* For $v\ge1$, use $P=(4/\sqrt\pi)v^{3/2}\sum n^2e^{-(n^2-1)v}$. The weights are at most $2^{-(n-1)}$. The second and fourth moments of these upper weights are 12 and 300 by applying $x\partial_x$ repeatedly to $x/(1-x)$ at $1/2$ and multiplying by 2. Hence for **all** $y\ge1$ including $v\le1$, $|P-1|\le40 z y^{3/2}$ and $|P'|\le1000z y^{3/2}$. The bound for $P-1$ uses $z^{3/2}\le z$ in the large-$v$ range. For the circle, $|2\pi j+\vartheta|\ge1+|j|$ and $s e^{-s/2}\le1$ give $|C|+|C'|\le40\sqrt y\,e^{-y/2}$. Indeed $\sum_j e^{-(1+|j|)^2 y/2}<3e^{-y/2}$ by the geometric series with ratio $e^{-3/2}$. After the factor $y^{-2}$ the error integral here is at most
\[
 z\left[2\cdot40(1000/3+40)+1/3\right]<30000z .
\]

Thus $|d^4(q-p)+\kappa|<250z<10^{-15}$. The bounds permit dominated convergence in $d$ even with a moving subtraction point, since it stays away from zero on the compact trial range. At its two endpoints the required $-d^4(q-p)$ is $1/(4\pi)$ and $4/\pi$ respectively. These straddle the computed range, proving existence by continuity for every trial $k$. At any such solution
\[
 1.234464721295795<\frac{d}{(N/H^2)^{1/4}}<1.234464721295799 .
\]
The script uses the tangent addition identity $\pi/4=4\arctan(1/5)-\arctan(1/239)$ with alternating series bounds. This result gives no claim of uniqueness or stabilization of the circle.

## Noise and scope

As a check of the particular original Gaussian measurement, the sphere radial inverse for one circle mode is
\[
 \frac H{4\pi}\frac{\sinh(\nu(\pi-H\rho))}{\sin(H\rho)\sinh(\pi\nu)},
 \quad \nu=\sqrt{m^2/H^2-1}.
\]
This follows by multiplying the radial equation by $\sin H\rho$ and fixing antipodal regularity and unit singular flux. Along fixed angles set $\rho=i(\tau-i0)$ for proper-time separation $\tau$, multiply by the corresponding circle exponential divided by $d$ and sum. Continuation from small separations holds on each open timelike half-line by the invariant mode equation. On $\tau=u-id$ shift both $\tau$ and circle separation by a common $s$ with $|s|\le d/4$. The sine magnitude exceeds $Hd/2$, and for $K_j=|2\pi j+\vartheta|$ one has $\nu Hd>.99K_j$. The hyperbolic ratio is bounded by $3e^{-.75\nu Hd}$ from its two exponentials. With the circle cost $e^{K_j/4}$ the covariance on this disk is bounded by
\[
 \frac3{2\pi d^2}\sum_{j\in\mathbb Z} e^{-.49(1+|j|)}<3/d^2 .
\]
The second derivative in $s$ is therefore bounded by $100/d^4$ by Cauchy's formula, also after the unitary change of basis. Wick contraction gives twice the sum of the squares over at most $2N$ ordered nonzero pairs. For Gaussian time smearing of standard deviation $d$ the difference weight is $e^{-\tau^2/(4d^2)}/(2\sqrt\pi d)$. Its absolute integral on the displaced line is $e^{1/4}$. The displacement is allowed first on strips bounded away from zero by exponential convergence. At the real boundary the factor $1/[i(\tau-i0)]$ is the Fourier integral of unit weight on positive frequencies. Additional powers and derivatives give polynomial growth by convolution. In the mode numerator the opposite frequency is suppressed by $e^{-2\pi\nu}$. Thus Gaussian testing of the products controls both the positive frequency sums and the possible cancellations, giving the same boundary limit. This yields
\[
 {\rm Var}\le4Ne^{1/4}10^4/d^8,\qquad
 |{\rm mean}|=N|q-p|>.14N/d^4 .
\]
The relative standard deviation is below $2\cdot10^{-15}$ for **this timelike sampling**. The test says nothing about unsmeared fluctuations along the null line. The sheet winds around the circle and admits timelike shortcuts. The state, topology, renormalized parameters, global causal structure and treatment of stability remain essential when comparing this model with a rotating collapse.
