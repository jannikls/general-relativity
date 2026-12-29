# Audit of the compactified current bounds

This calculation is a cross-check of the real-frequency inequalities at physical coupling. The integer argument in the article establishes the signs independently. All statements below about positivity refer to physical points of a cell. In particular a denominator may vanish on an excluded face of the compactification. The code only divides by a positive lower bound or by a strictly positive upper endpoint used in a one-sided estimate.

## Coordinates

Let $s=1/c$, $e_c=1-x$, $t=(o-1)/\delta$ and $H=\max(e_c,s,t)$. In each of the three charts $(e_c,s,t)=H(E,S,T)$ one of $E,S,T$ is identically one. These local variables have no connection with the spin or Heun variable. Write

$$
d_s=1+(1+x)s,\quad n_s=1+d_s,\quad
d_1=d_s+s,\quad d_x=d_s+xs,\quad D=1-xs,\quad b=1+xs .
$$

$$
j=d_1 D=s^2NZ,\quad O=sE n_s+d_x(1-s)T,\quad HO=s^2No,\quad
w=s^2W,\quad \ell=d_s+(2h-x)s^2.
$$

The symbol $h$ denotes $a^2$ in event-horizon units. The Python routine calls this quantity a. It obtains $w$ from the positive root of the rescaled quadratic in the paper. Define

$$
k=(1-t)\frac{E(1-s)+2(1+h)S}{1+x}+\frac{T\ell}{b},
\quad v=\frac{ts}{n_sb}+\frac{1-t}{d_1(1+x)},
\quad u=\frac{TD}{b}+\frac{(1-t)E}{1+x}.
$$

The identities $ZA=(1-t)Q$ and $-B=tQ$ determine the frequency ratio. The resulting formulas, checked in scaling.py, are

$$
r_*=\frac{2hXS}{k}\left(\frac{1-t}{1+x}+\frac{ts}{b}\right),\quad
\frac Qm=\frac{2awX}{Hke_c n_s},
\quad \frac{\xi_x}{m}=\frac{awXu}{k e_c D},\quad
\frac{\xi_{-d}}m=\frac{awXv}{Hk}.
$$

Put $J=h(wX)^2/k^2$, $C=Sn_s Jvu$, $\lambda=1/m$ and $L_*=L/m^2$. The expressions checked on each leaf are

$$
F=\frac{s^2N}{m^2}\left[V(o)-\frac{\mathcal U}{2o}-2Z\right]
=wL_*+\frac{2d_1C}{HO}-[d_x(1-s)+3HO]\lambda^2,
$$

$$
G=\frac{s^2N}{m^2}V(Z)
=wL_*+\frac{4C}{D}-(2j-se_c n_s)\lambda^2.
$$

## Angular lower bounds

For $m=1$ the input for $L_*$ is $5-21\alpha/10-10r_*/3$. For $m\ge2$ strengthen the linear Jacobi exponent in the paper to $\lambda_0 u_a+\lambda_1u_a^2/2$, using $u_a$ for the angular variable. With $\zeta=mr_*$ set $\lambda_1=\zeta^2/[3(2m+3)]$ and $\lambda_0=2(\zeta+\lambda_1)/(m+1)$. The extra contribution before division by $m^2$ is

$$
[2(m+1)-8/(m+1)]\lambda_1+
(1-u_a^2)[\zeta^2-(2m+3)\lambda_1-(\lambda_0+\lambda_1u_a)^2].
$$

The second summand is nonnegative because $\lambda_0+\lambda_1\le(2/3+5/36)\zeta <\sqrt{2/3}\,\zeta$ for $\zeta>0$. The first is at least $10\zeta^2/63$. Thus the lower bound for $L_*$ is

$$
1+\lambda-(1+3\alpha)\lambda^2+\frac{9\alpha}{10}
-2r_*-\frac{8r_*\lambda^2}{1+\lambda}+\frac{10r_*^2}{63}.
$$

Both resulting envelopes are concave on $0\le\lambda\le1/2$. At zero the angular bound is at least $5/126$ by $0\le r_*\le1/2$. The program checks $\lambda=1/2$ and the separate $m=1$ case. Monotonicity on the permitted frequency range allows the use of an upper endpoint for $r_*$ clipped at $1/2$.

## Bends and limiting quotients

Both tests require $F>10^{-4}$. The direct case also requires $G>10^{-4}$. If only the latter check is inconclusive at $m=2$, let $G_-$ be a lower bound for that case and write

$$
B_*=\frac{21\max(0,-G_-)j}{160 JS^2(1-t)},\qquad
I=\frac{se_c n_s}{d_x(1-s)}=\frac1\delta .
$$

This bounds $21/20$ times the positive part of the bend threshold for every $m\ge2$. The identities $\eta=t/(1-t)$, $\iota=I/(1-t)$ and $\gamma=d_1n_svu/S$ give the sufficient strict tests

$$
t<1/2,\quad B_*<1,\quad B_*(1+3t+2I)<3(1-t),
\quad d_1 n_svu>S(4B_*+2B_*^2)(t+I).
$$

If the threshold and its bound both vanish, strictness allows a small positive bend. A vanishing interval lower bound on $E$ and $T$ together can obscure the last sign. Substitution of $u$, $t$ and $I$ makes both sides linear combinations of $E$ and $T$ with nonnegative factors. The program can instead compare the two pairs of coefficients on the whole cell. The same argument for $u/O$ yields the lower bound

$$
\min\left(\frac{1-t}{(1+x)s n_s},\frac D{b\,d_x(1-s)}\right)
$$

where physical denominators are positive. Negative lower endpoints from interval evaluation of known nonnegative gains can be replaced by zero. All other inconclusive denominator or sign tests trigger dyadic subdivision. The forest ends at depth seven. The separate C++ implementation uses the same sufficient conditions with its own interval expressions and checks an enlarged-cell failure as a negative control.

## Independent metric checks

The geometric part of stress.cpp forms a $256\times256$ grid of closed cells in $(x,y)$ with $y=1/c$. Put $d=1+(1+x)y$, $D=d+(1+x+x^2)y^2$, $W_*=(D+\sqrt{D^2+4xdy^2})/2$. In these local variables $a^2=xd/W_*$, $M=(1+x)(1+xy)(1+y)/(2W_*)$ and $X=1+a^2y^2/W_*$. The two polynomial determinant tests are $64M(d/W_*)^2X^4$ and $16MX^5$, with the first extended continuously after dividing its absolute value by $x^2$. The transverse test on every cell is

$$
64M p_N p_S/X^3>0,\quad
p_N,p_S\in\{(d+y)/W_*,(1+d)/W_*\}.
$$

The physical derivatives at the event and cosmological horizons require factors $(1-x)(1-y)$ and $-(1-xy)(1-y)/y$, respectively. Positivity on the entire compact square refers only to the scaled expressions.

The other checks in this separate program concern the radial and angular Teukolsky–Starobinsky products. They are supplementary. For $z=a\omega$, $j=M\omega$, assume $|\Re z|,\Im z\le1/100$ and $|\Re j|,\Im j\le1/4$ in the closed upper half-plane. Let $A=K_0+2(1-\alpha)$, $s=A^{-1/2}$, $v=ms$, $G=1+s(k_1 s)z+s^2 k_2z^2$ and $B=(1+\alpha)v-sz$. The input $k_1 s$ is bounded independently in $[-4.5,4.5]$ and $0\le k_2\le1$. For $m\ge0$ use the enlarged ranges

$$
s\in[0,0.51],\qquad v\in[0,1.02],\qquad \alpha\in[0,0.072].
$$

With $P=G(G+2(1-\alpha)s^2)+12\alpha s^4$, the expression enclosed is

$$
\mathcal C/A^4=P^2+8zBs^3G(5G+6(1-\alpha)s^2)
+96G(s^6 z^2-\alpha s^4 B^2)+144zBs^6(zB-2\alpha s)+144j^2s^8 .
$$

This test has $128\times64\times8$ subdivisions in the three real inputs. The static examples $\ell=2,\ldots,128$ check that $\mathcal C$ vanishes at $j=\mathrm i(\ell-1)\ell(\ell+1)(\ell+2)/12$. The last test uses $m=0$, $a/M\le10^{-4}$, $\alpha\le10^{-6}$ and $|j-2\mathrm i|\le1/10$ with $|z|\le 21/100000$. It checks the angular cut and an upper bound of 2 for the deviation of the angular product from 576. Zeros of the radial product alone imply no simultaneous horizon solvability.
