# Cold matching away from the real continuum

**Analytical proposal.** The proposed exclusions and boundary analysis in C1–C7 depend on the indicated analytical steps. C8 supplies the family bound for the scalar zero computation. Neither the interval tests nor the algebraic proofs establish the identification with the generator. See the [second transfer](../cold/winding.py) for the calculation with 21 square boundaries.

**Certified computation.** In the first transfer each of six nested squares has winding one, down to half-side $10^{-42}$, with center
\[
 z_0=0.000009944254122562306340324993580753879658
       +0.003413962220508347532341074243111876279444\,i.
\]
There are six nearby winding-zero controls. The count is per scalar angular column.

**Analytical proposal C.** For the matching problem (5)–(7) of [the operator note](operator.md), every upper-half-plane matching zero with $\Re\Lambda>0$ satisfies
\[
       0<\Re\Lambda<\Lambda_c,\qquad |\Lambda|<0.011.
\]
Thus every compact rectangle of the open quadrant lying entirely in the complementary region has winding zero. The same holds by reflection below. In particular, assuming the operator identification in [the operator note](operator.md), the **spectral bound** in the cold odd quadrupole is $\Lambda_c$. This last assertion also uses the essential edge and the absence of real discrete spectrum above it. Semigroup growth bounds require further arguments. The count of slower oscillating modes remains open.

## 1. Flux identity and the two local branches

Adopt the notation of the operator note, with $B,C_0$ the two offsets, $g=p+w$, $p=\tau^2$, $\tau=\Lambda r/\alpha$, $T=T_1$, $V=V_1$, and $\dot f=r\partial_r f$ at fixed $\Lambda$. Write
\[
 L=B+C_0+4w,\quad Q=(L+\sqrt{L^2-4BC_0})/2,\quad q=BC_0/Q,\quad
 \Delta=(p+Q)(p+q).
\]
Here $Q$ is a root parameter, distinct from the current in (3) of the operator note. For $1<r\le5$, $0<u<0.13$, $0<w<0.18$, $0<d<0.26$, $B>C_0$ and $B,C_0>-6wu>-w$. Thus $L>0$. The discriminant $(B-C_0)^2+8w(B+C_0+2w)$ gives $Q>B+2w>w$, $Q<2$ (use $|B|,|C_0|<1/2$ and the formula for $Q$). Since $q-C_0=C_0(B-Q)/Q$ and $Q>B$, we have $q<C_0$ when $C_0>0$, equality when $C_0=0$, and $q>C_0$ when $C_0<0$. The positive local pole occurs precisely when $q<0$. Put $D_*(r)=-q(\alpha/r)^2$.

**Lemma C1.** With $l=j+f h$, the same system holds in $h,l$ with $T$ unchanged and
\[
 U_f=U-fT,\qquad V_f=V+2Uf-T f^2+k[(3-w)f+\dot f].
\]
For a scalar $c$ depending on radius let $F=\Re(c h\bar l)$. Then
\[
 k\dot F+k(1+w)F=\Re(cT)|l|^2+\Re(\bar c V_f)|h|^2
       +\Re\{[k\dot c+c(U_f-\overline{U_f})]h\bar l\}.                 \tag{C1}
\]
*Proof.* Substitute $j=l-fh$ and differentiate, then take the real part of the product rule for $c h\bar l$. The integrating factor is $r\alpha$. At a shear jump with $c$ continuous the increment is $|h|^2\Re(c\,\overline{[f]})$. Hence strict positivity of the right side for nonzero columns and nonnegative increments preclude matching, since regular and decaying columns give zero endpoint values of $r\alpha F$.

For $c=1/\Lambda$ the required positivity is exactly positive definiteness of the Hermitian part of
\[
 M(\tau)=\begin{pmatrix}\tau V_f&-U_f\\U_f&T/\tau\end{pmatrix}.
\]
Indeed use variables $h/\Lambda,l$ and reciprocal real scalings of the two diagonal terms. For $c=1$ the diagonal entries tested are $\Re V_f,\Re T$ and their product must exceed $(\Im U_f)^2$. In unsheared vacuum with $c=1/\Lambda$ positivity is immediate. $\square$

## 2. A shear removing the angular double pole

**Lemma C2.** In matter choose
\[
 a=\frac{4dw^2(w-1)(1+2w)}{d(1+2w)^2+w(1-4w)},\qquad f=\frac{ka}{g}.
\]
The only possible singular part at $g=0$ outside the $\Delta$ terms is $A/g$ in $V_f$, with $A>0$. At each fixed $r$ with $C_0>0$, the Hermitian part of $M$ is positive definite in $\Re\tau>0$.

*Proof.* Work initially where $\Delta(-w)\ne0$. Let
\[
 P=g^2\Delta V,\quad H=g\Delta U,\quad S=\Delta T .
\]
Use $\dot w=(d-u)(1+2w)^2$, $\dot k/k=(u-d)(1+2w)$, $\dot d=2K(3-2r)/r^3$, $K=1331/1536$. Write $P_f=g^2\Delta V_f$. Explicitly
\[
 P_f=P+2kaH-k^2a^2 S+
  k^2\Delta\left[\left((3-w+\dot k/k)a+\dot a\right)g-a\dot g\right].
\]
The rational identities at $g=0$ are $H-ka S=0$ and $P_f=0$. The remaining coefficient $A=(\partial_g P_f)(0)/\Delta(-w)$ extends even at coincidences. [residues.py](../cold/residues.py) performs these cancellations and proves that, after substitution of the mass profile, both numerator and denominator of $A$ have nonnegative coefficients in $r-1$, with at least one positive coefficient each. Thus $U_f$ and $V_f-A/g$ are rational in $p$ with denominator $\Delta$ only. The latter assertion follows by polynomial division by $g$ and $g^2$, respectively. These identities continue across $\Delta(-w)=0$.

At a simple pole $p=-s$, $s=Q,q>0$, write $R_T,R_U,R_V$ for residues in $p$ of $T,U_f,V_f$. They satisfy
\[
 R_T R_V+R_U^2=0,\qquad
 R_T=\frac{-2dw\,N(s)}{L-2s},\quad
 N(s)=C_0-s(1-w)+sw(B-s)/16 .
\]
For the first identity $PS+H^2$ is divisible by $\Delta$ by expansion, and the shear preserves the identity on the residues. Since $Q>B+2w$ and $Q<2$, $N(Q)<0$. When $C_0>0$, $0<q<C_0<B$ so $N(q)>0$. Thus $R_T<0$ and $R_V\ge0$. At $\tau=i\sqrt s$ the residue matrix is
\[
 \frac12\begin{pmatrix}
 R_V & i R_U/\sqrt{s}\\ -i R_U/\sqrt{s}&-R_T/s
 \end{pmatrix},
\]
Hermitian positive semidefinite by the identity. At the conjugate pole use the conjugate matrix. The angular pole gives first diagonal residue $A/2$. Coincidences can be handled by continuity at fixed interior $\tau$ from neighboring radii. They are isolated since $\Delta(-w)$ is rational and nonzero near 1. At $\tau=0$ the remaining residue is $T(0)=1-2dw/B>0$ on the second diagonal, since $B-2dw=C_0+dw^2/2>0$. After the simple fractions the polynomial part is $\operatorname{diag}(4,1/4)\tau$ plus a real skew matrix, as seen at infinity. Each $\Re(1/(\tau-i b))>0$ in this half-plane, so the linear part already gives a uniform strict lower bound at fixed interior $\tau$. This proves the assertion. $\square$

**Lemma C3.** This shear gives positive Hermitian part throughout $|\Lambda|\ge0.011$ or $\Re\Lambda\ge0.0054$, with positive real part of $\Lambda$.

*Proof.* By the exact sign checks in [residues.py](../cold/residues.py), the only crossing of $C_0$ for $r>1$ is beyond $29/8$ and $C_0$ is positive before that crossing. On $[29/8,5]$, [shear.cpp](../cold/shear.cpp) verifies $Q>0$, $|q|<(0.0054 r/\alpha)^2$ and $w>(0.011r/\alpha)^2$. Thus the circle exterior contains no lower-branch pole. Any pole on its imaginary boundary has positive semidefinite residue by Lemma C2's proof for $Q$ and $g$. Here $Q>w$ so they are separated.

The code checks the full right semicircle $|\Lambda|=0.011$ and the segment $\Re\Lambda=0.0054$, $|\Im\Lambda|\le0.011$, by conjugation and subdivision. Set $X=(\Re\tau)^2$, $Y=(\Im\tau)^2$. Evaluate a complex quantity as $a+i(\Re\tau)(\Im\tau)b$, using only real balls, starting with $p=(X-Y,2)$. Write $(v_0,v_1)$, $(t_0,t_1)$, $(u_0,u_1)$ for $V_f,T,U_f$ in this notation. The three strict tests are
\[
 D_1=v_0-Yv_1>0,\quad D_2=t_0+Yt_1>0,\qquad D_1D_2>(X+Y)Y u_1^2 .
\]
These divide out the vanishing real-part factor before bounding. They follow by multiplying out the Hermitian determinant. On the arc the subdivision variable is $X/(X+Y)$, on the line it is $(\Im\Lambda/0.011)^2$. Trials which fail any test require subdivision. At each radial step the incoming ball for $\log\alpha$ at $r_+$ is updated by subtracting $(r_+-r_-)w(I)/I$, with $I=[r_-,r_+]$. Within the cell the length ranges from zero to the full length. The profile enclosures also use the mean value theorem with $u'=(d-u)/r$, $d'=2K(3-2r)/r^4$. All tests use 640-bit real balls.

For a fixed vector apply the minimum principle to the real part of its quadratic form on $M$. On the regular imaginary boundary this real part is zero. At an isolated pole the positive residue term has nonnegative real part and the remaining regular real part tends to zero there. This gives nonnegative lower limit even at the poles. At infinity the linear part is positive in the interior, the skew part has zero real part and the remainder is $O(1/|\tau|)$. Truncate, remove tiny half-disks, and take limits to obtain nonnegativity in the semicircle exterior, then strict positivity by the strong minimum principle. Apply the same reasoning inside the semicircle to the right of the tested line. This proves the lemma.

Use $f=0$ in vacuum. At 1, $a\to0$, and at 5 the flux jump in (C1) with $c=1/\Lambda$ is $-|h/\Lambda|^2\Re(\Lambda f)\ge0$, since $a<0$ and $\Re(\tau/g)>0$. Lemma C1 now excludes every matching zero in this range. $\square$

## 3. Down to the essential edge

**Lemma C4.** There is no matching in
\[
 \Lambda=x+iy,\qquad \Lambda_c\le x\le0.0054,\quad 0\le y\le0.011,\quad
 |\Lambda|\le0.011
\]
off the real slit.

*Proof.* Use $c=1$ through radius 15. Use $f=0$ up to radius 2. In the core $\Re T>0$, $V=4$, $U=0$ directly. On $[1,2]$ [edge_flux.cpp](../cold/edge_flux.cpp) checks the three strict inequalities in Lemma C1 directly using Acb, with $0.00358\le x\le0.0054$ and the whole $y$ interval. The lower bound on $x$ uses [the certified edge](../evidence/edge.txt).

At $2\le r\le 5$ take the analytic formula
\[
 f=\frac{k(1-w)(2w-p-B)}{(p+w)(1+(p+B)/8)},\quad
 t=\frac{2k(1-w)w}{p+w},\qquad \delta=t+wf/4.
\]
At $(h,j)=(1,-f)$ the response in (5) is $(\delta/(2w),0)$ since $2w(t-f)=(p+B)\delta$. Thus
\[
 U_f=-(1+p/4)f-d\delta,\qquad
 V_f=4+2dw[3/g+(1-w)(p-w)/g^2]+d(t-f)\delta
      -(1+p/4)f^2+k[(3-w)f+\dot f].                                    \tag{C2}
\]
Only $T$ retains the pole. Write it as
\[
 T=1+p/4+dw^2/8+\frac{R}{p+Q}+\frac{S_0}{p+q}
\]
with $R=R_T(Q)$ and $S_0=R_T(q)$ as in Lemma C2. Set $X_0=(0.00358r/\alpha)^2$, $Y_0=(0.011r/\alpha)^2$. We have $X+q\ge0$ by the definition of $\Lambda_c$. Therefore
\[
 \Re\frac1{p+q}=\frac{X+q-Y}{(X+q-Y)^2+4XY}\ge-\frac1{4X_0}.
\]
This handles $S_0\ge0$ even at $x=\Lambda_c$. When $S_0\le0$ the interval calculation also requires $A=X_0+q>0$ on that cell. An upper bound for the real part is
\[
 \begin{cases}
 1/A,& A\le4X_0,\\
 [4\sqrt{X_0}(\sqrt A-\sqrt{X_0})]^{-1},& A>4X_0 .
 \end{cases}
\]
Indeed at fixed $X$ maximize $v/(v^2+4X(X+q-v))$ over $v=X+q-Y\le X+q$. The maximum occurs at $\min(X+q,2\sqrt{X(X+q)})$. Both branches decrease with $X$ where applicable, and they agree at the transition. When $A>Y_0$, the additional upper bound $1/(A-Y_0)$ applies. The high-branch loss is at most $|R|/(Q-Y_0)$. These inequalities give a lower bound for $\Re T$ without division by a ball crossing the slit. If the sign of $S_0$ is unresolved, charge the loss for both its positive and negative parts.

The program bounds (C2) with the full frequency box on each of 12,288 radial cells and verifies $\Re T,\Re V_f>0$ and $\Re T\Re V_f>(\Im U_f)^2$. It also verifies $\Re f>0$ at 2 and $\Re f<2$ at 5. The lapse is accumulated as in Lemma C3. This gives nonnegative jumps at both transitions if the exterior begins with $f=2$.

In the exterior set $f=2(1-\log(r/5)/\log3)$ up to radius 15, then zero. Here $k>0.88$, $w<0.15$, and on $[5,15]$ one has $|p|<0.036$. Thus $\Re T>0.99$, $|\Im U_f|<0.019$ and
\[
 \Re V_f=4-\Re(T)f^2+k[(3-w)f+\dot f]
 \ \ge\ 2-1.009 f^2+2.5 f\ \ge 2 .
\]
Finally let $c=\exp(-i\varphi)$ with $\varphi=(\arg\Lambda)\log(r/15)/\log4$ on $[15,60]$ and $\varphi=\arg\Lambda$ beyond 60. On the rotating interval, $\cos\varphi\ge0.00358/0.011>0.32$, $|\dot\varphi|<1$ and $|p|/4<0.15$. Since $\Im p\ge0$, $\Re(cT)\ge0.85\cos\varphi$. The second diagonal is $4\cos\varphi$, and the absolute cross coefficient is at most 1. Hence $4(0.85)(4)(0.32)^2>1$ suffices for (C1). The outermost constant phase is a positive multiple of $1/\Lambda$. Lemma C1 proves the claim. $\square$

Together Lemmas C3–C4 give the argument for Proposal C. No argument-principle contour through a local pole is used.

For example, the rectangles $[0.004,0.11]+i[0.00001,0.70]$ and $[10^{-8},0.004]+i[0.011,0.74]$ have winding zero. For each rectangle the exterior Volterra series and analytic finite-interval transfer in §6 give a holomorphic determinant on a neighborhood of its closure. Proposal C excludes zeros throughout, so the argument principle gives these counts directly. The result holds equally for arbitrary compact subrectangles there. The second example reaches real parts well below the oscillating mode but does not touch its imaginary frequency.

## 4. Boundary layers

**Lemma C5.** Every compact subinterval of $(0,\Lambda_c]$ has a neighborhood free of off-slit matching zeros. This statement includes the double radial root at $\Lambda_c$.

*Proof.* Suppose a sequence of zeros approaches $\lambda_0\in(0,\Lambda_c]$ from above. In the positive window $C_0<0<B$, choose $a<b$ strictly inside that window with all roots $D_*(r)=\lambda_0^2$ in $(a,b)$. By [the stationary-point check](../cold/edge.py) there are two simple roots or just the maximizing radius. On $[a,b]$ take (C2). All transformed entries are regular near $\lambda_0$ except for
\[
 T=T_{\rm reg}+\frac{\gamma(r)}{\Lambda^2-D_*(r)},\qquad
 \gamma=S_0(\alpha/r)^2>0 .
\]
At $p=-q>0$, substituting $C_0=-p-4wp/(p+B)$ into the numerator gives $-wp(1+4/(p+B)+(p+B)/16)<0$. Thus $\gamma$ is bounded below by a positive constant on this closed interval. At $a,b$ the regular-core and decaying-infinity columns, respectively, are analytic and real on the real axis near $\lambda_0$, since their intervals of propagation contain no poles. Consequently their currents $\Im(h\bar l)$ there are bounded by $O(y)(|h|^2+|l|^2)$ even after arbitrary complex rescaling. This uses the fact that a nontrivial column never vanishes as a vector.

Normalize the matched solutions by
\[
 \int_a^b \left(|h|^2+|l|^2+|l/(\Lambda^2-D_*)|^2\right)\,dr=1.
\]
The ODE gives uniform $H^1$ bounds, hence a uniformly convergent subsequence. By Fatou the limiting $l/(\lambda_0^2-D_*)$ lies in $L^2$. In particular $l$ vanishes at every root. The limiting columns to the left of the first root and right of the last must both vanish. To see this use the real cones of Sec. IX of the paper. For clarity, $T>0$ wherever $p>0,\Delta>0$ holds without a lower cutoff on $p$. If $C_0\ge0$, bound the numerator in (7) by $p+C_0$ and use $B>2dw$. If $C_0<0$ and $p+C_0\le0$ that numerator is negative. Otherwise bound it by $p$ and use $\Delta\ge4wp$. The clipped shear of the paper gives the positive lower-left entry by (9) on its active branch and by the inactive inequality there otherwise. Inside the positive window near each root the shear is active, since $p\le (0.004\cdot5/0.7)^2$ and $2w-B$ exceeds this throughout that window by the profile. A nonzero left column can therefore be scaled to $h,l>0$ and a nonzero right one to $h>0,l<0$ near its root. The diagonal entry driving $l$ is bounded by (C2). Variation of constants bounds $|l|$ below in the direction toward the root, a contradiction.

When there are two roots, the limit also vanishes between them. At the first simple root both components start at zero by continuity. If $m$ bounds their sum in absolute value up to distance $\epsilon$ to its right, the regular second row gives $|l|\le C m\,|r-r_*|$. In the first row the simple pole then costs at most $C m$, giving $m\le C'\epsilon m$. Take $\epsilon$ small and continue by ODE uniqueness.

Finally differentiate $\Im(h\bar l)$ as in (C1). The singular part on the right is $-2xy\,\gamma |l/(\Lambda^2-D_*)|^2$. The remaining terms are bounded by $C y(|h|^2+|l|^2)$ since the regular coefficients are real on the real axis. Multiply by $r\alpha$, integrate with $dr/(rk)$ and divide by $y$. The endpoint currents divided by $y$ and all regular integrals tend to zero. The singular integral stays bounded away from zero by normalization. This contradiction proves the assertion, including compact intervals by subsequence extraction. $\square$

**Lemma C6.** A punctured neighborhood of zero in the upper open quadrant contains no matching zero.

*Proof.* Normalize the exterior column by $\Lambda^2$ as in [the transfer note, §7](transfer.md). Its limit at 5 is real, obtained from
\[
 U_0(r)=15r^3\int_r^\infty \frac{ds}{s^6(1-2M/s)},\quad
 (h,j)(5)=\left(k_5(U_0+5U_{0,r})/4,U_0\right)_{r=5}.
\]
The error is $O(|\Lambda|(1+|\log|\Lambda||^2))$ uniformly from the right by the Volterra estimate there.

For the shell, take the following fixed detours in complex radius with the analytic continuation of the one-sided shell data. Put $s=r-1$. Near 1 use a ray $\arg s=\pi/6$ followed by a circular arc back to the real interval. Indeed $w(\alpha/r)^2=c s^2(1+O(s))$ with $c>0$, while $Q(\alpha/r)^2$ and $q(\alpha/r)^2$ are both $c_1s+O(s^{3/2})$, $c_1>0$, by the discriminant formula. These expansions are convergent in $\sqrt s$. In the closed sector $0\le\arg s\le\pi/6$ their imaginary parts are nonnegative for small $s$, by differentiating in the angle from zero (the leading angular derivatives are uniformly positive multiples of the leading radial powers). Since $\Im\Lambda^2>0$, the sector contains no pole. On the ray,
\[
 |g|\gtrsim |\Lambda|^2+|s|^2,\qquad
 |\Delta|\gtrsim (|\Lambda|^2+|s|)^2.
\]
This follows from the fixed angular separation of the positive-angle factors from the negative real ray. Substitution in (7) gives bounded coefficients, using $d=O(s)$, $B,C_0=O(s)$, $w=O(s^2)$. For instance $t=O(1)$ and the numerator of the $t^2/\Delta$ term in $V$ is $O((|\Lambda|^2+|s|)^2)$ before its factor $2d$. Dominated convergence and the integral equation give convergence of the transfer.

The only other possible contacts in the limit are the simple zeros $r_C,r_B$ of $C_0,B$. In small disks about them the singular factor is $\Lambda^2-D_*(r)$, with $D_*'$ respectively positive and negative. The inverse function has real boundary values and derivative of fixed real-part sign, so for $\Im\Lambda^2>0$ the perturbed pole is above the real path at $r_C$ and below at $r_B$. Pass below $r_C$ and above $r_B$ by fixed semicircles. All these deformations preserve the solution by holomorphic ODE continuation and homotopy. The remaining contour lies uniformly away from poles for small enough $\Lambda$, giving the limiting transfer there as well.

At zero the apparent $C_0$ contact cancels, since the $\Delta$ ratios in $U,V,T$ reduce to expressions with denominator $B$ alone. The solution from the core is real up to $r_B$ (the zero-frequency coefficients are removable also at 1). Near $r_B$ use the shear (C2). Only $T=1-2dw/B$ has a pole. The residue of the radial system is $N=\nu e_{12}$ with $\nu=-2dw/(rk B_r)>0$ there. In local coordinate $z=r-r_B$ a fundamental matrix is $P(z)(I+N\log z)$ with $P(0)=I$ real analytic. Indeed for the regular part $A(z)$ of the matrix the recurrence is $(nI-\operatorname{ad}N)P_n=[AP]_{n-1}$. Nilpotence gives an inverse bounded by $C/n$ for $n\ge1$, so the usual scalar majorant obtained from $p'=C(\sum\|A_j\|z^j)p$, $p(0)=1$, proves convergence.

From left to right on the upper semicircle the log changes its imaginary part by $-\pi$. A real incoming column therefore changes its limiting current $\Im(h\bar l)$ by $-\pi\nu|l(r_B)|^2$. If matching held this current would be zero on both sides, since the exterior real column and its complex multiples have zero current. Yet the right column has $l(r_B)\ne0$. Indeed at infinity $h/j\to-1/4$ on the static decaying branch. Propagate its quadrant backward with $f=2$ in vacuum and the clipped real shear in matter. On $r>r_B$ one has $B<0$ and $T>0$, so the same positive lower-left entry and bounded diagonal argument as in Lemma C5 bounds $|l|$ below. This contradiction proves that the limiting determinant is nonzero. $\square$

**Lemma C7.** Off-axis zeros cannot accumulate at any point $iy$ with $y\ge0.0033$.

*Proof.* It suffices to treat the compact range $0.0033\le y\le0.011$. Use the shear of Lemma C2. The flux $r\alpha F$ with $c=1/\Lambda$ is positive at $29/8$ for every regular nonzero solution in the open quadrant. On $[29/8,5]$, the exact rational checks in [residues.py](../cold/residues.py) prove
\[
 \Delta(-(0.0033r/\alpha(5))^2)<0,\quad
 w,\ B+2w>(0.011r/0.7)^2 .
\]
They test positive coefficients after mapping the radial interval to a nonnegative ray. Since $0.7<\alpha\le\alpha(5)$ this separates the imaginary segment from both roots and $g=0$ on this entire outer shell. There the Hermitian part vanishes at $x=0$ and is $O(x)$ uniformly as $x\downarrow0$. This also bounds the flux jump at 5 per unit squared amplitude. The exterior solution in the outgoing normalization of the transfer note has a continuous limit by its Volterra equation away from zero. At $\Lambda=iy$, $\Im(\Psi_z\bar\Psi)=-y$ by the constant current at infinity, with $z$ the tortoise coordinate. Thus $F(5+)=-5/(4k_5)$ in the normalization $(h,j)=((k_5\Psi+5\Psi_z/k_5)/4,\Psi)$. Propagating back with bounded coefficients keeps the column bounded and changes $r\alpha F$ by $O(x)$, contradicting positivity at $29/8$. $\square$

These neighborhoods have no explicit radii. Remaining possible boundary accumulation is confined to the low-frequency portion $0<y<0.0033$ of the imaginary axis, away from zero. The open interior still requires a count.

## 5. Independent check on a larger exclusion threshold

[flux.cpp](../cold/flux.cpp) also checks $|\Lambda|\ge0.169$ or $\Re\Lambda\ge0.027$ without the shear. This is redundant for Proposal C. To handle the imaginary boundary without dividing by a vanishing real part, use $P,H,S$ from §2 and the polynomial $J=(PS+H^2)/\Delta$. Explicitly
\[
 J=P(1+p/4)+T_0 V_0+d^2 k^2 p w^3(1-w)^2(w+4)^2
\]
where $T_0=S-(1+p/4)\Delta$ and $V_0=4g^2+2dw[3g+(1-w)(p-w)]$. Put $R=|\tau|^2$, $s=(\Re\tau)^2/R$ and denote by $D$ the determinant of the Hermitian part of unsheared $M$. Then
\[
 2R\,D |g|^4|\Delta|^2=
 \Re\!\left(RJ\overline{g^2\Delta}+pP\overline{Sg^2}-RHg\overline{Hg}\right).
\]
Indeed $2\Re a\Re b=\Re(ab+a\bar b)$ and $-2(\Im U)^2=\Re(U^2)-|U|^2$. The right side vanishes at $s=0$ identically at each $R$, including by polynomial continuation at poles. Replace each $\Re(p^i\bar p^j)$, after subtracting the value at zero and dividing by $2s$, by
\[
 R^{i+j}\frac{\mathcal T_{|i-j|}(2s-1)-(-1)^{|i-j|}}{2s}
\]
where $\mathcal T_n$ is the Chebyshev polynomial. This gives a degree-four polynomial in $s$. Its Bernstein coefficients multiplied by three are computed using the six rows checked in [residues.py](../cold/residues.py). At $R=(0.169r/\alpha)^2$ all five coefficients are strictly positive. Each radial cell bounds them at its midpoint plus a derivative enclosure over the cell times half the width. The lapse quadrature uses the midpoint rule with a second derivative enclosure and the usual $h^3/3$ error on half-width $h$. The program also checks $R>w$, so any pole on the outer imaginary axis is of the positive-residue type in Lemma C2. In particular if $q>0$ with $C_0<0$, then $q=BC_0/Q<w$ since $-w<C_0<B<0$ and $Q>w$.

At the positive real endpoint of the arc $T>0$ by the real estimate in Lemma C5. Thus determinant positivity gives positive definiteness along the arc. On the vertical line through $0.027$ the calculator checks (C1) directly on all cells through imaginary part $0.169$, with the same minimum principle as in Lemma C3. This check uses 4,950 radial cells for the arc and 789,586 accepted cells for the line.

## 6. The nonzero winding

The [first transfer](../cold/shot.cpp) uses the [radial recurrence](../cold/transfer.hpp), exterior Taylor degree 144, shell degree 65 and secant step $10^{-28}$. Define
\[
 F_*(\Lambda)=\Lambda^2(h_c j_e-j_c h_e)(1)
\]
where the core solution has $j_c/r^2\to1$ and the exterior normalization is as in Lemma C7 with $z(5)=0$ and $\Psi\sim e^{-\Lambda z}$. These factors are analytic on the disk of radius $R_0=10^{-6}$ around $z_0$. The radial recurrences and their proofs are in [the transfer note, §§2–4](transfer.md). Specifically the far datum uses 215 inverse powers at $r=32768$ with the integrated residual multiplied by $\exp(6/(0.0034r))$. Each vacuum basis step uses the bound $\exp(4sQ)/(3\cdot4^{144})$ in its scaled norm. Each shell step bounds both particle denominators and the radial matrix on a product of the frequency square and the complex radial disk of radius $8s$ for inward step $s$. Cauchy's bound charges $\exp(8sQ)/(7\cdot 8^{65})$ times the entering column norm and $8s\sup|w/r|/(7\cdot8^{65})$ for the log lapse. The two shots each pass 163 exterior steps and 2,498 shell steps. The sum of the step lengths times the full-disk matrix bounds on radius-$s$ disks is below 11. In particular this is a bound for the analytic family, independent of the two point values.

**Lemma C8.** On this disk $|F_*|<5\cdot10^6$.

*Proof.* Write $v=e^{\Lambda z}\Psi$ and $f_e=1-2M/r$. For $r\ge b=1000$, ordered Volterra iteration gives $|v|\le \exp(6/(0.0034 b))<c_*=6$ and $|v_z|\le6c_*/b$. On $[5,b]$ the homogeneous backward transfer for $v_{zz}-2\Lambda v_z=0$ costs at most $c_*+(z(b)-z)6c_*/b$ by the integral of the exponential. The potential kernel is bounded by the static kernel $(z'-z)V_{\rm ext}(z')$. Compare by ordered iteration with the static solution $W_{zz}=V_{\rm ext} W$, $W(b)=c_*$, $W_z(b)=-6c_*/b$. The same majorization with derivative kernel bounded by one gives $|v_z|\le -W_z$. Reduction of order using $r^3$ gives
\[
 W(r)=r^3\left(c_*/b^3+D_b\int_r^b\frac{ds}{s^6 f_e(s)}\right),\qquad
 D_b=c_* b^2(3 f_e(b)+6)\le 9c_* b^2.
\]
At 5, $W\le125 c_*/b^3+D_b/(125 f_e(5))$ and $-W_z\le D_b/125$. Thus $|h_e(5)|,|j_e(5)|<10^6$. The max norm with the second coordinate halved grows by at most $e^{11}$. The core series gives both entries below 2. Hence $|F_*|\le0.0035^2\cdot6\cdot10^6 e^{11}<5\cdot10^6$. $\square$

Put $a=F_*(z_0)$ and $S_*=(F_*(z_0+\delta)-a)/\delta$ with $\delta=10^{-28}$. The shot gives $|a|<10^{-38}$ and $\Im S_*<-46000$. By Cauchy's coefficient estimates, if $|z|\le t<R_0$,
\[
 |F_*(z_0+z)-a-S_* z|\le E(t)+t E(\delta)/\delta,\qquad
 E(t)=5\cdot10^6(t/R_0)^2/(1-t/R_0).
\]
For half-side $s=10^{-n}$, $n\in\{16,20,25,32,38,42\}$, take squares centered at $z_0+m s$, $m=0,3$. Use $t=(2+m)s$. On the whole perimeter the bound plus $10^{-38}$ is smaller than $46000s$ for $m=0$ and $92000s$ for $m=3$. Hence Rouché gives the counts 1 and 0, respectively. The C++ program separately covers each oriented edge by three rectangular images using the same remainder and computes signed crossings of the positive ray after dividing by $s S_*$. The smallest centered square contains exactly one simple zero. The controls supply no information on the total number farther away.
