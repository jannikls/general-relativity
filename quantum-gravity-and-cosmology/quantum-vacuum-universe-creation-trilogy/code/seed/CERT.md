# Arithmetic certificates and a fixed-state exterior comparison

[engine.cpp](cert/engine.cpp) computes real enclosures for the transport improvement in [GLOBAL](GLOBAL.md), the barriers of [SEED](SEED.md) and two optical tests below. The first optical test solves the **exact conformal wave equation on a prescribed Schwarzschild exterior**. It finds a nonvanishing leading defect for the initial-radius labeling even with identical initial field and normal momentum. The second computes an explicit six-derivative constant for the freely transported term, including all 16 tensor entries. The fixed background omits backreaction. The coupled results have their own hypotheses in [GEOMETRY](GEOMETRY.md) and [GLOBAL](GLOBAL.md).

## 1. Optical geometry and the improved stress

Use geometric mass \(M\), \(h=2M\in[0,1/8]\), radius \(r\ge1\),
\[
 f=1-h/r,\qquad ds^2=-fdt^2+dr^2/f+r^2d\Omega^2,\qquad
 J(r)=r+h\log(r-h),\quad Q=J(r)-t,\quad P=J(r)+t .
\]
The future outgoing rays have \(dr/dt=f\), so \(Q\) is optical since \(J'=1/f\). On the initial slice the outgoing label \(q\) equal to radius is \(q=J^{-1}(Q)\). Then
\[
 1\le J'\le8/7,\quad q'=f(q),\quad q''=hf(q)/q^2,\quad
 |\partial_M J|\le 2\log r+2(\log(8/7)+1/7)<2\log r+.56 .
\]
Indeed \(\partial_M J=2\log(r-h)-2h/(r-h)\). The weighted integral of the last upper bound against \(dr/r^2\) on \([1,\infty)\) is \(2.56\) by integration by parts. The same integral against \(dr/r\) diverges.

Writing \(\gamma\) for the unit sphere metric, the connection coefficients besides its intrinsic ones and lower-index symmetries are
\[
 \Gamma^t_{tr}=f'/(2f),\quad\Gamma^r_{tt}=ff'/2,\quad
 \Gamma^r_{rr}=-f'/(2f),\quad
 \Gamma^A_{rB}=\delta^A_B/r,\quad \Gamma^r_{AB}=-rf\gamma_{AB}.
\]
Substitution in the Ricci contraction gives \(R_{tt}=f(f''/2+f'/r)\), \(R_{rr}=-R_{tt}/f^2\), \(R_{AB}=(1-f-rf')\gamma_{AB}\), all zero. For radial \(u\),
\[
 \Box u=-u_{tt}/f+r^{-2}\partial_r(r^2 f u_r).
\]
The improved tensor is \(S_{ab}=u_a u_b+g_{ab}(u\Box u/3-|du|^2/6)-\nabla_{ab}^2u^2/6\) by expanding the given product. For \(u=A(Q)/r\), set \(B=A^2,\ \mathcal P=A'^2-B''/6\) with profile primes in \(Q\). Here \(\Box u=-f'A/r^2,\ |du|^2=-2AA'/r^3+fA^2/r^4\), and \((u^2)_r=B'/(fr^2)-2B/r^3\). Differentiating once more and subtracting the connection terms gives the exact identity
\[
 \mathcal R=S-r^{-2}\mathcal P\,dQ^2
 =\frac{AA'}{r^3}c\,(1,-f^{-1},f^{-2},0)
 +\frac{A^2}{6r^4}(f,0,-f^{-1},1-3h/r),\qquad c=-1/3+M/r.       \tag{1}
\]
The entries are \(tt,tr,rr,\theta\theta/r^2\). For example \(\nabla^2_{tr}u^2=-B''/(fr^2)+2B'/r^3+f'B'/(2fr^2)\). The two equal angular components produce the projector \(\delta_{ij}-n_i n_j\) with \(n=x/r\), the radial term \(n_i n_j\), and the mixed term \(n_i\). At \(M=0\), \(\mathcal R_{tt}=-AA'/(3r^3)+A^2/(6r^4)\), bounded by \(1/(2r^3)\) when \(|A|,|A'|\le1\).

For the same profile written as \(\widetilde A(q)\), the actual coefficient in \(Q\) minus the proposed \(q\)-formula pulled back to \(Q\) is exactly
\[
 -\frac16(\widetilde A^2)_q q''=-\frac{A A' h}{3q^2}.              \tag{2}
\]
This follows from the second derivative chain rule. At \(M=1/16,\ q=3/2\), one has \(q'=11/12,\ q''=11/216\). Taking \(\widetilde A=\widetilde A_q=1\) at this point gives \(-11/648\). A wave realizing a strict lower bound on the magnitude follows next.

## 2. Exact exterior solution at fixed initial state

Take smooth \(A_0\) supported in \([5/4,2]\) and
\[
 u(0,r)=2A_0(r)/r,\qquad N u(0,r)=0,\qquad N=f^{-1/2}\partial_t .
\]
For \(Q\ge1,\ P\ge Q\), \(r=J^{-1}((P+Q)/2)\ge1\). This domain depends only on the indicated initial exterior. Putting \(y=ru\) gives
\[
 4y_{QP}=V y,\qquad V=h f/r^3 .
\]
Indeed \(f r\Box u=(\partial_J^2-\partial_t^2)y-f f' y/r\). Write \(a(z)=A_0(J^{-1}(z))\), \(V_*(x)=V(J^{-1}(x))\). The equation with both initial values is
\[
 y=a(Q)+a(P)-Ky,\qquad Ky=\tfrac14\int_Q^P dz\int_z^P dp\,
 V_*((z+p)/2)y(z,p).                                          \tag{3}
\]
Differentiating in each endpoint verifies the equation. The double integral and its first derivatives vanish on \(P=Q\). Conversely, subtracting this formula leaves zero mixed derivative and both zero initial values, forcing a sum of two functions of one variable to vanish.

Use continuous bounded functions vanishing for \(Q\ge3\), a space closed under uniform limits. The free term vanishes there because \(J(2)<3\). For fixed \(z\), changing \(p\) to \(r'=J^{-1}((z+p)/2)\) gives \(dp=2\,dr'/f(r')\). From a lower radius \(R\) to infinity the kernel integral is \(h/(4R^2)\). The \(z\)-length is at most 2. Therefore \(\|K\|\le1/16\). The series \(\sum_{j\ge0}(-K)^j(a(Q)+a(P))\) converges uniformly by a geometric comparison to the unique bounded solution in this space. Uniqueness on each finite past triangle also holds without the support convention. Iteration there gives a factor \((P-Q)^j(h/4)^j/j!\) from the ordered \(z\)-integrals, tending to zero.

Here and below the derivative \(\partial_M\) in (3) holds both optical variables fixed. At fixed \(x\), \(\partial_M J^{-1}(x)=-f\partial_M J\). Thus
\[
 \begin{split}
 |\partial_M V_*(x)|
 &\le r^{-3}\{2+3h(2\log r+.56)/r\}\\
 &\le r^{-3}\{2+(3/8)(2/e+.56)\}<\tfrac52 r^{-3}.
 \end{split}
\]
Use \(|2-4h/r|\le2,\ |-3+4h/r|\le3\) and maximize \((\log r)/r\) by differentiation. Consequently \(\|\partial_M K\|\le 2(5/2)(8/7)/4=10/7\). The differentiated series converges uniformly since differentiating a power gives at most \(j\) terms bounded by \((10/7)(1/16)^{j-1}\), besides the differentiated data. Integrating the finite derivatives in \(M\) and passing to the uniform limit justifies the derivative. For \(\|A_0\|_{C^1}\le1\), maximum norm, we obtain
\[
 Y=32/15\ \ge\|y\|_\infty,\qquad
 Y_1=\frac{2(2\log2+.56)+(10/7)Y}{1-1/16}<8,\qquad
 \|\partial_M y\|_\infty\le Y_1 .                               \tag{4}
\]
The first bound alone requires only \(\|A_0\|_\infty\le1\).

For \(P\ge3,\ 1\le Q\le3\), replace both upper limits in \(K\) by infinity and omit \(a(P)\) to obtain the radiation field \(A(Q)\). In the difference, \(z\in[Q,3]\), \(p\ge P\), hence \(r'\ge r\). The kernel computations give
\[
 |y-A|\le Y/(16r^2),\qquad
 |\partial_M(y-A)|\le[(10/7)Y+Y_1/16]/r^2.
\]
The linear equation gives the same bounds for changes in initial profile in units of their \(C^1\) norm. These are uniform estimates in optical variables.

For clarity, the following verifies the higher regularity needed to evaluate (1) on an actual solution. For any fixed \(j\), \(\partial_x^j V_*\) and its mass derivative are \(O_j(r^{-3})\). Repeated \(f\partial_r\) gives finite sums of \(h\)-polynomials times powers \(r^{-k}\), \(k\ge3\), and the inverse-coordinate derivative contributes at worst \(O_j((1+\log r)r^{-4})\). Once either endpoint derivative hits (3), a single integral remains,
\[
 4\partial_Q Ky=-\int_Q^P V_*((Q+p)/2)y(Q,p)\,dp,\qquad
 4\partial_P Ky=\int_Q^P V_*((z+P)/2)y(z,P)\,dz .
\]
Further differentiation through total order \(j\) uses only derivatives through \(j-1\) under those integrals or at their endpoints. Induction therefore gives uniform bounds for every fixed order, including one mass derivative, by the same integrable kernel and bounded \(z\)-length. Each induction step uses only differentiation on finite intervals. For \(A\) and \(y-A\), truncating at finite \(p\) and passing to infinity is justified by uniform integrable tails for those differentiated integrands. Each \(Q\)-derivative of the tail preserves \(O_j(r^{-2})\), since a \(z=Q\) endpoint still has a \(p\)-tail. A \(P\)-derivative gives \(O_j(r^{-3})\) from \(p=P\). This proves existence and mass Lipschitz dependence of the smooth profile in this exterior. At fixed \((t,r)\), one mass differentiation now costs at most an extra \(1+\log r\), because \(P,Q\) both change by \(\partial_M J\) per unit mass.

Thus \(u-A/r=O(r^{-3})\), also for any fixed \(t,r\) derivatives. The stress error in using (1) is \(O(r^{-4})\) by its product form, with an additional \(1+\log r\) permitted on a mass derivative. The same orders hold with six spatial derivatives, as \(\partial_i r=n_i\) and \(\partial_i n_j=(\delta_{ij}-n_i n_j)/r\). On multiplying the **correctly** subtracted remainder by a smooth cutoff in \(Q\), zero through 1 and one from \(5/4\), its mass derivative is \(O((1+\log r)/r^3)\) through this order. The cutoff permits comparison on one full Cartesian chart by zero extension. For \(t\ge4\), the support lies in \(t/2\le r\le 2t\), since \(Q\in[1,3]\) and \(r-(1/8)\log(8/7)\le J\le (9/8)r\). Its width is at most 2 since \(J'\ge1\). Integrating the squared bounds with \(4\pi r^2dr\), then integrating the norm in time, uses only \(\int_4^\infty(1+\log(2t))t^{-2}dt<\infty\). Integrating in mass at fixed \((t,x)\) gives a Lipschitz estimate with no terminal time. This covers the exterior cutoff, without controlling waves returning from smaller radii.

**A nonzero defect with the two initial fields fixed.** Take \(h=1/8\) and \(A_0(\rho)=(\rho-1/2)\eta(\rho)\), \(0\le\eta\le1\) smooth supported in \([5/4,2]\) and identically one near \(3/2\). Such a cutoff follows by integrating and normalizing a positive smooth bump flat at both ends of each transition. Use \(\|A_0\|_\infty\le2\). At \(Q=J(3/2)\), (3) and its \(Q\)-derivative yield
\[
 A\ge 1-2Y/16=11/15,\qquad
 A'\ge 11/12-2Yh/4=47/60.
\]
Thus (2) is negative with magnitude at least \((11/15)(47/60)/54>1/100\). On a fixed open interval of \(Q\) around this point, \(r^2\) times the incorrectly subtracted \(tt\) entry stays bounded away from zero at late times. The question's radial cutoff is then one since \(r/t\to1\). At \(M=0\) the regular flat solution is \(ru=A_0^{\rm odd}(r-t)+A_0(r+t)\), with \(A_0^{\rm odd}\) the odd extension. On the same mass-delayed strip \(r-t=Q-h\log(r-h)\to-\infty\) uniformly. Both flat stress and flat radiation vanish there. Since \(dr/dQ\ge7/8\), the difference norm is bounded below by \(c/t\), giving logarithmic divergence. Scaling the data scales this obstruction quadratically. This tests the labeling on exact waves with no varying initial state. The two background metrics solve the vacuum equations and the wave is a test field, so this calculation alone cannot settle the constrained Einstein problem.

## 3. Explicit Cartesian \(H^6\) constants for the free term

Take the free term \(ru=a(Q)+a(P)\) of (3), now allowing \(\operatorname{supp} A_0\subset[1,2]\). Both initial data remain fixed. Extend the free profiles by zero below \(J(1)\). For \(r\ge1,\ t\ge4\), \(a(P)=0\), so use (1) with \(A=a\). The free term omits \(Ky\). In the following inequalities \(H^6\) is the square sum over all 16 components and spatial multi-indices \(|\alpha|\le6\), after zero extension from \(r\ge1\). With \(D_8=\max_{j\le8}\|A_0^{(j)}\|_\infty\),
\[
 \|\mathcal R\|_{L^1_{t\ge4}H^6}<1.88\cdot10^{10}D_8^2,\qquad
 \|\partial_M\mathcal R\|_{L^1_{t\ge4}H^6}<8.58\cdot10^{11} D_8^2
                                                                    \tag{5}
\]
for \(D_8>0\). The zero profile is trivial. The second bound integrates along the mass segment to control a finite difference. No numerical constants for the Volterra corrections at six derivatives are asserted here.

Here is the arithmetic derivation, sufficient to reproduce the truncated polynomials in [engine.cpp](cert/engine.cpp). Normalize \(D_8=1\). Use ordinary Taylor coefficients divided by factorial, majorized coefficientwise in absolute value. All calculations are finite jet operations by Leibniz and the chain rule, valid for smooth functions without any analytic extension. For radial increments let \(z\) be the formal variable, \(b=(1-z)^{-1}\), \(v=8/7\) and
\[
 F=1+zb/8,\quad I=v/(1-vz),\quad C=1/3+zb/16,\quad
 W=vz+\sum_{j=2}^{8}\frac{v^j z^j}{8j},\quad
 L=.56+\sum_{j=1}^{8}(2/j+2/7)v^jz^j .
\]
They bound \(f,f^{-1},c,\Delta Q,\partial_M Q-2\log r\), respectively, with \(2\log r\) subtracted **only from the constant coefficient** at the expansion point. Indeed \(1/r\) has absolute coefficients at most those of \(b\), \(f^{-1}=1+h/(r-h)\), and \(J\)'s logarithm gives the displayed \(1/j\) factors. The rational correction \(-2h/(r-h)\) in \(\partial_M J\) costs \(2v^j/7\). The coefficient \(b^k/r^k\) majorizes radius power \(r^{-k}\) with its derivatives at the given base radius \(r\).

For derivatives in the initial label \(\rho=J^{-1}(Q)\), define \(\mathcal L=F\,d/dz\),
\[
 d_j=[z^0]\mathcal L^j b,\qquad
 w_j=[z^0]\mathcal L^j\{Fb(L+2\log2)\}.
\]
These bound \(a^{(j)}(Q)\) and \(\partial_M a^{(j)}(Q)\) at fixed \(Q\), for \(j\le8\) and \(j\le7\) respectively. Indeed \(\partial_Q=f(\rho)\partial_\rho\), \(\partial_M a=-f(\rho)A_0'(\rho)\partial_M J(\rho)\), and \(\rho\le2\) wherever the data are nonzero. Eight Taylor orders suffice before applying \(\mathcal L\). Define, through degree six,
\[
 E_p=\sum_{j=0}^6 d_{p+j}W^j/j!\quad(p=0,1,2),\qquad
 T_p=\sum_{j=0}^6 w_{p+j}W^j/j!+E_{p+1}(L+2\log r)\quad(p=0,1).
\]
These bound the radial Taylor coefficients of \(a^{(p)}(Q)\) and of its mass derivative **at fixed spatial coordinates**.

Uniform bounds for the cubic and quartic coefficient vectors in (1), and their mass derivatives, are
\[
 c_*=CI^2,\quad d_*=I/6,\qquad \dot c_*=bI^2+4bCI^3,\quad
 \dot d_*=bI^2 .
\]
For example \(\partial_M f^{-2}=4f^{-3}/r\) and \(\partial_M(1-3h/r)=-6/r\). Dropping an extra \(1/r\le1\) from the quartic terms, after factoring out \(r^{-3}\) the single and mass derivative majorants are
\[
 \begin{split}
 H&=b^3 c_* E_0E_1+b^4d_*E_0^2,\\
 H_0+H_1\log r
 &= b^3[\dot c_*E_0E_1+c_*(T_0E_1+E_0T_1)]
   +b^4[\dot d_* E_0^2+2d_*E_0T_0].
 \end{split}
\]

To convert to Cartesian coefficients use \(U=1-\sqrt{1-2z-z^2}\), \(N=(1+z)b(U)\). For a formal spatial increment \(h_x\), replace \(z\) by the sum of the three formal coordinate increments in a nonnegative majorant. Expand
\[
 |x+h_x|-r=r\left(\sqrt{1+2n\cdot h_x/r+|h_x|^2/r^2}-1\right).
\]
In each binomial term the exterior \(r\) is canceled by at least one inverse \(r\). The absolute binomial coefficients give precisely the bound \(U\). Thus the shifted \(n_i\) is bounded by \(N\) and the angular reconstruction costs at most \(1+2N^2\). At order \(j\), a coefficient of \(z^j\) contributes \(j!/\alpha!\) times that coefficient to a multivariate monomial of degree \(\alpha\), so a derivative costs \(j!\). Hence put
\[
 \mathcal B(G)=4\left(\sum_{j=0}^6\binom{j+2}{2}
        \big(j![z^j](1+2N^2)G(U)\big)^2\right)^{1/2}.
\]
The factor 4 is \(\sqrt{16}\), and \(\binom{j+2}{2}\) counts multi-indices. This bounds the pointwise square sum of the differentiated entries after restoring \(r^{-3}\), using the triangle inequality for the two mass terms.

On the free shell, \(J(1)\le Q\le J(2)\), so its radial width is at most \(8/7\) and \(t/2\le r\le 2t\). Even \(r/(1+t)>3/4\) follows from \(J\le(9/8)r\) and \(J(1)>7/8\), so the radial cutoff is one throughout the support. Integrating \(r^{-6}\,4\pi r^2dr\) and taking the square root costs at most \(\sigma t^{-2}\) with \(\sigma=4\sqrt{4\pi(8/7)}\). Extending the positive scalar majorant down to \(t=1\) gives the two constants
\[
 \sigma\mathcal B(H),\qquad
 \sigma\big[\mathcal B(H_0)+(1+\log2)\mathcal B(H_1)\big],
\]
enclosed in rows 22 and 23 of the ledger. This proves (5).

## 4. Verification and scope

[ledger.tsv](cert/ledger.tsv) gives a key, integer \(n\), and exponent 192. Each exact quantity is strictly between \((n-1)2^{-192}\) and \((n+1)2^{-192}\). The code uses integer inputs and Arb operations at **256 and 512 bits**. Rounding the midpoint only proposes an integer. Arb must then prove both strict inequalities for the entire ball before writing the row.

| Rows | Meaning |
|---|---|
| 1–9 | Optical Jacobian, delay, flat remainder and the initial-label connection example in §1 |
| 10–17 | Exterior potential derivative, Volterra operator, profile estimates and fixed-state defect in §2 |
| 18–23 | \(\mathcal B(H),\mathcal B(H_0),\mathcal B(H_1),\sigma\) and the two free-term bounds of §3 |
| 24–30 | Upper \(g\), factors in \(b_r,b_{rr},LH,LH_r\) and the improved bootstrap ratios in [GLOBAL](GLOBAL.md) at \(x=1/256\). The last two ratios are below 0.130 and 0.311 |
| 31–38 | \(V_{80}\), critical ball radius \(\sqrt{3/V_{80}}\), radius-three compactness and bare mass bounds, the endpoints of the increasing \(H_0(p)\) on \([20,25]\), and \(3H_0(20)-1\) |
| 39–43 | \(V_8,(3/2)^2V_8-1,(3/8)\sqrt{3/2}\log10,\sqrt{3/2}(\log80-\pi/2),\sqrt{2\pi}\) for the wall and cutoff arguments in [SEED](SEED.md) |
| 44–46 | \(b=\sqrt{101/3}\exp(-60)\), \(2(1-b)\) and \((6/7-b)/(8\cdot101^2)-b>10^{-5}\) for the protected light cone |
| 47–49 | Enclosed mass coefficient, derivative lower bound and fourth-order defect lower bound on \([2.95,2.96]\) in [the coupled test](BREAKER.md) |
| 50–52 | \(H_0\) cap, sample momentum cap and forced decrement less the starting allowance for the unrestricted homogeneous argument in [SEED](SEED.md) §2 |
| 53–55 | The §5 high-curvature light distance margin exceeds \(0.79\sigma\). For the illustrative component cutoff \(B=1\), \(Z(R+t\sigma/100)/\sigma\) has opposite signs at \(t=19,21\). Arb uses the factored difference of cubes and Decimal checks the original polynomial. |

The joint derivative cutoff also passes the stronger test
\(\sqrt{3/2}\log80-\sqrt3\pi/2>\sqrt{2\pi}\) in both the driver and the independent checker.

The ledger is checked independently by cert/check.py. The release includes the scalar engine and numerical evidence. Geometric identities, estimates and admissibility of the sequences rely on the written proofs.
