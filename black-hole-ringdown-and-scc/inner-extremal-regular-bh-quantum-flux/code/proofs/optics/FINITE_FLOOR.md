# A finite lower bound at large radius ratios

The first argument gives a convenient round lower bound. The last subsection retains enough margin for the larger constant in the paper.

Can one give a uniform quantitative lower bound? For the specific \(2M=b,\ d=4\) family in [SPECTRUM](SPECTRUM.md), with \(r_-=1\), the answer for the matched monopole is yes. This is a conservative analytic bound, independent of both the quadrature and the asymptotic equivalent.

For \(b\ge10^8,\ L=\log b\), define
\[
 I=[1/(40\sqrt L),\,1/(5\sqrt L)].
\]
Then throughout I,
\[
 \frac{\omega N}{b}>0.00033,\qquad
 \boxed{a_0>\frac{7\times10^{-7}\,b}{\sqrt{\log b}}}.
\]
The entire band lies above \(5\kappa_+\). The small constant permits elementary estimates uniform in b and the exterior phase. [verify.py](../../verify.py) checks the scalar inequalities with rational arithmetic. The transfer argument below is a written proof.

## A growing real solution

Use the real transfer in [SCALING](SCALING.md) with \(Y=(Z,H)\), \(y=\log r,\ \alpha=\omega/w,\ w=-f/r,\ R=\sqrt{b/\omega}\). Write \(h=(1-1/r)^{-1}\). Exactly,
\[
 \alpha=\frac{\omega D+(r/R)^2}{1-r/b},
 \qquad D=h+h^2+(1+4/b)h^3.
\]
For \(2\le r\le R\), \(D\le3+23/r\). Indeed \(r(h+h^2+h^3-3)=h(3+2h+h^2)\le22\), and \(4rh^3/b\) need not be small all the way to b. We use this bound **only for \(2\le r\le R\)**, where \(4rh^3/b\le32R/b<1\). Everywhere beyond 2 the Euler derivative of D has modulus at most \(69/r\).

To check the scales, \(L>18\), \(\omega<0.048,\ R>40000,\ R/b<0.002\) and \(\log R\le0.65L\). The function \(b/\sqrt L\) increases here, and \(18<\log(10^8)<19\). Use \(\sqrt{19}<4.36\) at the lower endpoint to obtain \(R/b\le\sqrt{40\sqrt L/b}<0.002\) and \(b\omega>10^8/(40\cdot4.36)\). The last inequality follows from \(40\sqrt L<e^{0.3L}\) at 18 and monotonicity of the ratio. In particular on \([2,R]\),
\[
 \alpha\le1.01\{\omega(3+23/r)+(r/R)^2\}.
\]

Launch the unit vector \((1,0)\) at 2. Until \(t=H/Z\) first reaches 1 we have
\[
 Z_y/Z=1-\alpha t,\qquad t_y=\alpha(1+t^2)-2t,\qquad
 0\le t(r)\le2\int_2^r (s/r)^2\alpha(s)\,d\log s.
\]
Here positivity of Z continues while t stays bounded, and the vector field at \(t=0\) points inward. Up to 64 the supremum of \(\alpha\) is below 0.71. From 64 through R the integral is bounded by
\(1.01\{\omega(3+46/r)+(r/R)^2/2\}<0.69\).
Thus the stopping condition never occurs. The kernel \(2e^{-2s}\mathbf1_{s\ge0}\) has unit mass on the half-line and mass at most one on the truncated interval. Applying \(2uv\le u^2+v^2\) under this integral in the two orders gives \(\int\alpha t\,dy\le\int\alpha^2dy\). By integrating the upper polynomial,
\[
 \int_2^R\alpha^2 d\log r
 \le 1.01^2\left[(9\log R+136)\omega^2+(3+46/R)\omega+1/4\right]<1.
\]
The 136 bounds \(6\cdot23/2+23^2/8\). Use \(L\omega^2\le1/25\). Therefore \(Z(R)\ge R/(2e)\).

## The far end cannot erase this growth

The transfer and its inverse from 1 to 2 each have norm at most 2, ignoring endpoint rotations. Between R and \(\sqrt2 R\) the loss factor is at worst \(\sqrt2\). Beyond \(\sqrt2 R\), \(k=1/\alpha\le1/2\) decreases to zero since \(2(r/R)^2>69\omega/r\). Put \(F=Z^2+H^2-2kZH\). Then
\[
 F_y=-2k_y ZH\ \ge\ k_y F/(1+k),
\]
since \(F+2(1+k)ZH=(Z+H)^2\). Thus the ratio of final to initial **squared** norm on this last part is at least \((1-k_{\rm in})/(1+k_{\rm in})\ge1/3\). All statements can first be made between finite endpoints and then passed to the limit, because phase removal leaves an integrable matrix.

It follows that the top singular value S of the full transfer satisfies \(S\ge R/(4e\sqrt6)>0.037R\). In fact the inverse image of our launch vector costs at most 2 in norm. The transfer is real of determinant one, so the two singular values are S and \(1/S\). Applying it to \((1,i)\) gives squared norm \(S^2+S^{-2}=2+4|B|^2\). Hence \(|B|=(S-1/S)/2>0.0184R\). Also \(|A|<2|B|\), \(\kappa_+<1/(2b)\) and \(e^{-\pi\omega/\kappa_+}<10^{-4}\). The reverse triangle inequality with \(|\rho|\le1\) now gives the pointwise claim. The interval length is \(7/(40\sqrt L)\). Division by \(8\pi^2\) proves the flux floor.


## Sharpening the constant to \(9\times10^{-7}\)

Use the same band \(1/40\le u=\omega\sqrt L\le1/5\). For \(h=(1-1/r)^{-1}\) one has the exact identity
\[
 \alpha=\frac{\omega D_h+(r/R)^2}{1-r/b},\qquad D_h=h+h^2+(1+4/b)h^3.
\]
On \(2\le r\le R\) use \(r(h+h^2+h^3-3)\le22,\ 4rh^3/b\le32R/b<1\). On the whole interval beyond 2 use \(|(D_h)_y|\le(68+192/b)/r<69/r\). The first inequality is needed only up to R. All scale tests are monotone at the endpoint because \(b/\sqrt L\) increases, \(1/\sqrt L\) decreases and \(e^{0.3L}/\sqrt L\) increases. The last gives \(\log R\le0.65L\) by a check at 18.

Use \(18<\log(10^8)<19\) and \(4.36^2>19\). This closes both the \(R/b\) and temperature estimates. The rational check uses a positive exponential partial sum.

Launch \((1,0)\) at 2 in the unnormalized system. Before \(t=H/Z\) first reaches 1, positivity of Z follows from the linear equation for \(\log Z\) and \(t=0\) points inward. The inequality \(t_y+2t\le2\alpha\) and the kernel \(2e^{-2y}\mathbf1_{y\ge0}\) yield the two continuation bounds. The kernel mass is at most one when truncated. The \(L^2\) contraction of convolution on zero extensions yields \(\int\alpha t\le\int\alpha^2\). Put \(W=1/(5\sqrt{\log 10^8}),\ R_0=\sqrt{10^8/W},\ a=(1-\sqrt{40\sqrt{\log 10^8}/10^8})^{-1}\). We use the following outward bounds, holding uniformly.

| Estimate | Bound |
|---|---:|
| \(R/b\), \(R\) | \(<0.001311,\ >46324\) |
| \(t\) up to 64 by \(a[W(3+23/2)+(64/R_0)^2]\) | \(<0.67658\) |
| \(t\) from 64 to R by \(a[W(3+46/64)+1/2]\) | \(<0.67418\) |
| Loss \(I=a^2[9(0.65)/25+136W^2+(3+46/R_0)W+1/4]\) | \(<0.92158\) |
| \(S/R\ge e^{-I}/(4\sqrt6)\), \(|B|/R\) | \(>0.04060,\ >0.02030\) |

In the last line the factors in the denominator are the launch at 2, inverse entrance cost 2, middle loss \(\sqrt2\) and exit loss \(\sqrt3\). Indeed \(Z(R)\ge R e^{-I}/2\). Beyond \(\sqrt2 R\) the derivative estimate above gives \(k_y\le0\) and \(k\le1/2\) for \(k=1/\alpha\). For real data the identity \(F+2(1+k)ZH=(Z+H)^2\) yields \(F_y\ge k_y F/(1+k)\). The companion square with the minus sign gives \(F_y\le-k_y F/(1-k)\). Integration gives the asserted two squared-norm factors. The transfer has determinant one, so \(|B|=(S-1/S)/2\). Finally \(q=e^{-\pi\omega/\kappa_+}\le e^{-2\pi b\omega}<10^{-4}\), \(|A|<2|B|\), and
\[
 \omega N/b\ge(1-2q)^2(|B|/R)^2.
\]
Even \(0.02030^2(1-2\cdot10^{-4})^2\,7/(320\pi^2)>9\cdot10^{-7}\). The band length contributes \(7/(40\sqrt L)\). This establishes the stated stronger floor without assuming an exterior phase or an onset rate for the asymptotic formula. The stronger constant is a lower bound, with no optimality claim.
