# A minimizing-hull jump and two Kerr checks

## 1. Explicit nonround slice

Take time-symmetric data $K=0$ on $s\ge0$. Put $u=s/4$, $S=\sin^2\theta$, and for $0\le s\le12$ set
\[
 f=1+.04(u^4/4-5u^3/3+3u^2),\qquad
 b=.02\exp[-1/(1-(s/11)^2)]\quad(s<11),
\]
with $b=0$ thereafter. Use
\[
 g=ds^2+f^2(e^{2bS}d\theta^2+e^{-2bS}S\,d\phi^2).
\]
The pole expansions are smooth. Area is $4\pi f^2$, $H=2f'/f$ and $x^2=S e^{-2bS}$ on each slice. On $12\le s\le12.1$ extend $f$ by
\[
 f''=\chi f_{\rm poly}''+(1-\chi)(1-f'^2)/(2f),
\]
where $\chi$ decreases smoothly from one to zero, flat at both ends, and is zero afterwards. One choice is $\chi=B(12.1-s)/(B(12.1-s)+B(s-12))$ with $B(t)=e^{-1/t}$ for positive $t$, zero otherwise. The end is an increasing spatial Schwarzschild end.

For clarity, the unit-area-radius angular metric has Gauss curvature
$k=e^{-2bS}(1-2bS+4b\cos^2\theta(2-2bS))>.92$.
The scalar curvature is $2(k-f'^2-2ff'')/f^2-2(b'S)^2$. On the polynomial portion $1\le f<1.11$, $|f'|\le.03$, $f''\le.015$, $|b'|<.004$ (maximize $z^2 e^{-z}$ for $z\ge1$). The transition has $0\le f'\le.05$, $f<1.11$ by integration up to first exit, and $0<f_{\rm poly}''<.02$. Thus $R_g\ge0$ throughout. This is a matter example with several minimal coordinate spheres. The starting sphere is minimizing and minimal but is not outermost. It tests the jump calculation outside the vacuum theorem's precise boundary class.

## 2. Why it jumps

Let $p(s)=\min_{z\ge s} f(z)$. Since $f'=u(u-2)(u-3)/100$ and $f-1.09=(u-3)^2(3u^2-2u-3)/300$, $p$ agrees with $f$ except for the plateau $[s_-,12]$, $s_-=4(1+\sqrt{10})/3$. The proper arrival time $U=2\log p$ is a weak IMCF solution. Indeed $Y=(p/f)^2\partial_s$ has norm at most one, saturates the normal on the moving leaves, and satisfies
\[
 \operatorname{div}Y=(p^2)'/f^2=|\nabla U|,\qquad
 Y\cdot\nabla U=|\nabla U|
\]
a.e. and distributionally for the divergence, since $Y$ is continuous across the seams. Integration against compactly supported changes of $U$ proves the variational minimizing inequality by $|\nabla v|\ge Y\cdot\nabla v$. Equivalently, on the plateau flux through any enclosing surface is at least the old area, with the new sphere at 12 attaining equality. Outside 12 divergence is positive, so an equal-area enlargement cannot extend beyond it. This is an actual strictly minimizing hull jump with a skipped open region. The proof covers nonsymmetric competitors.

For $h=(1+x^2)^{-1}$ and unnormalized $Q_{\rm raw}=\int hH^2dA$, one has $Q_{\rm raw}=16\pi f'^2\int_0^1 h\,d\mu$ for $\mu=\cos\theta$. At $t_*=2\log(1.09)$ the right value vanishes, and the left is positive. The Hawking mass increase is $1.09 f'(s_-)^2/2$. Because $b(s_-)>0=b(12)$, $\langle x^2\rangle$ increases.

| Quantity | Arb value rounded for display |
|---|---:|
| $s_-$ | 5.54970354689117 |
| $t_*$ | 0.172355392482105 |
| $Q_{\rm raw}^-$ | 0.00589998033456139 |
| $Q_{\rm raw}^+$ | 0 |
| Change in $m_H$ | +0.000102370007850856 |
| Change in $\langle x^2\rangle$ | +0.00555301325512794 |

[Arb/Acb](../src/constants.py) integrates the analytic angular integrand with ball arguments. Independently, [C++](../numerics/test.cpp) computes the discrete suffix minimum on $[0,12]$, detects the plateau, bisects its left edge and uses midpoint angular quadrature. The finite-volume residual is the sum over cells of $|\Delta(2\log p)-\Delta(p^2)/f_{\rm mid}^2|$.

| Cells | Unrefined last moving grid point | Residual | $Q_{\rm raw}^-$ after bisection |
|---:|---:|---:|---:|
| 1,024 | 5.54296875 | $3.32\,10^{-8}$ | .00589997958421 |
| 8,192 | 5.548828125 | $5.17\,10^{-10}$ | .00589998032284 |
| 65,536 | 5.549560546875 | $8.20\,10^{-12}$ | .00589998033438 |

This calculation resolves the exact weak solution via its calibration. It does not simulate the sequence of elliptic regularizations or measure their limiting defect.

## 3. Kerr at Boyer–Lindquist time zero

For Kerr with mass $M$, $a=J/M$, $r_+=M+\sqrt{M^2-a^2}$, $R^2=r_+^2+a^2=2Mr_+$. Therefore
\[
 m^2=1/4+j^2,\qquad
 (m-1/2)/j^2=1/(m+1/2),\qquad |J|/M^2=j/m^2 .
\]
For the quotient take $j>0$ and use a limit at zero. The exact linear coefficient approaches 1 at zero and $2(\sqrt2-1)$ at extremality. Extremality is a limiting comparison with a cylindrical end. The quadratic gap to .6401 is $.3599j^2$. The [ball transcript](../logs/studio.constants) checks the gaps at ten spins. For nine subextremal samples the area residual ball contains zero. At $j=.5$ the spin ball contains one for $\chi=|J|/M^2$. These are consistency checks. The analytic identity follows from $2Mr_+=R^2$.

For an independent first-variation check use $M=1$, $\Sigma=r^2+a^2\mu^2$, $\Delta=r^2-2r+a^2$, $P=(r^2+a^2)^2-a^2\Delta(1-\mu^2)$. The spatial diagonal is $(\Sigma/\Delta,\Sigma,P(1-\mu^2)/\Sigma)$ in $(r,\theta,\phi)$. On a coordinate sphere $H=\sqrt{\Delta/\Sigma}P_r/(2P)$, so the first-order IMCF graph is $r+\tau\,2P/P_r$. The code takes the divergence of its exact unit normal and differences $\int H^2/(1+\lambda^2e^{-\tau})$ at $\tau=\pm10^{-4}$. This weight uses unit reference length. On the other side it computes (W3) with equality using (W1) and the vacuum scalar curvature
\[
 R_g=\frac{\lambda^2}{2\alpha^2\Sigma}
       \big(\Delta\omega_r^2+(1-\mu^2)\omega_\mu^2\big),\quad
 \alpha^2=\Sigma\Delta/P,\quad\omega=-2ar/P .
\]
This follows from the stationary shift $K_{i\phi}=\lambda^2\partial_i\omega/(2\alpha)$. The same shift gives a separate Komar flux check. At $r=r_++0.35$ the 65,536-cell errors for $a=.2,.9,.999$ are $4.54,4.67,5.13$ in units of $10^{-8}$. At that finest resolution the largest flux error is below $2\times10^{-11}$. The initial implementation counted only one hemisphere in the derivative term in (W1). This produced errors above 9. The corrected factor of two is explicit in the integrand. See [the full resolution study](../logs/nodec.cpp). This is an instantaneous check, with no assumption that Kerr coordinate spheres foliate by IMCF.
