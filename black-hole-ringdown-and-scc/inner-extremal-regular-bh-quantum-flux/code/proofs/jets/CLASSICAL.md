# Which horizon, which field, which derivative?

Use geometrized units and areal radius. Away from the center let
\[
 ds^2=-N^2 f\,dv^2+2N\,dv\,dr+r^2d\Omega^2,\quad
 F=N f,\quad x=r-a,\quad F=c x^p+O(x^{p+1}),\quad c\ne0 .
\]
Assume smooth coefficients, \(N>0\) finite, \(N(\infty)=1\). Surface gravity in this normalization is \(F'(a)/2\) with sign. Use \(N=1\) for the numerical examples, junction equations and quantum calculations. Infinite order, a zero of the lapse itself, and a throat where areal radius ceases to be a coordinate require new analyses.

With a static regular point center and static infinity the sign starts and ends positive. A trapped interval just outside its inner boundary has \(f<0\). Its boundary against a static core must have **odd** order and negative leading coefficient. A quadratic minimum with \(f''=2\kappa_2>0\) has two static sides. A negative even-order coefficient allows a trapped side but gives another trapped side across the root. Such a horizon could occur in a more complicated geometry. Only \(p=3\) among the three requested orders can directly delimit the static core. This distinction also applies to a metric labeled LQG or asymptotic safety if it satisfies the same hypotheses.

## Massless minimally coupled probe in four dimensions

Write a mode of the physical scalar as \(\psi(v,r)Y_{\ell m}\), put \(\chi=r\psi\), \(L=\ell(\ell+1)\), and let \(J_k=\partial_r^k\chi(v,a)/k!\). The divergence form of the wave equation, multiplied by \(Nr^2\), gives
\[
 2r\,\partial_v\chi'+(r^2 F\psi')'-NL\psi=0,\qquad
 2\partial_v\chi'+(F\chi')'-P\chi=0,\quad
 P=F'/r+NL/r^2 .
\]
Primes hold \(v\) fixed. If subscripts on \(F,P\) denote Taylor coefficients, equating powers of \(x^{k-1}\) gives the finite identity
\[
 \dot J_k=\sum_{i=0}^{k-1}M_{ki}J_i,\qquad
 M_{ki}=\frac{P_{k-1-i}-ki F_{k+1-i}}{2k},\quad k\ge1. \tag{1}
\]
There is no convergence assumption for an infinite Taylor series. Each result uses only sufficiently many derivatives. In particular \(\dot J_0\) is free in the local characteristic equations. Smooth data can be specified locally on two transverse null surfaces with matching corner values. This does not prescribe scattering data at infinity.

### Exact classification of constant-coefficient linear finite-jet charges

Here \(p\ge2\). At a simple zero the term \(F_1\) couples the equation for \(J_k\) to \(J_k\) itself, so the strictly lower triangular form (1) would require an extra diagonal entry \(-k F_1/2\).

For a charge \(H=\sum_{j=1}^k h_jJ_j\), \(h_k=1\), cancellation of \(J_{k-1}\) requires
\[
 NL/a^2\big|_a=k(k-1)F_2 . \tag{2}
\]
A term in \(J_0\) alone would introduce the free derivative. For \(p=2\) and a resonant \(k\), all lower pivots are nonzero. Determine \(h_{i+1}=-\sum_{j=i+2}^k h_j M_{ji}/M_{i+1,i}\) in descending order \(i=k-2,\ldots,0\). This gives a conserved \(H_\ell\) and proves necessity and sufficiency in this class. If \(J_0,\ldots,J_{k-1}\to0\), then \(J_k\to H_\ell\) and \(J_{k+1}/v\to -k F_2 H_\ell/(k+1)\). Further powers follow by integrating (1), with nonzero successive pivots. For \(p>2,\ell>0\) every pivot is nonzero and **no such charge exists**. For example \(2\dot J_1=N(a)LJ_0/a^2\). The integration constant in \(J_1\) matters even when \(J_0\) decays rapidly. Global data may select it to cancel the time integral. This is compatible with the higher-mode decay experiments in [Agrawal et al.](https://arxiv.org/pdf/2604.15260).

For the s-wave, (1) becomes strictly delayed by \(p-1\) indices. Exactly \(J_1,\ldots,J_{p-1}\) span the charges, since for \(k\ge p\) the last nonzero column is \(i=k-p+1\) with entry \(-ic/2\). Thus
\[
 H=J_1=\partial_r(r\psi)|_a,\qquad
 \dot J_p=-\frac c2(H-J_0/a). \tag{3}
\]
For \(J_0=o(1)\), \(H\ne0\), define \(k_m=1+m(p-1)\). Then
\[
 J_k=O(v^{\lfloor(k-1)/(p-1)\rfloor})\ (k\ge1),\qquad
 \lim_{v\to\infty}J_{k_m}/v^m
 = C_m=\frac{H(-c/2)^m}{m!}\prod_{j=0}^{m-1}(1+j(p-1)).
 \tag{4}
\]
Induct over \(k\) in (1). Its highest source has one less possible power. At \(k=k_{m+1}\) every source below \(J_{k_m}\) is \(o(v^m)\), including the decaying \(J_0\) for \(m=0\). Integrate to get \(C_{m+1}=-ck_m C_m/[2(m+1)]\). Division by \(a+x\) leaves the first member of each block unique at its power. In particular
\[
 \partial_r^{k_m}\psi\sim k_m! C_m v^m/a,\qquad
 \partial_r^p\psi/v\longrightarrow -p!cH/(2a).
\]
The remaining members only have an upper bound without testing their coefficients. For instance \(J_2\) may vanish identically at a triple root. A constant physical field has \(H=J_0/a\) and zero growth. Equation (4) refines the use of the known staircase by isolating compulsory coefficients.

If \(J_0\sim A v^{-q_\psi}\), \(q_\psi>0\), subtract \(-cHv/2\) from \(J_p\). The remainder is asymptotic to \(cA v^{1-q_\psi}/[2a(1-q_\psi)]\) below one, \(cA\log v/(2a)\) at one, and approaches a data-dependent constant above one with the same power correction. This follows by sandwiching the integrated error on a late interval, or integrating from infinity in the last case. With zero charge these distinctions can determine the first growth. Other charges and integration constants can dominate later members. There is no single power determined by \(p,q_\psi\) for arbitrary data.

### What energy actually does

On the finite-\(v\) ingoing chart the generator is \(K=\partial_v\), affine on the degenerate horizon. With \(Z=-N(a)^{-1}\partial_r\), \(K\cdot Z=-1\), both are parallel along \(K\) there. For an angle-independent field with its constant harmonic absorbed,
\[
 T_{KK}=T_{vv}=\dot J_0^2/a^2,\qquad
 T_{ZZ}=(H-J_0/a)^2/(a^2 N(a)^2),\qquad T_{KZ}=0.
\]
Thus the unit observer with instantaneous velocity \((K+Z)/\sqrt2\) measures half their sum. For a differentiable tail with \(\dot J_0\sim-q_\psi A v^{-q_\psi-1}\), \(T_{vv}\sim q_\psi^2 A^2 v^{-2q_\psi-2}/a^2\). Decay of a function alone need not give this derivative estimate. Higher radial derivatives grow while this measured density stays bounded. The static background has \(R_{KK}=0\). If the field is coupled through Einstein's equation its contribution to \(R_{KK}\) is \(8\pi G T_{KK}\), evaluated in the actual metric. No evolved metric is obtained by substituting the test field. A nonminimal coupling, higher-derivative operator, metric perturbation or different observer can change this test.

The **other limit** uses a fixed outgoing ray, \(dr/dv=F/2\). For \(N=1\), \(r\) is affine on it up to sign and scale. On the attracting side \(F\sim-2B x^p,\ B>0,\ x>0\), let
\[
 h=1/(p-1),\quad s=p/(p-1),\quad x\sim (h/B)^h v^{-h}.
\]
This follows by differentiating \(x^{1-p}\). The affine boost \(|dv/dx|=2/|F|\asymp v^s\). A double-null ingoing component \(T_{vv}|_u\sim A v^{-q_F}\) gives \(T_{xx}|_u\asymp v^{2s-q_F}\) in magnitude for nonzero \(A\). For \(q_F=2s\) it has a finite nonzero limit. This concerns a different component and approach from (3). An even minimum can be approached from \(x<0\) with the appropriate signed coordinate. At a simple inner root \(f'=-2\kappa\) the boost is exponential with rate \(\kappa\), the flux multiplier has rate \(2\kappa\).

## Controls and benchmark definitions

All radii at the tested horizon equal 1. Put \(x=r-1\), \(d=F_{p+1}/c\). The last column is for \(H=1,J_0=o(1)\). The invariant for \(N=1\) is \(K_{\rm Riem}=f''^2+4(f'/r)^2+4[(1-f)/r^2]^2\).

| Lapse | Order | \(c\) | \(d\) | \(K_{\rm Riem}(1)\) | \(\lim J_p/v\) |
|---|---:|---:|---:|---:|---:|
| extremal RN \(x^2/r^2\) | 2 | 1 | −2 | 8 | −1/2 |
| Hayward \(1-3r^2/(2r^3+1)\) | 2 | 1 | −4/3 | 8 | −1/2 |
| Bardeen \(1-r^2[3/(2r^2+1)]^{3/2}\) | 2 | 2/3 | −11/9 | 52/9 | −1/3 |
| Dymnikova below | 2 | 1.85572054 | −1.03160612 | 17.77479492 | −0.92786027 |
| IE4 | 3 | −1/4 | −3 | 4 | 1/8 |
| IE8 | 3 | −3/16 | −17/6 | 4 | 3/32 |
| \(x^4/[x^4+r^2(1+2r)]\) | 4 | 1/3 | −8/3 | 4 | −1/6 |

Dymnikova here has \(f=1-(1-e^{-zr^3})/[r(1-e^{-z})]\), where \(e^z=1+3z,\ z>1\). Strict convexity and opposite bracket signs isolate the root. The standard three core models above are tuned to **mergers**. The quartic is a local degeneracy control with a regular-curvature center. RN has a singular center. The two IE lapses use the rational family of [Carballo-Rubio et al.](https://arxiv.org/pdf/2205.13556),
\[
 P_*=x^3(r-4),\quad f=P_*/[P_*+r^2(8r+\beta)],\qquad \beta=4,8 .
\]
The denominator is \(r^4+r^3+(15+\beta)r^2-13r+4>0\) for \(r\ge0\). Both have \(1-f\sim \beta r^2/4\) at zero, with no assertion of an analytic Cartesian center. Altering the central geometry away from the horizon cannot change the local charge identity if the jets are preserved. It can affect the data and the global state.

For extremal RN with radius \(a\), \(r^2F=(r-a)^2\). Differentiate the first wave equation \(\ell\) times at the horizon. The spatial term gives \(\ell(\ell+1)\partial_r^\ell\psi\) and cancels the angular term. Hence \(\partial_v[a\partial_r^{\ell+1}\chi+\ell\partial_r^\ell\chi]=0\). With the lower-jet decay above, the next derivative of \(\chi\) grows with slope \(-(\ell+1)H_\ell^{\rm RN}/a^3\) in this normalization. In particular at \(a=1,\ell=0\), \(\partial_r^2\chi/v\to-H\). The numerical check contracts every column of (1) for \(\ell=0,\ldots,12\), clearing denominators before testing exact zeros.
