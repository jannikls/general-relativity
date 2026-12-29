# A direct moment enclosure of the two quartic residues

The [new implementation](moments.cpp) evaluates moments of the unknown Borel transform. It uses no adjoint, residue value, inherited polynomial coefficients, or source-code patch for the second force law. It shares the defining Borel equation, the split at half the singularity, the low-series contraction estimate and [generic Arb wrappers](arb_core.hpp) with the earlier method. The two laws are runtime inputs to the same executable.

| Law | Enclosure of \(10^{40}K_2\) |
|---|---|
| [Displayed](records/displayed.tsv) | [2244894764835085360592587007385570690985,2244894764835085360592587007385570690986] |
| [Shifted](records/shifted.tsv) | [53403803589883546373097208065119999068,53403803589883546373097208065119999069] |

The independent forward records enclose the same positive coefficients each inside the two adjoint intervals for its own law. See [scope and reproduction](../README.md) for the distinction between historical comparisons and the runnable forward calculation.

The primary numerical outputs are the last four fields of each record.

## 1. Analytic inputs and the low germ

Use the real cosine normalization of the quartic calculation in the article (Sections VI A–C) and write \(k=\sqrt3,\ a=k/2,\ d=a^2=3/4\). Norms are Wiener norms. At the numerical level a nonzero frequency is represented by two equal complex Fourier coefficients, so its contribution to the norm is twice the absolute value of either coefficient. Denote the cosine projection to frequency two by \(\Pi\). Set \(D_n(t)=t^2+1-n^2\) and
\[
 Q=H*H,\qquad D H=bQ+cH*Q,\qquad M=2bH+3cQ .
\]
Here \(*\) integrates over the interval from zero to its argument. Capitalized rows \(H_i,Q_i,M_i\) below are Taylor coefficients at zero in the variable \(t/a\). The convolution weight is
\[
 \beta_{ip}=a\frac{i!p!}{(i+p+1)!}.
\]

The implementation first works in the Laurent basis. For \(f_j\) the coefficient of \(v^{-j}\), use \(g_j=\sum_{i=1}^{j-1}f_if_{j-i}\) and \(R_j=b g_j+c\sum_{i=1}^{j-1}g_if_{j-i}\). Start with \(f_1=\sqrt{2/\lambda}\cos\tau\), \(f_0=0\), and set the translation coefficient in \(f_2\) to zero. Off the fundamental,
\[
 (1-n^2)f_{j,n}=R_{j,n}-(j-1)(j-2)f_{j-2,n}.
\]
The exact angular parity is \(n\equiv j\pmod2\), since products add the parities. The static and second cosine coefficients of \(f_2\) are \(b/\lambda,-b/(3\lambda)\). For odd \(j\ge3\), compute \(f_j,f_{j+1}\) provisionally with the fundamental of \(f_j\) zero. The change to the fundamental of \(R_{j+2}\) per unit change of this missing coefficient is \(3\lambda (2/\lambda)=6\) by the direct quadratic, induced quadratic and cubic products of Section VI B. Divide the provisional fundamental of \(R_{j+2}\) by \(j(j+1)-6\), restore \(f_j\), and recompute \(f_{j+1}\). Thus the stored \(N=1024\) rows are
\[
 H_i=a^if_{i+1}/i!,\qquad Q_i=a^ig_{i+1}/i!,\qquad 0\le i<N .
\]
Only after completing these Laurent recurrences does the code insert the Borel factors.

Each finite Fourier vector retains frequencies through 40. In a product of positive indices \(i,j\), one term goes to \(i+j\) and one to \(|i-j|\), with the latter counted twice when \(i=j\). If either index is zero only the sum index occurs. Terms above 40 contribute their full norm to a scalar error. Errors of size \(e_x,e_y\) on vectors with total bounds \(X,Y\) cost at most \(e_xY+Xe_y\), and an omitted product costs its entire norm. Every arithmetic radius is charged when taking centers. The resulting scalar error includes effects of high modes returning to low ones. A single complex coefficient of positive frequency takes at most half the norm error. The complementary divisor has inverse norm at most one.

Let \(h_0,q_0\) be prefix norm sums and
\[
 E(X,Y)=\sum_{i,j<N,\ i+j+1\ge N}\beta_{ij}\|X_i\|\|Y_j\|,\qquad
 r=10^{-54},\quad v_*=a/N .
\]
Each convolution yielding a degree at least \(N\) carries weight at most \(v_*\). For a trial \(H\)-tail of norm \(r\) or less this gives
\[
 d_Q=E(H,H)+v_*r(2h_0+r),\qquad
 d_F=b d_Q+|c|\{E(H,Q)+v_*[h_0d_Q+r(q_0+d_Q)]\}.
\]
For differences take \(l_Q=2v_*(h_0+r)\) and \(l_F=b l_Q+|c|v_*[q_0+d_Q+(h_0+r)l_Q]\). In the tail use the complementary recurrence after subtracting \(dH_{i-2}\) and the fundamental equation at degree \(i+2\) divided by \(d\). The first omitted fundamental is at degree \(N\). The last prescribed one at \(N-2\) uses nonlinear terms only through \(H_{N-1}\), by the convolution shift. Thus the closed parity ball is invariant and contracted if
\[
 d(r+\|H_{N-2}\|+\|H_{N-1}\|)+(1+1/d)d_F<r,\qquad d+(1+1/d)l_F<1 .
\]
The self-map left side divided by its radius and the Lipschitz bound in both runs are below \(0.829\). The strict inequalities persist on increasing the series radius slightly, by continuity of finite norms and the same estimates with the new radius. Consequently the germ is analytic past \(a\). The code uses full series bounds \(h=h_0+r,\ q=q_0+d_Q,\ m=\sum_{i<N}\|M_i\|+m_*\), where \(m_*=2br+3|c|d_Q\). Denote the total prefix errors plus tail bounds by \(e_H,e_Q\).

## 2. Primal identities near the pole

Set \(z=(k-t)/a\) and use \(T(z)=H(k-az)\) for \(0<z\le1\). For low restrictions extended by zero past \(a\), form
\[
 G(z)=(H^-*H^-)(k-az),\qquad W(z)=(H^-*Q^-)(k-az).
\]
In this formula \(Q^-\) means the restriction of \(Q\) itself. By splitting the convolution at \(a\), as in Section VI C, for \(U(z)=D(k-az)T(z)\) one obtains
\[
 U(z)=bG(z)+cW(z)+a\int_z^1\{cH(a(x-z))G(x)+M(a(x-z))T(x)\}\,dx. \tag{1}
\]
For the quadratic product the long factor can occur in either position. For the cubic there are three choices for the single long factor. The all-short contribution is \(W\) plus the integral with \(G\) when a pair of short arguments sums to more than \(a\).

The local estimate in Section VI C, which only needs the germ proved above and the analytic continuation argument, gives \(T=O(z^{-1})\), \((1-\Pi)T=O(1+|\log z|^2)\) and a finite limit of \(\Pi U\). For \(p\ge0\) put
\[
 G_p=\int_0^1 z^pG(z)\,dz,\quad W_p=\int_0^1 z^pW(z)\,dz,\quad
 U_p=\int_0^1 z^pU(z)\,dz,\quad J_p=\int_0^1 z^pT(z)\,dz .
\]
For \(J_0\) integrate only the complement and **define its target entry as zero**. Integration in the order \(0\le z\le x\le1\) gives exactly
\[
 \begin{split}
 U_p&=bG_p+cW_p+\sum_{i\ge0}\beta_{ip}
       \{cH_i G_{p+i+1}+M_i J_{p+i+1}\},\\
 U_{p,n}&=(4-n^2)J_{p,n}-3J_{p+1,n}+dJ_{p+2,n}.                 \tag{2}
 \end{split}
\]
Indeed the \(z\) integral of \(a z^p(x-z)^i\) is \(\beta_{ip}x^{p+i+1}\), so the change of order is absolutely integrable including \(p=0\). The factor \(4-n^2\) kills the exceptional undefined integral for \(n=2\).

At \(z=0\), \(G=W=0\) by the vanishing interval length. Since \(M_0\) is a multiple of \(\cos\tau\), \(\Pi M_0\Pi=0\). The remaining multiplier on the singular component is \(O(x-z)\) for \(z\le x\). Hence dominated convergence applies to the target in (1). The cosine coefficient of the numerator and the residue are
\[
 \mathcal N=\left[a\sum_{i\ge0}\{c H_iG_i+M_iJ_i\}\right]_{\cos2\tau},
 \qquad \operatorname{Res}=\mathcal N/(2k),\qquad K_2=\mathcal N/k .       \tag{3}
\]
Termwise integration follows from absolute summability and \(x^i\le x\) for \(i\ge1\). These formulas avoid numerical sampling of the pole itself.

## 3. Exact polynomial integration for the forcing

For each angle, reflect the entire low midpoint polynomials to \(f(x)=H(a(1-x))\) and \(g(x)=Q(a(1-x))\). Then \(G=a(f*f)\), \(W=a(f*g)\) in the variable \(z\). If \(u,v\) are the reflected power coefficient arrays, form the ordinary Cauchy product \(b_j=\sum_{r+s=j}r!u_r s!v_s\). The moment of order \(p\) is
\[
 \sum_{j=0}^{2N-2}\frac{a b_j}{(j+1)!(p+j+2)}.
\]
This is coefficient \(2N-1+p\) of the reversed array \(a b_j/(j+1)!\) multiplied by the power series with coefficients \(1/(i+1)\). The code computes these operations in 2450-bit Arb to cover cancellation in the reflected polynomials. Arithmetic error goes into the output balls.

Products have angular degree at most 80. The 162-point discrete Fourier average recovers all coefficients through 80 exactly for these polynomials, since every nonconstant exponential integrated has frequency of absolute value at most 160. Reflection pairs the samples except at 0 and \(\pi\). The code charges coefficients 41 through 80 to the norm error, adds
\[
 \frac{2ah e_H}{p+1},\qquad \frac{a(h e_Q+q e_H)}{p+1}
\]
respectively by telescoping the products on an interval of length at most one, and charges the arithmetic radii. Remaining operations use 320-bit Arb.

## 4. Certified descending recursion

Write \(P=880\) here for the first omitted moment index. Pointwise bounds for \(G,W\) and the part of (1) independent of \(T\) are
\[
 G_*=ah^2,\qquad W_*=ahq,\qquad C_*=bG_*+|c|(W_*+ah G_*).
\]
Every inverse diagonal entry is bounded by \(4/(3z)\) for \(0<z\le1\), since the target divisor has modulus \(z(3-dz)\), the fundamental divisor is at least \(3/4\), and all other moduli exceed one. Thus \(I_P=\int_0^1 z^P\|T(z)\|\,dz\), finite by Section VI C, satisfies
\[
 I_P\le\frac4{3P}(C_*+am I_P).
\]
This follows by integrating \(z^{P-1}\) to \(x\) in the ordered integral. The multiplier \(4am/(3P)\) is below one. Consequently for every \(p\ge P\),
\[
 \|J_p\|\le J_*:=\frac{4C_*}{3P-4am},\qquad
 \|U_p\|\le U_*:=\frac{C_*+am J_*}{P+1},\qquad
 \|G_p\|\le G_* /(P+1).
\]
The second bound uses (1) with \(z^p\), gaining \(x^{p+1}/(p+1)\).

Descend through \(p=P-1,\ldots,0\). At \(P-1\) all higher \(J\)'s use the crude bound just proved. At each subsequent step \(J_{p+1}\) lacks only its target. The term in (2) involving this entry has \(i=0\), so its target vanishes. Evaluate the first line provisionally with that entry zero. Recover
\[
 J_{p+1,2}=(dJ_{p+2,2}-U_{p,2})/3
\]
and restore its product with \(\beta_{0p}M_0\) before the complementary update. The code variable \(\mathrm{peak}\) starts at \(J_*\) and adds each computed norm bound, counting complements and later whole vectors separately. It therefore dominates every available moment bound. For \(i\ge N\) all needed indices are at least \(P\). Bounding \(\beta_{ip}\le a/(p+1)\), the omitted sum costs at most
\[
 a(|c|e_H G_*+m_*\mathrm{peak})/(p+1).
\]
For (3) the same estimate holds without \(1/(p+1)\).

On the complement let \(B\) be the forward shift of bounded sequences in \(p\). Invert \((4-n^2)-3B+dB^2\) as a power series. The constant term has modulus at least three. In its factorization the two geometric ratios have absolute values at most \(\eta=4/5\). For the static row the ratio modulus is \(a/2\), for the fundamental it is \(1/2\), and for all higher rows except the target it is bounded by \(a/(\sqrt8-k)<4/5\). Thus the coefficient of \(B^j\) has modulus at most \((j+1)\eta^j/3\). This absolutely summable inverse acts on the bounded sequence of true complementary moments.

For computed complementary midpoints \(X_p\) (zero beyond the cutoff), bound the norm of the residual against the second line of (2) by \(r_p\), adding the entire uncertainty in \(U_p\). For \(p\ge P\) take \(r_p=U_*\). The error bound on \(X_p\) is
\[
 \tfrac13\sum_{j\ge0}(j+1)\eta^j r_{p+j}.
\]
Two descending geometric sums compute it exactly up to outward rounding. This applies the inverse to the residual once. No estimated error on future midpoints is reinserted into the diagonal recurrence. Their uncertainties already entered the nonlinear products and the target update. All quantities used at each step are thus available by descending induction. This completes the enclosure proof via (3).

**Cutoff convention in the implementation.** At \(p=P-1\) the two complementary midpoint vectors used for the diagonal residual are zero. Only the first of those slots also stands for the ball of radius \(J_*\) used in products at *every* index at least \(P\). The other slot, \(J[P+1]\), contributes no midpoint and is never read as an error bound. At \(p=P-2\) the first recovered target is the one at \(P-1\), and its formula uses the full uncertainty at \(P\). For \(p\ge P\) the residual of the identically zero complementary midpoint sequence is bounded by \(U_*\). Thus the two geometric accumulators start at \(U_* /(1-\eta)\) and \(U_* /(1-\eta)^2\). They already include the infinite tail before the first descending update.
