# The first variation at infinity

This is an all-rank residue theorem for a specified class of solutions of the radial matching problem. It separates the local endpoint issue in the original residue argument from the global identification of the point-particle branch. The latter still needs a theorem. The extra vector residue in [TILTED.md](TILTED.md) matters to that distinction.

## Statement

Use \(s=1+h,\ n=s+1,\ k=n/s,\ p=w^2-1,\ w=x^s\), setting the mass scale to one. Use the stationary reduction with density

\[
 \sqrt\gamma\{R-k(\nabla P)^2+e^{2kP}(dA)^2/4\},
 \qquad e^{2P_0}=(w-1)/(w+1).
\]

Angular integration means normalized sphere average. Continue angular contractions by the sphere moments in \(3+h\) embedding dimensions. The four external ranks are integers at least two. Write \(W=\sum\ell_i,\ b=\sum_{B}1/\ell_i,\ N=W+1\).

Use the following hypotheses.

1. Work with the pure growing series at infinity, with no free mass, dipole, rotation or NUT data. In the variables below the single and pair coefficients after stripping their common powers are Taylor series in \(h\) through first order. This applies before angular contraction. All angular projectors and contractions used in this representation are regular. Singular subchannels may instead be removed in their entirety before applying the argument, provided the remaining action is stationary in its retained pair fields.
2. At order zero the pair solution is on the regular polynomial branch. In the physical scalar gauge below its lapse, angular scale and scalar are polynomials, with the reflection parity of the forced solution for the monopole. The angular shift with its index up is \(O(p^2)\). The magnetic radial and angular field strengths are regular at \(+1\), and respectively \(O((w+1)^2)\) and \(O((w+1)^3)\) at \(-1\). These same bounds and polynomiality apply to any retained evanescent components in the differentiated angular contractions. Tensor metric perturbations are measured relative to the background angular scale. Use a polynomial angular potential vanishing to third order at the mirror, and a radial potential vanishing to second order there.
3. Use the strong contraction with one test leg as in the restricted and independent field calculations, and the same two matching prescriptions. All equations through pair order are imposed, including the constraints. In the boundary argument use the low-mode gauge \(K=0\) for \(J=0,1\) and exclude independent low-mode integration constants as in hypothesis 1. Assume the retained angular sectors allow the stated orthogonality and boundary forms. The argument concerns formal Laurent coefficients. It needs no convergence of the mass expansion at a horizon.

For these data let \(Q_h\,dw\) be the contracted density, \(Q_0=F'\) with \(F(0)=0\), and \(a_\pm=(-W\pm b)/2\). Then
\[
 I_N'(0)=-a_+ F(1)-a_- F(-1),\qquad
 C_{\rm MS}=(1+b/W) C_{\rm sym}.
\]
Here \(I_N\) uses the \(d\log x\) convention. The factor \(1/s\) from changing coordinates has no effect on the derivative since \(I_N(0)=0\). This is an equality of coefficients including their zeros. Only divide if \(C_{\rm sym}\ne0\).

## Radial coordinates and external fields

Use lapse \(1+u\), angular metric \((1+t)\Omega\) plus the transverse traceless part, and an angular shift inside the brackets in
\[
 \gamma=p^{-h/s}\{(1+u)^2 dw^2/s^2+
 p\,g_{AB}(dn^A+V^A dw)(dn^B+V^B dw)\}.
\]
Write \(P=P_0+f\). Scale the magnetic potential to \(a=(w+1)^{h/s}A\). The radial Maxwell kinetic coefficient before this change is proportional to
\(p^{h/s}e^{2kP_0}=((w-1)/(w+1))^2(w+1)^{2h/s}\).
The new derivative on angular components is \(\partial_w-(h/s)/(w+1)\). The angular kinetic coefficient has an extra \(1/p\). Every single field now carries the same anomalous large-circle factor \(w^{-h\ell/s}\), apart from integer powers. A pair carries the product of those factors.

For an electric harmonic, the angular trace-free, momentum and radial constraint give, in order,
\[
 u=-ht/2,\quad 2kf= -spt'-hwt,\quad
 0=(\ell(\ell+s)-n)t/s-nwt'+2kf'+2ku .
\]
For example, the last relation follows by varying the lapse in the radial curvature term, whose isotropic part is \(n s\,p(w/(s p)+t'/2)^2\) at linear order after dividing the action by \(s\). The angular scalar curvature variation is \((n-1)(\ell(\ell+s)-n)t\). Thus
\[
 pt''+4wt'+(2-\nu(\nu+1))t=0,\qquad \nu=\ell/s .
\]
At zero \(t\propto P_\ell'\), \(f=-pt'/4\). The growing solution of the undifferentiated Legendre equation has even decrements from \(w^\nu\). Its recursion has no denominator zero at \(\nu=\ell\) since the indicial gap is odd. Its first variation is a polynomial plus
\(-(\ell/2)P_\ell\log p\), up to the same leading normalization. To see this, apply \(\partial_w p\partial_w-\ell(\ell+1)\) to the log product. The log-free term is \(2P_\ell+4wP_\ell'\), whose leading coefficient is \(2(2\ell+1)[w^\ell]P_\ell\). Subtracting the log term leaves a triangular polynomial inversion below degree \(\ell\). The remaining homogeneous freedom is fixed by normalization and parity at infinity. Differentiating gives a log times the original leg plus rational terms with at most simple poles. At \(w=e=\pm1\),
\[
 \operatorname{pp}_e(\dot t)=2e\,\operatorname{pp}_e(\dot f),\qquad \dot u\text{ is regular}.
\]
Here pp denotes the principal polar part after removing logs, and a dot means \(\partial_h|_0\).

For an unscaled magnetic harmonic the equation is
\[
 (w-1)A''+[2-2(w-1)/(s(w+1))]A'=
 (\ell+1)(\ell+h)A/[s^2(w+1)] .
\]
Put \(z=2/(1+w),\ \sigma=(\ell+1)/s,\ A_0=-\sigma,\ B_0=1+2/s-\sigma,\ C_0=2/s-2\sigma\).
Substitution gives \(z^{-\sigma}{}_2F_1(A_0,B_0;C_0;z)\). At zero the hypergeometric polynomial terminates at degree \(\ell-2\). The numerator has two zeros before the denominator's first zero, so the first derivative of the growing series is regular in the parameter on \(|z|<1\). At the outer endpoint the indicial exponents are \(0,-1\). The pole coefficient of the Gauss function in \(1-z\) is \(\Gamma(C_0)/(\Gamma(A_0)\Gamma(B_0))\) by Euler transformation and Gauss summation. Substitution of the pole and a logarithm in the equation gives the log coefficient by multiplying by \((A_0-1)(B_0-1)\). The regular local solution at order zero is unique up to scale and equals the external polynomial. Divide by its value at one, \((1-\ell)_{\ell-2}/(-2\ell)_{\ell-2}\), using the terminating Vandermonde sum. The three gamma arguments \(C_0,A_0-1,B_0-1\) approach \(-2\ell,-\ell-2,1-\ell\) with slopes \(2\ell,\ell+1,\ell-1\). The residues \((-1)^m/m!\) give
\[
 a_+(B)=-(\ell^2-1)/(2\ell).
\]
The scaled indicial exponents at the mirror are \(h/s,3-h/s\). At zero the polynomial has a triple zero. The first variation has a bounded log-free part there. More explicitly, the continued first variation around the outer point changes by \(2\pi i a_+\) times the polynomial. Around infinity it changes by \(-2\pi i\ell\) times the same polynomial. The two generators therefore give additive translations, fixing \(a_-=-\ell-a_+\) and excluding a second logarithm. After removing the two logs the solution is single valued, meromorphic by the regular singular equations, with at most a simple pole at the outer endpoint and none at the mirror. It has polynomial growth at infinity, hence is rational. This proves the claimed weights and bounds without assuming scalar monodromy of the pair solution.

[arbcheck.cpp](chart/arbcheck.cpp) encloses the **leading local log coefficient divided by h and the fixed limiting horizon value** on \(|h|\le2^{-100}\), ranks 2 through 64. It strips the poles using gamma recurrence. For \(|u|\le1/4\), the Taylor series of log gamma and \(\zeta(j)\le2\) give \(|\log\Gamma(1+u)|\le2|u|\). Each shifted argument here has \(|u|\le2^{-92}\). The code uses \(1\pm2^{-90}\) and 320-bit Arb arithmetic. This bound concerns the connection coefficient, not the full continued hypergeometric solution at a finite radius.

## Endpoint calculation

Discard the radial Einstein divergence before varying the action. In four dimensions the scalar and isotropic metric terms, through the orders needed with shift zero, are
\[
 {2(1+t)+2wt'+pt'^2/[2(1+t)]-4(1+t)f'-2p(1+t)f'^2\over1+u}
 +(1+u)(2-\Delta\log(1+t)-2|Df|^2).
\]
The apparent background pole has canceled. This cancellation holds also before differentiation in dimension, since the two background terms in the radial bracket give \(k(w^2-1)/p=k\). The volume and inverse factors for curvature and the scalar have \(p^{n/2} (p^{-h/s})^{s/2}=p\). Angular curvature has one inverse \(p\). Terms involving an upper-index shift have a factor \(V\) or an angular derivative thereof. In the extrinsic curvature replace the angular radial derivative by the derivative minus a Lie derivative. This introduces at worst the single factor \(w/p\) against the radial volume \(p\). The same holds for the scalar background derivative. The transverse metric enters through the regular relative angular metric and its derivatives. Thus explicit dimension derivatives of these terms have no endpoint poles. For Maxwell, a derivative of the new connection costs at most one inverse \(w+1\) times a potential. The field-strength bounds in the statement make this regular too.

The single magnetic rational variation can have derivative \(O((w-1)^{-2})\) at the outer endpoint. The radial weight there has a double zero and the angular one a simple zero. At the mirror these weights have poles of order two and three, canceled by the regular partner field strengths. No integration by parts on that leg is needed.

For the electric rational variation integrate by parts **only modulo derivatives of rational functions**, which have zero Laurent residue. Denote the linear fields by \(t,f\), the quadratic angular and potential fields by \(K,F_2\), and the quadratic lapse by \(u\). Products below mean the specified polarized coefficient, so \(h_t=(t^2/2)'\) includes both orders. At either endpoint the second-order \(pR_{ww}\) equation is
\[
 -2eK'+2eu'-\Delta u-4F_2'+2e h_t=0 .
\]
The two cubic Euler derivatives of the displayed density evaluated there are
\[
 \mathcal E_f/4=2e(tF_2'+Kf')-u't-ut'-2eu f',\qquad
 \mathcal E_t=4u f'-2et h_t+2e(t'K+K't)+2eu t'+t\Delta u .
\]
Maxwell terms vanish there by their weights. The shift terms vanish even after one radial derivative. Pair fields with two magnetic sources have \(f=\widetilde\phi-\log(1+4s_{\rm twist}^2)/4-P_0\), so the change of scalar has a double zero. Adding gives
\[
 \mathcal E_f/4+e\mathcal E_t/2=(t'+2ef')K=0
\]
by the linear constraint and \(f(e)=0\). This is the precise cancellation required by the simple poles. It is also checked in Scheme.lean. A bound on the test solution alone would miss this cancellation.

## Boundary forms and residue

Use four square-zero labels. Let \(L\) be their product coefficient in the first-derivative action with singles and pairs inserted. For each label \(i\) let \(B_i\) be the same coefficient in the sum of canonical radial momenta times fields whose label sets contain \(i\). Differentiating with respect to the scale of that label and using every pair equation gives
\(Q_i=L-\partial_w B_i\).
At order zero these are polynomials by the bounds above. The \(B_i(e)\) are independent of \(i\). Here are details for the low modes where dropping all boundary forms is unsafe.

The single contributions vanish. In the scalar variables the momenta are
\((2w+pt'/(1+t))/(1+u)\) and \(-4(1+t)(1+pf')/(1+u)\). The cubic part of the former vanishes at the ends and the latter is multiplied by a vanishing test. The magnetic momentum times the test also vanishes. The complementary polar pair contribution is
\[
 -2e u_{kl}K_{ij}-4(K_{kl}-u_{kl})F_{ij}.
\]
For \(J\ge2\) the trace-free equation forces \(u(e)=0\) (its source is a product of angular gradients of vanishing tides), and the momentum constraint gives \(F(e)=0\). For \(J=1\) use \(K=0\) and \(u=2e F\) there. For \(J=0\) use \(K=0\). The sources have equal ranks, with common radial function \(T\). Writing \(\lambda=\ell(\ell+1)\), the angular trace gives \(2u+wu'=2\lambda T^2\). Integrate the radial Ricci equation on \([0,1]\) using the reflection parity. For an electric pair the angular-scale terms integrate to a boundary term \(p(t^2/2)'\) and \(-p t'^2=-16T^2/p\). The latter is already present for magnetic sources. Hence
\[
 F(1)=(u(1)-\int_0^1u)/2-\int_0^1(pT'^2+4T^2/p)
     =(u(1)-\int_0^1u)/2+\lambda\int_0^1T^2=u(1).
\]
Here \(F\) denotes the pair potential only in this low-mode calculation. Reflection gives \(u=eF\) at both ends. Thus exchanging complementary pairs leaves the boundary term unchanged. Angular orthogonality excludes cross terms between different \(J\). Denote the common boundary value by \(B(e)\).

At infinity take the coefficient of \(1/w\) after removing the common factor \(w^{-hW/s}\). For a derivative of a boundary expression this operation at first order gives \(-W B_i(0)\), since the log-free derivative has zero residue. In the variation of \(L\) replace the derivative of each pair solution by the pair itself times the sum of its two external logarithms. Indeed the difference has log-free Laurent expansion at infinity, since for each leg the two logarithm weights sum to \(-\ell\). Its variation is a pure derivative by the pair equation at zero. This argument works before contraction only in the absence of Laurent poles.

Write \(G'=L_0,\ G(0)=0\). The logarithms multiplying undifferentiated fields yield \(-\sum_e a_e G(e)\) since \(\log(1-e/w)=-\sum_{j\ge1}e^j/(jw^j)\). Differentiating the logs inside the action yields \(+\sum_e a_e B(e)\) by the definition of the boundary forms. All remaining variations are residue-free by the endpoint calculation. Therefore
\[
 I'_N=-\sum_e a_e(G(e)-B(e))+W B_i(0)=-\sum_e a_e F(e),
 \quad F(w)=G(w)-B_i(w)+B_i(0).
\]
Finally \(C_{\rm MS}=(-F(1)+I'_N/W)/4\) and \(C_{\rm sym}=(F(-1)-F(1))/8\). Substitution proves the statement.

## Where the theorem stops

The absence of a measured double residue does not imply hypotheses 1 and 2. In gauges with negative powers in the primitive the condition \(F(0)=0\) cannot be imposed by evaluation. The numerical rule instead omits the constant Laurent coefficient. Using the proof in such a gauge needs an independent argument relating the boundary forms to the regular gauge. In particular a finite contracted series can hide singular uncontracted fields. A general proof must control the decaying homogeneous coefficients at infinity and the continuation of all low and evanescent modes. Checking constraints on polynomial solutions in four dimensions alone does not identify those coefficients. The global branch selection is an open step.
