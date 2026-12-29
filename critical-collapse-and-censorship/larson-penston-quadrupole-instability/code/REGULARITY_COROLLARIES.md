# Identification, sonic regularity and physical consequences

Use \(q=\kappa\) and the sign convention that a growing relative perturbation has positive \(s\). The claims concern separated linear solutions of the system.

## Identification at the isothermal limit

In the limit at fixed acoustic radius put \(X=y(1-a),\ V=ya,\ d=y^2 h\). Then \(D=X\partial_X\), \(y=X+V\). In the normalization of [Guo, Hadžić and Jang](https://doi.org/10.1007/s00220-021-04175-y) the profiles are
\[
 \widehat\omega=y/X,\qquad \widehat\rho=d/(2X^2).
\]
In fact \(D\log\widehat\rho=-N,\ D\log\widehat\omega=L-1\). Substituting \(a=1-1/\widehat\omega,\ z=X^2\widehat\omega^2\) gives
\[
 X\partial_X\log\widehat\rho=
 -\frac{2X^2\widehat\omega(\widehat\rho-\widehat\omega)}{1-X^2\widehat\omega^2},
\qquad X\partial_X\widehat\omega=1-3\widehat\omega-\widehat\omega X\partial_X\log\widehat\rho.
\]
At the centre \(\widehat\omega=1/3,\ \widehat\rho=(2+n_0)/6\). At sound \(X_s=1-a_s\), both fields equal \(1/X_s\). The larger root is \(n_s=1\), hence \(L_s=X_s-1\) and the \(X\)-derivatives of the two fields \((\widehat\rho,\widehat\omega)\) are \((-1,X_s-2)/X_s^2\). These are the LP sonic data.

For a comparison with the literature, consider the parameter box reported by [Guo, Hadžić, Jang and Schrecker, Appendix D, Lemmas D.6 and D.7](https://arxiv.org/pdf/2509.12435#page=114):
\[
 X_s\in[2.3411172805,2.34111728062],\qquad
 \widehat\rho(0)\in[0.83290803,0.83290811].
\]
Equation (2.11) of [the same work](https://arxiv.org/pdf/2509.12435#page=13) gives \(\widehat\omega'>0\). Thus \(y=X\widehat\omega\) is strictly increasing with positive derivative and the two analytic germs of the literature profile reach the same \(z=1/3\) section.

`small.cpp`, function `identity`, evaluates the two derivative columns over the *whole* transformed rectangle using 126 orders and 256 bits. Write \(U(n_0),V(a_s)\) for the inward-section data from the centre and sound. The recorded determinant of \([U',V']\) lies in \([-1.397396,-1.047600]\). The residual \(U-V\) has Jacobian \([U',-V']\), with determinant in \([1.047600,1.397396]\). The entrywise interval box for this signed matrix is convex, so it contains the integrated Jacobian on the segment between any two points of the rectangle. Invertibility excludes distinct zeros. The independent Newtonian trace is inside this rectangle. Any profile satisfying these external data and monotonicity therefore coincides with our independently constructed trace. Its analytic continuation for small \(q\) is locally unique by the same shooting theorem. Only the comparison with the external profile is conditional on the cited preprint. No external interval computation is used in the proof. The positive-pressure spectral theorem uses only our specified shooting family.

## Lipschitz density selects the analytic sonic space

**Theorem 3.** Suppose \(s\in[.341,.420]\) is real and the five-component state is continuous across the sonic surface, solves the equations classically on each side and has the usual perfect-fluid reconstruction. Work at positive area radius in the fixed regular Regge–Wheeler representative, in a regular transverse chart. If the density amplitude is locally Lipschitz through sound, the state and reconstructed amplitudes are real analytic there. At \(q=0\) use the limiting dimensionless density contrast. The conclusion concerns the analytic background in this problem.

Put \(x=z-1\). The residue has range spanned by the \(B\) coordinate, with nonzero index
\[
 \lambda_s=(1-a_s)(1-s)/L_s \in(1,2).
\]
The strict endpoints follow from `geometry` on the 20 background disks. The residue is diagonalizable with four zero eigenvalues. The four analytic germs give arbitrary \(K,C,M,P\) at zero. The indicial recursion for the fifth germ uses \((\lambda_s+j)I-A_0\) at positive orders and gives
\[
 Y=Y_{\rm an}+b_\pm |x|^{\lambda_s}(e_B+O(x)).
\]
There are no logarithms. Dimension five exhausts both punctured intervals. Continuity fixes the same analytic part on both sides.

In the density constraint \(\Delta\omega=-k''+\cdots,\ \Delta=8\pi\rho\), primes denote \(e_1\) and \(k'=W(y/r)^s qy^2 B\). The omitted terms have at most first metric derivatives. The fractional parts of \(K,C,M,P\) start at order \(\lambda_s+1\), and first derivatives contribute at worst order \(\lambda_s\). Only differentiating \(B\) produces order \(\lambda_s-1\). Since \(\Delta=2W^2 qy^2 h\),
\[
 \omega-\omega_{\rm an}=
 -b_\pm\,\operatorname{sgn}(x)\left.(y/r)^s
       \frac{L_s\lambda_s}{h_s}\right|_{x=0}|x|^{\lambda_s-1}
 +O(|x|^{\lambda_s}).
\]
The coefficient multiplying \(b_\pm\) is nonzero. For the acoustic limit strip the common homothetic time factor and absorb the constant \(q^{-s/2}\) in the normalization, as in Section VIII of the article. The remaining similarity factor tends to \((1-a_s)^{-s}\) up to a nonzero constant. The same obstruction therefore applies to the limiting contrast. Multiplication by the smooth positive background density preserves this obstruction for \(q>0\). Wherever the harmonic is nonzero it is Hölder with optimal exponent \(\lambda_s-1<1\) if the corresponding coefficient is nonzero. A Lipschitz density amplitude forces both coefficients to vanish. The reconstruction then differentiates only analytic fields. Requiring a \(C^1\) state alone would admit the fifth germ.

## Centre transport and the axial comparison

The remaining centre index in \(y\partial_y\) is
\[
 \lambda_P=\frac{1-9q-3(1+q)s}{1+3q}.
\]
Thus \(\Re\lambda_P>0\) precisely below
\(s_{\rm ax}=(1-9q)/[3(1+q)]\) in real part. A solution starting with \(y^{\lambda_P}e_P\) is then continuous at the centre, generally lacking even analytic parity. This is a dimension argument about separated solutions under a weakened centre condition. For example just below the line, away from resonances, the dimensions are three at the centre, four at sound and four at the past cone. Their two five-dimensional matching equations leave at least one nonzero solution for every such frequency. A zero amplitude on any segment would force the whole solution to vanish by column independence. This explains the continuum for weakened centre regularity. At the line the zero-index collision requires its own analysis. No assertion about the essential spectrum of a closed evolution generator is needed.

**Dominance corollary.** For every \(0<q\le.0106\),
\[
 s_{\rm pol,2}(q)>.352>\tfrac13\ge
 s_{\rm ax,1}(q)=\frac{1-9q}{3(1+q)} .
\]
The first inequality follows from the moving disks, or the Newtonian bracket and strict monotonicity. The last difference is \(10q/[3(1+q)]\). The axial rate is the regular dipole transport exponent of [Gundlach](https://doi.org/10.1103/PhysRevD.65.084021). At linear order an even quadrupole has zero projection on every axial dipole angular-momentum charge by parity and harmonic orthogonality. There are five independent angular choices of the quadrupole. The comparison is between these two channels and does not rank all possible modes.

## Density, Weyl curvature and flux

Let \(T>0\) denote remaining central proper time normalized as a homothetic length, and compare homologous points. Then \(\rho_c\propto T^{-2}\). For a nonzero dimensionless mode amplitude,
\[
 \frac{\delta}{\delta_i}=(T/T_i)^{-s}
   =(\rho_c/\rho_{c,i})^{s/2}.
\]
A one-percent seed formally reaches unit size after \(4/s\) decades of central density. The limit gives 11.35859 decades, and the threshold interval gives 9.7684 to 9.7688. Extrapolation to unit size estimates the end of validity of linear theory. It is not a prediction of fragmentation.

For \(Y=P_2(\cos\vartheta)\) and the normalized fluid-frame null tetrad, up to the overall Weyl sign,
\[
 \delta\Psi_4=-\frac{3\sin^2\vartheta}{4r^2}(k+\chi+\psi),\qquad
 \delta\Psi_0=-\frac{3\sin^2\vartheta}{4r^2}(k+\chi-\psi).
\]
The trace-free angular Hessian gives this contraction and removes the Ricci trace terms. At fixed similarity location \(r\propto T\), so \(\delta\Psi_4\propto T^{-2-s}\propto\rho_c^{1+s/2}\), and \(r^2\delta\Psi_4\propto T^{-s}\) away from nodes. The normalized \(K_0=1\) makes the order-\(y^2\) contribution nonzero as a profile. These are local first-order curvature laws.

**Conditional radiation law.** In an asymptotically flat wave zone take the convention \(r\Psi_4=-\partial_u\bar N\), \(P=(16\pi)^{-1}\int|N|^2d\Omega\) for strain news \(N\) in geometrized units. If a family of outgoing pulses transmits the self-similar radiative amplitude with scale-independent transfer and duration proportional to \(T\) in retarded time, then \(r\Psi_4\sim T^{-1-s}\), mode news scales as \(T^{-s}\), quadratic mode power as \(T^{-2s}\sim\rho_c^s\), and energy per logarithmic contraction interval as \(T^{1-2s}\). This last exponent is positive here. The local collapse solution does not set a Bondi normalization, exterior transfer, redshift or a nonzero radiated luminosity. A local Weyl scalar alone cannot establish an unconditional power law at infinity.

## Toward the first outgoing characteristic

The past-cone plane gives analytic continuation just across \(w=c\). In the regular \(\sigma\) chart factor out \(r^{-s}\) in the original metric equations. The principal coefficients for the second derivatives of \(k,\chi\) are proportional to \(q(1-w^2), q-w^2\) respectively, by \(e_0=W(cV,c), e_1=W(1,w)\). The transport equation has coefficient \(cW\). All are ordinary between \(w=c\) and the first \(w=-c\), including \(w=0\). The physical amplitudes therefore extend uniquely on every compact subinterval up to the outgoing characteristic. At that characteristic the wave pivot vanishes, quadratically at the fold. Bounds on its outgoing singular coefficient and any nonlinear trapped-surface consequence require further work. The growing interior mode is a different statement from a nonlinear instability theorem for a prescribed low-regularity perturbation.
