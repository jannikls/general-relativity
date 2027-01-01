# Which parts of the proposed bound survive?

The strongest reproducible conclusion is a conditional exclusion for a continuously integrated model. A sharp approximation, a continuum ramp and a field-theoretic solution answer different questions. [The proof](PROOF.md) locates the first two. No available calculation identifies the last with either approximation.

**Charge.** The continuum bound at the two central inputs, for the isolated orbit with $\Omega\ell\le1$, is
$$
5.31\times10^{12}\le Q_{\rm sup}<5.38\times10^{12}.
$$
The positive witness uses only the electron outside the fully restored flux. The exclusion allows all nine mass profiles. A numerical change of integration variables reproduces the older $5.41\times10^{12}$ only at low unsplit resolution. This locates a specific source of error.

**Time and information.** The finite exterior imposes $d/(\pi\ell)<0.430$ even for full transmission. The coefficient $0.80268225$ instead bounds the binary logarithm of a number of states per unit central charge. [A binomial witness](BIT_AND_ANEC.md) invalidates the proposed maximum for the empty-orbit rule. If one also demands orbital compatibility after slow loading, saturation of the empty orbit leaves zero margin. The resulting conditional bound is less than $9.0\times10^{12}$ bits across the input box. Neither calculation gives the Shannon or quantum capacity of the physical handle.

## Independent four-derivative response

Let $K_G=8\pi G$ and use a canonical Maxwell field. The action density is
$$
\mathcal L=R/(2K_G)-F^2/4+\alpha_1(F^2)^2+\alpha_2(F\widetilde F)^2+\beta W_{\mu\nu\rho\sigma}F^{\mu\nu}F^{\rho\sigma}.
$$
Use the unperturbed radius as length unit and dimensionless couplings $a=\alpha_1/(K_Gr_e^2)$ and $b=\beta/r_e^2$. The following check is at fixed magnetic flux, first order in the couplings and within the static spherical sector. The $\alpha_2$ term and its first variation vanish on a magnetic background.

For $ds^2=-N^2 f dt^2+dr^2/f+r^2d\Omega^2$, the orbit, mixed and angular sectional curvatures are
$$
K_{01}=-f''/2-3f'N'/(2N)-fN''/N,\quad
K_{02}=-f'/(2r)-fN'/(rN),\quad K_{12}=-f'/(2r),\quad K_{23}=(1-f)/r^2.
$$
Trace removal gives $3W_{2323}=K_{01}-K_{02}-K_{12}+K_{23}$. It vanishes on the equal-radius product but its derivative with respect to the metric need not vanish. Integrating out the angles and removing Einstein boundary terms gives the normalized radial density
$$
N(1-f-rf'-r^{-2})+\mathcal P,\qquad
\mathcal P=N[16a r^{-6}+8 b W_{2323}r^{-2}].
$$
The magnetic flux solves the gauge equation by angular symmetry. Vary both metric functions before imposing the background. Together these give the independent $tt,rr$ equations. Diffeomorphism conservation fixes the angular equation away from coordinate degeneracies, with regular limits at the horizon.

Write $f=f_0+h$, $f_0=1-m/r+1/r^2$, $m=2GM/r_e$, $N=1+n$. With $U,V$ the second-derivative Euler operators of $\mathcal P$ in $N,f$ evaluated at $(1,f_0)$,
$$
(rh)'=U,\qquad rn'=-V .
$$
No added ADM mass or time rescaling is allowed in the radial correction. [An independent Laurent polynomial calculation](src/exact.py) solves these equations in exact rationals and substitutes the answer into both residuals,
$$
h=-\frac{16a}{5r^6}+b\left(\frac8{3r^4}-\frac{10m}{3r^5}+\frac{16}{5r^6}\right),\qquad n=-\frac{2b}{3r^4}.
$$
The horizon mass parameter is $m_h=r+1/r+r h(r,r+1/r)$ at first order. Compute $\tau=4\pi r_e T=N\partial_r f$ at fixed mass before substituting $m_h$. The zero of $\tau$ shifts by $-8a-4b/3$. The Wald correction relative to the original area term is $2\delta r+8b/3$ from the $K_{01}$ derivative. Differentiating $m_h$ twice and dividing by $\tau'^2$ at the shifted double zero determines the stiffness. A second check integrates $-\mathcal P$ on RN from the horizon to infinity at fixed temperature, using $r_h=1+\tau/2+5\tau^2/8+\cdots$. The two results agree for each generator and both extremal sign witnesses.

| First-order shift | Result |
|---|---|
| $\delta M_{\rm ext}/M_{\rm ext}$ | $-2(4a+b)/5$ |
| $\delta S_0/S_0$ | $-16a$, equivalently $\delta S_0=-128\pi^2\alpha_1/K_G^2$ |
| $\delta C/C$ | $2(4a-3b)$ |

For **fixed support and the quadratic energy**, $\delta\ell/\ell=\delta C/C=-\delta E_b/E_b$. Varying the spectrum, exterior terms or orbit together with the metric changes that inference.

## What positivity permits

Under the static test $|b|\le4a$, $-8a\le4a-3b\le16a$. Both endpoints occur. Even strict examples exist, for example $b=0$ and $b=2a$ with $a>0$. These witnesses test a coefficient inequality, not the existence of specific ultraviolet completions. A pure positive $\alpha_1$ increases $\ell$ at fixed support.

For a conditional comparison, take the following two inequalities as hypotheses. They require a common heavy scale $M$, $L=\log(M/m_{\rm IR})$, pole-only subtraction and $m_{\rm IR}/M\le2^{-40}$. No dispersive bound is derived here. Assume $4\alpha_1 M^2/K_G\ge-25.402919L/4$. Apply the second hypothesis $|\beta| M^2\le1.702357\sqrt L$ once to the desired linear combination. Then
$$
\frac{\delta\ell}{\ell}\ge-\frac{2}{(Mr_e)^2}
\left(6.350730L+5.107071\sqrt L\right).
$$
The last inference is formalized by `beta_transfer`. This transfers leading terms under the parent truncation. Its use requires the same parent inequalities simultaneously and $M^2\gg\mathcal B$ for the heavy expansion. It gives no bound on arbitrary massless charged cuts. For a weak-field electron, the coefficient magnitudes $\alpha_1=e^4/(1440\pi^2m_e^4)$ and $|\beta|=e^2/(1440\pi^2m_e^2)$ in these conventions give $|\beta|K_G/(4\alpha_1)\simeq1.200305\,10^{-43}$. A factor four larger fails this check. [The weak-field test](EW_W_BOSON_CORONA.md) excludes this application in the operating throat.

**The tested inequalities do not forbid Casimir support.** The distinction matters because [Kanai, Maeda and Yoshida](https://arxiv.org/abs/2511.21017) study whether the local higher-derivative terms can themselves supply the opening. The sign calculation cannot establish consistency with every possible quantum-gravity constraint.

## Stationary intrinsic spin versus orbital support


On a connected static horizonless slice with axial generator $m$, positive lapse $N$, shift $-w m$, scalar potential $a_t$ and global magnetic lift $d\Psi=-\iota_mF$, put $E=(da_t+w\,d\Psi)/N$. The axial momentum and Gauss constraints have fluxes $J_K=-|m|^2Dw/(16\pi G N)$ and $E/g_{\rm em}^2$. Their divergences are $\delta p_D-E\cdot D\Psi/g_{\rm em}^2$ and $\delta\varrho$. Multiply by $-w,a_t$ and integrate by parts. The cross term completes the electric square,
$$
\int_\Sigma\left[\frac{|m|^2|Dw|^2}{16\pi G N}+
\frac{|Da_t+wD\Psi|^2}{g_{\rm em}^2N}\right]dV
+\int_\Sigma(-w\delta p_D+a_t\delta\varrho)dV
=\int_{\partial\Sigma}(-wJ_K+a_t E/g_{\rm em}^2)\cdot dS .
$$
A smooth seam cancels. Impose a fixed zero frame and potential at infinity, no work from supports, fixed holonomy and passive response. For a fixed gapped Dirac cutoff passivity follows from $2\sum_{\rm occ,emp}|V_{ij}|^2/(E_j-E_i)\ge0$. Both field squares vanish, hence $w=a_t=0$ and the improved angular momentum flux vanishes through every cut. This rules out a stationary spin tangent under the hypotheses. A renormalized continuum susceptibility still needs a sign bound. An orbit is driven and time dependent. Setting $\Omega_{\rm orb}=0$ would remove the support used to derive the charge ceiling.
