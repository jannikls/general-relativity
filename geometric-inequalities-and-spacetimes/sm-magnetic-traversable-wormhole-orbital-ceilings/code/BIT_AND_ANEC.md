# What the energy budget counts and what a null ray measures

## 1. Vacuum subtraction and partial transmission

In the reflectionless massless antiperiodic sector one complex Dirac field on circumference $L$ has two chiralities, each with particles and antiparticles. Summing the negative zero-point halves of $2\pi(n+1/2)/L$ gives $-\pi/(6L)$ after the bulk subtraction. For example $-\partial_s[1/(2\sinh(s/2))]=s^{-2}+1/24+O(s^2)$. The invariant reference in the throat is a reflecting strip of optical width $\pi\ell$, equivalent to one chirality on the doubled width. Its energy $-1/(24\ell)$ must be subtracted for the null stress. The result at $L=\pi\ell$ is $-1/(8\ell)$.

For a real one-dimensional mass profile, the zero-energy transfer equation can be written $\partial_s\psi=m(s)\sigma_1\psi$. The matrices commute, so the transfer matrix is $\cosh S+\sigma_1\sinh S$, $S=\int m\,ds$. Solving with no wave incident from the right gives transmission amplitude $t=\operatorname{sech} S$. With a real phase-free scatterer and antiperiodic holonomy the loop trace condition is $\cos kL=-t$. The two absolute spectra are shifted by $\pm z$, $z=(\pi-\arccos t)/(2\pi)$. Subtracting the divergence of their exponential sums yields $2\pi B_2(z)/L$ with $B_2(z)=z^2-z+1/6$. Adding the reference gives
$$
\boxed{E_i=\frac1{24\ell}-\frac{\pi(1+3w)}{24L}},\qquad
w=1-(2\arccos t/\pi)^2 .
$$
Here $2B_2(z)=-1/6+(\arccos t)^2/(2\pi^2)=-(1+3w)/24$. Hence summing nine loops yields the integrand in [the convex test](PROOF.md). At $L=\pi\ell$, $E_i=-w/(8\ell)$. For $t=0,1$ the weights are $0,1$. Concavity of sine on the first quadrant gives $2\arcsin t/\pi\le t$, so $w\le2t-t^2\le2t$. The [regulated sums](evidence/breakers.txt) agree to better than $5\,10^{-10}$. Replacing a scattering matrix at all frequencies by its zero-frequency value is a model assumption. Holonomy, dispersive phases, noncommuting masses and leakage could change the spectrum.

## 2. Two loading conventions

Let $D$ be the free central charge, $D_a$ the effective support and $N$ the excitation level. In the quadratic model $A=D_a/8$ and
$$
E_N=Cy^2-(A-2N)y,\qquad y_0=A/(2C).
$$
Slow loading leaves a positive minimizer iff $N<D_a/16$. The work to lose the minimum is $\int_0^{A/2}2y_N\,dN=A^2/(4C)$. An instantaneous deposit at fixed $y_0$ keeps $E_N(y_0)<0$ iff $N<D_a/32$, with the same threshold energy. This is a reduced Hamiltonian statement. The [collapse analysis of Mondal and Sadhukhan](https://arxiv.org/abs/2511.22671) specifies the disturbances and the energy retained in the throat. Arbitrary protocols need additional dynamical information.

### Counting the specified loop states

Here $N$ sums half-integer levels $k+1/2$ over occupied oscillators. For $D$ complex Dirac species, both charges and directions, use four independent oscillators per level per species. For any $b>0$ the spectral count below $N\le nD$ satisfies
$$
\log_2 \#\le D\,\frac{bn+Z_4(b)}{\log2},\qquad
Z_j(b)=j\sum_{k\ge0}\log(1+e^{-b(k+1/2)}).
$$
This follows by weighting every allowed state by at least $e^{-bnD}$. The logarithmic tail from $k=80$ lies between zero and $j e^{-80.5b}/(1-e^{-b})$. A fixed $b$ certifies an upper bound without having to locate the exact minimizer.

| Rule | $n$ | $b$ | Upper bits per unit $D$ |
|---|---:|---:|---:|
| Slow | 1/16 | 6.87458295862587 | 0.80268225 |
| Sudden | 1/32 | 8.287827133597 | 0.46448336 |
| One direction, slow, $j=2$ | 1/16 | 5.44552177575 | 0.67541980 |
| One direction, sudden, $j=2$ | 1/32 | 6.87458295862587 | 0.40134113 |
| Sharp edge, slow, $D_a/D=4/13$ | 1/52 | 9.270034242177 | 0.31293515 |
| Sharp edge, sudden | 1/104 | 10.66557894977 | 0.17576337 |

The logarithmic derivative of $\prod_{j\ {\rm odd}}(1+x^j)^{4D}$ gives an exact integer recurrence. [The independent run](evidence/exact.txt) finds 0.684846, 0.790130 and 0.799742 bits per unit for $D=54,540,2700$. For these examples $D/8$ is nonintegral so there is no ambiguity about equality at the cutoff.

**The factor 0.80268225 multiplies a central charge.** It has no kinematic interpretation. At the sharp edge using the full slow allowance for all species would give $3.81\,10^{13}$ bits. Using the reduced support to set the budget and retaining all oscillators instead gives $1.49\,10^{13}$ at that point. Restricting the oscillator count too gives a different answer. A projected gauge-invariant Hilbert space can have fewer states.

### Explicit counterexample to a uniform free-loop bound

Use $Q=4.5\,10^{12}$, $u=1/2$, $\kappa=1$. The proof of the lower witness in [§5](PROOF.md) works even with just the step support here. In the finite-length model $y_*\le D/(16C)$, so evaluating the loss bound at this **upper** clock rate gives $16Cy_*/D>0.498$ and a strictly positive empty-orbit margin. This passes the fluctuation cut as well. The free-loop convention uses $D_a=16Cy_*$ for the allowance, and **all** $4D$ free oscillators for each level.

Choose exactly $k=0.015(4D)=2.43\,10^{12}$ occupied lowest oscillators. Then $N=k/2=0.48D/16<D_a/16$. For $n_0=4D=1.62\,10^{14}$ the binomial mass at its mode $k$ with success probability $p=k/n_0$ is at least $1/(n_0+1)$. Hence
$$
\log_2 {n_0\choose k}\ge n_0 H_2(p)-\log_2(n_0+1)>18{,}202{,}435{,}036{,}051 .
$$
This is a **lower** bound above $1.7\,10^{13}$. It refutes a uniform count ceiling for that proxy. It makes no claim that these states can be transmitted, individually controlled, or kept in orbit after the population change.

### A stronger conditional bound when the loaded orbit must also qualify

Keep the same free oscillator cost $2Ny$ and require $y_N\ge\Omega$ at the new minimum. Write $a=16N/D$ and $p_0=9/4$. Differentiating the full $E(y)+2Ny$ gives
$$
a\le \int W/9\,dh-K(Q)u^{-p_0}.
$$
At a tangency of the **empty** finite-length orbit condition there is zero load margin at that separation, since the derivative increases strictly with $y$. For $Q\le10^{12}$ the full slow count already gives $<7.23\,10^{12}$ bits. Above this, $K(10^{12})>0.1^{p_0}$ forces $u>0.1$. The blocked-channel integral in [§4](PROOF.md) has $B(10^{12},0.1)<0.06$ in all three input runs. For $u\ge1$ this gives $a<0.06$ by the pointwise comparison with $F(h)$. For smaller $u$ maximize $1-0.94u-Ku^{-p_0}$ by differentiation. This yields
$$
a\le 1-\frac{13}{9}(9K/4)^{4/13}(0.94)^{9/13}.
$$
On each of 18 bins of width $2.5\,10^{11}$ starting at $10^{12}$, use the lower endpoint for $K$ and the upper for $D$. Take the larger of this bound and 0.06 and apply $b=9$ with $n=a/16$. All bins together give **less than $9.0\,10^{12}$ bits** including the input box. Without the loaded-orbit condition, using $u\ge K^{4/9}$ in the same argument gives the looser $2.80\,10^{13}$ ceiling for the original proxy.

This extension assumes the same excitation spectrum throughout loading. Real partially reflected modes can have different energies and degeneracies. Neither count is a coding theorem. A [Bekenstein comparison](https://arxiv.org/abs/0804.2182) needs an appropriate system, size and energy or modular Hamiltonian. Combining an asymptotic binding energy with a local areal radius does not supply these. The reference sphere area divided by $4G\log2$ is about $2.32\,10^{27}$ bits at the sharp edge. It does not fix a throughput.

## 3. Exact spherical identity and leading backreaction

For $ds^2=h_{ab}dx^a dx^b+r^2d\Omega^2$, $R_{ab}=R_{ab}(h)-2r^{-1}\nabla_a\nabla_b r$. The two-dimensional term is pure trace. Along any radial affine null ray the Einstein equation gives
$$
r''=-4\pi G r T_{kk},\quad
4\pi G\int_a^b T_{kk}\,d\lambda
=-[r'/r]_a^b-\int_a^b(r'/r)^2\,d\lambda .
$$
These are exact in the spherical two-derivative system including the total source. For complete ends with $r'/r\to0$, a nonconstant positive radius gives a strictly **negative** integral under the usual convergence conditions. A nondegenerate minimum has $T_{kk}<0$. Magnetic Maxwell stress has $T_{kk}=0$ radially. The constant-radius product alone has zero expansion and no flare. Setting the integral to zero in the opened geometry would eliminate the required radius change.

For a leading matched check write $F=1+\rho^2$, $t=\ell\tau$ and $ds_2^2=r_e^2(-F d\tau^2+d\rho^2/F)$. Take $k=\partial_\rho+F^{-1}\partial_\tau$ with affine parameter $\rho$ on this background. With short transparent loops of multiplicity $D_a$, the subtracted optical energy density and pressure are $-D_a/(8\pi\ell^2)$. Transforming and dividing by $4\pi r_e^2$ gives
$$
T_{kk}^{(4)}=-\frac{D_a}{16\pi^2r_e^2F^2},\qquad
\int_{-\infty}^{\infty}T_{kk}^{(4)}\,d\rho=-\frac{D_a}{32\pi r_e^2}.
$$
This is a throat approximation with a specified affine normalization. Writing $r^2/r_e^2=1+\phi$, the linearized radial equation gives $\phi''=GD_a/(2\pi r_e^2F^2)$. The symmetric solution with the usual matching constant is $\phi=GD_a(1+\rho\arctan\rho)/(4\pi r_e^2)$. Its outgoing slope $GD_a/(8r_e^2)=2r_e/\ell$ recovers $\ell=16r_e^3/(GD_a)$ before running. The replay's central sharp profile has dimensionless amplitude $2.28\,10^{-15}$ and $T_{kk}(0)\simeq-2.70\,10^{22}$ GeV$^2$ in this dimensionless affine coordinate. A self-consistent solution at the next order would require the other Einstein equations, the renormalized nonlocal stress, and matching into the exterior.

## 4. Achronality and quantum focusing

[MMP, Fig. 2 and §5](https://arxiv.org/abs/1807.04726) exploit a long path. Points on the through-ray can also be joined by a faster exterior route, hence by a timelike curve. Such a complete ray is chronal. The achronal ANEC hypothesis does not apply to it. An achronal segment does not by itself obey a complete-ray theorem. Neither zero nor a violation on a different complete achronal generator follows.

Saturation of a [dimensionally reduced energy inequality](https://arxiv.org/abs/2012.11569) does not determine the entropy variation. For a shear-free uniform spherical null deformation, write $\Theta=\theta+4G S_{\rm out}'/\mathcal A$ with renormalized area term and $\mathcal A=4\pi r^2$. At $\theta=0$ the [quantum focusing conjecture](https://arxiv.org/abs/1506.02669), if applicable in this scheme, requires
$$
\Theta'=-8\pi G T_{kk}+4G S_{\rm out}''/\mathcal A\le0,\qquad
S_{\rm out}''/\mathcal A\le 2\pi T_{kk}.
$$
The corresponding diagonal statement needs the local second shape derivative. The uniform derivative may include off-diagonal terms. Equality requires the matching entropy curvature, which the energy functional never computes. In addition $\theta=0$ need not imply $\Theta=0$. Higher-curvature entropy terms and shear require their own treatment. There is no certified QFC saturation or exact four-dimensional semiclassical solution here.
