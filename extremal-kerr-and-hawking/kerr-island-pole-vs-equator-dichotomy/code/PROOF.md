# Analytic and formal checks

Write \(a=J/M^2\), \(s=\sqrt{1-a^2}\), \(p=1+s\), \(A=2p\), \(\Omega=a/A\), \(\kappa=s/A\), \(T=\kappa/(2\pi)\). Use \(M=1\) in the exterior calculation. The coordinate increment in the tables is measured in \(\ell_P^2/M\). Only terms linear in this displacement and the slow evaporation rate are retained. The stationary Kerr calculation gives the variation relative to a nearby reference horizon. The reference expansion is supplied separately by adiabatic transport. The result requires a smooth subextremal horizon. The expansion is nonuniform at extremality.

## Intrinsic area transport

The [independent derivation](src/geometry.py) uses the pullback of the metric and transport of the area element on constant advanced-time cuts. The [symbolic log](evidence/geometry.txt) tests the inverse metric, nullity, both angular velocities, area derivative, full variation and tangent norm. It reduces numerators modulo \(a^2+s^2-1\).

Let \(u=\sin^2\theta\), \(\psi=\phi-\Omega v\), \(\Sigma=A-a^2u\). For a graph \(r=p+y(v,\theta,\psi)\), nullity gives \(2s y-2A y_v=0\), where the derivative fixes \(\psi\). At fixed \(v\), the determinant without gradients is \(u[(r^2+a^2)^2-a^2\Delta u]\). The cross term \(g_{r\phi}=-a u\) adds a term proportional to \(y_\psi\). Thus
\[
 \delta\log\sqrt{h}=B y-a\Sigma y_\psi/A^2,\qquad
 B=2p/A-a^2s u/A^2 .
\]
Raise the graph conormal and divide by its advanced-time component. The generator's angular velocities are
\[
 k^\theta=-y_\theta/A,\quad
 k^\psi=-(2p\Omega+\kappa a\Sigma/A)y/A
             -\Sigma^2 y_\psi/(A^3 u).
\]
Taking the time derivative of the area change plus the divergence of this drift gives
\[
 A\delta\theta_k= -\frac{\partial_\theta(\sin\theta\,y_\theta)}{\sin\theta}
 -\frac{\Sigma^2}{A^2u}y_{\psi\psi}
 -(2p\Omega+2\kappa a\Sigma/A)y_\psi+q y,\qquad
 q=\kappa A B=s-\frac{s^2(1-s)}{4(1+s)}u .
\]
Only in the axisymmetric sector does the second-order part reduce to the round unit sphere. With \(x=\cos\theta\) write \(L=-\partial_x[(1-x^2)\partial_x]+q\). In particular
\[
 \frac{3-2\sqrt2}{4}-\frac{s(1-s)}{4(1+s)}
 =\frac{(s+1-\sqrt2)^2}{4(1+s)}.
\]
Hence \(q_{\min}=s-s^2(1-s)/(4(1+s))\ge s(1+2\sqrt2)/4>0\). For an imposed cut \(V(\theta)\) the homogeneous transport \(y=e^{\kappa v}Y\) conjugates the operator to \(e^{\kappa V}Le^{-\kappa V}\). It preserves the sign comparison for sign-definite sources. It need not preserve a zero of a sign-changing source.

## Thermodynamics and the cut assumption

Use \(X=|\omega-m\Omega|/T\), and \(n=(e^X-\eta)^{-1}\), with \(\eta=1\) for bosons and \(-1\) for fermions. Signed absorption is \(\Gamma\). With vacuum input from infinity, [Frolov and Page, Eqs. (21)–(26)](https://arxiv.org/pdf/gr-qc/9302017#page=7) give the outgoing population \(e\) and the horizon return population \(v\).

| Branch | \(e\) | \(v\) |
|---|---:|---:|
| positive co-rotating frequency | \(\Gamma n\) | \(n-e\) |
| negative, boson | \(-\Gamma(1+n)\) | \(n+e\) |
| negative, fermion | \(\Gamma(1-n)\) | \(n+e\) |

The amplifier uses the expectation of the reversed oscillator ordering. The fermion uses the unoccupied fraction by the canonical anticommutator. The latter channel has nonnegative absorption throughout. The area-current weight is \(X(v-n)=(m\Omega-\omega)e/T\). This identity separately checks energy and angular momentum against the first law.

For independent thermal oscillators a translation of the outgoing affine cutoff by a Killing-time interval adds a layer of thermal modes. Its entropy per unit time is \(\int S(n)\,d\omega/(2\pi)\) per channel, by the density of states of packets of length \(\Delta v\), with frequency spacing \(2\pi/\Delta v\). Removing the same layer of returning packets subtracts \(S(v)\). This uses steady currents, an outgoing affine vacuum and the replacement of the QES derivative by its horizon value. The construction fixes a uniform displacement in the packet model. A local deformation mixes channels when the angular basis depends on frequency. The additional assignment of the difference to the pointwise angular probability is a hypothesis.

Define \(S(z)=\eta(1+\eta z)\log(1+\eta z)-z\log z\). Then \(S'(n)=X\), \(S''(z)=-1/[z(1+\eta z)]\). The weights
\[
 A_m=S(n)-S(v),\quad T_m=X(v-n),\quad G_m=A_m+T_m
\]
obey \(G_m\ge0\), strictly for changed populations in the interior of their domains. The tangent-line gap equals the relative entropy of the geometric or Bernoulli laws. Endpoint cases follow by limits. A vanishing source everywhere permits coincidence with the EH, so strict containment needs nontriviality. At exact synchronism these formulas require limits.

Let \(\sigma_i\) sum these weights with measure \(d\omega/(2\pi)\), physical multiplicity and reflection-averaged angular density normalized in \(dx\). The integral over \(x\) therefore gives the total current. The horizon area element is \(A\,dx\,d\psi\). Neglecting the expansion derivative at adiabatic order, shear squared and expansion squared, Raychaudhuri with a future stationary boundary condition gives \(\theta_{EH}=8\pi T_{kk}/\kappa\) to this order. This step assumes slow variation on the scale \(1/\kappa\) and identifies \(\sigma_T=2\pi A T_{kk}/T\) in the chosen normalization. The area entropy variation per unit area is \(\theta/4\). Adding the exterior derivative and imposing the outgoing extremality condition on the QES, or zero classical expansion on the marginal cut, gives
\[
 L y_Q=-2\sigma_G/\pi,\qquad L y_H=-2\sigma_T/\pi,\qquad
 L D=-2\sigma_A/\pi,\quad D=y_Q-y_H .
\]
Here zero denotes the **event horizon**, and \(H\) denotes the same-foliation marginal horizon assumed to represent the AH. The calculation does not prove that the marginal surface is outermost. Q denotes a candidate with vanishing outgoing generalized expansion. Full quantum extremality would also require the independent ingoing variation to vanish. Here \(S_{EH},S_H,S_Q\) denote areas divided by \(4G_N\), with no bulk entropy term. Integrating kills the flux derivative at the poles. The radial area variation is \(\pi A\int By\,dx/2=\pi\int q y\,dx/(2\kappa)\). This gives \(S_{EH}-S_Q=\int\sigma_G/\kappa\) and \(S_H-S_Q=\int\sigma_A/\kappa\). For a constant radial shift the area derivative is \(\pi(2p-a^2s/(3p))\). The area zero differs in general from the zero of the unweighted monopole of \(D\).

## Comparison and strictness

On the compact sphere \(L\) is coercive. Smooth sources have a unique smooth solution by elliptic theory. At a positive maximum of \(y\), \(Ly\ge qy>0\). For \(Ly=-g\), \(g\ge0\), this is impossible. Strict negativity follows immediately for \(g>0\) everywhere. If \(g\ge0\) and is nonzero somewhere, the strong maximum principle on the connected sphere gives the same conclusion. The latter strengthening is analytic. The Lean proof of strictness uses the everywhere-positive hypothesis. The regular flux at both poles is included in the independent mean-value argument in [Independent.lean](formal/Independent.lean).

For \(g\ge0\), constant barriers give the first inequality below. Applying comparison to both signs of a bounded \(f\) gives the second.
\[
 \min g/s\le -y\le\max g/q_{\min},\qquad
 \|L^{-1}f\|_\infty\le\|f\|_\infty/q_{\min}.
\]
If \(T_{kk}\le0\) everywhere then \(y_H\ge0\), precluding protrusion. A protrusion requires positive horizon flux somewhere. A sign at a particular angle does not locate the flux producing it.

The stationary tangent norm is \(-2\kappa y\Sigma/A\). It is spacelike inside and null on the EH. This is a local check on the proposed nesting, which also requires a consistent choice of global regions. With affine parameter \(\lambda=e^{\kappa v}\), \((L_0Y+\Theta_{EH}/\lambda)/\kappa\) decreases weakly exactly for \(\Theta_{EH}\ge0\). This restricted identity supplies no general proof of quantum focusing.

## Additional statements from the integrated note

* With \(S_\pm=2\pi M^2(1\pm s)\) the extrapolated gap to the inner root is \(4\pi M^2s-\mathcal A\). A negative \(\mathcal A\) increases it. For the ansatz \(Ps+2H/s\), squaring and subtracting \(8PH\) leaves a square.
* For the model wall, the curvature contraction at the chosen origin is \(K E^2=4\alpha\beta(3\alpha\beta+4\kappa_-^2)\). Inserting \(\alpha\kappa_-=8\pi\epsilon\mathcal T\) and its ingoing counterpart and \(E=2\kappa_-\lambda\) gives the quoted leading term. Assuming comparable streams gives the logarithmic clock. Changing that assumption changes its offset. See [curvature](evidence/wall.txt) and [EFT profile replay](evidence/eft.txt).
* The leading clock ratio is \(p_w(1-s)/(1+s)\). Equality for \(p_w>1\) occurs at \(2\sqrt{p_w}/(1+p_w)\), giving 0.94280904158 for 2 and 0.97979589711 for 3/2. For 1 there is no subextremal equality. The finite values 0.94766, 0.94531, 0.94500 use the interpolated external pole inputs for \(10^{15}\) g, \(10M_\odot\) and \(4.3\times10^6 M_\odot\), respectively. The low-spin estimate follows from \(r_-/M\sim a^2/2\) and \(48M^2/r_-^6\), giving \(\sqrt2\,48^{1/12}\epsilon^{1/6}\).
* Writing \(D_J=g-2f\), the edge approximation gives \(s^2\simeq 2D_J(v-v_0)/M^3\). Substitution of \(y=-4M^2\psi'/\psi\) in the Riccati equation yields \(\psi''=s^2\psi/(16M^2)\). Selecting the decaying Airy branch gives \(-2\operatorname{Ai}'(0)/\operatorname{Ai}(0)=1.45802226589\) multiplying \((D_J M)^{1/3}\). For the separate algebraic QES ansatz the positive root has floor \(\sqrt{2H/\pi}\). Both reductions are extrapolations. One emitted quantum gives \((M-\omega)^2-(M^2-m)=\omega^2+m-2M\omega\ge\omega^2\) under the stated condition.
* The heuristic collision \(s^2=16\pi\tau\epsilon^2\) lies below \(2\pi\epsilon\) in \(s\) for \(4\tau<\pi\). With \(\tau=0.0027\), \(1-a\sim0.06786\epsilon^2\). The adiabatic condition already fails there. The scaling alone does not exclude other dynamics.
* The formal \(\mathcal G\sim4\pi D_J/s^2\), \(\mathcal A\sim-2H/s\) laws use \(T\sim s/(4\pi M)\) and an assumed limiting entropy flux. The [numerical tables](evidence/tables.txt) include the gap maxima, Page and wall clocks and limiting coefficients. Their extrema and the physical wall hypotheses remain open to validation.

## Formal boundary

The two extracted files contain 24 theorem declarations. The independent file adds 17. [Audit.lean](formal/Audit.lean) prints the dependency set of each. [The build log](evidence/lean.log) includes repeated prints from the extracts. Quantitative comparison, orientation tests, strict mode entropy and the calculus reduction are formal statements. For example, the polar test uses strict monotonicity in spin and a positive divided difference from the pole at contact. The numerical estimates of those hypotheses are external to Lean. No Lean theorem assumes a decimal threshold as an axiom or proves the full continuum threshold.
