# Does the Einstein–Hilbert action give this scalar?

**The quadratic forms differ by a factor of −2. A physical scalar ghost in vacuum general relativity does not follow.** The variation that would enforce the Hamiltonian constraint has already been lost if one fixes the lapse and keeps just a spatial trace in the action. Conversely, the printed isolated quadratic scalar has a positive time kinetic coefficient and positive squared propagation speed. An extra source or independent effective theory needs its own consistency argument.

I checked the [journal version, pp. 4–5](https://authors.library.caltech.edu/119082/1/PhysRevD.107.024002.pdf) against [2209.07543v1](https://arxiv.org/pdf/2209.07543v1) and the model restatement in [2305.11224, Eqs. 2–5](https://arxiv.org/pdf/2305.11224). The journal copy is [Caltech107.pdf](https://authors.library.caltech.edu/119082/1/PhysRevD.107.024002.pdf).

## A calculation before imposing equations of motion

Use \(c=\hbar=1,\ \kappa=8\pi G=\ell_p^2\), signature \((-+++)\), \(R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\cdots\), \(R_{\sigma\nu}=R^\rho{}_{\sigma\rho\nu}\). Take perturbations with vanishing surface terms or supply matching boundary terms. A compact-support bulk identity alone does not determine the action on a finite null boundary.

Put \(b=1-\epsilon\phi(t,x,y,z)\), lapse one, shift zero, \(\gamma_{ij}=b\delta_{ij}\). Direct contraction gives

\[
 \sqrt{-g}R=3\sqrt b\,\ddot b-2 b^{-1/2}\Delta b
                +\tfrac32 b^{-3/2}|\nabla b|^2 .
\]

The coefficient of \(\epsilon\) is \(-3\ddot\phi+2\Delta\phi\). The coefficient of \(\epsilon^2\), before integrations by parts, is
\[
 \tfrac32\phi\ddot\phi+\phi\Delta\phi+\tfrac32|\nabla\phi|^2
 =-\tfrac32\dot\phi^2+\tfrac12|\nabla\phi|^2
 +\tfrac32\partial_t(\phi\dot\phi)+\partial_i(\phi\partial_i\phi).
\]
Thus the restricted EH bulk density, in units \(1/(2\kappa)\), is \(B=-3\dot\phi^2/2+|\nabla\phi|^2/2\). The ADM check gives \(K^i{}_j=-\epsilon\dot\phi\,\delta^i_j/2+O(\epsilon^2)\). The combination \(K_{ij}K^{ij}-K^2\) contributes \((3-9)\dot\phi^2/4\). Reversing the orientation of the unit normal leaves it unchanged. The intrinsic curvature gives the displayed gradient term. A control metric with \(h_{xx}=-h_{yy}=u(t,z)\) instead gives \((\dot u^2-u_z^2)/2\) in the same units. The relative kinetic sign is fixed.

## Where the difference enters

| Passage in Li, Lee, Chen & Zurek | Check |
|---|---|
| (2), (23) | Interpret the perturbation as \(h_{ij}=-\phi\delta_{ij}, h_{0\mu}=0\). The background in the line element is subtracted. |
| (12)–(15), (16)–(21) | The effective stress and the occupied ensemble are additional assumptions. An order \(h^2\) source cannot cancel an order \(h\) vacuum constraint in a regular perturbation expansion about empty Minkowski space. |
| (22) | Their first line has \(+h_{\mu\nu}G^{(1)\mu\nu}/(2\kappa)\). Varying EH with respect to the **covariant** metric gives \(-\sqrt{-g}G^{\mu\nu}/(2\kappa)\). Integrating the first variation along \(g=\eta+\epsilon h\) supplies another \(1/2\). The EH quadratic term is \(-h_{\mu\nu}G^{(1)\mu\nu}/(4\kappa)\). The contracted second line of (22) uses integration by parts. |
| (24) | \(hG^{(1)}=\phi(\Delta-3\partial_t^2)\phi\). Their free part indeed becomes \(3\dot\phi^2-|\nabla\phi|^2=-2B\). The same normalization discrepancy occurs for a transverse-traceless test perturbation in (22). The ratio compares the free terms with a fixed EH normalization and discarded surface terms. |
| (25)–(26) | With no source the restricted Euler equation from either normalization is \(3\ddot\phi-\Delta\phi=0\). This establishes the restricted sound speed only. If the interaction is inside the same prefactor as in (22), varying (24) gives \(\kappa\,\delta L_{\rm int}/(6\delta\phi)\) on the right of the normalized wave equation. The displayed \(\kappa/c_s^2\) in (25) would give \(3\kappa\). The typography of (24) does not clearly group the interaction. This comparison uses (22) and a fixed external stress. It does not enter the free PSD. |
| (27), (30) and Bub et al. (3)–(5) | With the printed positive action and standard unit-time-kinetic normalization, \(\phi=\sqrt{\kappa/3}\,\chi\) gives \(\dot\chi^2/2\). Their \(\sqrt\kappa\,\bar\phi\) gives \(3\dot{\bar\phi}^2/2\). Spatial-gradient normalization is possible, but then the conjugate momentum is \(3\dot{\bar\phi}\). Unit oscillator commutators with \(1/\sqrt{2\omega}\) require the time normalization. A factor of three in power can be absorbed in a fitted occupation. I preserve the explicit published two-point function in all data comparisons. |

For a fixed source the usual metric interaction is \(+h_{\mu\nu}T^{\mu\nu}/2\). Rescaling it along with the gravity term by −2 leaves the classical linear field equation invariant. An overall normalization of a standalone free equation is undetermined. Quantization, a source coupling and comparison to a positive tensor sector make these choices consequential.

## Constraints and conventions

The independent symbolic run [src/eh.py](src/eh.py) evaluates every Ricci component and both metric signs, and checks all equalities by subtraction. See [the run](logs/eh.log). At linear order
\[
 G_{00}=\Delta\phi,\qquad G_{0i}=\partial_i\dot\phi,\qquad
 G_{ij}=\tfrac12\partial_i\partial_j\phi+
 \delta_{ij}(\ddot\phi-\tfrac12\Delta\phi).
\]
The restricted equation sets only \(G_{ii}=0\) summed over space. The lapse equation gives \(-|\mathbf k|^2\phi_{\mathbf k}=0\). With the usual vacuum boundary conditions finite nonzero spatial wavenumbers vanish. A homogeneous solution must have \(\ddot\phi=0\), and is no oscillatory scalar. The linear tidal curvature \(R_{0i0j}=\delta_{ij}\ddot\phi/2\) would be observable for a genuinely sourced mode. [Bub et al., discussion of the proper detector frame](https://arxiv.org/pdf/2305.11224#page=6) explicitly recognize the failure of the vacuum field equations.

Under \(g\to-g\) in four dimensions at fixed curvature convention, the connection and covariant Ricci tensor stay fixed while \(R\to-R\). Both bulk signs flip. To keep the same positive tensor sector one flips the Einstein-action prefactor or the curvature convention too. Neither operation changes the scalar-to-tensor sign or supplies a factor of two.

For a **four-dimensional Weyl** rescaling \(g=e^{2\sigma}\bar g\), integration by parts yields \(e^{2\sigma}[\bar R+6(\bar\nabla\sigma)^2]\sqrt{|\bar g|}\). In Euclidean \(S_E=-\int\sqrt g R/(2\kappa)\) this gives a negative gradient direction. [Gibbons, Hawking & Perry (1978)](https://doi.org/10.1016/0550-3213(78)90161-X) address the contour of the gravitational integral. A Euclidean contour prescription does not turn a Lorentzian lapse constraint into a propagating field. The pixellon metric perturbs only space. A full Weyl factor leaves null cones unchanged, though clock and endpoint physics still matter.

The calculation does not test the stability of an unknown nonlocal completion, a boundary degree of freedom, or the authors' full effective stress tensor. It rules out identifying this free scalar calculation with an unconstrained propagating mode of source-free four-dimensional EH. See [formal scope](PROOF.md).
