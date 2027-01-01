# How large is the orbit-supported solution in the model?

## 1. Conventions and inputs

Use $\hbar=c_{\rm light}=1$, $P=G^{-1/2}$ (unreduced), $Q>0$ in units of hypercharge $Y_H=1/2$, and write $g$ for **the squared** running hypercharge coupling. The canonical field has $F_{\theta\phi}=Q\sin\theta/(2\sqrt g)$. Thus the charge-weighted field is $\mathcal B=\sqrt g\,|B_Y|=Q/(2r^2)$. In the broken, purely electromagnetic model replace $\sqrt g$ by $e$. The two fields cannot be interchanged in the vector fluctuation operator.

The numerical branches use the following inputs. The PDG columns come from [2026 Table 1.1](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-phys-constants.pdf) and the [electroweak review, Eqs. 10.24, 10.29 and 10.33–34](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-standard-model.pdf). Parentheses are uncertainties on the last digits. Masses are in GeV except where indicated.

| Input | reference replay | 2026 central run and sensitivity inputs |
|---|---:|---:|
| $m_e$ in MeV | 0.51099895 | 0.51099895069(16) |
| $m_W$ | 80.3692 | 80.3625(77) |
| $m_H$ | 125.20 | 125.13(11) |
| $m_Z$ | 91.1880 | 91.1879(20) |
| $\alpha(0)^{-1}$ | 137.035999 | 137.035999177(21) |
| $\hat s_Z^2$ in MS-bar | 0.23122 | 0.23122(6) |
| $\hat\alpha_Z^{-1}$, matching convention | 127.951 | 127.951 with an assigned ±0.020 sensitivity |
| $G_F$ in GeV$^{-2}$ for $v_F$ | diagnostic only | $1.1663785(6)\,10^{-5}$ |
| Planck input | $P=1.220890\,10^{19}$ | $G_{\rm SI}=6.67430(15)\,10^{-11}$ |

The measured parameters have no exact point values. I kept the reference model’s electroweak matching value separate from the measured low-energy fine structure constant. The width on the former is a scenario choice. $v_F=(\sqrt2G_F)^{-1/2}=246.219672$ GeV at the central value. This derived scale supplies no additional mass input. The W and Z inputs use the PDG energy-dependent width convention. Complex-pole masses differ. The W average in Eq. (10.33) excludes the discrepant CDF measurement. For SI conversions the 2026 run uses the defining values of $h,c_{\rm light},e_{\rm SI}$, giving $P=\sqrt{\hbar_{\rm SI}c_{\rm light}^5/G_{\rm SI}}/(\mathrm{J/GeV})$. The reference run preserves its rounded conversions. The rectangular input run propagates all displayed widths at once. Only the diagnostic $v_F$ depends on $G_F$, and $\alpha(0)$ does not enter the orbital charge test. It has no assigned coverage probability. The other masses in the ramp are fixed model inputs in [the code](src/cert.cpp).

## 2. Radius, stiffness and orbital condition

With $ds^2=-N^2Fdt^2+dr^2/F+r^2d\Omega^2$, put $F=1-2Gm(r)/r$. Magnetic energy density $Q^2/(8gr^4)$ gives $m'=\pi Q^2/(2gr^2)$ and $T^r_r=T^t_t$, hence $N=1$ after time normalization. A double zero requires $m(r_e)=r_e/(2G)$ and $m'(r_e)=1/(2G)$. At constant coupling this is magnetic RN with $M_{\rm ext}=r_e/G$. The reference model uses the following local running prescription with $b=41/6$.

$$
g_Z=\frac{4\pi}{(1-\hat s_Z^2)\hat\alpha_Z^{-1}},\quad
g^{-1}=g_Z^{-1}-\frac b{8\pi^2}\log(\mu/m_Z),\quad
r_e=\frac{\sqrt{\pi/g}\,Q}{P},\qquad \mu=P\sqrt{g/(2\pi Q)} .
$$

Treating that prescription as a local magnetic energy density, $r\,\partial_r(1/g)=b/(8\pi^2)$. With $\eta=bg/(16\pi^2)$, the horizon temperature $T=(1-2Gm')/(4\pi r_h)$ has $T'_e=(1-\eta)/(2\pi r_e^2)$. Differentiating $M(r_h)=r_h/(2G)+\int_{r_h}^\infty m'(s)ds$ gives $M''_e=(1-\eta)/(Gr_e)$. Consequently $M-M_e=2\pi^2 CT^2+\cdots$ with $C=r_e^3/[G(1-\eta)]$. The electromagnetic effective action, matching, exterior mass and force beyond this prescription remain physical inputs. For example, extrapolating the same logarithm to all radii would change $M_e$ by $+\eta r_e/G$ already. The mass column uses the RN proxy.

Let $D=9Q$ denote the large-flux free central charge, $f$ the fraction of active loops, $y=1/\ell$ the inverse clock length. Two near-extremal ends continued to the global throat give the positive $Cy^2$ cost. The vacuum subtraction in [the stress calculation](BIT_AND_ANEC.md) gives
$$
E(y)=Cy^2-Dfy/8,\quad y_*=\frac{Df}{16C},\quad E_b=-E(y_*)=Cy_*^2 .
$$
For equal masses $M$ separated by $d$, the centripetal force is $M\Omega^2 d/2$. Taking the attraction to be $2\chi GM^2/d^2$ gives $\Omega^2=4\chi r_e/d^3$. The reference model sets $\chi=(1+g/g_Z)/2$, which recovers $\chi=1$ for equal couplings. A long-distance electromagnetic force alone would use another matching. The [original MMP condition, Eq. 6.51](https://arxiv.org/pdf/1807.04726#page=22) is $\Omega\ell\ll1$. Here we test $\Omega\ell\le\kappa$. Saturation at one already rotates the binary by $\pi$ in a leading transit. [MMP §8](https://arxiv.org/pdf/1807.04726#page=27) also take the separation below the electroweak length to approximate all fermions as massless. Here $d m_H=x\sqrt Q$ is of order $10^6$ at the sharp optimum. Extended transmission along restored lines is a separate assumption.

## 3. Sharp transmission and the maximum

For the point-field model proved [here](PROOF.md), $x=dm_H/\sqrt Q$, $u=(x/2)^{2/3}$ and $f=(1-u)_+$. The orbit test gives
$$
1024\chi r_e C^2\le\kappa^2d^3D^2 f^2,\qquad
Q^{7/2}\le\frac{81\kappa^2(1-\eta)^2}{1024\chi}
\left(\frac{g}{\pi}\right)^{7/2}\left(\frac{P}{m_H}\right)^3x^3 f^2 .
$$
The endpoints give zero. In the interior $x^3 f^2=8u^{9/2}(1-u)^2$ has log derivative $9/(2u)-2/(1-u)$. The unique maximum has $u=9/13$, $f=4/13$, $x=1.15206963831$ and $M_*=0.1447669658333851262\ldots$. Thus
$$
Q_*=\frac{g}{\pi}(P/m_H)^{6/7}
\left[\frac{81M_*\kappa^2(1-\eta)^2}{1024\chi}\right]^{2/7}.
$$
This is implicit in $Q$ through $g$. Fixed couplings give the exact $\kappa^{4/7}$ scaling. With running, the [fixed point argument](PROOF.md) is needed.

| Quantity at this particular optimum | reference inputs | Updated central inputs |
|---|---:|---:|
| $Q_*$, continuous | 5,280,126,243,985.909 | 5,282,642,885,771.373 |
| $g$ | 0.17128256 | 0.17128196 |
| $\eta$ | 0.00741184 | 0.00741181 |
| $\chi$ | 1.170377 | 1.170375 |
| $r_e$ (m) | $3.65488\,10^{-22}$ | $3.65662\,10^{-22}$ |
| $M_{\rm ext}$ proxy (kg) | 492162 | 492398 |
| $d$ (m) | $4.17237\,10^{-12}$ | $4.17570\,10^{-12}$ |
| $\ell$ (m) | $2.06037\,10^{-7}$ | $2.06235\,10^{-7}$ |
| $\pi\ell/c_{\rm light}$ (s) | $2.15911\,10^{-15}$ | $2.16118\,10^{-15}$ |
| $E_b$ (GeV) | 875.23 | 874.81 |
| $d/(\pi\ell)$ | $6.44596\,10^{-6}$ | $6.44493\,10^{-6}$ |

For the sharp model alone the greatest integer at the central updated inputs is 5,282,642,885,771, or 5,282,642,885,766 if restricted to multiples of six. This rounding omits finite-flux corrections. The printed input box encloses $Q_*$ in $5.28\,10^{12}\pm8.92\,10^9$. At fixed $Q$ replacing $g_Z$ by the running value changes $\ell$ by the factor $(g_Z/g)^{3/2}/(1-\eta)=0.649$ at the edge. The sign of this comparison depends on what is held fixed.

| $\kappa$ | 0.1 | 0.25 | 0.3 | 0.5 | 1 | 2 |
|---|---:|---:|---:|---:|---:|---:|
| Sharp reference $Q_*/10^{12}$ | 1.4281 | 2.4029 | 2.6651 | 3.5620 | 5.2801 | 7.8271 |

## 4. Finite exterior, held configurations and lifetime

Replacing the step fraction by the specified Higgs ramp, barriers and finite exterior changes the variational problem. The [all-separation enclosure](PROOF.md) gives $5.31\le Q_{\rm sup}/10^{12}<5.38$ for either central set, with $3.6756<r_{\rm sup}/(10^{-22}\,\mathrm m)<3.7243$. In the input box use $5.28$ and $5.40$, respectively, and $3.654$ and $3.739$ for the radius in units of $10^{-22}$ m. Here the radius is the reference sphere, not a proper length or the corona size. Both reflection and the specified current-mass quark model are included. These intervals enclose a supremum of a model satisfying kinematic tests. They say nothing about formation.

Removing the orbital requirement removes this charge argument. Formal extrapolation of $\pi\,16C/(9Q)$ to the even Higgs threshold gives $4.38\,10^{16}$ yr. Equating the same expression to $4.35\,10^{17}$ s gives $Q=1.1234\,10^{29}$ and $r_e=8.80$ μm. At Higgs onset the scale hierarchy needed for well-separated symmetric mouths fails. None of these extrapolations constructs a static supported geometry.

With $\varrho=g/(4\pi\alpha(0))$, magnetic dipole power is $P_{\rm em}=(2/3)\varrho GM^2d^2\Omega^4$ and $E_{\rm orb}=-\chi GM^2/d$. Energy balance gives
$$
\dot d=-\frac{32\chi\varrho r_e^2}{3d^2},\quad
T(d,d_0)=\frac{d^3-d_0^3}{32\chi\varrho r_e^2},\quad
T(d,0)=\frac{\ell^2}{8\kappa^2\varrho r_e}\quad(\Omega\ell=\kappa).
$$
The positive lifetime to formal merger, about 0.026 s at the sharp edge, differs from time **inside** a shrinking admissible interval, which goes to zero at a tangency. The usual circular binary quadrupole expression $(32/5)G(M/2)^2 d^4\Omega^6$ gives coefficient $8/5$ for full separation, compared with $2/15$ printed in MMP (6.53). Its ratio to dipole power is about $5.27\,10^{-10}$ at the sharp optimum. The scalings in (6.52–54) give many transits to merger in the large-charge short-return regime, despite the word “small” after (6.54). The [separate scan](RESOLUTION.md) checks other maxima and their sensitivity.
