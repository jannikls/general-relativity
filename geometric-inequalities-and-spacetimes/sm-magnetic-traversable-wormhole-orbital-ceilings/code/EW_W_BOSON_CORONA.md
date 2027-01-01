# Electroweak branches, flux sectors and pair creation

## 1. Which field destabilizes which vacuum?

For a uniform field, the transverse covariant momenta have commutator of magnitude $|qB|$. Factoring the transverse kinetic energy into creation and annihilation operators yields $(2n+1)|qB|$. With gyromagnetic factor two, the spin term contributes $-2s_z|qB|$ for the aligned orientation. Thus
$$
E^2=p_\parallel^2+m^2+(2n+1-2s_z)|qB|.
$$
A spin-up Dirac particle has zero transverse cost in the lowest level. A broken-phase charged $W$ has $s_z=1$ and $E^2=p_\parallel^2+m_W^2-eB$. The homogeneous broken vacuum has an unstable mode for $eB>m_W^2$. The [Ambjørn–Olesen condensate](https://inspirehep.net/literature/265661) changes the background itself.

In the high-field symmetric phase $W^\pm$ have **zero hypercharge**. The tachyon formula using electromagnetic $Q$ cannot be applied there. The Higgs quadratic term at the origin is $-m_H^2/2$ at tree level, while hypercharge $1/2$ gives the scalar ground cost $\mathcal B/2$. This gives the classical restoration diagnostic $\mathcal B=m_H^2$. The numerical model uses a clipped linear interpolation of the averaged Higgs square between the two field values, following the estimate in [Maldacena §2, Eq. (8)](https://arxiv.org/abs/2004.06084). A mass along a path is taken proportional to the square root of that average. This additional prescription does not solve the non-Abelian equations.

| Central 2026 diagnostic | Value |
|---|---:|
| $m_e^2$ | $2.61120\,10^{-7}$ GeV$^2$ |
| $m_W^2$ | 6458.13140625 GeV$^2$ |
| $m_H^2$ | 15657.5169 GeV$^2$ |
| $\sqrt{\mathcal B}$ at the sharp orbit edge | $8.77035\,10^{11}$ GeV |
| $\mathcal B/m_W^2,\ \mathcal B/m_H^2$ | $1.191\,10^{20},\ 4.913\,10^{19}$ |
| Isolated estimates $r_H=\sqrt{Q/2}/m_H,\ r_W=\sqrt{Q/2}/m_W$ | $2.563\,10^{-12}$ m, $3.991\,10^{-12}$ m |

Mass squares in the table are products of central decimals. [Chernodub, Goy and Molochkov, Eqs. 10–11](https://arxiv.org/pdf/2206.14008#page=2) report bosonic lattice pseudocritical fields $0.68(5)m_W^2$ and $0.99(2)m_H^2$ in charge-weighted units. [The 2026 spectrum study by the same authors](https://arxiv.org/abs/2601.14573) also treats crossovers. Neither result is a two-mouth simulation with chiral fermions. Even a simple replacement of the restoration scale by $\lambda m_H^2$ changes the frozen sharp edge by $\lambda^{-3/7}$. The microscopic thresholds cannot be inferred exactly from vacuum masses.

## 2. Spherical stability diagnostics

For Chern number $n$ on a round sphere the scalar eigenvalues are $[j(j+1)-(n/2)^2]/r_e^2$ with $j=|n|/2,|n|/2+1,\ldots$, giving the lowest cost $|n|/(2r_e^2)$. In the equal-radius product, the scalar AdS$_2$ indicial roots are $1/2\pm\sqrt{1/4+m_{\rm eff}^2r_e^2}$. Requiring real roots gives the Breitenlohner–Freedman (BF) diagnostic.

For even $Q$ the Higgs components see $n=Q/2$. For odd $Q$ with the minimal weak center flux they see $(Q\pm1)/2$. Testing the lighter component gives
$$
2m_H^2r_e^2\le
\begin{cases}Q+1 & Q\ \text{even},\\ Q& Q\ \text{odd}.\end{cases}
$$
An unconditional $+1$ would fail in the odd sector. The upstream Lean identity assumes an even-sector effective mass. Minimal non-Abelian flux energy also affects the reference geometry at small charge. The large-charge central thresholds in the common RN prescription are both about $1.94239\,10^{32}$, separated by about one charge unit.

A [charged vector harmonic](https://arxiv.org/abs/hep-th/9308054) has an exceptional polarization $j=|n|/2-1$ only for $|n|\ge2$. Its angular eigenvalue including the magnetic moment is $-|n|/(2r_e^2)$. The minimal weak and color backgrounds have root differences of magnitude zero or one, so this instability is absent in that symmetric sector. For the hypothetical broken electromagnetic branch $n=Q\ge2$ and the BF test becomes $m_W^2r_e^2-Q/2\ge-1/4$. The large root using $e^2=4\pi/127.951$ is $3.60772\,10^{32}$. Equality on the product does not determine the global onset of hair or stability on a finite throat. The transition region cannot be described by a continuous family of bare electromagnetic RN solutions. See [Gervalle and Volkov](https://arxiv.org/abs/2504.09304).

## 3. Lowest levels and gauging

Use the quotient compatible with minimal weak and color center fluxes. Other allowed global forms of the gauge group can restrict the charge lattice. For a Weyl field the angular Dirac zero modes of signed flux $n$ have a single two-dimensional chirality and multiplicity $|n|$. For $n>0$ the two polar regularity conditions in a rotating spin frame are $m-1/2\ge0$, $n-m-1/2\ge0$ for half-integer $m$. Reversing the flux exchanges chirality.

Put $w=(Q\bmod2)/2$, $j=(((Q+1)\bmod3)-1)/3$ and $C_i=(j,j,-2j)$. In one left-handed generation the fluxes are
$$
Q/6\pm w+C_i,\quad -Q/2\pm w,\quad -2Q/3-C_i,\quad Q/3-C_i,\quad Q .
$$
They are integral with sum zero. At $Q\ge7$ the signs agree weakly with hypercharge by $w+|C_i|\le7/6$. Direct substitution through six handles the remaining cases. Three generations give $D=3\sum |n|/2=9Q$ for $Q\ge2$, and $12$ for one. The lepton subtotal is $3Q$. The mixed gravitational and cubic hypercharge sums vanish per generation, with quark cubic $-3/4$ and lepton cubic $+3/4$. Anomaly matching constrains the infrared description. It does not by itself guarantee three generations of transmitting lepton channels.

In the projected coset prescription each gauged $U(1)$ removes one and $SU(N)_k$ removes $k(N^2-1)/(k+N)$. For $6\mid Q$, counting positive doublet and triplet copies gives $k_2=3Q/2,\ k_3=2Q$. Thus
$$
D_{\rm IR}=9Q-1-3k_2/(k_2+2)-8k_3/(k_3+3).
$$
For odd $Q$ the weak subtraction becomes one. For nonzero color residue the color centralizer gives $SU(2)$ on the first two colors and one Abelian term. [Exact rational results for all 600 charges](evidence/exact.txt) give $D_{\rm IR}=36/5,62/5,59/3,2428/55$ at $Q=1,2,3,6$. The removal tends to 12 along multiples of six. In the [Maldacena–Qi reduction, Eqs. 4.44–45](https://arxiv.org/pdf/1804.00491), normalizability requires $n<A-1/2$ for $A=D_{\rm IR}/8$. This gives the quoted floor away from a half-integer and excludes a zero-binding threshold state at equality. None of the 600 rows hits that exception. A positive entry is not a controlled small-$Q$ wormhole.

## 4. Electric Schwinger effect, magnetic decay and weak-field validity

For a uniform parallel electric and magnetic field the one-loop spinor vacuum decay density is
$$
2\,\mathrm{Im}\,\mathcal L=\frac{e^2|EB|}{4\pi^2}
\sum_{n\ge1}\frac{\coth(n\pi |B/E|)}{n}
e^{-n\pi m_e^2/|eE|}.
$$
Each level contributes the electric tunneling factor with its transverse mass. Summing the single ground state and doubled excited levels gives the hyperbolic cotangent, and expanding the vacuum persistence logarithm gives $1/n$. See [Kim and Page, Eq. (1)](https://arxiv.org/abs/hep-th/0301132). At $E=0$ the massive-electron rate vanishes. $eB=m_e^2$ marks a weak-field crossover, not an electric pair-production threshold. An orbit can induce electric fields. Their invariant electric component and screening require the driven solution.

For a hypothetical monopole of magnetic charge $n$ times the unit $2\pi/e$, a flat local circular instanton of radius $R$ has action $2\pi R m-\pi R^2 |q_m B|$. Extremization gives $\pi m^2/|q_m B|=\pi Q (m/P)^2/|n|$ using the electromagnetic RN radius. In the ideal Euclidean AdS$_2$ disk put $\gamma=|q_m B|r_e^2$. The perimeter and area give $2\pi[m r_e\sinh u-\gamma(\cosh u-1)]$, with saddle $\tanh u=mr_e/\gamma<1$. The probe exponent is $2\pi[\gamma-\sqrt{\gamma^2-m^2r_e^2}]$, larger than the local estimate. For unit magnetic charge and a mass strictly below the equal-charge extremal RN mass, this probe calculation illustrates the **inequality** in [Maldacena Eq. 13](https://arxiv.org/pdf/2004.06084). It omits backreaction, spin, finite throat and prefactors.

For $10^{17}$ GeV and unit charge the leading coefficient is $2.10764\,10^{-4}$. It gives 147.53 at 700,000 and exceeds 150 only above about $7.12\,10^5$. Substituting a charge-six RN proxy at $Q=100$ gives about $6.46\,10^4$ with the low-energy electric coupling or $2.75\,10^4$ with the small-hole running hypercharge proxy, including the $1/6$ in the flat formula. An extremal fragment can be at the probe threshold. No unique $4.7\,10^4$ or exact black-hole emission rate follows.

Finally $\mathcal B\le\epsilon m^2$ and $(mr_e)^2\le1$ imply $Q\le2\epsilon$ identically. For the replay at $10^{10}$, $\mathcal B/m_e^2\simeq1.63\,10^{33}$. At $\mathcal B=m_e^2$ on the low-energy branch, $Q=2\alpha(0)P^2/m_e^2\simeq8.33\,10^{42}$, $r_e\simeq7.88\,10^8$ m, $M\simeq5.34\,10^5 M_\odot$ and $m_e r_e\simeq2.04\,10^{21}$. A controlled expansion needs a field well below that equality. The estimate $2m_e r_e\log(300Q)$ at the W scale is about $1.43\,10^{13}$ with its low-energy radius. This is a path estimate. None of these scales authorizes inserting electron Euler–Heisenberg coefficients into a restored throat.
