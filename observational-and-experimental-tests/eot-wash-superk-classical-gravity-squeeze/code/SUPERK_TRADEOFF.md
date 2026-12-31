# Radiation, acceleration and diffusion

**A common Gaussian length gives a conditional white-noise band of approximately 4.93–37.06 µm.** Replacing white noise by a Lorentzian with $\omega_c=c/R_0$ moves the lower endpoint to **64.43 nm**. The first number requires a model of MeV photon acceptance. The second depends on an approximate heat budget. Both require the same strong tensor-to-scalar and scale assumptions. These are intersections of constraints with different statistical meanings.

## Counts and the photon model

The 17 complete SK-I markers in [Bays et al., Fig. 12](https://arxiv.org/abs/1111.5031) give exactly **376**. One additional clipped error bar on the left edge suggests **377** for the pre-angle-cut plot. Use both. [Provenance](DATA_PROVENANCE.md) explains the reconstruction. All displayed events are allowed as possible signal, including sidebands and the 50–78° interval outside the fitted regions. The count covers the plotted sample. Only the signal integral is restricted to 20–80 MeV. Subtract zero background. No fitted atmospheric-neutrino prediction enters. For a count N solve

$$e^{-U}\sum_{j=0}^N U^j/j!=0.05.$$

This is the one-sided 95% upper mean for a Poisson count with zero assumed background, conditional on a fixed selection, independent events and the count reconstruction. Positive unknown background makes the all-count construction conservative for the signal mean. Multiplication by 1.05 is a chosen allowance, without a detector-specific coverage guarantee.

| Count | U | 1.05 U | DP endpoint | Equivalent white power cap |
|---|---:|---:|---:|---:|
| 376, complete-marker convention | 409.49561 | 429.97039 | 6.38517 nm | 3.81354×10⁻²¹ W/kg |
| 377, clipped point included | 410.53795 | 431.06485 | 6.37976 nm | 3.82325×10⁻²¹ W/kg |

In the Diósi convention, use $d\Gamma/d\ln E=K Z^2/R_0^3$ per coherent nucleus with $K=Ge^2/(12\pi^{5/2}\epsilon_0 c^3)=3.42105254\times10^{-65}$ m³/s. [Donadi et al.](https://arxiv.org/abs/2111.13490) pioneered the Gran Sasso radiation constraint. Their Penrose rate convention is larger by $8\pi$, so 0.54 Å rescales to approximately 0.184 Å at fixed yield. Keep the convention consistent when comparing [XENONnT](https://arxiv.org/abs/2506.05507v2). The MeV extension assumes coherent elastic emission modulated by an oxygen form factor. Its validity at these energies is part of the hypothesis.

For E in MeV define $u=(1.80 E/197.327)^2$ and $F^2=(1-u/8)^2e^{-u/2}$. The 22.5 kt × 1497 day water exposure gives $N_\mathrm{O}T=9.728097\times10^{40}$ oxygen-nucleus seconds. Count only photons from oxygen converting to an electron–positron pair. Model the pair fraction by $f=1-3.343\times10^{23}\sigma_\mathrm{KN}/0.0160$ with the standard total Klein–Nishina cross section per electron in cm². At 20, 40 and 80 MeV the values are 0.368, 0.635 and 0.794. [XCOM](results/xcom.csv) gives 0.440, 0.650 and 0.804 in water. Cross sections alone do not measure reconstruction efficiency.

Use the [Fig. 10 selection proxy](data/efficiency.csv) in steps and an additional factor 0.8. For white noise the dimensionless response is

$$J=64\int_{20}^{80} 0.8\,\epsilon(E) f(E) F^2(E)\,dE/E=33.63326327.$$

Thus the predicted count is $1.1193261334\times10^{-22}\ \mathrm{m}^3/R_0^3$. The proxy uses positron efficiency at the incident photon energy, with no migration matrix. It omits free hydrogen emission and Compton candidates. Containment, conversion location, angular reconstruction, the solar and spallation cuts, and the survival of two-track events require a photon simulation or a calibration sample. The factor 0.8 is unverified. Pair production in water, including conversion in electron fields, is distinct from emission by oxygen. No claim is made that every emitted photon interacts in the fiducial volume. For 377 events, removing that factor gives 6.87 nm. Halving the assumed efficiency gives 5.06 nm.

[OpenRSI physics-commons #11742](https://github.com/OpenRSI-Foundation/physics-commons/issues/11742) already reports the Super-K DP idea and a 7.31 nm 95% all-angle lower estimate with 377 events and a wider energy interval. It is an non-peer-reviewed submission. Its background-modelled result was not used.

## Translating a common noise moment

Use a Gaussian-regulated continuous Newtonian ansatz with the trade-off of [Oppenheim, Sparaciari, Šoda and Weller-Davies](https://arxiv.org/abs/2203.01982) in the normalization defined here. For the ultra-local class, x is direct decoherence and y is diffusion. Write

$$D(k)=x+(4\pi G/\hbar)^2y/k^4,\qquad xy\ge1/4,\qquad x,y\ge0.$$

AM–GM gives the modewise DP floor $4\pi G/(\hbar k^2)$. The DP kernel saturates the floor mode by mode. See also [Tilloy and Diósi on least decoherence](https://doi.org/10.1103/PhysRevD.96.104045). A single constant pair x,y need not do so at all k. For Gaussian single-body smearing, integrate $\hbar^2 k^2 D(k)e^{-k^2R_0^2}/2$ with measure $d^3k/(2\pi)^3$. The resulting specific heating for point constituents is

$$P_\mathrm{DP}=D_*/R_0^3,\quad D_*=G\hbar/(4\sqrt\pi),\qquad
P_\mathrm{local}=A x/R_0^5+2\sqrt\pi G^2 y/R_0,\quad A=3\hbar^2/[4(4\pi)^{3/2}].$$

The recast assumes that the same diffusion moment controls the radiation rate for each class. Set $P_\mathrm{SK}=D_*/R_\mathrm{DP,SK}^3$. Dropping positive heating terms gives a necessary lower bound $(A x_\min/P_\mathrm{SK})^{1/5}$. This calculation does not establish sufficiency of every point above it.

**Ultra-local floor.** The one-sided differential acceleration budget is $(1.74\times10^{-15})^2$ in SI units from [Armano et al.](https://repo.uni-hannover.de/bitstreams/944f70e6-8598-40f3-bdd9-fee7060fe891/download). The direct component can only add to it. The finite-cube calculation in [PROOF.md](PROOF.md) gives $y\le9.917822\times10^{-13}$ for $R_0\le100$ nm and hence $x\ge2.52071\times10^{11}$. Larger lengths already exceed both proposed ultra-local lower bounds. The measured central noise is a budget, without a 95% interpretation. This finite, differential, Gaussian-regulated calculation does not address every exclusion argument for noise throughout space in the original paper (preprint Eqs. 44–45).

**Covariant scenario.** For the [LVK O1–O4a Table III](https://arxiv.org/abs/2508.20721) uniform amplitude prior and $f^3$ spectrum use $\Omega(25\,\mathrm{Hz})\le10^{-9}$. [Oppenheim and Sajjad v2, September 2026](https://arxiv.org/abs/2605.05375v2) Eq. 91 gives $D_t=\alpha^{-1}\lesssim12\pi^2\Omega(H_0/2\pi f)^3=3.25596\times10^{-67}$ at 67.9 km s⁻¹ Mpc⁻¹. Use the paper's rounded ceiling $3.3\times10^{-67}$. In Eqs. 100–102, full positivity gives $\beta\le\alpha/4$, so $C_s=(\alpha-\beta)/2\ge3\alpha/8$. The tighter direct coefficient inequality here follows from Eq. 101. The paper’s summary table instead combines a scalar diffusion ceiling with the minimum in Eq. 102. The adopted Newtonian SI map is $x=2C_s(4\pi G)^2/c^3$, giving $x_\min=5.93357437\times10^{22}$. This is an effective extrapolation of the local term. It requires the map, a common smearing length, full positivity and scale-independent couplings. It is not a bound on the full frequency-dependent action. With the same map, α > 0 and transverse positivity 3β < α, Eq. 101 still implies $C_s>α/3$. The corresponding floor on x is 8/9 of the full-positivity value, despite an unbounded scalar-to-tensor diffusion ratio. This gives about 4.81 µm white and 62.93 nm tied at N = 377.

**Data vintage.** The reference uses the rounded O1–O4a ceiling throughout. Keeping the same Hubble constant and avoiding intermediate rounding gives 4.941 µm and 64.61 nm. Substituting only the newer [LVK O1–O4c1 Table IV](https://arxiv.org/pdf/2608.23477#page=19) uniform-prior cap 7.5×10⁻¹⁰ gives 5.234 µm and 68.43 nm by the same unrounded calculation. The newer data overlap the earlier runs and must not be multiplied in as independent evidence.

## The six lower endpoints

| Model | White, N = 376 | White, N = 377 | Lorentzian at c/R₀, either count | Driver with cutoff |
|---|---:|---:|---:|---|
| DP | 6.38517 nm | 6.37976 nm | 0.0445782 nm | XENONnT proxy |
| Ultra-local | 26.2131 nm | 26.1998 nm | 0.505013 nm | XENONnT proxy × LPF |
| Full positivity, scale-free | 4.93034 µm | 4.92784 µm | 64.4322 nm | Heat estimate × LVK |

Numbers display calculation precision. For example, 0.045 nm is rounded up from the evaluated endpoint. [The proof](proof/Squeeze.lean) uses outward-safe thresholds. Under white noise, XENONnT alone supplies the comparison power $P_X=3\hbar^2(3.7\times10^{-3})/(4m_0^2)=1.11922\times10^{-17}$ W/kg. The corresponding DP, ultra-local and covariant endpoints are 0.446 nm, 5.309 nm and 0.999 µm. The collaboration's separate 95% DP limit is 0.45 nm.

## What changes with colour

Assume a temporal spectrum $S(\omega)=1/[1+(\omega R_0/c)^2]$. It is a Lorentzian turnover, with no claim of Lorentz invariance. Applying this factor while retaining low-frequency trade-off parameters is a phenomenological sensitivity test. A non-Markovian theory can change the trade-off itself.

For each cap P solve $P R^n[1+(tR)^2]=K_n$ with $n=3,5,5$ and $K_n=D_*,Ax_\mathrm{LPF},Ax_\mathrm{LVK}$. The left side increases strictly for positive R. Use $t=\omega/c$. For Super-K use 20 MeV as an upper envelope on the rate, so even its strongest possible cutoff bound is below the selected limit. For XENONnT take 140 keV to obtain the minimum retained factor in the nominal energy band. This assumes a monotone total-yield interpretation of a published **white-spectrum shape fit**. Reweighting the actual XENONnT likelihood could change the inferred limits. Atomic correlations also matter at small R, as discussed in [arXiv:2608.07205](https://arxiv.org/abs/2608.07205).

| Radius in nm, 377 events | SK upper envelope on endpoint | XENONnT proxy | Heating |
|---|---:|---:|---:|
| DP | 0.03024 | 0.04458 | 0.00463 |
| Ultra-local | 0.3827 | 0.5050 | 0.3426 |
| Covariant scenario | 16.12 | 21.27 | 64.43 |

Heating uses 10⁻¹¹ W/kg at an assumed 10¹⁴ rad/s. [Adler and Vinante](https://arxiv.org/abs/1801.06857) estimate the residual heat. Bulk heating in a coloured model generally requires a phonon response integral. This is the least directly experimental step in the 64 nm result.

With the 37.064 µm Q endpoint, the covariant ratios are **7.52** and **575** (roughly 580). Using the coarse-grid normalized CLs interpolation (39.414 µm) gives about 8.0 and 612. At 4.93 µm, $c/R_0$ is about $6.1\times10^{13}$ rad/s. An unsuppressed spectrum through 80 MeV must extend to roughly $1.2\times10^{23}$ rad/s. That nine-order extrapolation drives the narrow result. See [SCOPE.md](SCOPE.md) for what survives changes in the theory.

The [full spectral integral](logs/noise.txt) gives 13.60574 nm for SK-I alone in the 377-count tied scalar case. Under the tied model the X-ray proxy gives 21.27380 nm. The heat result ranges from 102.10 to 40.66 nm as the allowance varies from 10⁻¹² to 10⁻¹⁰ W/kg. The updated LVK log-uniform cap is 2.6×10⁻¹⁰, yielding 6.46888 µm and 84.5758 nm. The original log-uniform input 3.2×10⁻¹⁰ gives 6.20574 µm and 81.1365 nm. The later reanalysis of O1–O4a alone gives 3.6×10⁻¹⁰ after different frequency cuts.
