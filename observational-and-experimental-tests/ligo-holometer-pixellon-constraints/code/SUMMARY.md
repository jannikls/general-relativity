In the Holometer reconstruction with the one-sided spectrum convention and fixed independent Gaussian errors, the published pixellon benchmark \(\alpha=1\) is disfavored under both reference cutoff prescriptions. Smaller amplitudes remain viable.

[README](./README.md) · [Discovery report](./DISCOVERY.md) · [Real-data analysis](./HOLOMETER_LIGO_FIT.md) · [Measurement plots](panels.py)

## Independent results

| Measurement | No IR cutoff | With IR cutoff |
|---|---:|---:|
| Holometer test of α = 1 | **4.094σ** | **3.339σ** |
| Holometer conservative 95% upper limit | 0.4488 | 0.5344 |
| S5 published-limit recast | 0.03874 | 23.39 |
| S5 direct fit, enlarged errors | 0.03199 | 13.73 |
| Conditional combined 95% limit | **0.031911688** | **0.533978002** |
| O4b Hanford conditional noise limit | 1.024 | 7.348 |

The joint row uses only S5 and the 704 h Holometer reconstruction. It assumes a common amplitude, a fixed environmental enlargement for S5 and a shared S5 field cutoff in the IR case. With a two-sided interpretation of the Holometer plot the IR joint endpoint would rise to 1.066. The unrounded no-IR endpoint begins 0.0319116879. O4 uses auto spectra only.

The most consequential experimental extension was recovering the [official S5 cross-spectrum](https://dcc.ligo.org/public/0020/P1000112/027/Fig6Left_S5H1H2_highfreq_result.txt). All 1,749 usable bins were fitted, reproducing all 15 published final sub-band statistics. All four O4 strain files were recovered and checksum-verified.

## Both theoretical findings

- **[Negative-variance audit](./AUDIT_2312_06757.md)** — Confirmed. Equation 16 cannot represent the proposed physical variance. The authors already acknowledge the minus sign. The corrected positive sum depends on the physical regulator.
- **[Einstein–Hilbert action audit](./PIXELLON_ACTION_SIGN.md)** — Confirmed factor of **−2** between the published scalar action and restricted EH quadratic action. Vacuum GR removes the propagating scalar through its constraint equations. This discrepancy does not establish a physical ghost in GR.
- **Astrophysical exclusion** — A continuous spectrum extending to 17 MHz gives a conditional VLTI ceiling of \(6.15\times10^{-4}\). Restricting support to a rectangular 20 kHz window centered at 17.6 MHz instead gives 1.17. A universal astronomical exclusion is therefore unjustified.

These two VLTI examples assume a projected 46.6 m separation and squared visibility of 0.80. They carry no observational confidence level.

No measured GQuEST exclusion or separate indexed erratum resolving either theory issue was located. [Priority audit](./PRIORITY.md)

## Certification

Six 256/512-bit runs from three builds agreed on 814 printed quantities. Lean 4.37.1 accepted all 21 proofs and rejected seven live changes. The independent reanalysis and comparison checks are documented in [the reproduction guide](README.md) and [proof notes](PROOF.md). See the [limits of inference](SCOPE.md) and [manifest](SHA256SUMS).
