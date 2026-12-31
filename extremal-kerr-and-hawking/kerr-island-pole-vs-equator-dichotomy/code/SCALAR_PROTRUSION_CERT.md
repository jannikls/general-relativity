# Scalar test and the provenance of 0.873

**The scalar is excluded from the mixed-field window for the specified interpolation.** The integrated note §4.2 gives 0.948739 for the real scalar area zero and 0.873093 for photons plus gravitons. The angular note §6.3 gives separate pole and equator columns. Both files already include spin two. Both calculations are identified by their digests in [the input list](evidence/inputs.sha256).

## Direct tests

Let \(D=(r_Q-r_{AH})M/\ell_P^2\). Positive means outside the apparent horizon. These are rounded values of the finite Arb quadrature with the field-specific Kerr angular functions. The [central runs](evidence/darwin.band.512) and [additional endpoints](evidence/darwin.end.512) give the intervals.

| Field | Spin | Pole \(D\) | Equator \(D\) |
|---|---:|---:|---:|
| real scalar | 0.8727 | −5.31862e−4 | −5.60637e−4 |
| real scalar | 0.9480 | −2.11951e−5 | −7.39650e−6 |
| real scalar | 0.9488 | −6.82730e−6 | +8.01791e−6 |
| real scalar | 0.9496 | +7.99516e−6 | +2.39113e−5 |
| photon + graviton | 0.8715 | −1.75353e−5 | −1.66120e−4 |
| photon + graviton | 0.8727 | +8.96293e−5 | −7.46165e−5 |
| photon + graviton | 0.8740 | +2.10169e−4 | +2.84465e−5 |

In the direct scalar run at 0.8727, the uniform upper bound is \(-5.30176267\times10^{-4}\). It covers both poles and every intervening angle. The spin-zero sum includes the spheroidal mode continuing the spherical \(\ell=0\) mode. At the scalar switch it is positive and offsets much of the negative co-rotating band. At \(c=0\) the scalar \(\ell=m=1\) angular density vanishes at the poles and peaks on the equator. The integrated threshold requires all channels.

## Continuous-angle test on a specified source

The separate high-cutoff scan forms 17 even moments. For the disputed interval only, use the unique quadratic in spin through 0.8718, 0.8727 and 0.8737 for each moment. [The interval calculation](evidence/darwin.response.512) gives
\[
 -0.000582514 < D(a,\theta)<-0.000519237
\]
uniformly on the entire proposed spin interval and hemisphere, with the exact spin-dependent potential. This is a theorem for the stipulated polynomial source. It leaves about \(5.19\times10^{-4}\) in displacement before an unmodeled correction could reach zero. A separate nine-knot cubic fit near the estimated scalar switch gives equator 0.94847156, area 0.94873893, pole 0.94924787. The secant signs certify the order for that interpolant. These decimals are useful for regression tests.

For the photon–graviton source at 0.8727, the high-cutoff solution gives \(D(0)=8.50342443\times10^{-5}\) and \(D(\pi/2)=-7.99168078\times10^{-5}\). The derivative with respect to \(\cos^2\theta\) is positive throughout. The boundary of each cap is at colatitude 40.70457° measured from its own pole. The event-horizon offsets are −0.00169085 and −0.00143461 at pole and equator. An area comparison alone misses the polar cap.

## Interpreting the interval

Even for photons plus gravitons, 0.8718–0.8737 is the rounded range of two different angular contacts. It is not an interval enclosing a single unknown critical spin. The higher-resolution fit puts first contact at 0.87175021, below the rounded lower endpoint, and last contact at 0.87371418, above the rounded upper endpoint. The physical interpolation error and the local entropy derivative remain unresolved. See [the numerical proof](NUMERICS.md) and [limitations](SCOPE.md).
