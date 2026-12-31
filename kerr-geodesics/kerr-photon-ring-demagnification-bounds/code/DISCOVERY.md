# A regular metric can reproduce both the Kerr circle and its demagnification

**Even with a known mass-to-distance ratio, the full critical curve and the half-orbit exponent together can fail to identify Kerr.** This is an existence result about four-dimensional line elements. No source has been identified as the regular solution.

## A concrete coincidence

Take polar Kerr with $a/M=\sqrt{2187/3700}=0.768817976559\ldots$ and spherical orbit $r_K/M=2.7$. In the [Carballo-Rubio et al. metric family](https://arxiv.org/abs/2205.13556) take $M=1$, $b_2=-u$, and

$$
A(r)=B(r)=
\frac{(r-u)^3(r-h)}{(r-u)^3(r-h)+2r^3-u r^2}.
$$

There exist $u=0.134495603396743\ldots$ and $h=1.768656561158667\ldots$ such that the unique exterior photon orbit $r=2.773878899950534\ldots$ satisfies the following equalities exactly. The printed decimals locate the solution. The [existence proof](PROOF.md) uses interval derivatives, a contracting map and a root count.

| Geometric observable | Polar Kerr | Inner-extremal twin |
|---|---:|---:|
| Every projected diameter in $M$ | 10.0068021381 | same |
| Diameter asymmetry | 0 | 0 |
| Every $\gamma$ | 2.8169040710 | same |
| Asymptotic contraction | 0.0597907644 | same |
| Half-period delay in $M$ | 15.62544950 | 15.71864804 |
| Half-period rotation in radians | 4.19853502 | 3.14159265 |

The Kerr minus static advance per polar half-period is **1.0569423663 radians**, rounded on the continuous azimuth branch. This is also the shortest unsigned angular gap modulo $2\pi$. Its origin is the azimuthal advance of the Kerr ray even at zero axial angular momentum. The static minus Kerr delay is $0.0931985415\,GM/c^3$. For example, the polar Kerr clock contains an elliptic factor $2E(a^2/B_c^2)/\pi<1$, where $B_c=d_V/2$. A static spherical photon orbit has $\tau=\pi B_c$. Consequently the delay in known mass units breaks any such circular coincidence with **rotating** polar Kerr. The comparison assumes the same normalization of asymptotic time. For rotation one must identify a feature or correlation and control phase aliases. A uniform stationary ring alone supplies no clock or azimuthal marker.

## Why a separation theorem still holds

At fixed scale the two projected extrema determine the two Kerr parameters except for the Schwarzschild direction. For nonzero spin exact circularity confines Kerr to its polar branch. Schwarzschild is circular in every direction. In the coordinates $D=\bigl[d_V/(6\sqrt3)\bigr]^2$ and $U=(\gamma/\pi)^2$, the rotating polar branch satisfies

$$\frac{21}{10}<\frac{1-U}{1-D}<3.$$

All nonzero static RN and Bardeen black holes and the specified inner-extremal slice $h=2-3u$ for $0<u\le0.1$ lie below the lower line in the ratio. Static Hayward lies above the upper line. They cannot match the entire Kerr triplet at fixed mass scale. Varying $h$ independently permits the counterexample. See the [complete comparison](DEGENERACY_BREAKING.md).

[Figure sources and data paths](figures/widths.tex)

For an inward ray traced back from the observer, $W_n$ spans the impact radii of the two source edges at crossing $n$, numbered from zero. The radial integral samples the entire path to the source. Two different thin emitting annuli give distinct width ratios even in a single metric. In annulus A the matched Kerr and its twin give $0.06596172$ and $0.06682707$. In annulus B they give $0.06372784$ and $0.06449851$. The [ray equations and endpoints](EHT_BHEX_CONSTRAINTS.md) show how to reproduce these results.

## Even both absolute widths can agree

With unknown source edges, the coincidence is stronger. **There is a single annulus in the regular metric whose $W_1$ and $W_2$ each equal those of Kerr annulus A**, at the same mass and distance. No brightness adjustment is required for these support widths. This statement concerns widths, without equality of the four individual image-edge positions.

Let $B_j(x)$ be the impact of crossing $j$ at radius $x$ for the twin. These functions are continuous and strictly increasing on $[2.16,2.648]$ by the radial integral. On this interval all source radii are below the photon radius. The travel angle rises from zero to infinity as the impact approaches the critical value from below. Define $E_j(x,y)=B_j(y)-B_j(x)-W_{j,K,A}$. The [certified endpoint signs](data/bounds.tsv) are under `witness/`. The following intervals round the published bounds outwards.

| Test annulus $[x,y]$ | $E_1/M$ | $E_2/M$ |
|---|---:|---:|
| [2.16, 2.376] | [−0.00029060063, −0.00029060061] | [0.00003174848, 0.00003174850] |
| [2.40, 2.648] | [0.00024458727, 0.00024458729] | [−0.00005910245, −0.00005910243] |

For each $x\in[2.16,2.40]$, choose $y(x)=B_1^{-1}(B_1(x)+W_{1,K,A})$. The second row ensures existence below 2.648 throughout, and the function is continuous. The first row forces $y(2.16)>2.376$, hence $E_2(2.16,y(2.16))>0$. The second forces $y(2.40)<2.648$, hence the opposite sign there. The intermediate value theorem supplies both equalities simultaneously. A [floating estimate](src/estimate.py) places a solution near $[2.25292,2.48156]$. Neither that estimate nor a uniqueness assumption enters the existence proof.

Thus there is no nonzero universal precision target even if one adds both absolute widths to the diameter, asymmetry and exponent while allowing these source edges to vary. Rotation or calibrated timing still provides genuinely different information for this pair.


## A second degeneracy when the angular scale floats

If the mass-to-distance ratio is free, even a static model on a **separated** branch can mimic the circular Kerr triplet in angular units. For any $\gamma$ between $2.4311577069\ldots$ and $\pi$, strict polar monotonicity fixes a Kerr spin. At zero spin the inclination remains arbitrary. Select $\theta_{g,K}/\theta_{g,m}=\sqrt{D_m/D_K}$ to make the angular diameters equal. This also matches all normal angles and the asymptotic width factor.

| Model at the benchmark size | Matching Kerr spin | Required $\theta_{g,K}/\theta_{g,m}$ |
|---|---:|---:|
| RN | 0.42427191 | 0.97296195 |
| Hayward | 0.83062613 | 1.00764867 |
| Bardeen | 0.64049534 | 0.98728215 |
| Inner-extremal slice | 0.59140531 | 0.98333925 |

These are exact solutions of the matching equations located by [interval brackets](data/bounds.tsv), keys `free/`. An independent mass scale can rule out a given rescaling. In particular, the narrow stellar-orbit priors for Sgr A* matter. The construction imposes no observational prior on that scale. It explains why such a prior must be stated when quoting [precision thresholds](EHT_BHEX_CONSTRAINTS.md).
