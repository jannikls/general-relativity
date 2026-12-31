# A global loss ceiling was being charged at the pole

The cell $5.82\le z\le5.88$ contains $z=3+\sqrt8$, exactly $a/M=1/3$. Its least retained gain is 5.621521 near the axis. The sectoral groups from 721 through 3400 cost at most 1.426320 under a global bound. The finite groups starting at offset one have an upper charge of 0.968921. The infinite central group has an upper charge of 0.005634. These are separately rounded parts of the [audit](logs/verify.log).

After all groups, a global upper loss of 3.440334 would give
$$
 5.621521-2.002107-3.440334-0.639510-0.035413=-0.495843 .
$$
This is a failed lower bound. On the very same cell and with the same direct calculation, the regional estimate for panels 0–184 is only 1.077418. The new lower bound there is
$$
 5.621521-2.002107-1.077418-0.639510-0.035413=\mathbf{1.867073}.
$$
The equatorial region uses the global ceiling 3.440334 and retains at least 9.184107. These are bounds, so this comparison does not locate the actual largest loss. Its positive margin and those of the five intervening regions are checked separately. The [formal proof at one third](lean/Third.lean) uses this closed cell without interpolation between spin samples.

![The regional estimate stays positive on all ten cells while the global estimate fails on the three lowest-spin cells](data/bridge.svg)

## At the new endpoint

On $5.94\le z\le6$, panel 3 has the least paired margin. It covers $[3\pi/512,4\pi/512]$, or about 1.055°–1.406° from the axis. The gain on the first panel is at least 5.934072. The [regional ledger](data/ledger.json) shows the tradeoff.

| Absolute-cosine cutoff | Least retained gain in region | Grouped loss ceiling |
|---:|---:|---:|
| 0 | 9.764985 | 5.495454 |
| 0.12 | 27.887839 | 5.389853 |
| 0.18 | 45.857244 | 3.670939 |
| 0.24 | 60.426524 | 2.805360 |
| 0.30 | 59.060692 | 2.213931 |
| 0.36 | 46.729080 | 1.882650 |
| 0.42 | 5.931617 | 1.692914 |

Subtracting the common direct, other finite and exterior charges gives **1.187196** in the limiting region. Using 5.495454 everywhere would instead give −2.615344. The panel with the weakest lower bound need not be the physical minimizer.

## What changed and where the evidence stops

The [new comparisons](INTERMEDIATE_MODE_CLOSURE.md) bound angular energy from both ends of a finite azimuth range and reduce the small-frequency prefactor. Finer contours cover the first several offsets. Seventeen first-offset modes join the 99 equatorial sectorals as retained positive contributions. The figure isolates the effect of latitude pairing alone. The original probe used different chart endpoints and fewer retained modes.

An exploratory width reaching $z=6.54$ gave inconclusive direct error estimates. The accepted direct fit ends at $z=6$. The proof makes no extrapolation below $12/37$. In particular it leaves the interval down to $3/10$ and the further target $1/4$ unverified.
