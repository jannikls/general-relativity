# Closed bridge and full cover

The ten rows run in increasing spin. In the coordinate $z=(1+\sqrt{1-a^2})/a$ they run from $6$ down to $27/5$ in steps of $3/50$. [Lean](lean/Bridge.lean) checks the rows in chart units of $1/2000000$ and budget units of $10^{-6}$.

| Left spin | Right spin | Gain | Direct | Grouped | Other finite | Exterior | Floor |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12/37 | 29700/90709 | 5.931617 | 2.252076 | 1.692914 | 0.762579 | 0.036852 | **1.187196** |
| 29700/90709 | 3675/11117 | 5.775176 | 2.123860 | 1.616603 | 0.696466 | 0.036125 | **1.302122** |
| 3675/11117 | 29100/87181 | 5.621521 | 2.002107 | 1.077418 | 0.639510 | 0.035413 | **1.867073** |
| 29100/87181 | 7200/21361 | 5.470638 | 1.886900 | 1.029411 | 0.577693 | 0.034710 | **1.941924** |
| 7200/21361 | 1140/3349 | 5.322517 | 1.776860 | 0.765466 | 0.514848 | 0.034013 | **2.231330** |
| 1140/3349 | 3525/10253 | 5.176785 | 1.674552 | 0.751621 | 0.468957 | 0.033324 | **2.248331** |
| 3525/10253 | 27900/80341 | 5.033445 | 1.579355 | 0.804148 | 0.429643 | 0.032642 | **2.187657** |
| 27900/80341 | 6900/19669 | 4.892846 | 1.488851 | 0.804148 | 0.393113 | 0.031968 | **2.174766** |
| 6900/19669 | 27300/77029 | 4.754973 | 1.409020 | 0.335580 | 0.355638 | 0.031301 | **2.623434** |
| 27300/77029 | 135/377 | 4.619817 | 1.358467 | 0.335580 | 0.325788 | 0.030641 | **2.569341** |

Each row uses the **gain and grouped loss from the same limiting region**. The other three charges are uniform. Every other region has at least this much gain minus grouped loss. A row’s gain column alone need not hold near the axis. The first two columns are closed endpoints. The third row contains $1/3$ strictly inside it.

## Latitude check

The [zone pairs](data/ledger.json) run from the equator to the axis. The [full panel ledger](data/latitude.csv) gives the smaller lower gain, larger regional charge and resulting net on each closed panel $[j\pi/512,(j+1)\pi/512]$. The next table shows the effect of replacing a single worst-case group charge with the regional estimates. Both columns use the same direct calculation.

| Left spin | Minimum gain minus global losses | Minimum after pairing | Limiting panel |
|---:|---:|---:|---:|
| 12/37 | -2.615344 | 1.187196 | 3 |
| 29700/90709 | -1.699504 | 1.302122 | 3 |
| 3675/11117 | -0.495843 | 1.867073 | 3 |
| 29100/87181 | 0.060132 | 1.941924 | 3 |
| 7200/21361 | 0.821404 | 2.231330 | 3 |
| 1140/3349 | 1.055745 | 2.248331 | 3 |
| 3525/10253 | 0.876144 | 2.187657 | 3 |
| 27900/80341 | 0.863253 | 2.174766 | 2 |
| 6900/19669 | 1.850047 | 2.623434 | 2 |
| 27300/77029 | 1.795954 | 2.569341 | 2 |

## Full chain

The [310-row table](data/cover.csv) preserves the prior credits. The overlap around $1/2$ is cut at exactly $1/2$. Only the final right endpoint is open. The weakest row remains $[80/89,31800/35281]$ with floor **0.013296**.
