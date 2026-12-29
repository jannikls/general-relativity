# Reading the prograde certificates

Use the definitions of the critical radius and the radial equation in the monograph. Both loop programs use 192-bit Arb and Acb arithmetic. The shift fixes a unique critical radius on the tested interval. Each row moves eight consecutive radius cells through the same contour estimates.

| Critical radius | Cells | Initial arcs per semicircle |
|---|---:|---:|
| 1.0018 to 1.01129 | 1024 | 4096 |
| 1.01129 to 1.025 | 1024 | 4096 |
| 1.025 to 1.060 | 256 | 2048 |
| 1.060 to 1.115 | 256 | 2048 |
| 1.115 to 1.235 | 256 | 2048 |

The three initial output fields give the group, the cell count for the radius interval and the initial arc count. If the group is \(h\) and the count is \(n\), Euclidean division of \(8h+k\) by \(n\) gives the interval index and within-interval cell index for \(0\le k<8\). Each arc is closed. An arc mesh of size \(N\) uses nodes \(\pi(i/N)^3\), with the complementary semicircle controlled by reflection.

## Which rows prove the exclusion

[strip.cpp](cert/strip.cpp) takes the damping fraction over the entire unit interval. The eight remaining fields in [its table](results/strip.txt) encode leaf depths in left-to-right order, separated by commas within each field. A leaf of depth \(j\le5\) has width \(2^{-j}\). Code 6 would denote depth five with twice the arc count. [verify_all.py](verify_all.py) checks alignment and coverage using integers. The 2816 radius cells give 3233 leaves and 11096064 accepted arcs.

[phase.cpp](cert/phase.cpp) restricts the damping fraction to one. Each remaining field in [its table](results/phase.txt) gives the accepted arc count. This second check covers the upper band and gives 9961472 arcs. [rate.cpp](cert/rate.cpp) uses 352-bit balls to locate the critical spin and test the derivative comparison on 1024 cells. The [rate table](results/rate.txt) records the radius bracket, spin bracket, lower bound enclosure for the derivative ratio and number of cells.

## Endpoint arithmetic

For the residual frequencies the exact check in [retro/verify.py](retro/verify.py) gives
\[
 t>\min\left(2\cdot0.13/(1+0.13^2)+0.030,\;0.30/(1+0.30^2)\right)>0.2752.
\]
Thus \(1/(2t)<1.83\). The sharper preliminary bound is \(0.92\) for shifts above \(0.970\). The first radius interval needs only the initial sign test. On each later cell the variable `zmax` caps the inverse frequency using two upper bounds,
\[
  \min\left(\frac{E_*}{1.92N},
      \frac12\sqrt{\frac{K_*}{(q/(q+W^2))^2+0.96}}\right).
\]
In this expression \(N\) denotes the lower angular ratio from the paper. Each call to `upper` returns a zero-radius Arb value. The function `small` compares those two exact endpoints and keeps the lesser. Computing a lower endpoint of an enclosing hull could round past the lesser endpoint and would lose the upper-bound guarantee.

The comparisons named `plus` and `minus` control the two sign tests. The last comparison adds \(10^{-4}\) to the phase error before comparing to `phaseLB`. The paper supplies the contour argument and its implication for simultaneous outgoing solutions.

## Reproduction

From the companion root run `python3 -B r3/verify_all.py` for arithmetic and receipt checks. To repeat one group in both builds use `python3 -B replay.py --run r3/cert/strip.cpp --index 128`. The index is the zero-based line number in the job file. Omit the index to run the entire table.
