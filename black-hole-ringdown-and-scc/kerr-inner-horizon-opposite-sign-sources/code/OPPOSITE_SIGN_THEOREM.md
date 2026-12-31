# The pole at four fifths

Use the signed incoming row in the screen prescription's Taylor convention, with \(G=M=\hbar=1\), north pole, positive Killing frequency and \(a=4/5\). Assume the radial current, continuation, angular and comparison inputs in [Scope](SCOPE.md). Define \(C_{\rm opt}\) by the subtracted optical integral and \(S\) by the two-sided limit of its shifted density as in [Proof](PROOF.md). Then
\[
\begin{split}
0.5114 &< C_{\rm opt}<0.5122<1<1.79,\\
1.792755578459745 &< S <1.792755578459746,\\
-1.282 &< C_{\rm opt}-S<-1.280 .
\end{split}
\]
These bounds apply to the full prescribed spectral expressions. They include both polar azimuths in the frequency integral. Only \(m=2\) reaches the soft point. The arithmetic is reproducible with [verify.py](src/verify.py).

## Two implications for a metric source

* Under the one-sided shift bound alone, including existence of its scaled raw limit, \(C_{\rm raw}\le C_{\rm opt}-1.79< -1.2778\). Consequently
\[
 C_{\rm raw}<-1.20<0<0.50<C_{\rm opt}.
\]
In this deduction one needs an upper bound at most 0.59 with appropriate strictness. Using just \(C_{\rm raw}< C_{\rm opt}-1.79\), an optical ceiling of 1.79 gives negativity. The one-sided screen bound improves the gap to at least \(6.75/(1.2\pi)>1.79\).
* Under the screen transport and initial or mixed data conditions giving the relative variance formula, with no further leading contribution and with the raw limit, continuity at the soft point gives the equality \(C_{\rm raw}=C_{\rm opt}-S\). This yields the two-sided bound above. For exact zero initial relative data this is a prescription for a relative form. Applying it to a renormalized metric state has the additional requirements in [Scope](SCOPE.md).

## Physical reading

At the level of second-order log area on the transverse bundle, and assuming the renormalized vacuum constraint, the total rate per advanced time is \(-8\pi G\kappa C_{\rm opt}\). In the specified IRG splitting the mean-metric response has rate \(-8\pi G\kappa C_{\rm raw}\). With \(\kappa=3/4\) the displayed optical and difference intervals give rates in \((-9.655,-9.639)\) and \((24.12,24.17)\), respectively, in the chosen units. Here the mean-metric rate uses the two-sided identification and the same regular endpoint conditions. The two rates describe different operations on a fluctuating metric. The sign of the latter depends on the splitting and gauge. See [Gauge cancellation](GAUGE_CANCELLATION.md) for what survives a change of gauge.

## Reading the numerical logs

The first integral test deliberately remains available in full. Its combined interval was too wide. For each host and precision take only the 23 **positive**-azimuth rows in its `integral-800-*` log, including the row labelled 24 for all higher degrees. For the other azimuth take the complete `NEGATIVE_M` sum from `spins-*`, which integrates the high-frequency majorant separately on inverse-frequency slabs. The two covers are disjoint in azimuth. The checked sum uses the radii of the printed balls, including their decimal conversion costs. No intersection with a pilot value is taken.
