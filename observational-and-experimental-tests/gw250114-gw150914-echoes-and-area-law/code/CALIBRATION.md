### Additional checks after unblinding

The GW250114 off-source maximum at GPS integer 1420878785 is 509.779, dominated by H1. The next largest is 11.373. The survival plot marks this off-scale trial with an arrow. The trial is retained. The two background exceedances in the fixed ringdown gain test occur at adjacent GW250114 epochs 1420879091 and 1420879092. Treat them as two sampled epochs, with uncertain independence.

Sort the open scores by GPS and keep pairs one second apart. Spearman correlations are 0.647 (944 pairs) and 0.734 (278 pairs), in event order GW250114 and GW150914. The three PSD bins centered on 60 Hz contribute approximately 65% and 87% of the predicted single-lag projection variance. For this diagnostic, convolve each normalized filtered quadrature with the reversed FIR, evaluate its squared Fourier magnitude on the PSD grid, weight by the detector PSD and sum over quadratures and detectors. Divide the three-bin contribution by the full sum. This is a linear variance estimate, not the distribution of maxima. The finite filters leave a strong line contribution. No line removal or veto enters the lock.

These diagnostics weaken an exchangeable-noise interpretation. The ranks are exact empirical counts. The nominal coverage theorem has explicit hypotheses and does not guarantee coverage at these event epochs.
