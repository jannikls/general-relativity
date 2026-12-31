# Normalization of one reported position

With nominal spherical cell count \(cN\), take \(d^2=4\pi/(cN)\). Translation gives variances \(d^2/12\) in each of two directions. Chord conversion divides their sum by two, giving \(D=\eta d^2/12=\eta\pi/(3cN)\) with projection allowance \(\eta\). At concentration \(\kappa=hN\) and reference concentration \(b'=\kappa/(1+\kappa D)\), the cancellation is \(-(\kappa-b')/\kappa+b'D=0\). The leading charge is \(\log(1+\eta\pi h/(3c))\). The half in the derivative of a Legendre polynomial belongs to prediction. Inserting it again in the divergence would give the incorrect denominator \(6c\).

At a fixed grid rotation, a uniform jet leaves at least \(\log(2h/(\eta c))-1\) nats in its first noisy direction conditional on the tag, under the tag and count hypotheses of the paper. The two examples in controls.py exceed the halved allowance. This falsifies that charge alone. Earlier bounds using it cannot be justified by those cost calculations even when their numerical inequalities follow from the stronger theorem.

In a shifted planar cell write \(z\) for the displacement divided by side \(a\). Against a Gaussian of coordinate variance \(T^2=a^2\tau^2\), the divergence at coordinate noise variance \(v_h=\sigma^2\rho_j^{-h}\) is
\[
 \log(T^2/v_h)-1+v_h/T^2+|z|^2/(2\tau^2).
\]
The mean squared observation is \(2v_h+a^2|z|^2\). The noise entropy is \(\log(2\pi e v_h)\). Both coordinates contribute. For a uniform base point the optimizing coordinate variance is \(\sigma^2+a^2/12\). The shifted record needs no further factor of two.

The revised driver tests the function that actually constructs the row costs. It recomputes the determinant, trace and mean-level terms by an independent geometric sum. The two intentional changes halve \(1/(2b\tau^2)\) or replace \(4p_j/3\) by \(p_j\). Both can lower the final sum and thereby pass a comparison with an upper target. Each must instead fail at the altered charge. These checks complement the kernel tests of analogous scalar identities.
