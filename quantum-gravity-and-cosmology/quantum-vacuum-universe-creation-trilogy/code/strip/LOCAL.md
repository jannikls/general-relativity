# What can be concluded with less transverse room?

This section separates hypotheses that can describe quite different families. Throughout $\epsilon=Ng$, $H_f=1$ and the subtraction length is one. All positive constants are uniform within the indicated class.

## A direct upper estimate on the old cost

Suppose the chart bounds (2) in [SCALE.md](SCALE.md) hold on width $c\lambda$ and $s$ at each fixed $t$ is already an affine parameter for the **null** rays. Assume the short causal and Hadamard boxes of that proof. These are additional coordinate requirements for this particular comparison. With $T=\kappa\lambda$, $X(s,u)=(s,Tu)$, a sufficiently small fixed $\kappa$ gives an admissible original tube because the launch expansion is uniformly continuous by the first two metric bounds, and the short estimates hold on the entire sampler. For the unscaled kernel use (6) and (8) of the scale proof. Changing time variable to $u$ gives
\[
 A_4\le CT^{-4},\qquad A\le CT^{-2},\qquad
 B\le C\lambda^{-2},\quad L\le C\lambda^{-2}(1+|\log T|),\qquad
 D\le C T\lambda^{-3}.
\]
The real log acquires $\log T$ and the imaginary sign is unchanged. Therefore $q_*\le q(X)\le C_4/\lambda^4$ and $\epsilon>27\lambda^4/(256\pi C_4)$ by the individual tube comparison. For example $L$ is harmless since $1+\log(1/\lambda)\le1/\lambda$. With more width the [signed integral argument](SCALE.md) bypasses this fourth-power loss, without requiring an affine chart off the central ray.

## At just one forced dip

Take the [normalized synchronous box](foundations/LOCAL_SCALE.md) at a point with $\mathrm{Ric}_{kk}<-3/2$. Such a point follows under the [past half-line hypotheses](foundations/DEFICIT.md) there. Use the specified parallel extension along the timelike geodesic, and allow also the fixed finite $I$ term from [SAMPLING.md](SAMPLING.md). Use the normalized quintic profile $p$ of variance $1/23$. Suppose for some $D>0$ the central contraction is strictly below $-D$ and its second proper-time derivative bounded above by $E$ throughout a sample of half-duration $T$. Two integrations and evenness give
\[
 -8\pi\epsilon Q/T^4
 \ \le\ \int p^2\mathrm{Ric}_{kk}(Tu)\,du
 \ <\ -D+E T^2/46 .
\]
Here $Q$ is the upper geometric cost computed with the kernel multiplied by $T^4$ and time variable $u$. This is the null Einstein equation and the same positive-type inequality. The projection of the classical source is nonnegative. Put $T=\kappa\lambda$ and decrease $\kappa$ by a uniform factor to fit the box.

* **Bounded curvature amplitude with derivative length $\lambda$.** Assume the scaled curvature and its needed scaled derivatives are $O(\lambda^2)$ in the uniformly regular scaled box. Then $E\le M/\lambda^2$. The Jacobi and transport proof of (8) in SCALE.md applies with the same small curvature factor, even if the scaled connection is only bounded. All coefficients in scaled proper time are bounded. The extra real logarithm costs $O(\lambda^2|\log\lambda|)$ because the scaled differentiated $V_j$ is $O(\lambda^2)$. The scaled finite tensor is also bounded by its two curvature or two derivative formula. Hence $Q\le Q_0$. With $D=3/2$, choose $M\kappa^2/46\le1/2$. Thus $\epsilon>\kappa^4\lambda^4/(8\pi Q_0)$.
* **Dip at the curvature scale.** Allow the full original scaled metric bounds without amplitude smallness, but assume $D=d_0/\lambda^2$ for a fixed $d_0>0$. Then $E\le M/\lambda^4$, and $Q\le Q_1(1+\log(1/\lambda))$ by the scaled wave estimate in the included single-box proof with $T/\lambda=\kappa$ fixed. The finite tensor contributes only a bounded scaled diagonal. Choose $M\kappa^2/46\le d_0/2$. Then $\epsilon>\kappa^4 d_0\lambda^2/[16\pi Q_1(1+\log(1/\lambda))]$. Thus large negative curvature of natural amplitude at its own regularity scale is also constrained nearly to species length.

If only the original hypothesis holds, $D=3/2$ and $E=O(\lambda^{-4})$ can coexist. This point argument must then allow $T$ of order $\lambda^2$ and recovers only the eighth power. No inference that one of the improved alternatives must hold follows just from a dip.

