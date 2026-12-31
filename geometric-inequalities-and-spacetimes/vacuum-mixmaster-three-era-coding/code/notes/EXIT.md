# Algebraic exit and constraint consistency

This calculation concerns inhomogeneous **plateau fields** and their limiting transfers. It needs no shear integration. The hypotheses on the clock and the passive rows matter. The exact finite-data version with a measured residual is given below.

## Hypotheses

Use a frame $X_a$ with dual $\theta^a$ and positive factors $F_a$. Physical rows on a plateau are $f_a X_a$ with $f_a$ equal to $F_a$ times spatial constants. Take spatially constant Kasner eigenvalues $p_a$ of sum and squared norm one. The mean curvature is spatially constant. Suppose $\prod F_a$ is spatially constant, $p_b<0$, and $c=\theta^b([X_i,X_k])\ne0$ for the passive indices $i,k$. Work on a box of fixed sign. Use
\[
 R=(1+2p_b)^{-1},\quad a=R-1,\quad V_b=1,\quad V_i=V_k=-1,
 \quad P_j=R(p_j+V_j)-V_j .
\]
These $P$ again have sum and squared norm one and $2P_b=a$. Put $q=cF_iF_k/F_b$. The only timing input used is
\[
 d\log F_l^+=d\log F_l+(P_l+V_l)d\log|q|.                \tag{6}
\]
Indeed $3(R-1)/(-6p_b)=R$, so this is precisely the spatial differential of the integrated wall clock. Its exponents sum to zero. For a direct check of the underlying integration let $\lambda=-6p_b$, $d_0=2(R-1)/\sqrt R$, $\rho=1+(R-1)v$ and
$|q|e^{\lambda\xi}=d_0\sqrt v(1-v)^{-1/(2R)}\rho^{-\lambda/2}$.
For $l=|\rho(p+V)-V|^{-2}$ differentiation gives $\rho'=3(l-1)\rho$ and
$\sigma'=l\rho$ for $\sigma=\log(v/(1-v))/(2\lambda)-\log(|q|/d_0)/\lambda$.
The row factor relative to its incoming coefficient is
$\rho^{-V_j}\exp(3(p_j+V_j)\sigma-3(1+V_j)\xi)$, by differentiation. At the positive end $\sigma-R\xi$ has spatial differential $(R-1)d\log|q|/\lambda$. This proves (6).

## Exact passive calculation

For a diagonal endomorphism $p$ in these rows the spatial momentum covector is, up to a common nonzero factor,
\[
 M_j=X_jp_j+\sum_{l\ne j}(p_l-p_j)
 (\theta^l([X_j,X_l])+X_j\log F_l).
\]
This follows from the divergence in orthonormal rows using Koszul. The derivative term vanishes here. Set $X_b^+=X_b+u_i X_i+u_k X_k$, $X_i^+=X_i,X_k^+=X_k$. Then $\theta^{b+}=\theta^b$ and $\theta^{k+}=\theta^k-u_k\theta^b$. In $M_i^+$ the $b$ repeated bracket increases by $c u_k$ and the $k$ repeated bracket decreases by $c u_k$. The differentiated coefficients lie in the passive plane and drop out. This proves
\[
 M_i^+=R_i+(P_b-P_k)c u_k.                                   \tag{7}
\]
Here $R_i$ means the outgoing diagonal expression on **unchanged** rows. Exchange $i,k$ and replace $c$ by $-c$ for the second equation. There is no $u_i$ in (7).

Write $A_i=\theta^b([X_i,X_b])$. The difference of the two eigenvalue gaps from their incoming gaps multiplied by $R$ is $2a$ in the $b$ term and zero in the $k$ term. Also $\sum_l(P_l-P_i)(P_l+V_l)=2P_b=a$. Thus
\[
 R_i=R M_i+2a(A_i+X_i\log F_b)+aX_i\log|q|
     =R M_i+a(X_i\log|c|+2A_i).
\]
The product condition is used in the last step. With incoming and outgoing momentum zero and both gaps nonzero the **unique** answer is
\[
 u_k=-\frac{a}{P_b-P_k}\frac{X_i\log|c|+2A_i}{c},
 \qquad u_i=-\frac{a}{P_b-P_i}\frac{X_k\log|c|+2A_k}{-c}.
\]
This formula includes the repeated-bracket drift. [Lean](../lean/Mixmaster.lean) checks the displacement, clock reduction, division and uniqueness of the pair. [identities.py](../identities.py) independently substitutes the rational Kasner parameter before simplification.

**Robust form.** Equation (7) holds exactly also for variable eigenvalues on a CMC slice when $X_iP_i$ is included in $R_i$. The passive rows, spectrum, factors and normalization must be supplied. For variable prescribed trace, include its derivative in the residual as well, using the unnormalized shape tensor. If the measured equation is $r_*+g_* u=0$ and the ideal one is $r+g u_0=0$,
\[
 |u-u_0|\le (|r_*-r|+|g_*-g||u_0|)/|g_*|.
\]
Thus a close clock in $C^1$, close passive rows in $C^1$ and a lower bound on the actual divisor suffice with the corresponding control of the spectrum and the reference active row. This is a reconstruction in a prescribed triangular representation. For an arbitrary orthonormal frame change with all three rows unknown the momentum equation is differential.

## The active component

Here is a proof independent of the model shear ODE. Let $\mu=\theta^b\wedge\theta^i\wedge\theta^k$, a constant multiple of physical spatial volume on each plateau. For a test vector $Y$ the covector can be written
\[
 M(Y)=\sum_l p_l\{\theta^l([Y,X_l])+Y\log F_l\}
                       +\operatorname{div}_\mu(pY).
\]
Checking on the rows proves the identity since the derivatives of the test coefficients cancel. Write $\theta=\theta^b$, $w=\sum_{j\ne b}(P_b-P_j)u_jX_j$. The tilt changes the endomorphism by $w\otimes\theta$ and preserves $\mu$. Substitution in this last formula gives the additional terms
$\theta([Y,w])+\operatorname{div}_\mu(\theta(Y)w)$.
Before tilt, the change from $RM$ at $Y=X_b$ is
$a(X_b\log|c|+2\operatorname{div}_\mu X_b)$.
Together the required active cancellation is
\[
 \theta([X_b,w])+\operatorname{div}_\mu D+a X_b\log|c|=0,
 \qquad D=2aX_b+w.                                            \tag{8}
\]

The passive equations state $\theta([X_j,D])=-aX_j\log|c|$ for $j=i,k$. Put $f=|c|^{-1/2}$. Then $d(f\theta)(X_j,D)=0$ for both passive rows, and hence for all rows by skewness and $\theta(D)=2a\ne0$. Since $(f\theta)\wedge d(f\theta)=\pm\mu$, the Reeb field $D/(2af)$ preserves $\mu$ by Cartan's formula. So $\operatorname{div}_\mu D=D\log f=-a X_b\log|c|-w\log|c|/2$. Evaluating $d(f\theta)(X_b,D)=0$ gives $\theta([X_b,w])=w\log|c|/2$. This proves (8) and full momentum consistency. The argument iterates wherever the stated hypotheses recur.

## Double eigenvalue

At a tie keep $w_j$ as a shear coefficient without division by the gap. In an unrotated block with off-diagonal entry $(f_b/f_j)w_j$ in orthonormal components, the endomorphism sends $X_b$ to the additional $w_jX_j$ and $X_j$ to $(f_b/f_j)^2w_j X_b$. In the divergence formula the off-diagonal pair of bracket contractions is
$w_j\theta^b([Y,X_j])+(f_b/f_j)^2w_j\theta^j([Y,X_b])$.
This follows by pairing the shape tensor with the symmetric part of the test-vector gradient. When $f_b/f_j\to0$ with the reverse terms negligible in $C^1$, the surviving contribution including divergence is exactly the one in (8). Thus $R_i+c w_k=0$ determines $w_k$ even if $P_b=P_k$. No in-plane rotation follows. For wall four of $7/5$ take $b=y,i=x,k=z$ to get $R_x=w_z[X_z,X_x]^y$. The next projected plane bracket is unchanged by an oriented determinant-one basis change, since derivatives of its coefficients stay in the plane.

The identity replaces shear integration for the **exit value** under these hypotheses. It gives no a priori control inside a core, and a vanishing divisor at a tie cannot be repaired by taking more numerical precision.
