# Static response on the smooth branch

## Starting equations and conventions

Use geometrized units, \(s=r_S,\ b=r_B,\ f_i=1-r_i/r,\ c=\cos\vartheta\), and absorb the Maxwell normalization into \(\widehat A\). Write \(p^2=P=3sb/4\). The coordinates are ordered \((t,y,r,c,\phi)\). Our density symbol has \(\epsilon^{tyrc\phi}=+1\).

\[
 g=\mathrm{diag}\left(-f_S,f_B,(f_Sf_B)^{-1},
 r^2/(1-c^2),r^2(1-c^2)\right),\qquad \widehat A=-pc\,d\phi .
\]
\[
 R_{ij}=2F_{ik}F_j{}^k-\tfrac13g_{ij}F^2,\qquad
 \partial_i(\sqrt{|g|}F^{ij})+
 \frac{\lambda}{2\sqrt3}\epsilon^{jikmn}F_{ik}F_{mn}=0.
\]

Here \(F=d\widehat A\). [reduce.py](src/reduce.py) first checks the background. It uses \(\delta g^{-1}=-g^{-1}hg^{-1}\), varies both occurrences of the connection in the Ricci products, varies the Maxwell determinant and contracts the two fluxes against the permutation symbol. The static magnetic check keeps the angular eigenvalue \(L\) symbolic. Electric perturbations with potential along \(d\phi\) have vanishing wedge source. All calculations have zero physical circle momentum.

## Three electric channels

Let \(\delta=(b-s)/2>0,\ x=(r-(b+s)/2)/\delta,\ X=(b+s)/(b-s),\ D=x^2-1\). Then \(D=(r-s)(r-b)/\delta^2\). The \((r,y)\) section near the tip is \(d\rho^2+\rho^2d\theta^2\) at leading order, with
\[
 \rho^2=\frac{4b^2(r-b)}{b-s},\qquad
 \theta=\frac{\sqrt{b-s}}{2b^{3/2}}y,\qquad \theta\sim\theta+2\pi .
\]
The norm of the time Killing vector stays negative. The hyperbolic plane below is an auxiliary geometry for the radial operators. The factors \(e^{im\theta}\) keep track of the master fields. Applying a ladder to a physical five-dimensional perturbation requires removing the auxiliary phase and reconstructing the new fields.

For the reduction write \(g_{tt}=-e^{2a},\,g_{yy}=e^{2a_y},\,\sigma=a+a_y,\,d=a-a_y\), and use base metric \(e^{-2\sigma}\gamma\). After dropping the gravitational divergence the scalar kinetic form before dualization is \(da^2+da_y^2+d\sigma^2\). Imposing the magnetic Bianchi identity by a multiplier and eliminating the base two-form gives the target metric in half-gap units
\[
 G=\tfrac12\,\mathrm d d\otimes\mathrm d d+
 \tfrac32\left(\mathrm d\sigma^2-(X^2-1)e^{-2\sigma}\mathrm d\psi^2\right).
\]
Here \(\psi\) is scaled so the background is \(1/(x+X)\). The base is \(dx^2+Dd\Omega^2\), \(d=\tfrac12\ln[(x+1)/(x-1)]\), and \(e^\sigma=\sqrt D/(x+X)\). With \(E=e^\sigma,\ T=-(Xx+1)/(x+X),\ H=X^2-1\), the parallel directions in \((d,\sigma,\psi)\) order are
\[
 e_f=(-3,T,E^2),\quad e_n=(0,HE,TE),\quad e_g=(1,T,E^2).
\]
Their norms squared are \(6,-3H/2,2\). The curved factor has sectional curvature \(-2/3\), and the projected tangent has squared norm \(3/2\). This gives the normal Jacobi term \(1/D\). In the even angular gauge the traceless equation fixes the radial base lapse perturbation to zero. The tangent amplitude \(u_g\) couples to the fractional angular base perturbation \(2K\) by
\[
 (D u_g')'=Lu_g+2K',\qquad DK'=2u_g,\qquad
 (L-2)K=DK''+4xK'.
\]
For \(L=\ell(\ell+1)>2\) there is no leftover integration constant. The flat, normal and tangent equations, respectively, are
\[
 {\cal H}_{\ell m}f=(Df')'-\left[L+\frac{m^2}{D}\right]f=0,
 \qquad m=0,1,2 .
\]

### Independent five-dimensional check of this reduction

[electric.py](src/electric.py) substitutes the following lift into the tensor variation. It eliminates only derivatives implied by \((Dp')'=Lp\) and \(((1-c^2)Y_c)'_c=-LY\). In this table alone \(p=P_\ell(x)\) denotes the polynomial, \(q=p'\), \(U=Lp-2xq\), and \(Y=P_\ell(c)\).

| \(m\) | \(\delta d\) | \(\delta\sigma\) | \(K\) | magnetic potential amplitude \(A\) |
|---|---|---|---|---|
| 0 | \(-3p\) | \(Tp\) | \(0\) | \(-Dq/L\) |
| 1 | \(0\) | \(HDq/(x+X)\) | \(0\) | \((Xx+1)p-XDq/L\) |
| 2 | \(U\) | \(TU\) | \(2q\) | \(-(DU'-4q)/L\) |

The fractional diagonal entries are \(Y(\delta\sigma+\delta d,\delta\sigma-\delta d,-2\delta\sigma,2K-2\delta\sigma,2K-2\delta\sigma)\). Multiply \(A\) by the background magnetic charge and \((1-c^2)Y_c\). Each row passes all components, with \(3\delta\sigma-\delta d=0\) at the cap. After common polynomial normalization and dividing columns by \(1,\ell,\ell(\ell-1)\), the leading source matrix in \((\delta d,\delta\sigma,(\ell+1)A/(x+X))\) has rows \((-3,0,1),(-X,H,-X),(-1,X,-1)\) and determinant \(-4\). In the quadrupole units of the article the three source vectors have determinant \(72(s-b)^3\). See the [symbolic log](evidence/electric.log).

## The representation and the vanishing response

The auxiliary metric \(dx^2/D+Dd\theta^2\) is the unit hyperbolic metric, with \(x=\cosh\eta\). Define
\[
 E_0=-i\partial_\theta,\qquad E_\pm=e^{\pm i\theta}
 \left(\sqrt D\,\partial_x\ \pm\frac{i x}{\sqrt D}\partial_\theta\right).
\]
Direct differentiation on a general two-variable function gives
\[
 [E_0,E_\pm]=\pm E_\pm,\quad [E_+,E_-]=2E_0,\quad
 \Delta=E_+E_-+E_0^2-E_0.
\]
Differentiation on general functions verifies the signs of both the commutator and the Casimir.

On a weight \(m\ge0\), strip \(D^{m/2}e^{im\theta}\). The raising operator sends \(f\) to \(f'\), while lowering sends it to \(Df'+2mxf\) in the adjacent basis. Starting at \(P_\ell\) gives \(D^{m/2}P_\ell^{(m)}\) with ordinary derivatives. The return factor for a raise followed by a lower is \((\ell-m)(\ell+m+1)\). Complex conjugation supplies the negative weights. Raising stops at \(m=\ell\) and lowering stops at \(-\ell\). Since the weights are simple and all interior links are nonzero, any nonzero invariant subspace contains every weight. This proves irreducibility over the complex numbers. The real form is obtained by pairing conjugate modes. Equivalently the functions are restrictions of degree-\(\ell\) traceless tensors in the three hyperboloid coordinates \(x,\sqrt D\cos\theta,\sqrt D\sin\theta\). The action of \(SO^+(2,1)\) pulls back to \(SL(2,\mathbb R)\), with trivial action of the center.

Thus the three physical channels occupy three weights of a \(2\ell+1\) dimensional module. Only the completed module is closed under the generators. This is a finite-dimensional nonunitary action on growing solutions. It does not assert an isometry of the entire star.

There is also a degree ladder at fixed order,
\[
 D^+_\ell=D\partial_x+(\ell+1)x,\quad D^-_\ell=-D\partial_x+\ell x,
 \qquad D^-_{\ell+1}D^+_\ell=-D{\cal H}_{\ell m}+(\ell+1)^2-m^2 .
\]
The reversed product at \(\ell-1\) has constant \(\ell^2-m^2\). Both intertwining identities were checked.

At \(x=1\) the second solution is logarithmic for \(m=0\) and singular like \((x-1)^{-m/2}\) for positive order. In physical variables the tangent irregular mode produces a pole in \(\delta d\), then the flat irregular mode a logarithm. Once both are removed the normal irregular mode gives a nonzero conical mismatch because \(D Q_\ell'\to-1\). The remaining regular basis spans all sources. With response defined by the independent decaying branch \(Q_\ell^m\), this proves \(k_\ell^E=0\) for the full three-channel matrix for integer \(\ell\ge2\). The expansion of a square root or a reconstructed metric prefactor can still contain inverse powers.

## Four coupled magnetic equations

Return to \(p^2=P=3sb/4\). Put \(R=r-s,\ B=r-b,\ Y=P_\ell(c)\). Factor \((1-c^2)Y_c\) out of \(h_{t\phi},h_{y\phi}\) and \(Y\) out of \(\widehat A_t,\widehat A_y\). The amplitudes in that order are \(p w,\sqrt3 z,v,\sqrt3 p q\). Use matrix order \((w,v,z,q)\). The four cleared residuals are
\[
\begin{aligned}
0={}&-r^2RBw''-brRw'+(Lr^2+3sb-2sr)w+4r^2v,\\
0={}&-rR(rBv')'+Lr^2v+LPw+4\lambda P rR q',\\
0={}&-r^2RBz''-srBz'+(Lr^2+3sb-2br)z+4Pr^2q,\\
0={}&-rB(rRq')'+Lr^2q+Lz+\tfrac43\lambda rBv'.
\end{aligned}
\]
Their equality to the tensor equations and the vanishing of the other components are recorded in [reduce.log](evidence/reduce.log).

Factor \(\mathrm{diag}(r,1,r,1)r^\ell\) on the left of the solution matrix. Set \(C_0=I,\ C_{-1}=0,\ N=2\ell+1\). For \(k<N\), write \(t=\ell+1-k,\ n=t+1\). Substitution gives
\[
 k(N-k)C_k+A(t)C_{k-1}+B(t+1)C_{k-2}=0.
\]
With \(g(b,s)=(b+s)n(n-1)-bn-2s,\ h(b,s)=st(t+1)+bt^2\),
\[
 A(t)=\begin{pmatrix}
 g(b,s)&4&0&0\\ LP&h(b,s)&0&4\lambda Pt\\
 0&0&g(s,b)&4P\\0&4\lambda t/3&L&h(s,b)
 \end{pmatrix}.
\]
\(B(t)\) has diagonal \((j,k_0,j,k_0)\), \(j=bs(3+n-n(n-1)),\ k_0=-bst^2\), with additional entries \(B_{24}=-4\lambda Pst,\ B_{42}=-4\lambda bt/3\) in one-based notation. At \(k=N\) the first term becomes \(N\beta\) from differentiation of \(r^{-N}\log r\). This fixes the logarithm independently of the free constant at resonance.

| \(\ell\) | Nonzero entries at generic coupling | Common gcd up to a rational unit | Complete regular Laurent columns per sign tested |
|---|---:|---|---:|
| 1 | 2 | \(bs(1-\lambda^2)\) | dipole treated separately |
| 2 | 14 | \(bs(1-\lambda^2)\) | 4 |
| 3 | 16 | \(bs(1-\lambda^2)\) | 4 |
| 4 | 16 | \(bs(1-\lambda^2)\) | 4 |
| 5 | 16 | \(bs(1-\lambda^2)\) | 4 |

[All 80 quotient polynomials](evidence/quotients.tsv) use zero-based row and source indices. Multiply by \(1-\lambda^2\). The quadrupole entry is
\[
 \beta_{ww}=-\frac{3}{20}b^3s^2(1-\lambda^2).
\]
The direct derivative check includes the logarithmic terms. At either sign, for degrees 2 through 5 the pre-resonance truncation solves the **entire** differential system. Its \(z,q\) vanish at the cap, and \(w,v\) vanish at \(r=s\). The [explicit positive-sign basis](evidence/cap.txt) gives the other sign by conjugation with \(\mathrm{diag}(1,1,-1,-1)\). The [Lean witnesses](src/Supergravity.lean) check every recurrence equation through the obstruction at \(+1\), together with the sign transformations. Exact division for general \(\lambda\) uses the polynomial ring in [magnetic.py](src/magnetic.py).

This establishes cancellation of the logarithmic running in the stated range. The recurrence alone is silent about a choice of finite counterterm. No all-degree magnetic conclusion or \(G_{2(2)}\) reduction is assumed.
