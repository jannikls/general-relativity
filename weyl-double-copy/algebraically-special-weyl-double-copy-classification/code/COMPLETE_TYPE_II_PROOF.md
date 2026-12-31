# The two vacuum type II obstructions

Work locally on a real Ricci-flat Lorentzian four-manifold of constant proper type II. The conventions and the other Petrov cases are in [PROOF.md](PROOF.md). Write \(p,e,E,P\) for thorn, eth, eth prime and thorn prime. Thus \(p,P\) are the two real directions. Use \(X=\Psi_2\ne0\). The repeated leg is \(o\), with \(\kappa=\sigma=0\). The **only** unordered quadratic decompositions are

* A, \((o\beta)(o\gamma)\), two non-null fields
* B, \((oo)(\beta\gamma)\), a null field and a non-null field.

Here \(\beta,\gamma\) are the distinct simple legs. The expression “3+1” describes the multiplicities of type III. Both type II decompositions use degrees 2 and 2. In B it suffices to obstruct the non-null field. The algebraic branch split also appears in [Keeler and Monga](https://arxiv.org/pdf/2404.03195#page=13) and [Wang, Zhang and Zhang, (2.14)–(2.17)](https://arxiv.org/pdf/2611.30242#page=7).

Every case division below is on open sets. A nonzero value persists on a neighborhood. If no such neighborhood exists the quantity vanishes identically and its derivatives vanish. With finitely many tests one can always shrink to a nonempty regular patch. In particular a candidate either meets \(\rho\ne0\), including every twisting patch, or has \(\rho=0\) throughout. The argument does not divide by an optical scalar at an isolated zero.

## 1. Nonzero complex optical scalar

Here use Held's frame. For the input equations see [Andersson, gr-qc/0001092, §§2–3, especially (27)–(31)](https://arxiv.org/pdf/gr-qc/0001092#page=8) in vacuum, with zero cosmological constant. A null rotation sets \(\tau=0\) because \(\rho\ne0\). The lower left curvature entries on \((p,P)\) and \((e,P)\) then give \(\rho\bar{\tau'}=\rho\bar{\sigma'}=0\), hence \(\tau'=\sigma'=0\). Introduce
\[
 r=\rho,\quad O=1/\bar r-1/r,\quad d=e/\bar r,\quad D=E/r,\quad
 T=P+\tfrac12(i X/r+j\bar X/\bar r)
\]
on weight \((i,j)\), with \(i,j\) integers. On \(p\)-constants the brackets are
\[
 [d,D]=OT+iR-j\bar R,\qquad [T,D]=i k,\qquad [T,d]=j\bar k .
\]
The following symbols are \(p\)-constant. Write \(X=U r^3,\ W=DO,\ h=DU/U,\ s=2\Psi_3^\circ/(3U),\ Y=2\Psi_4^\circ/(3U)\). Write \(R=\rho'^\circ,\ k=\kappa'^\circ\). In particular \(\bar O=-O\). The integration table needed here is
\[
\begin{gathered}
 pr=r^2,\quad er=0,\quad Er=Wr^3,\quad
 Tr=r^2(\bar R-rU/2-\bar r\bar U/2),\\
 m=\rho'=\bar r R-(r^2+r\bar r)U/2,\quad
 dU=0,\quad TO=\bar R-R,\quad dW=U-\bar U+2O\bar R,\\
 DR=-Ok-\tfrac32Us,\quad Dk=-\tfrac32UY,\quad
 TU=\tfrac32U\,ds,\quad T(Us)=d(UY).
\end{gathered}
\]
The last two equations are the complex Bianchi transport equations. They can be derived directly without inferring a complex equation from the real combination in Andersson (30). For example \(e\Psi_3=P X-3m X,\ e\Psi_4=P\Psi_3+3\kappa'X-4m\Psi_3\) give them by leading powers. The normalized ratios are
\[
 c=\frac{2\Psi_3}{3X}=\frac{s}{r}+\frac23h+Wr,\qquad
 b=\frac{2\Psi_4}{3X}=\frac Y{r^2}+\frac{Ds+sh}{r}+Ws+
 \frac{Dh+h^2}3+r(Wh+DW/3)+W^2r^2 .
\]
These solve \(pc+rc=2E\log X/3,\ pb+2rb=Ec+cE\log X\). For coefficient comparison, parallelize the dyad along a short generator by a spin and boost so that \(\alpha_p=0\). This preserves the vanishing spin coefficients. Then \(p\)-constant coefficients are ordinary constants there and \(p(1/r)=-1\). Clearing nonzero denominators gives polynomial identities on infinitely many complex values. Leading or lowest powers in formal expansions require no physical approach to \(r=0\) or infinity. Neither reality of \(r\) nor polynomial dependence of \(\bar r\) on \(r\) is assumed. The latter is rational, \(\bar r=r/(1+Or)\).

### 1A. Two non-null fields

Take \(\phi_0=0,\ \phi_1=f r^2,\ \phi_2=x\phi_1\) for either field. The divergence equations give \(pf=df=0,\ px+rx=E\log\phi_1,\ ex=P\log\phi_1-2m\). Integration yields
\[
 x=L/r+D\log f+Wr,\qquad dL=T\log f .
\]
The second equation follows by comparing constant terms after inserting the first. Substituting \(x_\pm\) into the product gives \(x_++x_-=2c,\ x_+x_-=b\). Thus \(L_\pm=s\pm a,\ D\log f_\pm=2h/3\pm v\). The variable \(a\) is called \(e\) in the coefficient script and is distinct from the eth operator. The difference \(x_+-x_-=2(a/r+v)\) is nonzero for proper II. Comparing \(r^2(b-c^2)=-(a+vr)^2\) gives
\[
 DW=Wh,\quad Dh=h^2/3+3Ws-3v^2,\quad
 Ds=hs/3-2va,\quad Y=s^2-a^2. \tag{1}
\]
With \(u=ds,\ j=da\), the brackets on \(U,f_\pm\) and Bianchi give
\[
 dh=\tfrac32Ou+3(\bar R-R),\quad dv=Oj,\quad
 Ts=su/2-2aj,\quad Th=\tfrac32Du-3k .
\]
Here the weights of \(U,f_\pm,s,h,W,O\) are respectively \((-3,-3),(-2,-2),(-1,1),(-2,0),(-3,-1),(-1,-1)\).

For clarity the derivative elimination can be done without solving a large system. Put \(Z=D\bar R\). First
\[
 Du=(dh)s/3+hu/3-2Oja-2vj-O Ts+(R+\bar R)s,\quad
 TW=Z-DR-kO .
\]
Now \(d(Dh)-D(dh)-[d,D]h=0\) and the analogous formula for \(W\) reduce to
\[
\begin{aligned}
6Z&=3Wu+4h\bar R-3Us-6\bar U s,\\
6OZ+3OUs&=2(-\bar U+2O\bar R)h+3WOu .
\end{aligned}
\]
Subtracting \(O\) times the first equation eliminates \(Z\), leaving \(\bar U(h-3Os)=0\). Therefore \(h=3Os\). Apply \(D,T\) to this identity and use (1). The results are
\[
 v(v-2Oa)=0,\qquad k=Rs+j(2Oa-v).
\]
In the \(v=0\) branch \(dv=0\) gives \(Oj=0\), so both branches have \(k=Rs\). Differentiating this last equation and using \(Dk\) gives \(3Ua^2+4Rva=0\). For \(v=0\) this forces \(a=0\). Otherwise \(v=2Oa\ne0\) and \(3U=-8OR\). Applying \(D\) gives \(WR=0\), hence \(W=0\). Since \(dO=-\bar W\), the bracket on \(O\) yields \(2O(\bar R-R)=0\). Now \(R\) is real, so \(dW=U-\bar U+2O\bar R=-10OR/3\ne0\), impossible. This also covers zero twist without a division by \(O\) in the first branch.

### 1B. The simple pair

The non-null field has components \(3X\chi(1,c/2,b/4)\). Define \(G=r^2(b-c^2)\). It has degree at most three by the table above. It cannot vanish for proper II. Write \(f=p\log\chi,\ g=E\log\chi,\ l=e\log\chi,\ n=P\log\chi\). In the two Maxwell equations for the \((p,E)\) pair the scaled residuals are
\[
 pc+c(r+f)-2(E\log X+g),\quad
 pb+b(2r+f)-2(Ec+c(E\log X+g)).
\]
Subtract \(c\) times the first from the second. Similarly use \(ec=2(P\log X-3m)/3,\ eb=Pc+c(P\log X-4m)+2\kappa'\) in the remaining equations. One obtains
\[
 f=p\log G,\quad l=e\log G,\quad
 g=cf/2-2hr/3-2Wr^2,\qquad n=cl/2-ec-2m .
\]
Thus \(\chi=\chi_0 G,\ p\chi_0=e\chi_0=0\). The \(h\) term in \(g\) must be retained or absorbed into the constant angular derivative. It has no effect on the highest power.

Choose degree \(n_0\) with leading coefficient \(g_*\ne0\) on a subpatch where all higher coefficients vanish identically. In the \(E\) equation divided by \(r\chi_0\), the top two derivative terms are \(Wr^2G'-(cr/2)G'\), alongside \(2WrG\). The coefficient at \(r^{n_0+1}\) is \((n_0+4)Wg_*/2\). Hence \(W=0\). Now \(DW=dW=0,\ \deg G\le2\). The \(P\) equation divided by \(\bar r\chi_0\) is
\[
 \frac{T_{\rm coeff}G+G T\log\chi_0+Tr\,G'-r^2 UG+2mG}{\bar r}
 +G(u/r+2dh/3)-c\,d_{\rm coeff}G/2=0 .
\]
Here \(T_{\rm coeff},d_{\rm coeff}\) differentiate only the coefficients. The weight of \(\chi\) is \((2,0)\), explaining the term \(-r^2UG\). The coefficient of \(r^{n_0+2}\) is \(-(n_0+4)OUg_*/2\). Thus \(O=0\) as well. Then \(dW=0\) gives \(U=\bar U\), and the coefficient of \(r^{n_0+1}\) is \(-(n_0+3)Ug_*\), again impossible. See [exact identities](logs/held.log) and [their derivation](src/held.py).

## 2. Real Kundt regions

Use the unique rotation about the repeated leg setting \(\Psi_3=0\). Write
\[
 t=\tau,\ B=\bar t,\ A=\tau',\ C=\bar A,\ m=\rho',\
 S=\sigma',\ N=\kappa',\ Y=\bar X,\quad Z=K^2=-2\Psi_4/(3X)\ne0.
\]
These symbols are local to §2. Choose a smooth square root on a small patch. The working Ricci and Bianchi table is
\[
\begin{gathered}
 pt=pA=pX=0,\quad et=t^2,\quad Et=eA=tB+X,\quad EA=A^2+c,\quad c=pS,\\
 eX=3tX,\quad EX=3AX,\quad PX=3mX,\quad pm=tB-AC,\\
 pZ=-2S,\qquad eZ=-2tZ-2N,\quad
 PS-EN=(m+\bar m)S-(A+B)N-\tfrac32 XZ .
\end{gathered} \tag{2}
\]
Useful checks from [the slot convention](PROOF.md) are \(p\Psi_4=3SX,\ e\Psi_4=t\Psi_4+3NX\). The \(p,E\) component of the upper off-diagonal curvature gives \(pS=EA-A^2\). Also \(pA,pm,eA\) follow by commuting on \(X\). On weight \((i,j)\) the brackets used below are
\[
\begin{aligned}
 [p,e]&=-C p,&[p,E]&=-A p,\\
 [e,E]&=(\bar m-m)p+iX-jY,\\
 [p,P]&=(B-A)e+(t-C)E-i(X-tA)-j(Y-BC).
\end{aligned} \tag{3}
\]
For \(p\)-constant scalars the first term in the horizontal bracket drops. From (2)–(3),
\[
 pc=0,\qquad ec=B(2tB+X)-A(2tB+Y),\qquad pN=eS+(2t-C)S .
\]
Use \(Et=tB+X\) to exclude \(t=0\) on an open set. Normalize by
\[
 x=X/(tB),\quad y=Y/(tB),\quad a=A/B,\quad b=C/t,\quad h=c/B^2,\quad
 J=2+x-a(2+y).
\]
Thus \(ec=tB^2J\). In this section \(d=e/t,\ D=E/B\) on invariant functions. The following table incorporates the derivatives of the normalizing factors.
\[
\begin{array}{c|cc}
 & d & D\\ \hline
 x &x(1-y)&x(3a-2-x)\\
 y &y(3b-2-y)&y(1-x)\\
 a &1+x-a(1+y)&a^2+h-a\\
 b &b^2+\bar h-b&1+y-b(1+x)\\
 h &J-2(1+y)h& (3a-z-2)h\ \text{in B}
\end{array}
\]
In particular a locally constant \(x\) gives \(x=y=1,\ a=1,\ J=0\). Neither \(x=-2\) nor \(y=-2\) can hold on a patch. When \(J=0\), \(a=(2+x)/(2+y)\) and \(DJ=-(2+y)h\) there. Thus \(c=0\). This removes a branch without dividing by \(2X-Y\).

### 2A. Two non-null fields

Now \(\phi_2/\phi_1=\pm K\). For the plus sign the four derivatives of \(\log(\phi_1/X^{2/3})\) are \((0,0,\ell,n)\) with \(\ell=pK=-S/K,\ n=eK+tK=-N/K\). The other sign only reverses the form. Closure gives \(p\ell=e\ell=0\), hence \(c=-\ell^2,\ ec=0\). Thus \(J=0\) and \(S=0\). If \(N=0\) on a patch (2) would give \(XZ=0\). So work where \(u=n/(tK)\ne0\).

On a weight-zero scalar killed by \(p,e,E\), the brackets with \(P\) give \(en=tn,\ En=Bn\). Thus \(du=u-u^2\). By the last equation of (2), \(E\log K=A-3X/(2tu)\), while \(e\log K=t(u-1)\). Commuting on \(K\), of weight \((-2,0)\), gives
\[
 F=(a-1)u^2+(2+x)u-3x/2=0.
\]
Moreover \(dF-(1-y-2u)F=u((2+2x-y)u-2x+2y)=0\). If \(x=y\) this contradicts \(u(x+2)\ne0\). Otherwise differentiate first, substitute \(a=(2+x)/(2+y)\) into \(F,dF\), and eliminate \(u\). The resultant is \(3x(x-y)P_0/[4(y+2)^2]\), where
\[
 P_0=4x^3y+24x^2y-xy^3-6xy^2+36xy-8x+32y.
\]
Its conjugate interchanges \(x,y\). Difference and sum give \(xy(x+y+6)=8,\ xy=(x+y)^2+6(x+y)+12\). Hence \((x+y+4)^3=0\), then \((x-y)^2=0\). This is the excluded real branch.

### 2B. The simple pair

The non-null field is \(F(1,0,-Z/4)\). Substituting into Maxwell gives \(EF=AF,\ PF=mF,\ p(FZ)=-4SF,\ e(FZ)=tFZ-4NF\). Thus for \(F_0=F/Z\) of weight \((6,0)\),
\[
 pF_0=0,\quad e\log F_0=5t,\quad
 \xi=E\log F_0,\quad M=m-P\log F_0,\quad EZ=(A-\xi)Z,\quad PZ=MZ .
\]
Set \(z=\xi/B\). From (3)
\[
 p\xi=0,\quad e\xi=5tB+11X,\quad dz=5+11x-(1+y)z,
 \quad ES=(2A-\xi)S,\quad Ec=(3A-\xi)c .
\]
For weighted logarithms these expressions mean covariant derivative divided by the field. Define
\[
 M_1=pM=tB-AC-[5t(B-A)+(t-C)\xi-6(X-tA)] .
\]
The \(p,P\) bracket on \(Z\) gives **\(PS=MS+(A-B)N+(tB-X)Z\)**. Apply \(p\) twice and use \(pc=pM_1=0\). On the left compute \(p^2PS=p([p,P]S)+[p,P]c\). On the right one gets \(2M_1c+(A-B)p^2N+2(X-tB)c\), with \(p^2N=ec+2(t-C)c\). After normalization, this equality and the horizontal bracket on \(c\) give
\[
 (a-1)J+(3x+y-4)h=0,\qquad (2a-3-z)J=3(2x-y)h . \tag{4}
\]
The independent expansion is in [kundt.py](src/kundt.py). It normalizes homogeneous equations **after** covariant differentiation.

**When \(J\ne0\)**, neither \(a=1\) nor \(3x+y-4=0\) can hold on a patch. The latter implies \(x=y=1\) by conjugation. The former gives \(x=y\) by \(da=0\). Put \(B_0=3x+y-4,\ H=(1-a)/B_0\). Then \(h=JH,\ z=2a-3-3(2x-y)H\). Differentiate the first equation of (4) and the formula for \(z\) with \(d\), using the table. The two numerator polynomials are linear in \(b\). Their resultant, with the normalization of the script, is \(27y(a-1)B_0 R(a,x,y)\). No leading coefficient of either linear equation has been divided out. The quadratic \(R\) and \(\operatorname{Res}_a(R,DR)\) after clearing denominators are printed in [kundt.log](logs/kundt.log). The latter nonzero polynomial has gcd \(432(x-1)(y-1)\) with its conjugate up to units. Neither \(x=1\) nor \(y=1\) holds on this branch. Removing those factors gives coprime plane curves with finite intersection. Continuity forces \(x\) locally constant, hence \(J=0\).

**When \(J=0\)** we already have \(c=0\). Use \(a=(2+x)/(2+y),\ b=1/a\).

* If \(S=0\), let \(u=N/(tZ)\). The equation for \(PS\) gives \((a-1)u=x-1\). The horizontal bracket on \(Z\) gives \(E(N/Z)=tB+2X\). The Ricci equation in (2) then gives \((1+z)u=1+x/2\).
* If \(S\ne0\), put \(\mu=(eS)/(tS)\). Then \(pN=tS(\mu+2-b)\), and \([e,E]S\) gives \(E(t\mu)=-3tB-6X+Y\). Compare \(pPS=[p,P]S\) with the derivative of the displayed \(PS\) equation. Differentiate the last Ricci equation of (2) once by \(p\) as well. With \(m_1=1-ab,\ m_2=M_1/(tB)\) the resulting equations are
\[
\begin{aligned}
0={}&m_2+(a-1)(\mu+2-b)+2(x-1)\\
 &-[(1-a)\mu+(1-b)(2a-z)+3(x-a)-(y-b)],\\
0={}&m_2-2m_1+(a+z)(\mu+2-b)+3x .
\end{aligned}
\]

For \(x\ne y\) these two cases respectively give
\[
 z=\frac{x^2-3xy-2x+4}{2(x-1)(y+2)},\qquad
 z=\frac{13x^2-19xy-16x+10y+12}{(y+2)(5x+y-6)} .
\]
The extra denominator \(5x+y-6\) would force \(x=y=1\) by reality. Apply \(d\) and the equation for \(dz\). With the conjugate, saturation by \(xy(x-y)(x+2)(y+2)\) gives zero-dimensional ideals. The exact lexicographic bases have univariate tails of degrees 6 and 10 respectively. Thus \(x\) is locally constant, impossible here.

For \(x=y\), \(a=b=1\). The first equation in either case gives \(x=1\) (in the shear case it is \(6(x-1)=0\)). The second gives \(u=3/[2(1+z)]\) or \(\mu=-1-3/(1+z)\). In particular \(z\ne-1\). The above equations for \(E(tu)\) or \(E(t\mu)\) imply \(Dz=-2z(z+1)\), while \(dz=16-2z\). Now \([e,E]\xi=-(X+Y)\xi\) implies
\[
 (-4z-1)(16-2z)+4(-2z(z+1)+z)-48+2z=-64(z+1)=0,
\]
a contradiction. This finishes the real Kundt analysis and therefore both possible type II products.
