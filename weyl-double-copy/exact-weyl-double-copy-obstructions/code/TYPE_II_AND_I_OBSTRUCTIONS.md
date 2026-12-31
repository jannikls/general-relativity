# Two type II families and three type I tests

All claims concern the single-product equation on the original Ricci-flat metric. See [the common conventions](PROOF.md). Here z,b are transverse complex coordinates with b=conjugate(z), and the auxiliary spinor parameter is denoted by ξ. Wirtinger derivatives commute. The two type II families below do not exhaust the nonexpanding Kundt class.

## Robinson–Trautman

Use the coframe
```
ℓ=du,   n=dr+(K/2−rU−m/r)du,   m_form=r dz/P,
U=∂ᵤ log P,   K=2P²∂z∂b log P.
```
On any open patch with nonzero mass aspect use the standard null-time reparametrization to make m constant. More explicitly u′=f(u), r′=r/f′, P′=P/f′ gives m′=m/(f′)³. The zero mass branch has Ψ₂=0 and hence cannot be type II. The Ricci calculation leaves only Ricᵤᵤ=(2P²K_zb+12mU)/(2r²). Introduce
```
A=P K_z,    a=(P² K_z)_z/2,    c=−P² ∂ᵤ(P_zz/P),    J=c+A²/(6m).
```
The quartic is ξ²(C₂+C₃ξ+C₄ξ²), with
```
C₂=−6m/r³,    C₃=2A/r²,    C₄=a/r²+c/r.
C₃²−4C₂C₄=24m(a+rJ)/r⁵.
```
All coefficients were computed from the frame, including the vacuum equation, in [geometry.py](src/geometry.py).

**Two aligned factors.** For an arbitrary polynomial Bξ+Cξ², dF=0 implies B_b=0, rB_r+2B=0 and 2(rC)_r=−P B_z. Thus
```
B=Q/r²,     C=g/r+P Q_z/(2r²),     Q_b=0.
```
The remaining equation can only reduce freedom. Q and its partner cannot vanish since C₂≠0. The ratios C/B and C̃/B̃ are affine in r. Their sum equals −Ar/(3m) and their product equals −(ar+cr²)/(6m). Their constant coefficients have zero sum and zero product, so both vanish. The product then has no linear term, forcing a=0.

Write h=P²K_z and L=log P. Now h_z=0 and 6mU=−h_b+2hL_b by vacuum. Differentiating gives
```
6m ∂ᵤ(P_zz/P) = 6m(U_zz+2L_z U_z)
               = 2h(L_zzb+2L_z L_zb) = h K_z/P² = K_z².
```
Hence J=0 too. This contradicts type II.

**Null factor along the repeated direction.** The other factor must be χ(C₂+C₃ξ+C₄ξ²). On an open type II patch it is non-null. Solving ω∧B=−dB for this quadratic gives ωᵣ=−a/[r(a+rJ)], using (PA)_z=2a. Hence χ=X(u,z,b)(J+a/r). In the coordinate order (r,u,z,b) the constant and linear coefficients of r⁵(dF)_{rub} are
```
24m²Xa/P,       9mX(2mJ−Ka)/P.
```
No derivative of X occurs at these orders. The identity on an open radial interval forces a=J=0 again. A zero of a+rJ at a single radius is outside the type II patch and does not invalidate the division there.

For P=(z+b)³ᐟ² one has K=−3(z+b), a=−9(z+b)²/2 and c=0. With m=1 the discriminant is 36(z+b)²[r(z+b)−3]/r⁵. The computed rz component of the second factor's closure defect is 15/[2(r(z+b)−3)²]. With m=0 use the separate type III proof.

## Non-pp vacuum with a null Killing vector

Use the [Dautcourt normal form, Eqs. (36) and (42)](https://arxiv.org/pdf/1910.00561#page=6) with x⁰=−v, x¹=u, x²=x, x³=y and profile F=−2M. In the nonparallel region let x=(z+b)/2>0, z=x+iy. The coframe and profile equation are
```
ℓ=x du,  n=dv+M du,  m_form=c dz,  c=1/(√2 x^{1/4}),
4xM_zb+M_z+M_b=0,     M=M(u,z,b).
```
Put Q=M_z and σ=(8/3)x²Q_z+2xQ. This σ is a profile invariant in the chosen coordinates, unrelated to NP shear. The computed coefficients are C₂=3/(4x^{3/2}), C₃=0, C₄=C₂σ/x. Type II means σ≠0. The field equation differentiated once gives
```
σ_b=3σ/(4x)−Q/2.
```
This also follows off shell by adding (2x/3)∂z(4xM_zb+M_z+M_b) to the right.

**Two aligned factors.** Write one field as
```
F=a(du∧dv−c² dz∧db/x)+h du∧dz.
```
Here a≠0. The two ratios w=h/a are opposites since C₃=0 and satisfy σ=−x^{3/2}w²/2. Closure gives a_v=a_b=0, h_v=a_z, h_b=a_u/(2x^{3/2}). Since w² is independent of v and nonzero, h_v=0. Set β=a_u/a and w=H(u,z)−2β/√x with H_b=0. The σ identity gives Q=βw. Its definition then requires
```
(8/3)βH_z x² + H² x^{3/2}/2 − (2/3)β²√x = 0.
```
Divide by √x. The coefficients are killed by ∂b. Two b derivatives first kill the constant and linear terms, forcing the coefficient of x^{3/2} to vanish. One further comparison forces H=β=0, impossible.

**One null factor.** Its companion can be written
```
F=Y[(dv+Mdu)∧db−σ du∧dz].
```
The four closure equations give Y_v=Y_u=Y_z=0 and σ_b+yσ+Q=0 with y=Y_b/Y. Consequently (3/(4x)+y)σ=−Q/2. The prefactor cannot vanish identically since y_z=0. On a smaller patch let J=1+4xy/3≠0. There Q≠0 by the preceding equation and σ≠0. Use a local square root of J. Substituting the definition of σ gives
```
Q_z/Q=−1/x + y/(3+4xy),     Q=q x⁻² √J,     q_z=0.
```
Differentiate the original vacuum equation in z to get 4xQ_zb+3Q_b+Q_z=0. Multiplying its left side by x³J^{3/2} gives exactly
```
2q + (4qy−q_b)x + (4qy²+2qy_b−4q_b y)x²/3.
```
All three coefficients are killed by ∂z, while ∂z x=1/2. Two differentiations and back substitution force every coefficient to vanish. In particular q=0, contradicting σ≠0. This needs no rationality assumption, reflection, or evaluation at a singular boundary. [spin.py](src/spin.py) checks both substitutions. The explicit test M=y²−x²/2 gives σ=−(b+z)(b+5z)/4.

## Kasner

For ds²=−dt²+Σ t^{2pᵢ}dxᵢ² with Σpᵢ=Σpᵢ²=1 the electric eigenvalues times t² are pᵢ(1−pᵢ), up to a common sign, and the magnetic part vanishes. Relabel the axes a,b,c. The gaps are A=(b−a)c, B=(c−a)b. Take (0,1,k)φ with k²=−B/A. The transverse divergence and first curl give E₂φ+kE₃φ=kE₂φ−E₃φ=0 in the physical spatial frame. Since 1+k²≠0 both derivatives vanish. With one choice of chirality the remaining equations give
```
φ=t^{−q}X(x₁),    (1+k²)q=k²(a+b)+a+c,
X′/X=i k(a+b−q)t^{a−1}.
```
Changing chirality reverses the sign of i. The right side must be independent of time. But (1+k²)(a+b−q)=b−c≠0, k≠0, and a=1 would imply b=c=0. This works for every axis. The exact rational family and grid appear in [spin.txt](logs/spin.txt). The proof covers irrational exponents too. The nonflat locally rotationally symmetric Kasner points, permutations of (−1/3,2/3,2/3), are D and do admit a loose square. A claim covering all nonflat Kasner metrics would be false.

## Diagonal vacuum Bianchi class A

The complete characteristic-zero computation is [classA.py](src/classA.py), with [its output](logs/classA.txt). It uses two small elimination problems. It includes the zero pattern (0,1,1) and avoids a modular-to-rational inference.

### From the metric to the polynomial flow

Use a complex orthonormal coframe with metric Σ(θᵃ)². Multiply the timelike leg by i when starting with a real Lorentz metric. Let θ⁰ be the closed normal, θⁱ=aᵢσⁱ, dσⁱ=nᵢσʲ∧σᵏ for cyclic indices, and D the dual normal derivative. Thus
```
dθⁱ=Hᵢ θ⁰∧θⁱ + Nᵢ θʲ∧θᵏ,     Hᵢ=D log aᵢ,   Nᵢ=nᵢaᵢ/(aⱼaₖ).
```
Constant phases can be absorbed into the nᵢ. This covers either sign of the non-null orbit normal, and the argument is algebraic over the complex numbers. All directions must be diagonal in this fixed invariant coframe. Set Rᵢ=Nᵢ−ΣN/2 and kᵢ=Hᵢ+Rᵢ. Cartan's first equation gives ωᵢ₀=Hᵢθⁱ and ωⱼₖ=−Rᵢθⁱ. The chiral curvature Ωᵢ₀−Ωⱼₖ is
```
(Dkᵢ+kᵢHᵢ) θ⁰∧θⁱ + Lᵢ θʲ∧θᵏ,     Lᵢ=kᵢNᵢ+kⱼkₖ.
```
Ricci flatness makes the two coefficients equal and their trace zero. Thus
```
Dkᵢ=Lᵢ−kᵢHᵢ,   DNᵢ=Nᵢ(Hᵢ−Hⱼ−Hₖ),   ΣL=0.
```
The chiral Weyl eigenvalues are proportional to Lᵢ. Reversing the orientation is equivalent to changing spatial coframe signs and using the other chiral frame. Since DNᵢ is proportional to Nᵢ, each Nᵢ either stays zero or is nowhere zero on a connected normal interval. A kᵢ cannot vanish identically on an interval of type I. Its evolution would give Lᵢ=kⱼkₖ=0, hence a second zero k on a subinterval and a second zero eigenvalue. Restrict to a patch where all kᵢ are nonzero.

### Maxwell closure without assuming a homogeneous field

Select axis 1 and put
```
p=k₁, v=k₂, w=k₃, A=L₂−L₁, z=(L₃−L₁)/A, k²=−z.
```
Here z is a ratio, unrelated to the coordinates above. Type I requires A z(1−z)≠0. Expand F in θ⁰∧θⁱ+θʲ∧θᵏ with components f(0,1,k). Write Eᵢ for the spatial duals. Closure gives E₂f=E₃f=0 as for Kasner. For u=D log f, x=E₁ log f the other two equations are
```
u+p+w+kx=0,    u+p+v+D log k−x/k=0.
```
The diagonal coefficients follow from Hⱼ+Hₖ−Nᵢ=kⱼ+kₖ. Differentiating the eigenvalue differences gives
```
a=DA/A=−(1−z)p−2w−zv,     b=D(zA)/A=−(z−1)p−2zv−w,
Z=Dz=b−za,    G=w−p−z²(v−p)=2z(w−v)−Z,
x=−kG/[2z(1−z)].
```
Both u and x depend only on normal time. Closure of uθ⁰+xθ¹ imposes N₁x=0 and Dx+H₁x=0. The sign of k makes no difference.

Assign weight one to kᵢ,Nᵢ, two to A, zero to z. On weight d let T=D+d ΣN/2. It obeys Leibniz on homogeneous quantities, with
```
Tkᵢ=2Lᵢ−kᵢ²−kⱼkₖ,  Tz=Z,  TA=A(a+ΣN),
(L₁,L₂,L₃)=A(−1−z,2−z,2z−1)/3.
```
Let J=TG. The two cases use the following exact eliminations.

### N₁ nonzero

G=0 forces v=p+s, w=p+z²s. Substitution gives
```
J=−2z(z−1)[A+3z(z+1)s²]=0,    Z=2z(z−1)(z+1)s.
```
Thus s≠0, z≠−1 and Z≠0. Divide weights by the corresponding powers of s, set s=1 and differentiate ratios by D/s. In these coordinates A=U=−3z(z+1), v=p+1, w=p+z². With S=T(v−p) evaluated after normalization, put P=Tp−pS and W=Z. Differentiate the constraint A=U in these normalized variables. The numerator E of
```
U_z W − U(a+ΣN−2S),     Nᵢ=(Lᵢ−kⱼkₖ)/kᵢ
```
must vanish. So must the numerator E₁ of E_p P+E_z W. Their resultant in p is a nonzero polynomial in z, printed in full in the log. This forces continuous z to be constant, contradicting Z≠0. No solution is inferred from any individual zero of a resultant.

### N₁ zero

L₁=vw excludes z=−1. Normalize instead by v, write t=w/v and reuse p for p/v. Now v=1, w=t, A=−3t/(1+z). Here H₁=p+ΣN/2 before normalization, so the closure equation is equivalent to
```
F=2z(1−z)(pG+J)+(3z−1)ZG=0.
```
Indeed x=kR with R=−G/[2z(1−z)] and D log k=Z/(2z). Multiplying TR+(p+Z/(2z))R by −4z²(1−z)² gives F. No division by G occurs. In normalized coordinates use
```
P=Tp−pTv,    U=Tw−tTv,    W=Z,
jet(f)=numerator(P f_p+U f_t+W f_z).
```
Take f to be the numerator of the normalized F. The polynomials f, jet(f), jet²(f) vanish along any admissible curve. Eliminate p from the first and each later polynomial separately. The two resulting polynomials have t-degrees 6 and 10. Their t-resultant is nonzero as a polynomial of z because specialization at 3 preserves both degrees and gives the nonzero integer in the log. The [matrix calculation](independent/flow.py) independently verifies both degrees and the nonzero determinants at 2 and 3. See the [complete output](logs/extended.txt). This is a proof of nonidentity over ℚ by exact evaluation. Thus z is constant.

W=0 gives p=(2tz−t+z²−2z)/(z²−1). Substituting into f and jet(W), clearing only nonzero prefactors, gives
```
H=(z²−z+1)(t²+1)+(z²−4z+1)t=0,
K=((z−2)t+2z−1)((2z−1)t+z−2)=0.
```
The combination (z−2)(2z−1)H−(z²−z+1)K is −3(z−1)²(z+1)²t, impossible. Lean checks the identity and contradiction as constantRatioBezout. Since N₁ either vanishes identically or stays nonzero and the axes may be cycled, this exhausts diagonal class A for every splitting.

## Khan–Penrose collision

Take u,v>0 and u²+v²<1 in the smooth interaction region of [Khan and Penrose (1971)](https://doi.org/10.1038/229185a0). See also [the line element, Eq. 3](https://iopscience.iop.org/article/10.1088/2399-6528/aaaa7f). Set P=arcsin u+arcsin v and Q=arcsin u−arcsin v. Up to signature, constant rescaling and transverse coordinate units the metric is
```
e^{2A}(−dP²+dQ²)+e^{2X}dx²+e^{2Y}dy²,
A=¾ log cos P−¼ log cos Q,
X,Y=½ log(cos P cos Q) ± artanh(sin P).
```
[collision.py](src/collision.py) computes the curvature by the warped metric Hessians. With p=tan P, q=tan Q, c=sec P the Ricci tensor is identically zero. The quartic times e^{2A} is
```
¾[−c(p+q)+(3p²+q²+4)ξ²−c(p−q)ξ⁴].
```
At p=3/4, q=5/12 it normalizes to 1+Uξ²+Vξ⁴ with U=−422/105, V=2/7. This point lies strictly after both fronts. V and U²−4V are nonzero. The six projective candidates are
```
1+bξ²,        b=(U±√(U²−4V))/2,
1+dξ+eξ²,     e=±√V,    d=±√(2e−U).
```
The script differentiates the variable coefficients twice before evaluating, including frame lengths. It solves the exterior linear system and its differentiated system. In units normalizing the coframe lengths at the point, the first pair has PQ curl ∓9194834113√41371/1971716706432. Each of the other four has nonzero Px curl, with absolute values about 6.639614 or 1.175043. All six radicals here are in [collision.txt](logs/collision.txt). The second point p=8/15 and q=−1/5 gives U=−1101/85, V=11/5 and paired magnitudes 0.7109012639, 4.7725452751 and 0.7352201489. See [both exact evaluations](logs/extended.txt) and the [frame derivation](independent/kp.py).

This point test extends to the connected analytic interaction region. There p>|q|, V>0 and (3p²+q²+4)²>4(1+p²)(p²−q²), since even at q=0 the difference is 5p⁴+20p²+16. Hence U<−2√V throughout. The six displayed branches are real analytic with nonvanishing denominators. An identically closed factor on any open patch would continue to one of the tested branches, contradicting the nonzero curl there. Nothing is asserted about distributional matching across the impulses.
