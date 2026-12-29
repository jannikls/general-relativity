# Local outgoing null directions on the matched branch

Write \(q=\kappa\), \(c=\sqrt q\), \(g=1+q\). The pressure interval in this note is \(0<q\le 0.0106\). The background is the analytic centre–sound shooting solution of Section II of the article, continued from its upper sonic slope. All interval statements below refer to that solution.

**Theorem 1.** Put
\[
 q_* = 0.010485125355808154923292571600749963167234116615537801365 .
\]
There is one transition \(q_{\rm NS}\in[q_*-10^{-41},q_*+10^{-41}]\) for the first outgoing self-similar null direction. A future outgoing radial null geodesic from the curvature singularity reaches positive area radius in the regular untrapped continuation for \(0<q\le q_{\rm NS}\). At equality the direction is double. Above it the untrapped collapse reaches trapping without an outgoing direction. This is a local criterion in the collapsing similarity spacetime. It makes no prediction of escape to future null infinity in a completed spacetime.

## 1. One background for both calculations

Use the fluid-frame \(y,z=y^2,a,n,N=zn,h,d=zh\), with \(D=e_1/W\) on similarity scalars, \(W=e_1(r)/r>0\). The centre chart has \(a_0=-2/(1+3q)\), free \(n_0\). At \(z=1\) select \(a_s\) and the larger root of
\[
 (1-q^2)n_s^2+[q-3-(5q+1)a_s]n_s+(3q+1)a_s+2=0 .
\]
Match \(a,n\) at \(z=1/3\). The local copy `core.hpp` retains the shooting equations and the derivative recurrences. Its `background` computes a polynomial predictor \(p=(n_0,a_s)\), an interval inverse \(B\) at the predictor and the Jacobian on the sup ball of radius \(10^{-14}\). For the matching residual \(f\), the two row tests give \(\|I-B f_p\|_\infty<1/2\), and \(\epsilon=4\|B f\|_1+10^{-67}<10^{-16}\) with the computed upper norms. The map \(p'\mapsto p'-B f(p')\) contracts into the large ball and locates the zero within \(\epsilon\). All parameter bounds hold on complex pressure disks. See [the arithmetic details](ANALYTIC_BRANCH.md#arithmetic-and-error-control).

`visibility.release` contains 20 disks. Disk \(i\) uses
\[
 q=(265+530i+530t)10^{-6},\qquad |t|\le1,\quad 0\le i<20 .
\]
Only \(-1/2\le t\le1/2\) is needed for real coverage. Each coordinate has 12 coefficient balls followed by a uniform error bound. `proof.py` compares both endpoint enclosures on each join. The distance between the corresponding roots is bounded by the diameter of the union, less than \(10^{-15}\), so both lie in a single contraction neighborhood. The independent Newtonian trace is inside the two \(10^{-16}\) anchor intervals. The independent high-order solve at \(q_*\) joins disk 19 by the same test. Local uniqueness along the real interval identifies the continued solution. The spectral programs read these very coefficients and errors.

## 2. A chart across infinite acoustic radius

Set \(w=1/y,\ V=ya,\ a=wV,\ F=(1+qa)/g,\ H=(1+qa)/(1-a)\). Define \(M=m/w^2\) by its regular formula below. Start at \(z=3\) with \(\sigma=0\) and use \(D=w\,\partial_\sigma\). A subscript \(\sigma\) denotes a derivative in this chart.
\[
 \begin{split}
 M&=\frac{2F-gd/(1-a)}{1-w^2},\qquad N=2F+w^2M,\qquad L=1-a+w^2M-qN,\\
 w_\sigma&=-L,\qquad V_\sigma=M-qV^2N,\\
 d_\sigma&=d[-2qV(1+2F)-(g+2qa)wM].
 \end{split}
\]
Indeed \(Dw=-wL,\ D(ya)=y(m-qa^2N)\) and \(D\log d=2-(g+2qa)N\). This removes the apparent singularity at \(w=0\) and permits a turning point of \(w\). In \((\log r,\sigma)\) the frame rows are \(e_0=W(cV,c), e_1=W(1,w)\). The determinant is \(-cW^2(1-a)\), \(Z=(rW)^{-2}=1+q(2dH-V^2)\), and \(8\pi\rho=2qdW^2\). The frame and field equations extend analytically wherever the checked inequalities hold, by continuation from \(w>0\).

For outgoing future nulls \(e_0+e_1\) the equation is
\[
 \frac{d\sigma}{d\log r}=\frac{c+w}{1+cV}.
\]
Thus the outgoing direction condition of [Ori and Piran](https://doi.org/10.1103/PhysRevD.42.1068) in these variables is \(c+w=0\) with \(1+cV>0\). Its fold satisfies \(w_\sigma=0\). The past cone instead has \(w=c\).

## 3. Global sign control in the chart

`visibility.cpp` starts from \((1/\sqrt3,\sqrt3\,a(3),3h(3))\). Each step of length \(1/50\) uses 36 radial coefficients and a validated summable tail. Tests use 16 closed time slices and 8 real pressure slices per step. The 320-bit checks imply

* \(|w|<1,\ a<1,\ V<0,\ d>0,\ Z>0\) through \(\sigma=0.68\), and through \(0.74\) on disk 19.
* \(qV^2<1\) through \(0.68\), and \(w_\sigma+2(1-a)>0\) wherever \(w\le0\) there.
* \(w_\sigma<0\) through \(0.60\). On \([0.60,0.68]\), \(w<0,\ w_{\sigma\sigma}>1,\ 0<w_q<4\). The second derivative uses the chain rule in `acc`. For \(w_q\), subtract the affine polynomial on the unit pressure disk. Cauchy's estimate on the half disk bounds the remaining derivative by twice the supremum of that remainder, before division by \(530\cdot10^{-6}\).
* On disk 19, \(w_\sigma>0\) from \(0.68\) to \(0.74\). At \(0.74\), \(V<-10\) for \(0.260\le t\le0.501\), covering all supercritical pressures here. Since \(q>0.01\) there, \(1+cV<0\).

Define \(m_*(q)=\min_{[.60,.68]}w(\sigma,q)\). Its minimizer is unique by strict convexity, hence continuous by compactness. Comparing values at the old and new minimizers gives \(m_*'=w_q\) at the minimum, also for a constrained endpoint. Thus \(G(q)=m_*(q)+\sqrt q\) increases strictly throughout the range. On \(0.01<q\le0.0106\), \(4<G'<9\), in particular \(G'\in[4,10]\).

## 4. Interval Newton after elimination of the turning time

The earlier numerical estimate supplies only a trial pressure. At \(q_*\) the same shooting equations use 246 inner orders, followed by 62 coefficients per continuation step. At
\[
 \sigma_* = 0.636488849576877861200966082699932011143374687876622725080775
\]
the executable checks \(|w+c|<10^{-42}\), \(|w_\sigma|<10^{-41}\). The rounded record alone gives \(|w+c|<10^{-42}\) by squaring positive bounds. Strong convexity places the minimizer within \(10^{-41}\) of \(\sigma_*\) and changes the minimum value by at most \(10^{-82}/2\). Both endpoints exceed the minimum by more than \(10^{-4}\), a gap preserved throughout \(I=[q_*-10^{-41},q_*+10^{-41}]\) by the \(w_q\) test. Thus elimination is interior and the second equation of the fold is solved uniquely there.

With \(B=1/7\) the reduced Krawczyk image is
\[
 q_*-B G(q_*)+(1-B[4,10])(I-q_*)\subset\operatorname{int} I ,
\]
since \((3\cdot10^{-42}+10^{-82}/2)/7+(3/7)10^{-41}<10^{-41}\). This strict rational comparison is replayed locally. The two-variable Jacobian at the solution has determinant \(G'w_{\sigma\sigma}>0\) in the order \((q,\sigma)\). Monotonicity then supplies the signs throughout the pressure interval, without extrapolating a local fold test.

**Rounding corollary.** For the rounded endpoints \(w_-\le w\le w_+<0\) at the trial point, the exact tests
\[
  (-w_- -10^{-42})^2<q_*<(-w_+ +10^{-42})^2
\]
bound the null residual. After the preceding inclusion, the mean value theorem on \(I\) gives
\[
  |q_{\rm NS}-q_*|\le (10^{-42}+10^{-82}/2)/4 < 3\cdot10^{-43}.
\]
This smaller interval lies strictly within the rounding cell of radius \(5\cdot10^{-43}\) about \(0.010485125355808154923292571600749963167234\). Thus the displayed decimal here is correctly rounded to 41 significant digits. For the displayed centre \(d_{41}\), the additional exact inequality \((-w_- -10^{-43})^2<q_*\) implies
\[
 q_*-10^{-42}/4<q_{\rm NS}<q_*+(10^{-43}+10^{-82}/2)/4 .
\]
This interval is within \(3\cdot 10^{-43}\) of \(d_{41}\) itself.

## 5. Causal interpretation

For \(G<0\) the first zero occurs on the decreasing side, starting from \(w(0)>0\). For \(G=0\) the second derivative is strictly positive. In both cases \(1+cV>0\). Along the constant-\(\sigma\) ray let \(K=\partial_{\log r}\). It is homothetic, \(K^2=(1-w^2/q)/(W^2(1-a)^2)\). Using \(\nabla_K K=2K-\nabla(K^2)/2\) on the ray gives
\[
 \nabla_KK=\left(2+\frac{w_\sigma}{1-a}\right)K=\nu K .
\]
The checked \(\nu>0\) makes affine length to \(r=0\) proportional to \(\int_0^r v^{\nu-1}dv<\infty\). The Ricci scalar \(8\pi(1-3q)\rho\) diverges like \(r^{-2}\).

For \(G>0\) the numerator stays positive through the first trapping point. An outgoing ray with past end at \(r=0\) in this finite post-collapse untrapped strip would require an infinite interval of \(\log r\), whereas \((1+cV)/(c+w)\) is bounded there. The ingoing direction has negative radial velocity. At trapping the outgoing expansion reaches zero and null focusing for \(\rho+p>0\) rules out recovery of positive expansion along that generator before a caustic. The local statement concerns this regular continuation up to trapping. No gluing assumption, classification of other self-similar branches or exterior event horizon is used.
