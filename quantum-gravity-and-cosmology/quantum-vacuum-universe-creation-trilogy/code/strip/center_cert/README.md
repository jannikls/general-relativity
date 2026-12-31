# Validating the incoming collar

[The physical argument](../CENTER.md) defines the equations and domains. [tube.cpp](tube.cpp) is a finite computer-assisted proof, with a separate comparison at every cell. Each of the two hosts ran both release and ASan/UBSan with signed overflow trapping. Both builds run the same 14 parameter slabs at **256 and 512 working bits in Arb**. This includes the bump derivative enclosures, every accepted cell's seven simultaneous integral bounds, positivity of denominators, the strict trapped-sphere test, interval overlap, the core time limit and the upper bound on $J_\ell$. The auxiliary series use binary64 with analytical allowances for all their roundoff. No assertion of 256 correct digits in a PDE solution is needed.

## Cell geometry

Partition $z-B$ by two copies of the 85-piece partition in the function **profiles**, scaled by $1/40$. All endpoints are multiples of $1/81920$. In the initial collar $u\le -B$ use the same partition for $-u-B$. Beyond it partition $\xi=(B-u)/(2B)$ downwards from 1 by the steps in **check**. Each full step has size $2^{\lfloor\log_2\xi\rfloor-4}$. The final step is shortened if necessary. Subtraction is exact on this mesh, as the full steps fit the dyadic grid and the last two endpoints lie within a factor two with a common representable spacing. In ordinary rectangles, $X,Y\in[0,1]$ increase with $u,z$ respectively. The physical $z$ width is constant and $u$ width in the core strip is $2B|\Delta\xi|$, linear in $\beta$ for $B=b+h\beta$. The third polynomial variable $\beta$ ranges over the entire interval $[-1,1]$.

For a matching collar interval $[l,l+H]$ on the Cauchy diagonal take
\[
 u=-B-l-HX,\qquad z=B+l+HY,\qquad 0\le X\le Y\le1 .
\]
The two initial traces are the same Cauchy polynomials evaluated on $X=Y$. The operation **y_to_x** acts only on initial polynomials independent of $X$. Integrate the four $z$ equations from $Y=X$ and the three $u$ equations from $X=Y$, using $-H$ as the signed $u$ width. The resulting outgoing edges are $Y=1$ and $X=0$. On $Y=1$ one **must reverse orientation** with $X\mapsto1-X$ for the next row. The function **reverse_edge** does so by the binomial theorem. In each row the code then traverses successively smaller preceding collar indices, followed by the increasing-$u$ core strip. This ordering supplies the full past cone of the final witness, with the homogeneous solution supplying the remainder.

## Polynomials and integral bounds

For a polynomial $P$ of total degree at most ten write $a_i(P)$ for the sum of absolute coefficients of grade $i$, $|P|_1=\sum a_i$, and $\underline P=P_0-\sum_{i>0}a_i$. A pair $(P,e_P)$ means that the true variable differs from this polynomial by at most $e_P$ in supremum norm on the whole cell. No differentiability bound on this difference is presumed. We use $|P|_1$ as an upper bound and $\underline P$ as a lower bound for $P$ on the box. In the program **mag** and **lo** include rounding guards.

The new polynomial on a cell is built grade by grade. Start with the incoming boundary polynomials made constant in the transport direction. Given terms through grade $j$, the right sides through this grade are determined by multiplication and solving scalar series divisions with nonzero constant term. Integrate their grade $j$ terms exactly as polynomials up to the rounding bounds below. A factor linear in $\beta$ in the width contributes its variable part one degree later still. Drop output grades above ten. In the approximate right sides set the potential and its derivative to zero. The *errors* always include their contributions. In code **U** holds $(r,d,m,Q)$, **V** holds $(K,T,\psi)$, and the member **V.F** stores $\psi$.

The following rules justify the uniform errors. In a product $P H$ let
\[
 R(P,H)=\sum_{i+j>10}a_i(P)a_j(H)
\]
plus a guard bounding coefficient roundoff. For the polynomial $W$ returned by multiplication, $|W-PH|\le R(P,H)$. A sufficient output error is therefore
\[
 R(P,H)+e_P|H|_1+(|P|_1+e_P)e_H .
\]
For division $W=P/H$ use the residual $W H-P$. Its bound is $R(W,H)$ with the division roundoff guard. Provided $\underline H>e_H$, a sufficient error is
\[
 \frac{R(W,H)+e_P+|W|_1e_H}{\underline H-e_H}.
\]
For a positive square root use the residual $W^2-P$ divided, after adding $e_P$, by $\underline W>0$, since the exact root is nonnegative. Check $\underline P>e_P$. These division and square root rules need no assumption on a Taylor radius of convergence.

In **step** use the polynomials
\[
\begin{gathered}
 S=m/r,\ J=SK,\ L=K-J,\ H=dJ,\ A=H/r,\ W=T^2,\ C=W/K,\\
 E_1=dT,\ Z=E_1/r,\ G=Q/r,\ O=GQ,\ I=O/d,\ N=IK,\ P_t=GL .
\end{gathered}
\]
The symbol $E_1$ in this list is the local variable named E. The seven right sides used for the polynomial are $(L,A,C,Z,-N,-P_t,G)$. Write $r_+,d_+,K_+,L_+$ for the respective upper absolute bounds including errors. Add to the right-side errors for $A,C$ respectively
\[
 3\ell^2 r_+d_+K_+,\qquad 3\ell^2 r_+^2 L_+ .
\]
For $Z$ and $-P_t$ add $0.003\,r_+d_+K_+$ unless the box proves $\psi>\Delta/2$, in which case $F'=0$. Indeed the bump normalized derivative is below 8 by the middle-half estimate in the foundation. Thus $|F'|/2\le3\ell^2\,8/\Delta<0.003$. Either sign of the outgoing velocity and either sign of each scalar flux are allowed.

Let the width be $h_0+h_1\beta$. To integrate a right side approximated by $P$ with error $e$, add to the incoming error
\[
 (|h_0|+|h_1|)\big(e+a_{10}(P)\big)+|h_1|a_9(P),
\]
along with the roundoff guards. This bounds the omitted integrand integrated over length at most one in the normalized variable. Even for a diagonal cell, where two endpoint terms enter the coefficient computation, the omitted integrand is integrated along one segment of length at most one. There is no factor two in this remainder.

**Acceptance.** Guess seven simultaneous error bounds for the whole cell. Apply the rules above to the integral equations with these errors on the right. Require each result strictly smaller than its guess and also strictly below the respective number propagated to the outgoing edges. The function **certify** repeats these comparisons in Arb, including the potential allowances. Its division tests require lower bounds greater than $10^{-9}$ on $r,d,K$. The polynomial restriction to an outgoing edge then adds only the evaluation and, if needed, reversal roundoff. At a first point of equality with any guessed bound, all earlier characteristic values obey their guesses. The integral bounds there would give strict inequality. This also covers a possible first equality on the initial edges by the incoming bounds. A putative earlier failure of existence while inside the guesses contradicts the continuation argument in [CENTER.md](../CENTER.md). Thus the boxes are valid, independently of how the guesses were found.

## Boundary data errors

* **Bump.** On each normalized subinterval write $s=z+hY$, $t=s(1-s)$ and $p=e^{-1/t}$. Near the two endpoints, on the outer $1/32$ at each end, $p\le e^{-1024/31}<5\cdot10^{-15}$, so zero with error $6\cdot10^{-15}$ suffices. In the interior, compute coefficients through degree ten at the left endpoint from $t^2p'=t'p$, by equating powers successively. Doing the same with the base point ranging over the whole interval bounds the eleventh normalized derivative divided by $11!$. Indeed, expansion with an auxiliary displacement $hX$ about any point has the same quadratic $t$ coefficients used in **Shape**. The repeated fundamental theorem of calculus, integrating the eleventh derivative against $(Y-v)^{10}/10!$ from zero to $Y$, bounds the remainder by the absolute upper bound on this coefficient. These operations use Arb. Convert the first eleven coefficients to binary64, add their conversion errors and the remainder, and integrate the resulting polynomial and error over every subinterval with Arb. This encloses the normalization integral. Dividing by that positive integral gives the normalized derivative. Integrate with negative sign from value one at zero to enclose the cutoffs. The normalizer and final endpoint enclosure appear in both receipts.
* **Initial mass.** For (3) write $m_y=w-lm$, $l=y g_y^2$. The potential is exactly $3\ell^2$ on the first strip. On the second include $|F|\le3\ell^2$ in $w$'s error. Construct a candidate polynomial $P$ by integrating $w-lP$ one grade at a time. Evaluate the residual with the polynomial rules, treating $P$ as exact. For an interval of width $H$ and $l_+$ the upper absolute bound including error, the true error satisfies $e\le e_{\rm initial}+e_{\rm residual}+H l_+ e$. Divide by $1-Hl_+>0$. This is the operation in **Init::slice**, with an extra residual allowance for forming the difference. The bound $H l_+<1$ follows already from $H\le1/40$, $y<0.31$ and $|g_y|<5/8$ for exact data. In the enclosure the positivity of the denominator is checked by requiring a finite nonnegative quotient with strictly positive numerator. Initial lapse and null data are then ordinary polynomial operations.
* **Homogeneous edge.** Put $\epsilon=\ell^2$, $A=a^2$ and $A_0=1-4t$ with $0\le t\le1/4$. The scalar ODE is
\[
 A'=-4\sqrt{1-\epsilon(1-A^3)/4}.
\]
It gives $0\le A-A_0\le\epsilon t$ by rationalizing. For $0\le x\le\epsilon/4$,
$0\le 4(1-\sqrt{1-x})-2x=2x^2/(1+\sqrt{1-x})^2\le2x^2$.
Replacing $A^3$ by $A_0^3$ in the linear term adds derivative error at most $3\epsilon^2 t/2$. Integrating gives
\[
 \left|A-\left[A_0+\frac{\epsilon}{2}
    \left(t-\frac{1-A_0^4}{16}\right)\right]\right|\le\epsilon^2 .
\]
This is the additive analytical error in **hom**, followed by the positive square roots and products of (4).

## Roundoff accounting

The proof assumes correctly rounded IEEE binary64 basic operations and square root on these x86-64 hosts, ordinary C++ integer semantics, and correct FLINT/Arb ball arithmetic. Compilation disables fast math and multiply-add contraction. Nearest rounding, no invalid arithmetic, no division by zero and no overflow are checked at runtime. All arrays have a fixed maximal total degree ten. The arithmetic guards below apply to the computations used in the proof, independently of the untrusted box-search iterations.

Let $u=2^{-53}$. One normal operation has absolute error at most $u$ times the exact result's magnitude. Allow $2^{-1022}$ extra per operation for tiny results. An accumulated sum with at most $j$ rounding factors along any path consequently has absolute error bounded by $((1+u)^j-1)$ times the sum of absolute contributions, plus the tiny absolute errors. This follows by distributing the products of the rounding factors. For backward residuals one may use $(1-u)^{-j}-1$ in the same argument. The allowances below have slack for either bound. Magnitudes are guarded by $10^{12}$, positive division denominators by $10^{-9}$, and the number of coefficient operations in a single primitive is below $10^5$. Thus even a $10^{12}$ amplification of $10^5$ tiny errors costs less than $10^{-290}$. The code pads grade sums by $10^{-280}$ and primitive errors by $10^{-250}$, or $10^{-260}$ in the Arb integration comparison. All bounds below concern one primitive with existing errors already included at its inputs.

1. There are 286 monomials, at most 66 in a grade. Each coefficient of a product of total grade at most ten uses at most $(i+1)(j+1)(k+1)\le80$ terms for $i+j+k\le10$. The positive sum of grade products for the discarded tail uses 55 terms. Rounding in these positive sums, including both grade sums in each product, is covered by the factor $1+10^{-11}$ (fewer than 230 factors per path). The lower polynomial estimate subtracts an additional $2\cdot10^{-12}|P|_1$.
2. Multiplication and the residuals of division and square root use at most 90 rounding factors per coefficient path. In division, isolate the term with constant denominator and solve for each coefficient, then multiply back in the error analysis. For a square root isolate both constant-factor terms, using the rounded square root for grade zero. The sum of the magnitudes entering these residuals is bounded by the product of the two polynomial norms plus the relevant right-side norm. A factor $3\cdot10^{-13}$ on these norms covers the coefficient errors. **prepare** adds the high-grade tail. **prediv** and **root** include the right-side norm as well. In boundary calculations the positive scalar majorants are inflated by $1+10^{-11}$ and a subtraction in a quotient denominator is decreased by $2\cdot10^{-12}$ times the sum of its upper operands. In the actual cell comparison the quotient denominators and propagation of the residuals use Arb.
3. Polynomial addition or subtraction is componentwise, with one rounding per coefficient, so $5\cdot10^{-16}$ times the two norms suffices. A normalized linear input has allowance $5\cdot10^{-15}$ times its norm. Restriction to an ordinary edge sums at most eleven entries per coefficient and uses $5\cdot10^{-15}|P|_1$. The reflection $X\mapsto1-X$ has absolute amplification at most $2^{10}$, using exactly generated binomial integers. Thirteen rounding factors times this amplification fit within $5\cdot10^{-12}|P|_1$.
4. Integration multiplies a coefficient by a width and divides by an integer between one and ten. In a diagonal cell one term goes to each of two coefficients. At most ten such terms accumulate into a pure boundary coefficient, plus its initial value. If $B_0$ is the incoming polynomial norm and $D$ is width times integrand norm, the retained-term absolute error is bounded by $((1+u)^{15}-1)(B_0+2D)$ plus the tiny allowances. Here the width calculation uses at most one rounding and the ordinary cell with a variable width can have two contributions to a coefficient. In a diagonal cell there is no variable width. With $P_{\rm out}$ the resulting polynomial and $\eta$ the retained-term error, $B_0\le |P_{\rm out}|_1+2D+\eta$. Solving this inequality bounds the retained-term error by $10^{-14}|P_{\rm out}|_1+7\cdot10^{-15}D$ plus the tiny allowance. For the scalar mass and cutoff integrations the initial data have no powers of the integration variable, so no sum with their coefficients occurs. The discarded grades in **int_error** use a further factor $1+2\cdot10^{-14}$ on their grade sums. Arb inflates the complete majorant by $1+10^{-13}$ before the two strict tests, which also encloses the coordinate rounding in multiplying the errors by widths.
5. Converting Arb balls uses the nearest binary64 midpoint, the upper radius from **mag_get_d**, $3\cdot10^{-16}$ times the absolute midpoint and a tiny absolute allowance. The normalization integral has midpoint near $0.007$ and radius below $10^{-8}$, so even the rounding in adding these last two contributions is covered by the midpoint allowance. For the bump coefficients the sum of the errors is further inflated before use. The bump widths used in this integral are powers of two.

