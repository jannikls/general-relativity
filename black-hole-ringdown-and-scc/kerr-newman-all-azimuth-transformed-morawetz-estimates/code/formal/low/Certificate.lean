import Mathlib
/- Independent local algebra. All variables are real unless stated.
   The numerical leaf conditions enter as hypotheses, never axioms. -/
namespace KN
set_option maxHeartbeats 800000
section Angular

theorem solveQ (d Q : ℝ) (hd : 4-d^2 ≠ 0) (h : Q*d^2+3*d=4*Q) :
    Q = 3*d/(4-d^2) := by
  rw [eq_div_iff hd]
  linarith

theorem discriminant (d : ℝ) : (4-d^2)^2-(3*d)^2 = (1-d^2)*(16-d^2) := by ring

theorem gapFactor (d : ℝ) (h : 4-d^2 ≠ 0) :
    1-(3*d/(4-d^2))^2 = (1-d^2)*(16-d^2)/(4-d^2)^2 := by
  field_simp
  ring

theorem shiftedOrigin (d C : ℝ) (h : d^2+2*C*d=4) (hd : d ≠ 0) :
    C + d/2 = 2/d := by
  rw [eq_div_iff hd]
  linarith

theorem staticShift (v C d : ℝ) (h : d^2+2*C*d=4) :
    C^2-(v+d/2)^2 = -(v^2-(C+d/2)^2)-d*v-2 := by
  linarith

theorem mixedCharge (Q : ℝ) (hq : Q ≠ 0) (h : 1-Q^2 ≠ 0) :
    2*(2*Q/(1-Q^2))*(3/(2*Q)) = 3*(2*Q^2/(1-Q^2)+2) := by
  field_simp
  ring

theorem normDifference (q : ℝ) : (1+q)^2-4*q = (1-q)^2 := by ring

theorem spinSquare (b t c s : ℝ) (ht : t^2=1+b^2) (hs : c^2+s^2=1) :
    (b*c)^2+(t*s)^2=b^2+s^2 := by
  linear_combination s^2*ht + b^2*hs

theorem upperCross (b d C t : ℝ) (h : 2*b*C=3*(t+1)) :
    b*(2*C+d)-4*t = 3+(d*b-t) := by linarith

theorem lowerCross (b d C t : ℝ) (h : 2*b*C=3*(t+1)) :
    b*(2*C-d)-2*t = 3-(d*b-t) := by linarith

theorem offCross (b d t s : ℝ) : b*s-d*t*s = -(d*t-b)*s := by ring

theorem renormalize (n n0 m w b t s M T : ℝ)
    (h : n^2-n0^2=T-2*m*w*(1+t)+w^2*(b^2+s^2)+w*M) :
    n^2-n0^2+2*m*w*t-(b*w)^2=T-2*m*w+w^2*s^2+w*M := by
  linear_combination h

theorem cosNumerator (d : ℝ) :
    6*d^2*(4-d^2)-(4-d^2)^2-9*d^2 = -(16-7*d^2)*(1-d^2) := by ring

theorem sinNumerator (d : ℝ) :
    d*((4-d^2)^2+9*d^2)-6*d*(4-d^2) = -d*(8+d^2)*(1-d^2) := by ring

theorem cancelCos (d : ℝ) (h : 4-d^2 ≠ 0) (i : 1-d^2 ≠ 0) (j : 16-d^2 ≠ 0) :
    let Q := 3*d/(4-d^2)
    (2*d*Q-(1+Q^2))/(1-Q^2) = -(16-7*d^2)/(16-d^2) := by
  dsimp
  rw [gapFactor d h]
  field_simp
  ring

theorem cancelSin (d : ℝ) (h : 4-d^2 ≠ 0) (i : 1-d^2 ≠ 0) (j : 16-d^2 ≠ 0) :
    let Q := 3*d/(4-d^2)
    (d*(1+Q^2)-2*Q)/(1-Q^2) = -d*(8+d^2)/(16-d^2) := by
  dsimp
  rw [gapFactor d h]
  field_simp
  ring

theorem cosBounds (d : ℝ) (h : d^2 ≤ 1) :
    -1 ≤ -(16-7*d^2)/(16-d^2) ∧ -(16-7*d^2)/(16-d^2) ≤ -3/5 := by
  have p : 0 < 16-d^2 := by linarith
  rw [le_div_iff₀ p, div_le_iff₀ p]
  constructor <;> nlinarith

theorem sinBounds (d : ℝ) (h : 0 ≤ d) (i : d ≤ 1) :
    0 ≤ d*(8+d^2)/(16-d^2) ∧ d*(8+d^2)/(16-d^2) ≤ 3/5 := by
  have p : 0 < 16-d^2 := by nlinarith
  rw [le_div_iff₀ p, div_le_iff₀ p]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_right i (sq_nonneg d)]

theorem normForm (a b c s x y : ℝ) (h : c^2+s^2=1) :
    (a*c*x+b*s*y)^2+(b*s*x-a*c*y)^2 =
    (a^2+(b^2-a^2)*s^2)*(x^2+y^2) := by
  linear_combination a^2*(x^2+y^2)*h

theorem normMajor (a b c s : ℝ) (ha : a^2 ≤ 1) (hb : b^2 ≤ 1) (h : c^2+s^2=1) :
    a^2*c^2+b^2*s^2 ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_right ha (sq_nonneg c), mul_le_mul_of_nonneg_right hb (sq_nonneg s)]

theorem determinant (k d : ℝ) : k^2*(k^2-4+d^2)-(-d*k)^2 = k^2*(k^2-4) := by ring

theorem levelSquare (l k d x y : ℝ) (h : k^2=l^2+l-2) :
    (l+2)*((k^2-l^2+4)*x^2-2*d*k*x*y+(k^2+d^2-l^2)*y^2) =
    ((l+2)*x-d*k*y)^2+(l^2-4)*(1-d^2)*y^2 := by
  linear_combination ((l+2)*(x^2+y^2)-d^2*y^2)*h

theorem levelGap (l k d x y : ℝ) (h : k^2=l^2+l-2) (hl : 2 ≤ l) (hd : d^2 ≤ 1) :
    (l^2-4)*(x^2+y^2) ≤ k^2*x^2-2*d*k*x*y+(k^2-4+d^2)*y^2 := by
  have p : 0 ≤ (l^2-4)*(1-d^2)*y^2 :=
    mul_nonneg (mul_nonneg (by nlinarith) (by linarith)) (sq_nonneg _)
  have f := levelSquare l k d x y h
  have z := nonneg_of_mul_nonneg_right (f.symm ▸ add_nonneg (sq_nonneg _) p :
     0 ≤ (l+2)*((k^2-l^2+4)*x^2-2*d*k*x*y+(k^2+d^2-l^2)*y^2)) (by linarith : 0 < l+2)
  linarith

theorem schur (x y : ℝ) : 0 ≤ x^2/58-2*x*y+58*y^2 := by
  nlinarith [sq_nonneg (x-58*y)]

theorem linearPencil (T N w : ℝ) (h : 0 ≤ T) (e : 0 ≤ T+N/4) (h0 : 0 ≤ w) (h1 : w ≤ 1/4) :
    0 ≤ T+w*N := by
  nlinarith [mul_nonneg (show 0 ≤ 1-4*w by linarith) h, mul_nonneg h0 e]

theorem axialMix (d : ℝ) :
    d*(3*(16-d^2)-(16-7*d^2))/2-2*d*(8+d^2) = 0 := by ring

theorem highShift (u d : ℝ) : u^2-d*u = (u-d/2)^2-d^2/4 := by ring

theorem highOperator (v d w : ℝ) (h : d^2 ≤ 1) (i : v ≥ -d^2/4-4-9*w) :
    -17/4-9*w ≤ v := by linarith
end Angular

section Geometry

theorem radialDelta (e D : ℝ) (h : (1-D)*e^2+3*e=4) :
    (e-1)*(e+4)=D*e^2 := by linarith

theorem radialCoupling (e D x : ℝ) (h : (e-1)*(e+4)=D*e^2)
    (he : e+4 ≠ 0) (ht : D*x+2 ≠ 0) :
    e-2/(D*x+2) = D*(e*x+2*e^2/(e+4))/(D*x+2) := by
  field_simp
  linear_combination 2*h

theorem radiusMinimum (k x D : ℝ) :
    k^2*x^2+2*(1+D)*x+4-2*x*(1+D+2*k)=(k*x-2)^2 := by ring

theorem peakLocation (k x D : ℝ) (hx : 0 < x) :
    2*(1+D+2*k) ≤ (k^2*x^2+2*(1+D)*x+4)/x := by
  rw [le_div_iff₀ hx]
  linarith [radiusMinimum k x D, sq_nonneg (k*x-2)]

theorem horizon (k a D : ℝ) (h : a^2=D-k^2) :
    (1+k)^2+a^2=1+D+2*k := by linarith

theorem tailDerivative (k x D : ℝ) :
    x*(2*k*x+2*(1+D))-(k*x^2+2*(1+D)*x+4)=k*x^2-4 := by ring

theorem densityDerivative (k x D : ℝ) :
    x*(2*k*x+2*(1+D))*(x+2)-2*(k*x^2+2*(1+D)*x+4)
      = 2*(k*x^3+(k+1+D)*x^2-4) := by ring

theorem rootDivision (k x r : ℝ) :
    k*r^2*x^3+(4-k*r^3)*x^2-4*r^2 =
    (x-r)*(k*r^2*x^2+4*(x+r)) := by ring

theorem rootOrder (k r D : ℝ) (hr : 0 < r) (hk : 0 ≤ k) (hD : 0 ≤ D)
    (h : k*r^3+(1+D+k)*r^2=4) : k*r^2 < 4 := by
  nlinarith [mul_nonneg hk (show 0 ≤ r^3 by positivity), mul_nonneg hD (sq_nonneg r)]

theorem profileDerivative (Z z B G : ℝ) :
    2*((1+2*Z/5)*z*B-Z*(1+Z/5)*G)+Z*(1+Z/5)*B*G =
    2*(1+2*Z/5)*z*B+Z*G*(1+Z/5)*(B-2) := by ring

theorem kinetic (Z z B G : ℝ) (h : -1 ≤ Z) (hz : 0 < z)
    (hB : 1 ≤ B) (hU : B ≤ 5/4) (hg : Z*G ≤ 0) :
    0 < 2*(1+2*Z/5)*z*B+Z*G*(1+Z/5)*(B-2) := by
  have a : 0 < 1+2*Z/5 := by linarith
  have b : 0 < B := by linarith
  exact add_pos_of_pos_of_nonneg (by positivity)
    (mul_nonneg_of_nonpos_of_nonpos (mul_nonpos_of_nonpos_of_nonneg hg (by linarith)) (by linarith))

theorem kinkZero (p r : ℝ) (h : r=1) : p*(r-1)=0 := by rw [h]; ring

theorem tauKinetic (t f d h g : ℝ) :
    2*(t*d+f*g)+(t*h-f*g)=t*(2*d+h)+f*g := by ring

theorem tauLower (t k f g : ℝ) (ht : 1 ≤ t) (hk : 0 < k) (hf : 0 ≤ f) (hg : 0 ≤ g) :
    k ≤ t*k+f*g := by nlinarith

theorem tauFlux (a m w H : ℝ) (h : w ≠ 0) (i : H ≠ 0) :
    w*((w^2+2*a*m*w/(2*H))/w^2)=w+m*a/H := by field_simp

theorem tailODE (s x w d : ℝ) (h : w+s*x ≠ 0) :
    (s*x*d/(w+s*x))*(w+s*x)-s*x*d=0 := by field_simp; ring

theorem conjugate (d r t G H : ℝ) :
    2*d*(H-r*G/2)-r*d*G/2+t*G = d*(2*H-3*r*G/2)+t*G := by ring

theorem logSecond (u v p : ℝ) :
    v*p-u^2*p*(1-p)+(u*p)^2 = v*p+u^2*(2*p^2-p) := by ring

theorem lagrangian (G G1 G2 r dr : ℝ) :
    -(G2-dr*G/2-r*G1/2-r*(G1-r*G/2))/2 =
    -G2/2+3*r*G1/4+(dr-r^2)*G/4 := by ring

theorem correction (f h V d w : ℝ) :
    f*d+(h-f*w)*V=f*(d-w*V)+h*V := by ring
end Geometry

section Elimination

theorem squareCost (u g r : ℝ) (hu : 0 < u) :
    u*r^2-g*r+g^2/(4*u) = (2*u*r-g)^2/(4*u) := by
  field_simp
  ring

theorem youngCost (u g r : ℝ) (hu : 0 < u) :
    g*r ≤ u*r^2+g^2/(4*u) := by
  have p := squareCost u g r hu
  linarith [div_nonneg (sq_nonneg (2*u*r-g)) (show (0:ℝ) ≤ 4*u by positivity)]

theorem chargeBudget (u g r q S : ℝ) (hu : 0 < u) (hq : 0 < q) (h : r^2 ≤ q*S) :
    g*r ≤ u*S+q*g^2/(4*u) := by
  have m := youngCost u (q*g) r hu
  have eq : (q*g)^2/(4*u)=q*(q*g^2/(4*u)) := by ring
  rw [eq] at m
  apply le_of_mul_le_mul_left _ hq
  nlinarith [mul_le_mul_of_nonneg_left h hu.le]

theorem excess (u g n r q S : ℝ) (hu : 0 < u) (hq : 0 < q)
    (hg : 0 ≤ g) (hn : 0 ≤ n) (hs : 0 ≤ S) (h : r^2 ≤ n^2+q*S) :
    -(g*n)-q*g^2/(4*u) ≤ u*S-g*r := by
  rcases le_total r n with p|p
  · have c : 0 ≤ q*g^2/(4*u) := by positivity
    nlinarith [mul_nonneg hu.le hs, mul_le_mul_of_nonneg_left p hg]
  · have f : (r-n)^2 ≤ q*S := by nlinarith
    linarith [chargeBudget u g (r-n) q S hu hq f]

theorem freeExcess (u g n r q S : ℝ) (hn : 0 < n)
    (hg : 0 ≤ g) (hs : 0 ≤ S) (h : r^2 ≤ n^2+q*S) (hbudget : g*q ≤ 2*n*u) :
    g*r ≤ g*n+u*S := by
  have i : 2*n*(r-n) ≤ q*S := by nlinarith [sq_nonneg (r-n)]
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < 2*n by positivity)
  nlinarith [mul_le_mul_of_nonneg_left i hg,mul_le_mul_of_nonneg_right hbudget hs]

theorem splitCost (a b u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    a^2/u+b^2/v-(a+b)^2/(u+v) = (a*v-b*u)^2/(u*v*(u+v)) := by
  field_simp
  ring

theorem coEnvelope (N Q z j : ℝ) :
    (N+Q*(z-2*j*Q))^2-(N^2+Q^2*z*(z-2*j*Q)) =
    2*Q*(z-2*j*Q)*(N-j*Q^2) := by ring

theorem coBound (N Q z j : ℝ) (hq : 0 ≤ Q) (hz : 0 ≤ z) (hn : j*Q^2 ≤ N) :
    N^2+Q^2*z*(z-2*j*Q) ≤ (N+Q*max (z-2*j*Q) 0)^2 := by
  rcases le_total (z-2*j*Q) 0 with i|i
  · rw [max_eq_right i]
    nlinarith [mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ Q^2*z by positivity) i]
  · rw [max_eq_left i]
    have p : 0 ≤ 2*Q*(z-2*j*Q)*(N-j*Q^2) :=
      mul_nonneg (mul_nonneg (by positivity) i) (sub_nonneg.mpr hn)
    linarith [coEnvelope N Q z j]

theorem counterEnvelope (N Q z j w t s : ℝ) :
    (N+Q*z+Q*t*w)^2-(N^2+Q^2*(z^2+2*j*Q*z+s*w)) =
    2*Q*z*(N-j*Q^2)+Q*w*(2*N*t-Q*s)+2*Q^2*z*t*w+(Q*t*w)^2 := by ring

theorem counterBound (N Q z j w t s : ℝ) (hq : 0 ≤ Q) (hz : 0 ≤ z)
    (hw : 0 ≤ w) (ht : 0 ≤ t) (hn : j*Q^2 ≤ N) (hs : Q*s ≤ 2*N*t) :
    N^2+Q^2*(z^2+2*j*Q*z+s*w) ≤ (N+Q*z+Q*t*w)^2 := by
  apply sub_nonneg.mp
  rw [counterEnvelope]
  have i := sub_nonneg.mpr hn
  have p := sub_nonneg.mpr hs
  positivity

theorem coBulk (B u T s w S g r N q : ℝ) (hu : 0 < u) (hq : 0 < q)
    (hg : 0 ≤ g) (hn : 0 ≤ N) (hs : 0 ≤ S) (h : r^2 ≤ N^2+q*S) :
    B+u*T-u*s*w-g*N-q*g^2/(4*u) ≤ B+u*(T-s*w+S)-g*r := by
  linarith [excess u g N r q S hu hq hg hn hs h]

theorem counterBulk (B u T s w S g r N q : ℝ) (hu : 0 < u) (hq : 0 < q)
    (hg : 0 ≤ g) (hn : 0 ≤ N) (hs : 0 ≤ S) (h : r^2 ≤ N^2+q*S) :
    B+u*T+u*s*w-g*N-q*g^2/(4*u) ≤ B+u*(T+s*w+S)-g*r := by
  linarith [excess u g N r q S hu hq hg hn hs h]

theorem staticCoercivity (B r N u g S q W : ℝ) (hu : 0 < u) (hq : 0 < q)
    (hg : 0 ≤ g) (hn : 0 ≤ N) (hs : 0 ≤ S) (h : r^2 = N^2+q*S)
    (leaf : W/1000000 ≤ B-g*N-q*g^2/(4*u)) :
    W/1000000 ≤ B+u*S-g*r := by
  linarith [excess u g N r q S hu hq hg hn hs h.le]

theorem staticCenter (B S g r u W : ℝ) (hz : u=0) (hg : g=0)
    (leaf : W/1000000 ≤ B) : W/1000000 ≤ B+u*S-g*r := by
  simpa [hz,hg] using leaf

theorem angularTail (m : ℝ) : 2*(m-6) ≤ (m^2-36)/6 := by nlinarith [sq_nonneg (m-6)]

theorem frequencyTail (m w : ℝ) (hm : 6 ≤ m) (hw : w ≤ 1/4) :
    2*(m-6)*w ≤ (m^2-36)/24 := by
  nlinarith [angularTail m, mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr hw)]

theorem tailMass (m S : ℝ) : m^2-4+S=32+(m^2-36+S) := by ring

theorem shareAccounting (m S l : ℝ) :
    m^2-4+S - l*m^2 - (m^2-36)/24 =
    32-36*l + (1-l-1/24)*(m^2-36+S)+(l+1/24)*S := by ring

theorem concaveChord (a b c p : ℝ) :
    a+b*p-c*p^2=(1-p)*a+p*(a+b-c)+c*p*(1-p) := by ring

theorem endpoints (a b c p d : ℝ) (h0 : d ≤ a) (h1 : d ≤ a+b-c)
    (hp : 0 ≤ p) (hq : p ≤ 1) (hc : 0 ≤ c) : d ≤ a+b*p-c*p^2 := by
  rw [concaveChord]
  have k : 0 ≤ 1-p := by linarith
  nlinarith [mul_le_mul_of_nonneg_left h0 k, mul_le_mul_of_nonneg_left h1 hp,
    mul_nonneg (mul_nonneg hc hp) k]

theorem penalizePositive (r g p : ℝ) :
    -(r^2*max g 0)*p^2 ≤ -(r^2*g)*p^2 := by
  have a := mul_le_mul_of_nonneg_left (le_max_left g 0) (sq_nonneg r)
  nlinarith [mul_le_mul_of_nonneg_right a (sq_nonneg p)]

theorem omegaDeficit (A L C w : ℝ) :
    A+L*w+C*w^2=(1-4*w)*A+4*w*(A+L/4+C/16)-C*w*(1/4-w) := by ring

theorem omegaPenalty (w : ℝ) : w*(1/4-w) ≤ 1/64 := by nlinarith [sq_nonneg (w-1/8)]

theorem omegaCover (A L C w d : ℝ) (h : 0 ≤ w) (i : w ≤ 1/4)
    (a : d ≤ A-max C 0/64) (b : d ≤ A+L/4+C/16-max C 0/64) :
    d ≤ A+L*w+C*w^2 := by
  have p := mul_le_mul_of_nonneg_right (le_max_left C 0)
    (mul_nonneg h (sub_nonneg.mpr i))
  have q := mul_le_mul_of_nonneg_left (omegaPenalty w) (le_max_right C 0)
  rw [omegaDeficit]
  nlinarith [mul_le_mul_of_nonneg_left a (show 0 ≤ 1-4*w by linarith),
    mul_le_mul_of_nonneg_left b h]

theorem farRescale (z X t : ℝ) (hz : X*z=1) : X*(z*t)=t := by rw [← mul_assoc,hz,one_mul]

theorem farMixed (X z W q F k Z : ℝ) (hz : X*z=1) :
    X*(q*F*(1-k)*Z^2*z*W/2) = q*F*(1-k)*Z^2*W/2 := by
  linear_combination (q*F*(1-k)*Z^2*W/2)*hz

theorem threeQuarters (M j h b v : ℝ) (hm : 0 < M) :
    j*h*v+b*v ≤ M*v^2+j^2*h^2/(3*M)+b^2/M := by
  have u := youngCost (3*M/4) (j*h) v (by positivity)
  have w := youngCost (M/4) b v (by positivity)
  have e : (j*h)^2/(4*(3*M/4))=j^2*h^2/(3*M) := by field_simp
  have i : b^2/(4*(M/4))=b^2/M := by ring
  rw [e] at u
  rw [i] at w
  linarith

theorem farShare (M j h b v u : ℝ) (hm : 0 < M) (hh : h^2/(3*M) ≤ u/2) :
    j*h*v+b*v ≤ M*v^2+j^2*u/2+b^2/M := by
  have z := mul_le_mul_of_nonneg_left hh (sq_nonneg j)
  rw [← mul_div_assoc] at z
  linarith [threeQuarters M j h b v hm]

theorem bumpBudget (f pk a w c P k j : ℝ) (hj : 1 ≤ j) (hf : 0 ≤ f) 
    (h : c*a*w*P*k ≤ 7*f*pk^2/4) :
    j*f*pk^2/4 ≤ 2*j*f*pk^2-c*a*w*P*k := by
  nlinarith [mul_le_mul_of_nonneg_right hj (show 0 ≤ f*pk^2 by positivity)]
end Elimination

section Trapping

theorem phiExpansion (k B x : ℝ) :
    (x+2)*(k*x^2+2*(B-k)*x+4) =
    k*x^3+2*B*x^2+(4*B-4*k+4)*x+8 := by ring

theorem phiDerivative (k B r x : ℝ) :
    k*x^3+B*x^2-4-(k*r^3+B*r^2-4) =
    (x-r)*(k*(x^2+x*r+r^2)+B*(x+r)) := by ring

theorem phiGradient (k r x : ℝ) :
    (2*k*x*r^2+2*(4-k*r^3))*x^2-8*r^2 =
    (x-r)*(2*k*x^2*r^2+8*(x+r)) := by ring

theorem phiGap (k r x : ℝ) :
    k*x*r^2*(x^2-r^2)+2*(4-k*r^3)*x*(x-r)+8*r*(r-x) =
    (x-r)^2*(k*x*r^2+8) := by ring

theorem shiftedMinimum (k r : ℝ) :
    k*r^4+2*(4-k*r^3)*r+4*(4-k*r^3)-4*k*r^2+4*r^2+8*r+
    (2*k*(r+2)^2+2)*r^2 = (k*(r+2)^2+6)*r^2+16*r+16 := by ring

theorem phiConvex (k x : ℝ) (hx : 0 < x) :
    2*k < 2*k+16/x^3 := by
  have p : 0 < (16:ℝ)/x^3 := by positivity
  linarith

theorem phiSeparated (k r x : ℝ) (hr : 0 < r) (hx : 0 < x) :
    k*(x-r)^2 ≤ (x-r)^2*(k+8/(x*r^2)) := by
  have a : 0 ≤ (x-r)^2*(8/(x*r^2)) := by positivity
  linarith

theorem gaugeLower (k r : ℝ) (hk : 0 ≤ k) (hr : 0 < r) :
    6 ≤ k*(r+2)^2+6+16/r+16/r^2 := by
  have h : 0 ≤ k*(r+2)^2+16/r+16/r^2 := by positivity
  linarith

theorem gaugeTransfer (n p c A w : ℝ) (h : n=p+c) :
    w^2*n-(A+c*w^2)=w^2*p-A := by rw [h]; ring

theorem largeFrequency (w A c : ℝ) (hw : 10 ≤ w) (hc : 2 ≤ c) (h : -17/4-9*w ≤ A) :
    w^2 ≤ A+c*w^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hc (sq_nonneg w)]

theorem barrierOrder (L m w A : ℝ) (hl : 8 ≤ L) (hm : m^2=L^2)
    (hw : 0 ≤ w) (h : w ≤ L/16) (i : m ≤ L)
    (hb : m^2-4-(2*m+4)*w ≤ A) : L^2/2 ≤ A := by
  nlinarith [mul_le_mul_of_nonneg_right i hw,
    mul_le_mul_of_nonneg_left h (show 0 ≤ 2*L+4 by linarith)]

theorem tailTilt (p r : ℝ) (h : 1 ≤ r) (hp : p ≤ 1) :
    1 ≤ r-p*(r-1) := by nlinarith

theorem tailStrict (x : ℝ) (h : 2 ≤ x) : 1/2 ≤ 1-2/(x+2) := by
  have z : 2/(x+2) ≤ 1/2 := by
    rw [div_le_iff₀ (by linarith : 0 < x+2)]
    linarith
  linarith

theorem centerCombination (r k d : ℝ) :
    -(-1/4:ℝ)/2+3*r*(k/2)/4+(d-r^2)*(1/2)/4 =
    (1+3*r*k+d-r^2)/8 := by ring

theorem centerValue (x y d k : ℝ) (h : y=x+2) (hy : y ≠ 0) :
    (1+3*(2/y)*k+(d-2*x/y^2)-(2/y)^2)/8 =
    (x/y+d)/8+3*k/(4*y) := by
  subst y
  field_simp
  ring

theorem centerMargin (x d k : ℝ) (h : 0 < x) (hd : 0 ≤ d) (hk : 1/5 ≤ k) :
    3/40 ≤ (x/(x+2)+d)/8+3*k/(4*(x+2)) := by
  field_simp
  nlinarith

theorem centerAbsorption (A b z L : ℝ) (ha : 0 < A) (hl : 0 < L)
    (h : b^2 ≤ A*L^2/10) :
    1/20 ≤ A*L^2*z^2-b*z+3/40 := by
  have p : 0 < A*L^2 := by positivity
  have q : b^2/(4*(A*L^2)) ≤ 1/40 := by
    rw [div_le_iff₀ (by positivity)]
    linarith
  linarith [youngCost (A*L^2) b z p]

theorem fluxNorm (a b : ℝ) (hb : 0 ≤ b) (h : b^2=1+a^2) : 1 ≤ b := by nlinarith

theorem wronskian (w : ℝ) (a b : ℂ) (h : ‖b‖^2=1+‖a‖^2) :
    2*|w| ≤ ‖2*Complex.I*(w:ℂ)*b‖ := by
  have p := fluxNorm ‖a‖ ‖b‖ (norm_nonneg _) h
  have e : ‖2*Complex.I*(w:ℂ)*b‖=2*|w| *‖b‖ := by simp
  rw [e]
  nlinarith [abs_nonneg w]

theorem greenDerivative (a b c d W : ℝ) (h : W=a*d-b*c) (hw : W ≠ 0) :
    a*d/W-b*c/W=1 := by rw [← sub_div,← h,div_self hw]

theorem cauchyAbsorb (X Y C : ℝ) (hx : 0 ≤ X) (h : X^2 ≤ X*(C*Y)) :
    X^2 ≤ C^2*Y^2 := by
  by_cases z : X=0
  · rw [z]
    nlinarith [sq_nonneg (C*Y)]
  have p : 0 < X := lt_of_le_of_ne hx (Ne.symm z)
  rw [sq] at h
  have i := le_of_mul_le_mul_left h p
  nlinarith [sq_nonneg (C*Y-X)]

theorem derivativeLoss (w m : ℝ) : (1+w+m)^2 ≤ 3*(1+w^2+m^2) := by
  nlinarith [sq_nonneg (w-1),sq_nonneg (m-1),sq_nonneg (w-m)]
end Trapping

section Fourier
theorem spinCancel (x t b e : ℝ) (h : t=x+b+2) :
    3*e*t-3*e*x-3*e*(b+2)=0 := by rw [h]; ring

theorem betaSquare (b : ℝ) : (1+b)^2-1=b*(b+2) := by ring

theorem radialPolynomial (x D : ℝ) :
    2*(2*x+2)*D*(D*x+2)*(x+2)-3*x*(x+2)^2*D^2-9*x*(D*x+2)^2 =
    -4*(2*D^2*x^3+7*D*x^2+(3-D)^2*x-4*D) := by ring

theorem fourierQuadratic (x a q B : ℝ) :
    (x+2)^3+x*(2*a*(x+2+B)-(a+q)*((x+2)^2-B^2)-q*B^2) =
    (x+2)*((1-a-q)*x^2+2*(2-q)*x+4)+a*B*(B+2)*x := by ring

theorem gaugeDerivative (p q d v : ℝ) (h : p ≠ 0) :
    -p*(q/p)^2*v+2*q*(q/p)*v+d*v=(d+q^2/p)*v := by field_simp; ring

theorem liouville (y r x : ℝ) :
    (y/2+r/4)^2-r*(y/2+r/4)/2+x=y^2/4-r^2/16+x := by ring
end Fourier
end KN

