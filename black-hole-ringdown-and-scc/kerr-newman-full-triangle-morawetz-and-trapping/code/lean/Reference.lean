import Mathlib
/-! Kerr-Newman, M = 1 units where stated. kap = 1 - a^2 - Q^2, X = 1/x, rho = r - 1, A = a^2 - a*mu, mu = m/omega. -/
namespace ClassicalIdentities

/-- m = 0 joint constraint: pointwise density bound. e1 = 2+h, e2 = 4-h, 0 <= h <= 2.
    The completed square leaves at least z^2 b^2 |U|^2. -/
theorem joint_density (h s z b2 Y P Rprime R0 : ℝ) (h0 : 0 ≤ h) (h2 : h ≤ 2) :
    z^2*b2*(P^2+R0^2) ≤ Y^2 - (z/2)*(2+h)*s*Y*P + z^2*(b2+s^2)*P^2
      + (Rprime^2 - (z/3)*(4-h)*s*Rprime*R0 + z^2*(b2+s^2)*R0^2) := by
  have a1 : 0 ≤ (z*s*P)^2*(1-(2+h)^2/16) := mul_nonneg (sq_nonneg _) (by nlinarith)
  have a2 : 0 ≤ (z*s*R0)^2*(1-(4-h)^2/36) := mul_nonneg (sq_nonneg _) (by nlinarith)
  nlinarith [sq_nonneg (Y - z/4*(2+h)*s*P), sq_nonneg (Rprime - z/6*(4-h)*s*R0)]

/-- Spectral form: (lam+C)(lam-ls) >= a^2 b^2 w^2 is a shifted-square bound. -/
theorem shifted_square (lam C dl abw : ℝ) (h : (abw)^2 ≤ (lam + C)*(lam - (C+dl))) :
    (C+dl/2)^2 + abw^2 ≤ (lam - dl/2)^2 := by nlinarith

/-- e = dl/Q solves q e^2 + 3 e = 4; the coupling coefficient e - 2/T carries an exact factor D = 1-q. -/
theorem coupling_factor (q e x : ℝ) (he : q*e^2 + 3*e = 4) (h4 : e + 4 ≠ 0) (hT : (1-q)*x+2 ≠ 0) :
    e - 2/((1-q)*x+2) = (1-q)*(2*(e^2/(e+4)) + e*x)/((1-q)*x+2) := by
  have h1 : (e-1)*(e+4) = (1-q)*e^2 := by linear_combination he
  field_simp
  linear_combination 2*h1

/-- Transform-space principal function: Phi = y (kap x^2 + 2(1+a^2+kap - a mu) x + 4)/x. -/
theorem Phi_factor (kap a mu x : ℝ) (hx : x ≠ 0) :
    (x+2)^3/x - (1-kap)*(x+2)^2 + 2*(a^2-a*mu)*(x+2)
      = (x+2)*(kap*x^2 + 2*(1+a^2+kap-a*mu)*x + 4)/x := by
  field_simp; ring

/-- Physical trapping cubic: 2 r Delta - (r-1)(r^2+A) is a depressed cubic in rho = r-1. -/
theorem trapping_cubic (kap A rho : ℝ) :
    2*(rho+1)*(rho^2-kap) - rho*((rho+1)^2+A) = rho^3 - (1+A+2*kap)*rho - 2*kap := by ring

/-- Dictionary x = 2/rho: transform-space critical equation = physical trapping cubic. -/
theorem trapping_dictionary (kap A rho : ℝ) (h : rho ≠ 0) :
    (kap*(2/rho+2) + 1 + A - 4/(2/rho)^2) * (-rho) = rho^3 - (1+A+2*kap)*rho - 2*kap := by
  field_simp; ring

/-- Value of the cubic at the horizon rho = sqrt kap = k: minus k (r_+^2 + a^2 - a mu). -/
theorem cubic_at_horizon (k A : ℝ) :
    k^3 - (1+A+2*k^2)*k - 2*k^2 = -k*((1+k)^2 + A) := by ring

/-- Exact trapping / superradiance dichotomy: the positive root rho lies outside the horizon iff r_+^2+a^2-a mu > 0. -/
theorem trapping_iff (k A rho : ℝ) (hk : 0 < k) (hr : 0 < rho)
    (h : rho^3 - (1+A+2*k^2)*rho - 2*k^2 = 0) :
    k < rho ↔ 0 < (1+k)^2 + A := by
  have key : k*rho*((1+k)^2+A) = (rho-k)*(rho*k*(rho+k) + 2*k^2) := by linear_combination (-k)*h
  have pos1 : 0 < rho*k*(rho+k) + 2*k^2 := by positivity
  constructor
  · intro hlt
    have : 0 < k*rho*((1+k)^2+A) := by rw [key]; exact mul_pos (by linarith) pos1
    exact (pos_iff_pos_of_mul_pos this).1 (mul_pos hk hr)
  · intro hA
    have h1 : 0 < (rho-k)*(rho*k*(rho+k) + 2*k^2) := by rw [← key]; positivity
    have := (pos_iff_pos_of_mul_pos h1).2 pos1
    linarith

/-- Uniqueness of the positive root. -/
theorem trapping_unique (kap B raux r2 : ℝ) (hk : 0 < kap) (h1 : 0 < raux) (h2 : 0 < r2)
    (e1 : raux^3 - B*raux - 2*kap = 0) (e2 : r2^3 - B*r2 - 2*kap = 0) : raux = r2 := by
  have : (raux-r2)*(raux*r2*(raux+r2) + 2*kap) = 0 := by linear_combination r2*e1 - raux*e2
  rcases mul_eq_zero.1 this with h | h
  · linarith
  · nlinarith [mul_pos (mul_pos h1 h2) (add_pos h1 h2)]

/-- Strict monotonicity: larger B (smaller a mu) moves the trapped radius outwards. -/
theorem trapping_monotone (kap B1 B2 raux r2 : ℝ) (hk : 0 < kap) (h1 : 0 < raux) (h2 : 0 < r2) (hB : B1 < B2)
    (e1 : raux^3 - B1*raux - 2*kap = 0) (e2 : r2^3 - B2*r2 - 2*kap = 0) : raux < r2 := by
  have key : (r2-raux)*(raux*r2*(raux+r2) + 2*kap) = raux*r2*(B2-B1) := by linear_combination raux*e2 - r2*e1
  have p : 0 < raux*r2*(raux+r2) + 2*kap := by positivity
  have q : 0 < (r2-raux)*(raux*r2*(raux+r2) + 2*kap) := by
    rw [key]; exact mul_pos (mul_pos h1 h2) (by linarith)
  have := (pos_iff_pos_of_mul_pos q).2 p
  linarith

/-- Trigonometric closed form of the trapped radius: rho = 2 t cos(psi), t^2 = B/3, t^3 cos(3 psi) = kap. -/
theorem trapping_closed_form (kap B t psi : ℝ) (ht : 3*t^2 = B) (hc : t^3*Real.cos (3*psi) = kap) :
    (2*t*Real.cos psi)^3 - B*(2*t*Real.cos psi) - 2*kap = 0 := by
  rw [Real.cos_three_mul] at hc
  rw [← ht, ← hc]; ring

/-- Minimum value: at the critical point Phi = y^2 (4/x^2 - kap) = y^2 Delta(r_trap) with r_trap = 1+2/x. -/
theorem Phi_min_value (kap A x : ℝ) (hx : x ≠ 0) (h : kap*(x+2) + 1 + A = 4/x^2) :
    (x+2)*(kap*x^2 + 2*(1+A+kap)*x + 4)/x = (x+2)^2*(4/x^2 - kap) := by
  have hA : A = 4/x^2 - 1 - kap*(x+2) := by linarith
  subst hA; field_simp; ring

/-- Superradiant band 0 < w (r_+^2+a^2) <= a m : Carter bound gives K >= m^2/4, uniformly up to extremality. -/
theorem superradiant_carter_gap (a rp m w K : ℝ) (hm : 0 < m) (ha : 0 ≤ a) (har : a ≤ rp) (hrp : 0 < rp)
    (hs : w*(rp^2+a^2) ≤ a*m) (hK : (m-a*w)^2 ≤ K) : m^2/4 ≤ K := by
  have h1 : a*w*(rp^2+a^2) ≤ a^2*m := by nlinarith [mul_le_mul_of_nonneg_left hs ha]
  have h2 : a*w ≤ m/2 := by
    by_contra hc
    push Not at hc
    nlinarith [mul_lt_mul_of_pos_right hc (by positivity : 0 < rp^2+a^2), mul_nonneg hm.le (by nlinarith : 0 ≤ rp^2-a^2)]
  nlinarith

/-- No trapped superradiant frequency: the radial function is <= -m^2/4 at the only critical point. -/
theorem no_superradiant_trapping (k x w m K : ℝ) (hk : 0 < k) (hx : 0 < x) (hsup : 2/x ≤ k) (hK : m^2/4 ≤ K) :
    w^2*((x+2)^2*(4/x^2 - k^2)) - K ≤ -(m^2/4) := by
  have h1 : 4/x^2 ≤ k^2 := by
    have h2 : 0 < 2/x := by positivity
    have : 4/x^2 = (2/x)^2 := by field_simp; norm_num
    rw [this]; nlinarith
  have : w^2*((x+2)^2*(4/x^2 - k^2)) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) (by linarith))
  linarith

/-- Frequency-localised normalisation N = Phi + c: principal bulk is Phi' (K + c w^2)/N^2, with one sign. -/
theorem principal_bulk (w2 K c Phi Phi1 : ℝ) (hN : Phi + c ≠ 0) :
    (w2*Phi1*(Phi+c) - (w2*Phi - K)*Phi1)/(Phi+c)^2 = Phi1*(K + c*w2)/(Phi+c)^2 := by
  field_simp; ring

/-- Curvature term at the trapped point: exact strictly positive value for f = Z + k Z^2. -/
theorem trapped_curvature (k y n2 : ℝ) (hy : y ≠ 0) :
    -(1/2)*(-(1/4) - (3/2)*(2/y)*(k/2) + (-(1/2)*(n2 - 2*(y-2)/y^2) + (1/2)*(2/y)^2)*(1/2))
      = (y-2)/(8*y) + 3*k/(4*y) + n2/8 := by
  field_simp; ring

/-- Kinetic coefficient of the two-scale multiplier: 2 f_x + f G_x > 0. zp = (Z(1+kZ))_x, P = Z(1+kZ), G_x = -g, P g >= 0. -/
theorem kinetic_pos (zp P g G G0 : ℝ) (hz : 0 < zp) (hPg : 0 ≤ P*g) (hG : 0 ≤ G) (hG0 : G ≤ G0) (h1 : G0 ≤ 1) :
    0 < 2*(zp*(1+G0-G) + P*g) - P*(1+G0-G)*g := by
  have : 0 < zp*(1+G0-G) := mul_pos hz (by linarith)
  nlinarith [mul_nonneg hPg (by linarith : 0 ≤ 1 - G0 + G)]

/-- Certificate inequality used for every angular level: mu E - g sqrt(nu0^2+E) >= -g nu0 - g^2/(4 mu). -/
theorem level_bound (mu g n E r : ℝ) (hmu : 0 < mu) (hn : 0 ≤ n) (hr : 0 ≤ r) (h : r^2 = n^2 + E) (hE : 0 ≤ E) :
    -(g*n) - g^2/(4*mu) ≤ mu*E - g*r := by
  have hrn : n ≤ r := by nlinarith
  have h1 : (r-n)^2 ≤ E := by nlinarith
  have h2 : mu*(r-n)^2 ≤ mu*E := mul_le_mul_of_nonneg_left h1 hmu.le
  have h3 : 0 ≤ mu*((r-n) - g/(2*mu))^2 := by positivity
  have h4 : mu*((r-n) - g/(2*mu))^2 = mu*(r-n)^2 - g*(r-n) + g^2/(4*mu) := by field_simp; ring
  nlinarith

/-- Morawetz current with a Lagrangian correction h (u'' = (V-w2)u + G). -/
theorem morawetz_h (f f1 f2 f3 h h1 h2 V V1 w2 u1 u2 p1 p2 G1 G2 : ℝ) :
    let raux := (V-w2)*u1 + G1; let r2 := (V-w2)*u2 + G2
    (f1*(p1^2+p2^2) + f*(2*p1*raux+2*p2*r2) + f1*(w2-V)*(u1^2+u2^2) - f*V1*(u1^2+u2^2)
      + f*(w2-V)*(2*u1*p1+2*u2*p2) + (f2+h1)*(p1*u1+p2*u2) + (f1+h)*(raux*u1+r2*u2+p1^2+p2^2)
      - (f3+h2)/2*(u1^2+u2^2) - (f2+h1)/2*(2*u1*p1+2*u2*p2))
    = (2*f1+h)*(p1^2+p2^2) + (-f*V1 - f3/2 + h*(V-w2) - h2/2)*(u1^2+u2^2)
      + G1*(2*f*p1+(f1+h)*u1) + G2*(2*f*p2+(f1+h)*u2) := by
  intro raux r2; simp only [raux, r2]; ring

/-- Extremal corner D -> 0, x fixed (extremal RN profile): numerator of g0. -/
theorem corner_inner_g0 (x : ℝ) : 0 < 441*x^4 - 2124*x^3 + 4668*x^2 - 1008*x + 1472 := by
  nlinarith [sq_nonneg (21*x^2 - (354/7)*x), sq_nonneg (x - 1/4), sq_nonneg x]

/-- Same corner, frequency channel included: numerator of g0 - gz^2/(4 mu_gamma). -/
theorem corner_inner_full (x : ℝ) (hx : 0 ≤ x) :
    0 < 3675*x^5 + 4350*x^4 - 73348*x^3 + 217128*x^2 - 40736*x + 73344 := by
  nlinarith [mul_nonneg hx (sq_nonneg (x^2 - (7/2)*x)), mul_nonneg hx (sq_nonneg (x - 3)), sq_nonneg (x^2 - 4*x),
    sq_nonneg (x - 1/5), mul_nonneg hx (sq_nonneg x), sq_nonneg x, mul_nonneg hx (sq_nonneg (x^2-9)), pow_nonneg hx 5, pow_nonneg hx 3]

/-- Extremal corner, outer scale X = D x: numerator of g0 - 2 g1 is positive for 0 <= k <= 1. -/
theorem corner_outer (X k : ℝ) (hX : 0 ≤ X) (hk : 0 ≤ k) (h1 : k ≤ 1) :
    0 < 56448 + X*(141120 + 112896*k) + X^2*(138152 + 274288*k + 62888*k^2)
      + X^3*(63168 + 268828*k + 156968*k^2 + 924*k^3)
      + X^4*(15274 + 122360*k + 162890*k^2 + 10332*k^3 - 4256*k^4)
      + X^5*(1470 + 30023*k + 74536*k^2 + 20671*k^3 - 6356*k^4 - 420*k^5)
      + X^6*(2940*k + 19040*k^2 + 9408*k^3 - 2212*k^4 - 448*k^5)
      + X^7*(1932*k^2 + 2912*k^3 - 1008*k^4 + 28*k^5) + X^8*(336*k^3 - 112*k^4) := by
  have k4 : k^4 ≤ k^3 := pow_le_pow_of_le_one hk h1 (by norm_num)
  have k5 : k^5 ≤ k^3 := pow_le_pow_of_le_one hk h1 (by norm_num)
  have p2 := pow_nonneg hk 2; have p3 := pow_nonneg hk 3; have p5 := pow_nonneg hk 5
  have c4 : 0 ≤ 15274 + 122360*k + 162890*k^2 + 10332*k^3 - 4256*k^4 := by linarith
  have c5 : 0 ≤ 1470 + 30023*k + 74536*k^2 + 20671*k^3 - 6356*k^4 - 420*k^5 := by linarith
  have c6 : 0 ≤ 2940*k + 19040*k^2 + 9408*k^3 - 2212*k^4 - 448*k^5 := by linarith
  have c7 : 0 ≤ 1932*k^2 + 2912*k^3 - 1008*k^4 + 28*k^5 := by linarith
  have c8 : 0 ≤ 336*k^3 - 112*k^4 := by linarith
  positivity

/-- Outer scale: the frequency channel is in the endpoint regime, g1 <= 4 mu_gamma. -/
theorem corner_outer_regime (X k : ℝ) (hX : 0 ≤ X) (hk : 0 ≤ k) (h1 : k ≤ 1) :
    2*X^2*k + X*k^2 + 5*X*k + 2*X + 6*k + 2 ≤ (X+2)*(X*k+2)^2 := by
  have : 0 ≤ X*k*(1-k) := by apply mul_nonneg (mul_nonneg hX hk); linarith
  have e : (X+2)*(X*k+2)^2 - (2*X^2*k + X*k^2 + 5*X*k + 2*X + 6*k + 2)
      = X^3*k^2 + 2*X^2*k + 2*X^2*k^2 + 2*X*k + X*k*(1-k) + 2*X + 6*(1-k) := by ring
  have : 0 ≤ X^3*k^2 + 2*X^2*k + 2*X^2*k^2 + 2*X*k + X*k*(1-k) + 2*X + 6*(1-k) := by
    have : 0 ≤ 1-k := by linarith
    positivity
  linarith

end ClassicalIdentities
