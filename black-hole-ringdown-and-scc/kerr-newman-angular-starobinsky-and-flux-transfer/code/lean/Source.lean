import Mathlib
/-! Kerr-Newman, M = 1, axisymmetric (m = 0) transfer between the Whiting-transformed and the physical field.
q = Q^2, D = 1-q, bt = 2q/D, sk = sqrt(1-a^2-q), B = r_+^2+a^2, xi = w B/sk = (w/surface gravity). -/
namespace Separation

/-! ### A. Pointwise equivalence of Hintz's radial amplitudes and the NP curvature scalars -/

/-- Frobenius norm of the separating matrix X: |X|_F^2 <= 2(1+Q^2), stated times rho^2/2. -/
theorem X_frobenius (r a q s c : ℝ) (hsc : s^2 + c^2 = 1) (hr : 1 ≤ r) (hq : 0 ≤ q) (h : a^2 + q ≤ 1) :
    q*((r^2-2*r+a^2+q) + a^2*s^2) + ((r^2+a^2*c^2) - 2*q*r + q^2) ≤ (1+q)*(r^2+a^2*c^2) := by
  have hs : a^2*s^2 ≤ a^2 := by nlinarith [sq_nonneg (a*c)]
  have k : 0 ≤ q*(4*r - 2*q - 2*a^2*s^2) := mul_nonneg hq (by nlinarith)
  have hc : c^2 = 1 - s^2 := by linarith
  rw [hc]; nlinarith

/-- det X = Q^2 - 1, times rho^2. -/
theorem X_det (r a q s c : ℝ) (hsc : s^2 + c^2 = 1) :
    q*((r^2-2*r+a^2+q) - a^2*s^2) - ((r^2+a^2*c^2) - 2*q*r + q^2) = (q-1)*(r^2+a^2*c^2) := by
  have hc : c^2 = 1 - s^2 := by linarith
  rw [hc]; ring

/-- Smaller squared singular value from determinant and Frobenius norm. -/
theorem smallest_singular (s1 s2 D F : ℝ) (h1 : 0 < s1) (_h2 : 0 < s2) (hd : s1*s2 = D^2) (hF : s1 + s2 ≤ F) :
    D^2 ≤ F*s1 := by nlinarith [mul_pos h1 h1]

/-! ### B. The conserved physical flux -/

/-- d/dr (z wb + De z' wb') = 0: the eps=-1 solution paired with the conjugate eps=+1 solution. -/
theorem flux_conserved (al ga z zs wb wsb De dDe h hb dz dzs dwb dwsb : ℂ)
    (e1 : dz = al*zs) (e2 : De*dzs + h*zs = ga*z) (e3 : dwb = -ga*wsb) (e4 : De*dwsb + hb*wsb = -al*wb)
    (hh : h + hb = dDe) :
    dz*wb + z*dwb + dDe*zs*wsb + De*dzs*wsb + De*zs*dwsb = 0 := by
  have a1 : De*dzs = ga*z - h*zs := by linear_combination e2
  have a2 : De*dwsb = -al*wb - hb*wsb := by linear_combination e4
  subst e1 e3 hh
  linear_combination wsb*a1 + zs*a2

/-- Three derivatives of rho^(1-i xi) at the horizon. -/
theorem horizon_factor (xi : ℂ) :
    (1 - Complex.I*xi)*(-(Complex.I*xi))*(-1 - Complex.I*xi) = Complex.I*xi*(1+xi^2) := by
  have h := Complex.I_sq
  linear_combination (-(Complex.I*xi^3))*h

/-- Weight of the incoming amplitude at infinity: 1 - (bt/b)^2 = D, b^2 = bt(bt+2). -/
theorem incoming_weight (q : ℝ) (h0 : 0 < q) (h1 : q < 1) :
    1 - (2*q/(1-q))^2/((2*q/(1-q))*(2*q/(1-q)+2)) = 1 - q := by
  have : (1:ℝ)-q ≠ 0 := by linarith
  have hq : q ≠ 0 := h0.ne'
  have e : 2*q/(1-q)+2 = 2/(1-q) := by field_simp; ring
  rw [e]; field_simp

/-- Weight of the outgoing amplitude at infinity: 1 - (bt+2)^2/b^2 = -D/Q^2. -/
theorem outgoing_weight (q : ℝ) (h0 : 0 < q) (h1 : q < 1) :
    1 - (2*q/(1-q)+2)^2/((2*q/(1-q))*(2*q/(1-q)+2)) = -((1 - q)/q) := by
  have : (1:ℝ)-q ≠ 0 := by linarith
  have hq : q ≠ 0 := h0.ne'
  have e : 2*q/(1-q)+2 = 2/(1-q) := by field_simp; ring
  rw [e]; field_simp; ring

/-- The two radial phases at infinity solve the dispersion relation. -/
theorem dispersion (bt : ℝ) : (2+bt)^2 - 2*(1+bt)*(2+bt) + bt*(bt+2) = 0 := by ring

/-- m = 0: horizon flux coefficient has the sign of the frequency. -/
theorem no_superradiance (w B sk : ℝ) (hw : w ≠ 0) (hB : 0 < B) (hs : 0 < sk) :
    0 < w*(8*sk^3*(w*B/sk)*(1+(w*B/sk)^2)) := by
  have e : w*(8*sk^3*(w*B/sk)*(1+(w*B/sk)^2)) = 8*B*w^2*(sk^2+(w*B)^2) := by field_simp
  rw [e]
  have := sq_pos_of_ne_zero hw
  positivity

/-- Closed form of the horizon weight. -/
theorem horizon_weight (w B sk : ℝ) (hs : sk ≠ 0) :
    sk^3*(w*B/sk)*(1+(w*B/sk)^2) = w*B*(sk^2 + w^2*B^2) := by field_simp

/-! ### C. The coupled Teukolsky-Starobinsky constant -/

/-- Static value of the angular constant and its positivity off lam = C. -/
theorem N_static_pos (lam C : ℝ) (_hC : 0 < C) (h : C^2 ≤ lam^2) (hne : lam ≠ C) :
    0 < (lam - C)^2*(lam^2 - C^2 + 2)^2 := by
  have h1 : lam - C ≠ 0 := sub_ne_zero.2 hne
  have h2 : lam^2 - C^2 + 2 ≠ 0 := by nlinarith
  positivity

/-- The angular intertwiner has no kernel for z = a w ≠ 0: the two pole conditions contradict 2bC = 3(bt+2). -/
theorem no_kernel (z ep bt b C lam : ℝ) (hz : z ≠ 0) (hep : ep^2 = 1) (hbt : 0 ≤ bt) (hbC : 2*b*C = 3*(bt+2))
    (north : 4*z*(ep + ep*(1+bt)) = (C + z*ep*b)^2 - lam^2)
    (south : -(4*z*(ep + ep*(1+bt))) = (C - z*ep*b)^2 - lam^2) : False := by
  have h1 : z*ep*(2*(bt+2)*4 - 2*(2*b*C)) = 0 := by linear_combination north - south
  rw [hbC] at h1
  have he : ep ≠ 0 := by rintro rfl; norm_num at hep
  have h2 : 2*(bt+2)*4 - 2*(3*(bt+2)) = 0 := by
    rcases mul_eq_zero.1 h1 with h | h
    · exact absurd h (mul_ne_zero hz he)
    · exact h
  linarith

/-- Strict positivity of the radial constant for w ≠ 0. -/
theorem radial_TS_pos (Q w N : ℝ) (hQ : Q ≠ 0) (hw : w ≠ 0) (hN : 0 ≤ N) : 0 < 2*Q^2*w^2 + N/8 := by
  have := sq_pos_of_ne_zero hQ
  have := sq_pos_of_ne_zero hw
  positivity

/-- Eigenvalue bookkeeping: lam^2 - C^2 - (abw)^2 = Theta + nu dl + 2. -/
theorem lambda_split (nu dl C abw : ℝ) (h : dl^2 + 2*C*dl = 4) :
    (nu + dl/2)^2 - C^2 - abw^2 = (nu^2 - (C+dl/2)^2 - abw^2) + nu*dl + 2 := by linear_combination h/2

/-- Real part identity behind the physical radial potential. -/
theorem Ktilde_identity (r a q D bt : ℝ) (hD : D ≠ 0) (hd : D = 1-q) (hb : bt = 2*q/D) :
    (r^2+a^2+bt*(r^2-2*r+a^2+q))^2 - (r^2+a^2)^2 - bt*(bt+2)*(r-q)^2*(r^2-2*r+a^2+q)
      = a^2*(bt*(bt+2))*(r^2-2*r+a^2+q) := by
  have hq : bt*(1-q) = 2*q := by rw [hb, ← hd]; field_simp
  have hq2 : bt = q*(bt+2) := by linarith
  linear_combination (r^2-2*r+a^2+q)*bt*(q - 2*r)*hq2

/-! ### D. Consequences of flux conservation -/

/-- Real-axis mode stability at m = 0 from the flux alone. -/
theorem real_mode_excluded (cI cH cO T2 I2 O2 : ℝ) (hH : 0 < cH) (hO : 0 < cO) (hT : 0 ≤ T2) (hO2 : 0 ≤ O2)
    (flux : cI*I2 = cH*T2 + cO*O2) (hin : I2 = 0) : T2 = 0 ∧ O2 = 0 := by
  subst hin
  have h1 := mul_nonneg hH.le hT
  have h2 := mul_nonneg hO.le hO2
  constructor
  · have : cH*T2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hH.ne'
  · have : cO*O2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hO.ne'

/-- Explicit lower bound for the physical Wronskian, |W| = (D/Q)|A_in| with |T| = 1. -/
theorem wronskian_lower (D w B k A2 rest : ℝ) (_hD : 0 < D) (hw : 0 < w) (hrest : 0 ≤ rest)
    (flux : 8*D*w^3*A2 = 8*(w*B*(k + w^2*B^2)) + rest) :
    B*(k + w^2*B^2) ≤ D*w^2*A2 := by
  have h : w*(B*(k + w^2*B^2)) ≤ w*(D*w^2*A2) := by nlinarith
  exact le_of_mul_le_mul_left h hw

/-- Green kernel bound from a Wronskian bound. -/
theorem green_bound (zh zi W W0 : ℝ) (h0 : 0 < W0) (hW : W0 ≤ W) (h1 : 0 ≤ zh) (h2 : 0 ≤ zi) :
    zh*zi/W ≤ zh*zi/W0 := div_le_div_of_nonneg_left (mul_nonneg h1 h2) h0 hW

/-! ### E. Exact transfer of the boundary fluxes -/

/-- Algebra of the thermal transfer law. X = |T|^2-weight, E1 = exp(-8 pi w), E2 = exp(-2 pi xi). -/
theorem thermal_ratio (X A c E1 E2 Tx Tp : ℝ) (hA : A ≠ 0) (hc : c ≠ 0) (h1 : 1-E1 ≠ 0) (h2 : 1-E2 ≠ 0)
    (hp : Tp = X/(c*A)) (hx : Tx = (X/(1-E2))/(c*A/(1-E1))) : Tx = Tp*((1-E1)/(1-E2)) := by
  rw [hp, hx]; field_simp

/-- r_+^2 + a^2 >= 4 sqrt(1-a^2-q): the hole is never hotter than Schwarzschild of the same mass. -/
theorem temperature_bound (a sk : ℝ) : 4*sk ≤ (1+sk)^2 + a^2 := by nlinarith [sq_nonneg (sk-1), sq_nonneg a]

/-- Equality only for Schwarzschild. -/
theorem temperature_equality (a sk : ℝ) (h : 4*sk = (1+sk)^2 + a^2) : sk = 1 ∧ a = 0 := by
  have h1 : (sk-1)^2 + a^2 = 0 := by linarith
  constructor
  · have : (sk-1)^2 = 0 := by nlinarith [sq_nonneg (sk-1), sq_nonneg a]
    have := pow_eq_zero_iff (two_ne_zero) |>.1 this
    linarith
  · have : a^2 = 0 := by nlinarith [sq_nonneg (sk-1), sq_nonneg a]
    exact pow_eq_zero_iff (two_ne_zero) |>.1 this

/-- The thermal factor is at most one. -/
theorem thermal_factor_le_one (p s : ℝ) (hp : 0 < p) (h : p ≤ s) :
    (1 - Real.exp (-p))/(1 - Real.exp (-s)) ≤ 1 := by
  have h1 : Real.exp (-s) ≤ Real.exp (-p) := Real.exp_le_exp.2 (by linarith)
  have h2 : Real.exp (-s) < 1 := by rw [← Real.exp_zero]; exact Real.exp_lt_exp.2 (by linarith)
  rw [div_le_one (by linarith)]; linarith

/-- Superradiant side: the thermal factor is negative, so the transformed transmission is positive. -/
theorem superradiant_sign (p s Tp : ℝ) (hp : 0 < p) (hs : s < 0) (hT : Tp < 0) :
    0 < Tp*((1 - Real.exp (-p))/(1 - Real.exp (-s))) := by
  have h1 : Real.exp (-p) < 1 := by rw [← Real.exp_zero]; exact Real.exp_lt_exp.2 (by linarith)
  have h2 : 1 < Real.exp (-s) := Real.one_lt_exp_iff.2 (by linarith)
  exact mul_pos_of_neg_of_neg hT (div_neg_of_pos_of_neg (by linarith) (by linarith))

/-- Explicit bound on amplification, from transformed transmission <= 1. -/
theorem amplification_bound (Z p s : ℝ) (hp : 0 < p) (hs : 0 < s)
    (h : Z*((1 - Real.exp (-p))/(Real.exp s - 1)) ≤ 1) : Z ≤ (Real.exp s - 1)/(1 - Real.exp (-p)) := by
  have h1 : Real.exp (-p) < 1 := by rw [← Real.exp_zero]; exact Real.exp_lt_exp.2 (by linarith)
  have h2 : 1 < Real.exp s := Real.one_lt_exp_iff.2 hs
  have h3 : 0 < 1 - Real.exp (-p) := by linarith
  have h4 : 0 < Real.exp s - 1 := by linarith
  rw [le_div_iff₀ h3]
  rw [mul_div_assoc', div_le_one h4] at h
  exact h

/-- Indicial exponents at x = -2: 0 and 3 eps. The TS map is multiplication by (x+2)^3. -/
theorem indicial_y (rho ep : ℝ) : rho*(rho-1) - (3*ep-1)*rho = rho*(rho-3*ep) := by ring

/-! ### F. What the half line x > 0 does not see -/

/-- Both roots of the null symbol are positive outside the horizon. -/
theorem symbol_positive (De S y k : ℝ) (hD : 0 < De) (hS : 0 < S) (hk : 0 < k) (h : De*y^2 - 2*S*y + k = 0) : 0 < y := by
  by_contra hn
  have hn : y ≤ 0 := not_lt.1 hn
  nlinarith [mul_nonneg hD.le (sq_nonneg y), mul_nonneg hS.le (neg_nonneg.2 hn)]

/-- Outgoing root (y <= S/De) lies in y < 2, i.e. x < 0, once r^2 - 4r + a^2 + 2q > 0. -/
theorem outgoing_invisible (r a q y : ℝ) (hD : 0 < r^2-2*r+a^2+q) (hr : 0 < r^2-4*r+a^2+2*q)
    (hy : y ≤ (r^2+a^2)/(r^2-2*r+a^2+q)) : y < 2 := by
  refine lt_of_le_of_lt hy ?_
  rw [div_lt_iff₀ hD]; linarith

/-- A ray crosses x = 0 exactly at 8r = k + 4q. -/
theorem crossing_radius (r a q k : ℝ) :
    (r^2-2*r+a^2+q)*2^2 - 2*(r^2+a^2)*2 + k = 0 ↔ 8*r = k + 4*q := by
  constructor <;> intro h <;> linarith

/-- The trapped orbit is visible: x = 2/(r-1) > 0. -/
theorem trapped_visible (r : ℝ) (h : 1 < r) : 0 < 2/(r-1) := div_pos two_pos (by linarith)

/-- The skew subprincipal symbol of the physical coupled system vanishes at the trapped orbit. -/
theorem skew_subprincipal_zero (r S De q D bt : ℝ) (hD : D ≠ 0) (hd : D = 1-q) (hb : bt = 2*q/D)
    (trap : S*(r-1) = 2*r*De) :
    (2*S*(r-1) + 4*bt*De*(r-1) + 2*r*De - 3*(bt+2)*(r-q)*De)*(S+bt*De) - bt*(bt+2)*(r-q)*De^2 = 0 := by
  have hq : bt*(1-q) = 2*q := by rw [hb, ← hd]; field_simp
  have k1 : (bt+2)*(r-q) = (bt+2)*r - bt := by linarith
  have e : 2*S*(r-1) + 4*bt*De*(r-1) + 2*r*De - 3*(bt+2)*(r-q)*De = bt*(r-1)*De := by
    linear_combination 2*trap - 3*De*k1
  rw [e]
  linear_combination bt*De*trap - bt*De^2*k1

/-- Static exponents: 9 + 4(l-1)(l+2) = (2l+1)^2, so w ~ r^(l-1) or r^(-l-2). -/
theorem static_exponents (l : ℝ) : 9 + 4*((l-1)*(l+2)) = (2*l+1)^2 := by ring

end Separation
