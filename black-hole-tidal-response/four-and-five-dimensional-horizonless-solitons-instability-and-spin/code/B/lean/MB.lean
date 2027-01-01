import Mathlib
open Real
namespace MB

/-- product of sines -/
theorem sin_prod (x y : ℝ) : sin x * sin y = sin ((x+y)/2)^2 - sin ((x-y)/2)^2 := by
  have hx : x = (x+y)/2 + (x-y)/2 := by ring
  have hy : y = (x+y)/2 - (x-y)/2 := by ring
  have h1 := sin_sq_add_cos_sq ((x+y)/2)
  have h2 := sin_sq_add_cos_sq ((x-y)/2)
  calc sin x * sin y = sin ((x+y)/2 + (x-y)/2) * sin ((x+y)/2 - (x-y)/2) := by rw [← hx, ← hy]
    _ = _ := by
      rw [sin_add, sin_sub]
      linear_combination (-(sin ((x-y)/2))^2) * h1 + (sin ((x+y)/2))^2 * h2

theorem sin_prod_le (x y : ℝ) : sin x * sin y ≤ sin ((x+y)/2)^2 := by
  rw [sin_prod]; nlinarith [sq_nonneg (sin ((x-y)/2))]

/-- `e1*T` for four angles -/
theorem w_pair (a b c d : ℝ) :
    cos a*sin b*sin c*sin d + sin a*cos b*sin c*sin d + sin a*sin b*cos c*sin d + sin a*sin b*sin c*cos d
      = sin (a+b)*(sin c*sin d) + sin (c+d)*(sin a*sin b) := by
  rw [sin_add, sin_add]; ring

theorem pair_diff (u v : ℝ) : sin (2*u) * sin (2*v) = sin (u+v)^2 - sin (u-v)^2 := by
  have h := sin_prod (2*u) (2*v)
  rw [show (2*u+2*v)/2 = u+v by ring, show (2*u-2*v)/2 = u-v by ring] at h; exact h

theorem pair_collapse (u v : ℝ) :
    (2*sin u*sin v*sin (u+v))^2 + 4*cos (u+v)*sin (u+v)^2*(sin u*sin v)
      = sin (2*u)*sin (2*v)*sin (u+v)^2 := by
  rw [sin_two_mul, sin_two_mul, cos_add]; ring

/-- the parameter-free key inequality -/
theorem key_ineq (a b c d r : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hs : a+b+c+d < π) (hT : r^2 = sin a*sin b*(sin c*sin d))
    (hw : 0 ≤ sin (a+b)*(sin c*sin d) + sin (c+d)*(sin a*sin b)) :
    (sin (a+b)*(sin c*sin d) + sin (c+d)*(sin a*sin b))^2
      + 4*cos ((a+b+c+d)/2)*sin ((a+b+c+d)/2)^2*r ≤ sin ((a+b+c+d)/2)^4 := by
  set u := (a+b)/2 with hu
  set v := (c+d)/2 with hv
  have hD : (a+b+c+d)/2 = u+v := by rw [hu, hv]; ring
  have su : 0 < sin u := sin_pos_of_pos_of_lt_pi (by rw [hu]; linarith) (by rw [hu]; linarith)
  have sv : 0 < sin v := sin_pos_of_pos_of_lt_pi (by rw [hv]; linarith) (by rw [hv]; linarith)
  have cp : 0 < cos (u+v) := cos_pos_of_mem_Ioo ⟨by rw [hu, hv]; linarith, by rw [hu, hv]; linarith⟩
  have p1 : sin a*sin b ≤ sin u^2 := sin_prod_le a b
  have p2 : sin c*sin d ≤ sin v^2 := sin_prod_le c d
  have q1 : 0 < sin a*sin b := mul_pos (sin_pos_of_pos_of_lt_pi ha (by linarith)) (sin_pos_of_pos_of_lt_pi hb (by linarith))
  have q2 : 0 < sin c*sin d := mul_pos (sin_pos_of_pos_of_lt_pi hc (by linarith)) (sin_pos_of_pos_of_lt_pi hd (by linarith))
  have sab : 0 < sin (a+b) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have scd : 0 < sin (c+d) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have e1 : sin (a+b) = 2*sin u*cos u := by rw [← sin_two_mul]; congr 1; rw [hu]; ring
  have e2 : sin (c+d) = 2*sin v*cos v := by rw [← sin_two_mul]; congr 1; rw [hv]; ring
  have hwle : sin (a+b)*(sin c*sin d) + sin (c+d)*(sin a*sin b) ≤ 2*sin u*sin v*sin (u+v) := by
    have h1 := mul_le_mul_of_nonneg_left p2 sab.le
    have h2 := mul_le_mul_of_nonneg_left p1 scd.le
    have h3 : sin (a+b)*sin v^2 + sin (c+d)*sin u^2 = 2*sin u*sin v*sin (u+v) := by
      rw [e1, e2, sin_add]; ring
    linarith
  have hrle : r ≤ sin u*sin v := by
    apply le_of_sq_le_sq _ (mul_pos su sv).le
    calc r^2 = sin a*sin b*(sin c*sin d) := hT
      _ ≤ sin u^2*sin v^2 := mul_le_mul p1 p2 q2.le (sq_nonneg _)
      _ = (sin u*sin v)^2 := by ring
  have h4 := pow_le_pow_left₀ hw hwle 2
  have h5 : 4*cos (u+v)*sin (u+v)^2*r ≤ 4*cos (u+v)*sin (u+v)^2*(sin u*sin v) :=
    mul_le_mul_of_nonneg_left hrle (by positivity)
  have h6 := pair_collapse u v
  have h7 := pair_diff u v
  rw [hD]
  have h8 : sin (2*u)*sin (2*v)*sin (u+v)^2 ≤ sin (u+v)^4 := by
    rw [h7]; nlinarith [mul_nonneg (sq_nonneg (sin (u-v))) (sq_nonneg (sin (u+v)))]
  linarith

/-- solving the quadratic -/
theorem core (w r s c p q : ℝ) (hw : 0 < w) (hs : 0 < s) (hr : 0 < r) (hc : 0 < c)
    (hq : 0 ≤ q) (hp : 0 < p) (hpq : p^2 = q^2+1) (slack : (q*w)^2 ≤ (2*c*r)^2)
    (key : w^2 + 4*c*s*r ≤ s^2) : (p+q)*w ≤ s := by
  have h1 : q*w ≤ 2*c*r := le_of_sq_le_sq slack (by positivity)
  have h2 : 0 ≤ (s-(q+p)*w)*(s+(p-q)*w) := by
    have : (s-(q+p)*w)*(s+(p-q)*w) = s^2 - 2*q*w*s - (p^2-q^2)*w^2 := by ring
    rw [this, hpq]; nlinarith [mul_le_mul_of_nonneg_right h1 hs.le]
  have hpq' : q < p := by nlinarith
  have h3 : 0 < s+(p-q)*w := by have := mul_pos (sub_pos.2 hpq') hw; linarith
  have := nonneg_of_mul_nonneg_left h2 h3
  linarith

/-- spin ceiling in reduced variables; `s = sin²(Δ/2)`, `c = cos(Δ/2)`, `r = √T` -/
theorem ceiling_reduced (w r s c p q : ℝ) (hw : 0 < w) (hs : 0 < s) (hr : 0 < r) (hc : 0 < c)
    (hq : 0 < q) (hp : 0 < p) (hpq : p^2 = q^2+1) (slack : (q*w)^2 ≤ (2*c*r)^2)
    (key : w^2 + 4*c*s*r ≤ s^2) : p*q^2*w^3/(r^2*(4*s*c^2)) ≤ p/(p+q) := by
  have h := core w r s c p q hw hs hr hc hq.le hp hpq slack key
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have h1 : (q*w)^2*((p+q)*w) ≤ (2*c*r)^2*s := mul_le_mul slack h (by positivity) (by positivity)
  nlinarith [mul_le_mul_of_nonneg_left h1 hp.le]

/-- **Main theorem.** every single-rod soliton of the orbit in the regular sector obeys the ceiling -/
theorem spin_ceiling (a b c d p T w : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hs : a+b+c+d < π) (hp : 1 < p) (hT : T = sin a*sin b*(sin c*sin d))
    (hwd : w = sin (a+b)*(sin c*sin d) + sin (c+d)*(sin a*sin b)) (hw : 0 < w)
    (slack : (p^2-1)/2*(w^2/T) ≤ 1 + cos (a+b+c+d)) :
    p*(p^2-1)*w^3/(T*sin (a+b+c+d)^2) ≤ p/(p+√(p^2-1)) := by
  have hTp : 0 < T := by
    rw [hT]; have := sin_pos_of_pos_of_lt_pi ha (by linarith); have := sin_pos_of_pos_of_lt_pi hb (by linarith)
    have := sin_pos_of_pos_of_lt_pi hc (by linarith); have := sin_pos_of_pos_of_lt_pi hd (by linarith); positivity
  have hq0 : 0 < p^2-1 := by nlinarith
  have hqs : √(p^2-1)^2 = p^2-1 := sq_sqrt hq0.le
  have hrs : √T^2 = T := sq_sqrt hTp.le
  have sp : 0 < sin ((a+b+c+d)/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have cp : 0 < cos ((a+b+c+d)/2) := cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
  have k := key_ineq a b c d (√T) ha hb hc hd hs (by rw [hrs, hT]) (by rw [← hwd]; exact hw.le)
  rw [← hwd] at k
  have hcos : cos (a+b+c+d) = 2*cos ((a+b+c+d)/2)^2 - 1 := by rw [← cos_two_mul]; congr 1; ring
  have hsin : sin (a+b+c+d) = 2*sin ((a+b+c+d)/2)*cos ((a+b+c+d)/2) := by rw [← sin_two_mul]; congr 1; ring
  have sl : (√(p^2-1)*w)^2 ≤ (2*cos ((a+b+c+d)/2)*√T)^2 := by
    rw [mul_pow, hqs, mul_pow, hrs]
    rw [hcos] at slack
    have h := mul_le_mul_of_nonneg_right slack hTp.le
    have h' : (p^2-1)/2*(w^2/T)*T = (p^2-1)/2*w^2 := by field_simp
    rw [h'] at h; nlinarith
  have m := ceiling_reduced w (√T) (sin ((a+b+c+d)/2)^2) (cos ((a+b+c+d)/2)) p (√(p^2-1)) hw (by positivity)
    (sqrt_pos.2 hTp) cp (sqrt_pos.2 hq0) (by linarith) (by rw [hqs]; ring) sl (by nlinarith [k])
  rw [hqs, hrs] at m
  rw [hsin]
  calc _ = p*(p^2-1)*w^3/(T*(4*sin ((a+b+c+d)/2)^2*cos ((a+b+c+d)/2)^2)) := by ring_nf
    _ ≤ _ := m

theorem ceiling_two : (2:ℝ)/(2+√(2^2-1)) = 4-2*√3 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  rw [show (2:ℝ)^2-1 = 3 by norm_num, div_eq_iff (by positivity)]; nlinarith

theorem ceiling_antitone (p : ℝ) (hp : 2 ≤ p) : p/(p+√(p^2-1)) ≤ 4-2*√3 := by
  have h3 : √3^2 = 3 := sq_sqrt (by norm_num)
  have hq : 0 ≤ p^2-1 := by nlinarith
  have h : √3*p ≤ 2*√(p^2-1) := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow, mul_pow, h3, sq_sqrt hq]; nlinarith
  have hs3 : √3 < 2 := by nlinarith [sqrt_nonneg 3]
  rw [div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.2 h) (sub_nonneg.2 hs3.le)]

/-- equal angles saturate the bound -/
theorem equal_sharp (p q k : ℝ) (hq : 0 < q) (hp : 0 < p) (hpq : p^2 = q^2+1) (hk : k = p+q) :
    4*p*(p^2-1)*k/(k^2-1)^2 = p/(p+q) := by
  have h1 : k^2-1 = 2*q*k := by rw [hk]; nlinarith
  have h2 : p^2-1 = q^2 := by linarith
  have hk0 : 0 < k := by rw [hk]; linarith
  rw [h1, h2, ← hk]; field_simp; ring

/-- `χ = J/M²` in the cotangent variables -/
theorem chi_cot (p e1 e3 : ℝ) (h1 : e1 ≠ 0) (h : e3-e1 ≠ 0) :
    (p*(p^2-1)*e1/4)/((e3-e1)/(2*e1))^2 = p*(p^2-1)*e1^3/(e3-e1)^2 := by
  field_simp; ring

theorem sin_four (a b c d : ℝ) : sin (a+b+(c+d)) =
    cos a*cos b*cos c*sin d + cos a*cos b*sin c*cos d + cos a*sin b*cos c*cos d + sin a*cos b*cos c*cos d
    - (cos a*sin b*sin c*sin d + sin a*cos b*sin c*sin d + sin a*sin b*cos c*sin d + sin a*sin b*sin c*cos d) := by
  rw [sin_add, sin_add, sin_add, cos_add, cos_add]; ring

/-- quadrupole ratio of the whole orbit; `C = cosΔ` -/
theorem kappa_orbit (p M J M1sq e1 T C : ℝ) (hM : M ≠ 0) (hT : T ≠ 0) (he : e1 ≠ 0) (hp : p ≠ 0) (hq : p^2-1 ≠ 0)
    (hJ : J = p*(p^2-1)*e1/4) (h1 : M1sq = p^2*(M^2 + (p^2-1)*C/(4*T) - ((p^2-1)*e1/4)^2)) :
    -(p^2*M - M1sq/M)*M/J^2 = 4*C/((p^2-1)*T*e1^2) - 1 := by
  rw [h1, hJ]; field_simp; ring

/-- ceiling at `κ_Q = 1` for the whole orbit -/
theorem kappa_one_ceiling (w r s c p q P Q : ℝ) (hw : 0 < w) (hs : 0 < s) (hr : 0 < r) (hc : 0 < c) (hc1 : c ≤ 1)
    (hp : 0 < p) (hQ : 0 ≤ Q) (hP : 0 < P) (hQ2 : Q^2 = 2*q^2) (hPQ : P^2 = Q^2+1)
    (hk : q^2*w^2 = 2*r^2*(2*c^2-1)) (key : w^2 + 4*c*s*r ≤ s^2) :
    p*q^2*w^3/(r^2*(4*s*c^2)) ≤ p/2/(P+Q) := by
  have hC : 2*c^2-1 ≤ c^2 := by nlinarith
  have sl : (Q*w)^2 ≤ (2*c*r)^2 := by
    have : (Q*w)^2 = 4*r^2*(2*c^2-1) := by rw [mul_pow, hQ2]; linarith
    rw [this]; nlinarith [mul_le_mul_of_nonneg_left hC (by positivity : 0 ≤ 4*r^2)]
  have h := core w r s c P Q hw hs hr hc hQ hP hPQ sl key
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have e : p*q^2*w^3 = p*w*(2*r^2*(2*c^2-1)) := by rw [← hk]; ring
  rw [e]
  have h1 : (2*c^2-1)*((P+Q)*w) ≤ c^2*s := by
    calc _ ≤ c^2*((P+Q)*w) := mul_le_mul_of_nonneg_right hC (by positivity)
      _ ≤ _ := mul_le_mul_of_nonneg_left h (by positivity)
  nlinarith [mul_le_mul_of_nonneg_left h1 (by positivity : 0 ≤ 2*p*r^2)]

/-- nut value of the regularity function, up to a positive factor -/
theorem nut_identity (a b c d : ℝ) :
    (cos (a+b)*(sin c*sin d) + cos (c+d)*(sin a*sin b))*cos ((a+b+c+d)/2)
      + (sin (a+b)*(sin c*sin d) + sin (c+d)*(sin a*sin b))*sin ((a+b+c+d)/2)
      = cos ((a+b-c-d)/2)*(sin a*sin b + sin c*sin d) := by
  have h1 : cos ((a+b-c-d)/2) = cos (a+b)*cos ((a+b+c+d)/2) + sin (a+b)*sin ((a+b+c+d)/2) := by
    rw [← cos_sub]; congr 1; ring
  have h2 : cos ((a+b-c-d)/2) = cos (c+d)*cos ((a+b+c+d)/2) + sin (c+d)*sin ((a+b+c+d)/2) := by
    rw [← cos_sub, ← cos_neg]; congr 1; ring
  linear_combination (-(sin c*sin d))*h1 - (sin a*sin b)*h2

/-- the pairing (largest, smallest | middle two) always has a positive cosine -/
theorem order_cos (a b c d : ℝ) (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hd : 0 < d) (ha : a < π) :
    0 < cos ((a+d-b-c)/2) := cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩

/-- hence the outer sector is singular: `cos(Δ/2) < 0` forces a negative nut value -/
theorem outer_sector_singular (a b c d V : ℝ) (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hd : 0 < d) (ha : a < π)
    (hD : cos ((a+d+b+c)/2) < 0)
    (hV : V*cos ((a+d+b+c)/2) = cos ((a+d-b-c)/2)*(sin a*sin d + sin b*sin c)) : V < 0 := by
  have h1 := order_cos a b c d hab hbc hcd hd ha
  have h2 : 0 < sin a*sin d + sin b*sin c := by
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < a) ha; have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < b) (by linarith)
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < c) (by linarith); have := sin_pos_of_pos_of_lt_pi hd (by linarith); positivity
  by_contra h; rw [not_lt] at h
  have h3 := mul_pos h1 h2
  rw [← hV] at h3; nlinarith [mul_nonneg h (neg_nonneg.2 hD.le)]

/-! ### supersymmetric two-centre bubbles (`p = 1`) -/

theorem bps_poly (b : ℝ) : 16*b^3 ≤ 3*√3*(1+b^2)^2 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  have h0 : 0 < √3 := by positivity
  have key : 3*√3*(1+b^2)^2 - 16*b^3 = √3*(b-√3)^2*(3*b^2 + 2*√3/3*b + 1) := by
    linear_combination (-√3 - 5/3*√3*b^2 + 16/3*b^3 - 2/3*√3^2*b)*h
  have h1 : 0 ≤ 3*b^2 + 2*√3/3*b + 1 := by nlinarith [sq_nonneg (3*b+√3)]
  nlinarith [mul_nonneg (mul_nonneg h0.le (sq_nonneg (b-√3))) h1]

theorem bps_trig (v : ℝ) (hv : 0 < sin v) : 16*sin v*cos v^3 ≤ 3*√3 := by
  have h := bps_poly (cos v/sin v)
  have e : 1+(cos v/sin v)^2 = 1/sin v^2 := by
    rw [eq_div_iff (by positivity)]; field_simp; linarith [sin_sq_add_cos_sq v]
  rw [e] at h
  have h2 := mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ sin v^4)
  have e1 : 16*(cos v/sin v)^3*sin v^4 = 16*sin v*cos v^3 := by field_simp
  have e2 : 3*√3*(1/sin v^2)^2*sin v^4 = 3*√3 := by field_simp
  rw [e1, e2] at h2; exact h2

/-- angular bound for one supersymmetric bubble -/
theorem bps_product (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hs : a+b+c ≤ π) :
    sin a*sin b*sin c ≤ 3*√3/8*sin ((a+b+c)/2)^2 := by
  have hv : 0 < sin (c/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have cv : 0 < cos (c/2) := cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
  have su : 0 < sin ((a+b)/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hcc : 0 ≤ cos ((a+b)/2+c/2) := cos_nonneg_of_mem_Icc ⟨by linarith, by linarith⟩
  have hD : (a+b+c)/2 = (a+b)/2+c/2 := by ring
  have e : sin c = 2*sin (c/2)*cos (c/2) := by rw [← sin_two_mul]; congr 1; ring
  have h1 : sin ((a+b)/2) ≤ sin ((a+b)/2+c/2)*cos (c/2) := by
    have := mul_nonneg hcc hv.le
    have t : sin ((a+b)/2) = sin ((a+b)/2+c/2)*cos (c/2) - cos ((a+b)/2+c/2)*sin (c/2) := by
      rw [← sin_sub]; congr 1; ring
    linarith
  have h2 := pow_le_pow_left₀ su.le h1 2
  have h3 := bps_trig (c/2) hv
  rw [hD, e]
  calc sin a*sin b*(2*sin (c/2)*cos (c/2)) ≤ sin ((a+b)/2)^2*(2*sin (c/2)*cos (c/2)) :=
        mul_le_mul_of_nonneg_right (sin_prod_le a b) (by positivity)
    _ ≤ (sin ((a+b)/2+c/2)*cos (c/2))^2*(2*sin (c/2)*cos (c/2)) := mul_le_mul_of_nonneg_right h2 (by positivity)
    _ = sin ((a+b)/2+c/2)^2/8*(16*sin (c/2)*cos (c/2)^3) := by ring
    _ ≤ sin ((a+b)/2+c/2)^2/8*(3*√3) := mul_le_mul_of_nonneg_left h3 (by positivity)
    _ = _ := by ring

/-- **BPS ceiling** for every charge ratio `x` -/
theorem bps_ceiling (a b c x : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hs : a+b+c ≤ π) (hx : 0 < x) :
    4*(sin a*sin b*sin c)/(x+1/x-2*cos (a+b+c)) ≤ 3*√3/8 := by
  have hp := bps_product a b c ha hb hc hs
  have sp : 0 < sin ((a+b+c)/2) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hx2 : 2 ≤ x+1/x := by
    have : x+1/x-2 = (x-1)^2/x := by field_simp; ring
    have := div_nonneg (sq_nonneg (x-1)) hx.le; linarith
  have hcos : cos (a+b+c) = 1-2*sin ((a+b+c)/2)^2 := by
    have := cos_two_mul ((a+b+c)/2); rw [show 2*((a+b+c)/2) = a+b+c by ring] at this
    linarith [sin_sq_add_cos_sq ((a+b+c)/2)]
  have hden : 4*sin ((a+b+c)/2)^2 ≤ x+1/x-2*cos (a+b+c) := by rw [hcos]; linarith
  rw [div_le_iff₀ (lt_of_lt_of_le (by positivity) hden)]
  nlinarith [mul_le_mul_of_nonneg_left hden (by positivity : 0 ≤ 3*√3/8)]

theorem bps_limit_value : sin (π/3)^3 = 3*√3/8 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  rw [sin_pi_div_three]; linear_combination (√3/8)*h

/-- the explicit smooth bubble beats the `p ≥ 2` ceiling -/
theorem witness_beats : 4-2*√3 < 10976/17161 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  nlinarith [sqrt_nonneg 3]

theorem witness_below : (10976/17161:ℝ) < 3*√3/8 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  nlinarith [sqrt_nonneg 3]

theorem witness_chi : 2*(56/65:ℝ)^3/(1-(4*(33/65)^3-3*(33/65))) = 10976/17161 := by norm_num

theorem witness_moments : (1/3584:ℝ)/(131/6272)^2 = 10976/17161 := by norm_num

noncomputable def W (r x : ℝ) : ℝ := r^4 + 131/1568*r^3 - 2*r^2*x^2 + 99/50176*r^2 - 131/1568*r*x^2 + r/1605632
  + x^4 - 6337/3211264*x^2 - 1/3211264

/-- quartic invariant positive everywhere outside the rod -/
theorem witness_W_pos (h x : ℝ) (hh : 0 < h) (hx : x^2 ≤ 1) : 0 < W (1+h) x := by
  obtain ⟨y, hy⟩ : ∃ y, y = 1-x^2 := ⟨_, rfl⟩
  have hy0 : 0 ≤ y := by linarith
  have e : W (1+h) x = h^4 + 6403/1568*h^3 + 2*h^2*y + 213379/50176*h^2 + 6403/1568*h*y + 274625/1605632*h
      + y^2 + 274625/3211264*y := by unfold W; rw [hy]; ring
  rw [e]; positivity

/-- no closed timelike curves, `J = 1/3584` -/
theorem witness_no_ctc (h x : ℝ) (hh : 0 < h) (hx : x^2 ≤ 1) :
    4*(1/3584)^2*(1-x^2)*h < W (1+h) x*(h+2) := by
  obtain ⟨y, hy⟩ : ∃ y, y = 1-x^2 := ⟨_, rfl⟩
  have hy0 : 0 ≤ y := by linarith
  have e : W (1+h) x*(h+2) - 4*(1/3584)^2*(1-x^2)*h = h^5 + 9539/1568*h^4 + 2*h^3*y + 623171/50176*h^3
      + 12675/1568*h^2*y + 13930881/1605632*h^2 + h*y^2 + 414083/50176*h*y + 274625/802816*h + 2*y^2
      + 274625/1605632*y := by unfold W; rw [hy]; ring
  have : 0 < W (1+h) x*(h+2) - 4*(1/3584)^2*(1-x^2)*h := by rw [e]; positivity
  linarith

theorem observed_above : 3*√3/8 < 13/20 ∧ 4-2*√3 < 27/50 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  constructor <;> nlinarith [sqrt_nonneg 3]

theorem aligned_bound_lt_one : 3/π < 1 := by
  rw [div_lt_one pi_pos]; exact pi_gt_three

/-! ### five dimensions -/

theorem five_d_ratio (k : ℝ) (hk : 1 < k) : 1 < k/√(k^2-1) := by
  have h : 0 < k^2-1 := by nlinarith
  rw [lt_div_iff₀ (sqrt_pos.2 h), one_mul]
  exact (sqrt_lt' (by linarith)).2 (by linarith)

theorem jmart_spin_sum (k Y a M : ℝ) (hk : 1 < k) (hY : Y ≠ 0) (ha : a ≠ 0) (hM : M = a*((k*Y)^2-Y^2)) :
    a*(k*Y)^2/M = k^2/(k^2-1) := by
  have h : k^2-1 ≠ 0 := by nlinarith
  have e : M = a*Y^2*(k^2-1) := by rw [hM]; ring
  rw [e]; field_simp

theorem five_d_amgm (A B C : ℝ) (hA : 1 ≤ A) (hB : 1 ≤ B) (hC : 1 ≤ C) :
    A*B*C ≤ 8/27*(A+B+C-3/2)^3 := by
  have h1 : 27*(A*B*C) ≤ (A+B+C)^3 := by
    nlinarith [mul_nonneg (by linarith : 0 ≤ A) (sq_nonneg (B-C)), mul_nonneg (by linarith : 0 ≤ B) (sq_nonneg (A-C)),
      mul_nonneg (by linarith : 0 ≤ C) (sq_nonneg (A-B)), mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (A-B)),
      mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (B-C)), mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (A-C))]
  have h2 := pow_le_pow_left₀ (by linarith : 0 ≤ A+B+C) (by linarith : A+B+C ≤ 2*(A+B+C-3/2)) 3
  rw [mul_pow] at h2; linarith

theorem five_d_ceiling (A B C k : ℝ) (hA : 1 ≤ A) (hB : 1 ≤ B) (hC : 1 ≤ C) (hk : 1 < k) :
    27/8*(k^2/(k^2-1))*(A*B*C)/(A+B+C-3/2)^3 ≤ k^2/(k^2-1) := by
  have h := five_d_amgm A B C hA hB hC
  have hk2 : 0 < k^2/(k^2-1) := div_pos (by positivity) (by nlinarith)
  have hs : 0 < (A+B+C-3/2)^3 := pow_pos (by linarith) 3
  rw [div_le_iff₀ hs]
  nlinarith [mul_le_mul_of_nonneg_left h hk2.le]

/-- an explicit smooth non-supersymmetric JMaRT soliton above the Myers–Perry bound -/
theorem jmart_overspins : (1:ℝ) < 27/8*(2^2/(2^2-1))*(101/100*(101/100)*1)/(101/100+101/100+1-3/2)^3 := by norm_num

/-- supersymmetric 5D supertubes: no ceiling -/
theorem supertube_unbounded (N : ℝ) : ∃ Q : ℝ, 0 < Q ∧ N < 27/64*Q :=
  ⟨64/27*(|N|+1), by positivity, by have := le_abs_self N; linarith⟩

end MB
