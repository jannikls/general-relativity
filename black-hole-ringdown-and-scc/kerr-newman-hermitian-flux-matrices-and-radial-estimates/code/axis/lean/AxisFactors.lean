import Mathlib
/-! Kerr-Newman, M = 1, m = 0: physical high-frequency trapping.  A = a^2, q = Q^2, bt = 2q/(1-q),
De = r^2-2r+A+q, S = r^2+A, U = De/S^2, y = t^2 = kappa*U, L = (log U)'. -/
namespace AxisFactors

/-- The trapping cubic: (r-1)S - 2rDe. -/
def c (A q r : ℝ) : ℝ := -r^3 + 3*r^2 - (A+2*q)*r - A

/-! ### A. The skew term is an exact logarithmic derivative -/

theorem skew_law (r S De q D bt : ℝ) (hD : D ≠ 0) (hd : D = 1-q) (hb : bt = 2*q/D) :
    3*((r-1)*(S+bt*De)) - 3*(bt+2)*(r-q)*De = 3*((r-1)*S - 2*r*De) := by
  have hq : bt*(1-q) = 2*q := by rw [hb, ← hd]; field_simp
  linear_combination (-3*De)*hq

theorem trapping_cubic (r A q : ℝ) : (r-1)*(r^2+A) - 2*r*(r^2-2*r+A+q) = c A q r := by unfold c; ring

theorem U_deriv (A q r : ℝ) (h : 0 < r^2+A) :
    HasDerivAt (fun x : ℝ => (x^2-2*x+A+q)/(x^2+A)^2) (2*c A q r/(r^2+A)^3) r := by
  have h1 : HasDerivAt (fun x : ℝ => x^2-2*x+A+q) (2*r-2) r := by
    have := (((hasDerivAt_pow 2 r).sub ((hasDerivAt_id r).const_mul 2)).add_const A).add_const q
    exact this.congr_deriv (by norm_num)
  have h2 : HasDerivAt (fun x : ℝ => (x^2+A)^2) (2*(r^2+A)*(2*r)) r := by
    have := ((hasDerivAt_pow 2 r).add_const A).pow 2
    convert this using 1; norm_num
  have h3 := h1.div h2 (by positivity)
  convert h3 using 1
  unfold c; field_simp; ring

/-! ### B. One trapped radius, always between 2M and 3M -/

theorem chord (A q r R : ℝ) :
    (R-1)*c A q r = (r-1)*c A q R - (r-R)*(2*(1-A-q)) - (R-1)*(r-1)*(r-R)*(r+R-2) := by unfold c; ring

theorem trap_exists (A q : ℝ) (hA : 0 ≤ A) (hq : 0 ≤ q) (h : A+q ≤ 1) : ∃ R ∈ Set.Icc (2:ℝ) 3, c A q R = 0 := by
  have hc : ContinuousOn (c A q) (Set.Icc 2 3) := by unfold c; fun_prop
  have := intermediate_value_Icc' (by norm_num : (2:ℝ) ≤ 3) hc
  exact this ⟨by unfold c; nlinarith, by unfold c; nlinarith⟩

theorem neg_outside (A q r R : ℝ) (h : A+q ≤ 1) (hR : 1 < R) (h0 : c A q R = 0) (hr : R < r) : c A q r < 0 := by
  have k := chord A q r R
  rw [h0] at k
  have h1 : 0 ≤ (r-R)*(2*(1-A-q)) := mul_nonneg (by linarith) (by linarith)
  have h2 : 0 < (R-1)*(r-1)*(r-R)*(r+R-2) :=
    mul_pos (mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)) (by linarith)
  by_contra hn
  have := mul_nonneg (by linarith : (0:ℝ) ≤ R-1) (not_lt.1 hn)
  linarith

theorem pos_inside (A q r R : ℝ) (h : A+q ≤ 1) (h1 : 1 < r) (h0 : c A q R = 0) (hr : r < R) : 0 < c A q r := by
  have k := chord A q r R
  rw [h0] at k
  have h2 : 0 ≤ (R-r)*(2*(1-A-q)) := mul_nonneg (by linarith) (by linarith)
  have h3 : 0 < (R-1)*(r-1)*(R-r)*(r+R-2) :=
    mul_pos (mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)) (by linarith)
  by_contra hn
  have := mul_nonneg (by linarith : (0:ℝ) ≤ R-1) (neg_nonneg.2 (not_lt.1 hn))
  nlinarith

theorem trap_ge_two (A q R : ℝ) (hA : 0 ≤ A) (h : A+q ≤ 1) (hR : 1 < R) (h0 : c A q R = 0) : 2 ≤ R := by
  by_contra hn
  have := neg_outside A q 2 R h hR h0 (not_le.1 hn)
  unfold c at this; nlinarith

/-! ### C. A scalar multiplier f(r) alone cannot work -/

/-- Growth rate G = -dlog|f|/dlog U required at rho = 1/t. -/
theorem growth_threshold (t : ℝ) : (3*t - t^2 + 1)/2 ≤ 13/8 := by nlinarith [sq_nonneg (t-3/2)]

theorem growth_threshold_sharp (t : ℝ) : (3*t - t^2 + 1)/2 = 13/8 ↔ t = 3/2 := by
  constructor
  · intro h
    have : (t-3/2)^2 = 0 := by linarith
    have := pow_eq_zero_iff (two_ne_zero) |>.1 this
    linarith
  · intro h; rw [h]; norm_num

theorem growth_threshold_spin (s t : ℝ) : (2*s*t - t^2 + 1)/2 ≤ (s^2+1)/2 := by nlinarith [sq_nonneg (t-s)]

/-- At rho = 2/3 (kappa U = 5/9) the bulk symbol of a pure multiplier is negative if G < 13/8. -/
theorem pure_multiplier_fails (G : ℝ) (h : G < 13/8) : G*(2/3)^2 + (1-(2/3)^2)/2 - 3/2*(2/3) < 0 := by
  linarith

/-! ### D. The conserved matrix weight and the rotated multiplier -/

theorem deriv_cube_inv (t : ℝ → ℝ) (t1 s p0 rowB : ℝ) (h : HasDerivAt t t1 s) (h0 : t s ≠ 0) :
    HasDerivAt (fun x => (p0 + rowB*(t x)^2)/(t x)^3) ((-3*p0/(t s)^4 - rowB/(t s)^2)*t1) s := by
  have h1 : HasDerivAt (fun x => p0 + rowB*(t x)^2) (rowB*(2*t s*t1)) s := by
    have := ((h.pow 2).const_mul rowB).const_add p0
    convert this using 1; norm_num
  have h2 : HasDerivAt (fun x => (t x)^3) (3*(t s)^2*t1) s := by
    have := h.pow 3
    convert this using 1
  have h3 := h1.div h2 (pow_ne_zero 3 h0)
  convert h3 using 1
  field_simp; ring

/-- Flux component of the conserved current: e' + (3/2) L f = 0. -/
theorem conserved_flux (t : ℝ → ℝ) (L s : ℝ) (h : HasDerivAt t (t s*L/2) s) (h0 : t s ≠ 0) :
    HasDerivAt (fun x => (4 + (-3)*(t x)^2)/(t x)^3) (-(3/2)*L*((4 + (-1)*(t s)^2)/(t s)^3)) s := by
  have := deriv_cube_inv t _ s 4 (-3) h h0
  convert this using 1
  field_simp; ring

/-- Energy component: f'R + f R'/2 + (3/2) L e = 0 with R = 1 - t^2, R' = -L t^2. -/
theorem conserved_energy (t : ℝ → ℝ) (L s f1 : ℝ) (h : HasDerivAt t (t s*L/2) s) (h0 : t s ≠ 0)
    (hf : HasDerivAt (fun x => (4 + (-1)*(t x)^2)/(t x)^3) f1 s) :
    f1*(1-(t s)^2) + (4 + (-1)*(t s)^2)/(t s)^3*(-(L*(t s)^2))/2 + 3/2*L*((4 + (-3)*(t s)^2)/(t s)^3) = 0 := by
  have := hf.unique (deriv_cube_inv t _ s 4 (-1) h h0)
  rw [this]; field_simp; ring

/-- Lorentz norm of the conserved current, times y^3: it is spacelike with unit length. -/
theorem conserved_norm (y : ℝ) : (4-3*y)^2 - (4-y)^2*(1-y) = y^3 := by ring

/-- Symbol of the Chandrasekhar-type map u = c1 u0 - c2 Du0, k^2 = 2(1+t). -/
theorem gauge_symbol (t k : ℝ) (hk : k ≠ 0) (h : k^2 = 2*(1+t)) :
    2*((2-t)*k/2)*((2+t)/k) = 4 - t^2 ∧ ((2-t)*k/2)^2 + ((2+t)/k)^2*(1-t^2) = 4 - 3*t^2 := by
  have h1 : 1+t ≠ 0 := by intro h2; rw [h2] at h; simp at h; exact hk h
  constructor
  · field_simp; ring
  · have e1 : ((2-t)*k/2)^2 = (2-t)^2*(1+t)/2 := by rw [div_pow, mul_pow, h]; ring
    have e2 : ((2+t)/k)^2 = (2+t)^2/(2*(1+t)) := by rw [div_pow, h]
    rw [e1, e2]; field_simp; ring

/-- The map is invertible: determinant t^3 before normalising by t^(-3). -/
theorem gauge_det (t k : ℝ) (hk : k ≠ 0) (h : k^2 = 2*(1+t)) :
    ((2-t)*k/2)^2 - ((2+t)/k)^2*(1-t^2) = t^3 := by
  have h1 : 1+t ≠ 0 := by intro h2; rw [h2] at h; simp at h; exact hk h
  have e1 : ((2-t)*k/2)^2 = (2-t)^2*(1+t)/2 := by rw [div_pow, mul_pow, h]; ring
  have e2 : ((2+t)/k)^2 = (2+t)^2/(2*(1+t)) := by rw [div_pow, h]
  rw [e1, e2]; field_simp; ring

/-- Rotated multiplier f = g(4-3t^2)/t^3, e = g(1-t^2)(4-t^2)/t^3: energy component of the bulk is a positive
multiple of the scalar bulk g'(1-t^2) - L t^2 g/2.  The derivatives f1 are those of `deriv_cube_inv`. -/
theorem rotated_energy (g g1 L t f1 : ℝ) (ht : t ≠ 0)
    (hf : f1 = g1*((4-3*t^2)/t^3) + g*((-12/t^4 + 3/t^2)*(t*L/2))) :
    f1*(1-t^2) - g*((4-3*t^2)/t^3)*(L*t^2)/2 + 3/2*L*(g*((1-t^2)*(4-t^2)/t^3))
      = (4-3*t^2)/t^3*(g1*(1-t^2) - L*t^2*g/2) := by
  subst hf; field_simp; ring

/-- Flux component of the same bulk. -/
theorem rotated_flux (g g1 L t e1 : ℝ) (ht : t ≠ 0)
    (he : e1 = g1*((1-t^2)*(4-t^2)/t^3) + g*((-12/t^4 + 5/t^2 + 1)*(t*L/2))) :
    e1 + 3/2*L*(g*((4-3*t^2)/t^3)) = (4-t^2)/t^3*(g1*(1-t^2) - L*t^2*g/2) := by
  subst he; field_simp; ring

/-- The bulk vector is timelike: the two eigen-channels carry (1-rho)^3 and (1+rho)^3. -/
theorem cone_margin (rho B : ℝ) (h1 : rho < 1) (hB : 0 < B) :
    rho*(3+rho^2)*B < (1+3*rho^2)*B := by
  have : 0 < (1-rho)^3 := pow_pos (by linarith) 3
  nlinarith

theorem cone_factor (rho : ℝ) :
    (1+3*rho^2) - rho*(3+rho^2) = (1-rho)^3 ∧ (1+3*rho^2) + rho*(3+rho^2) = (1+rho)^3 := by
  constructor <;> ring

/-! ### E. Sylvester positivity of the 2x2 physical bulk matrix -/

theorem sylvester (a d : ℝ) (b z w : ℂ) (ha : 0 < a) (hdet : Complex.normSq b < a*d) (h : z ≠ 0 ∨ w ≠ 0) :
    0 < a*Complex.normSq z + 2*(b*w*(starRingEnd ℂ) z).re + d*Complex.normSq w := by
  have key : a*(a*Complex.normSq z + 2*(b*w*(starRingEnd ℂ) z).re + d*Complex.normSq w)
      = Complex.normSq (a*z + b*w) + (a*d - Complex.normSq b)*Complex.normSq w := by
    simp [Complex.normSq_apply]; ring
  have : 0 < a*(a*Complex.normSq z + 2*(b*w*(starRingEnd ℂ) z).re + d*Complex.normSq w) := by
    rw [key]
    by_cases hw : w = 0
    · subst hw
      have hz : z ≠ 0 := by simpa using h
      have h3 : (a:ℂ)*z ≠ 0 := mul_ne_zero (by exact_mod_cast ha.ne') hz
      simpa using Complex.normSq_pos.2 h3
    · have := mul_pos (sub_pos.2 hdet) (Complex.normSq_pos.2 hw)
      have := Complex.normSq_nonneg (a*z + b*w)
      linarith
  exact (mul_pos_iff_of_pos_left ha).1 this

/-- Pull-back of diag(P, 2g') under the invertible map Z -> (u, Du) is positive definite. -/
theorem bulk_positive (P gp : ℝ) (rowA rowB d1 d2 z w : ℂ) (hP : 0 < P) (hg : 0 < gp) (hdet : rowA*d2 - rowB*d1 ≠ 0)
    (h : z ≠ 0 ∨ w ≠ 0) : 0 < P*Complex.normSq (rowA*z+rowB*w) + 2*gp*Complex.normSq (d1*z+d2*w) := by
  by_cases h1 : rowA*z+rowB*w = 0
  · have h2 : d1*z+d2*w ≠ 0 := by
      intro h2
      have e1 : (rowA*d2-rowB*d1)*z = 0 := by linear_combination d2*h1 - rowB*h2
      have e2 : (rowA*d2-rowB*d1)*w = 0 := by linear_combination rowA*h2 - d1*h1
      rcases h with h | h
      · exact h ((mul_eq_zero.1 e1).resolve_left hdet)
      · exact h ((mul_eq_zero.1 e2).resolve_left hdet)
    have := Complex.normSq_pos.2 h2
    have := Complex.normSq_nonneg (rowA*z+rowB*w)
    positivity
  · have := Complex.normSq_pos.2 h1
    have := Complex.normSq_nonneg (d1*z+d2*w)
    positivity

/-- A Hermitian weight with negative determinant takes both signs: no definite conserved energy exists. -/
theorem weight_indefinite (a b d : ℝ) (h : a*d - b^2 < 0) :
    (∃ x y, 0 < a*x^2 + 2*b*x*y + d*y^2) ∧ (∃ x y, a*x^2 + 2*b*x*y + d*y^2 < 0) := by
  by_cases ha : a = 0
  · subst ha
    have hb : b ≠ 0 := by rintro rfl; simp at h
    have e1 : 0*((1-d)/(2*b))^2 + 2*b*((1-d)/(2*b))*1 + d*1^2 = 1 := by field_simp; ring
    have e2 : 0*((-1-d)/(2*b))^2 + 2*b*((-1-d)/(2*b))*1 + d*1^2 = -1 := by field_simp; ring
    exact ⟨⟨(1-d)/(2*b), 1, by rw [e1]; norm_num⟩, ⟨(-1-d)/(2*b), 1, by rw [e2]; norm_num⟩⟩
  · have e : a*(-b)^2 + 2*b*(-b)*a + d*a^2 = a*(a*d-b^2) := by ring
    rcases lt_or_gt_of_ne ha with h1 | h1
    · exact ⟨⟨-b, a, by rw [e]; exact mul_pos_of_neg_of_neg h1 h⟩, ⟨1, 0, by simpa using h1⟩⟩
    · exact ⟨⟨1, 0, by simpa using h1⟩, ⟨-b, a, by rw [e]; exact mul_neg_of_pos_of_neg h1 h⟩⟩

/-! ### F. Energy identity, absorption, boundary fluxes -/

/-- Morawetz identity for u'' + W u = F with a real potential (apply to real and imaginary parts). -/
theorem morawetz (g g1 g2 u v W : ℝ → ℝ) (g3 W1 F s : ℝ) (hg : HasDerivAt g (g1 s) s) (hg1 : HasDerivAt g1 (g2 s) s)
    (hg2 : HasDerivAt g2 g3 s) (hu : HasDerivAt u (v s) s) (hv : HasDerivAt v (-(W s)*u s + F) s)
    (hW : HasDerivAt W W1 s) :
    HasDerivAt (fun x => g x*(v x*v x) + g x*W x*(u x*u x) + g1 x*(u x*v x) - 1/2*(g2 x*(u x*u x)))
      (2*g1 s*(v s)^2 + (g s*W1 - 1/2*g3)*(u s)^2 + F*(2*g s*v s + g1 s*u s)) s := by
  have := (((hg.mul (hv.mul hv)).add ((hg.mul hW).mul (hu.mul hu))).add (hg1.mul (hu.mul hv))).sub
    ((hg2.mul (hu.mul hu)).const_mul (1/2))
  convert this using 1
  simp only [Pi.mul_apply]; ring

/-- Uncertainty step: (w x u^2)' >= w u^2 - v^2 - w^2 x^2 u^2. -/
theorem uncertainty (w x u v : ℝ) : w*u^2 - v^2 - w^2*x^2*u^2 ≤ w*u^2 + 2*w*x*u*v := by nlinarith [sq_nonneg (v + w*x*u)]

/-- An O(w) error vanishing at the trapped radius is absorbed up to O(1). -/
theorem absorb (k C w x : ℝ) (hk : 0 < k) : k/2*(w*x)^2 - C^2/(2*k) ≤ k*(w*x)^2 - C*(w*x) := by
  have e : k*(w*x)^2 - C*(w*x) - (k/2*(w*x)^2 - C^2/(2*k)) = (k*(w*x) - C)^2/(2*k) := by field_simp; ring
  have : 0 ≤ (k*(w*x) - C)^2/(2*k) := by positivity
  linarith

/-- Adding a multiple of the conserved flux makes both boundary terms nonpositive. -/
theorem boundary_absorbed (cO cT K O2 T2 : ℝ) (hO : cO ≤ K) (hT : cT ≤ K) (h1 : 0 ≤ O2) (h2 : 0 ≤ T2) :
    cO*O2 + cT*T2 - K*(O2 + T2) ≤ 0 := by nlinarith [mul_nonneg (sub_nonneg.2 hO) h1, mul_nonneg (sub_nonneg.2 hT) h2]

/-- Both physical fluxes are controlled by the source: no superradiant sign at m = 0. -/
theorem fluxes_bounded (O2 T2 src : ℝ) (h1 : 0 ≤ O2) (h2 : 0 ≤ T2) (h : O2 + T2 = src) : O2 ≤ src ∧ T2 ≤ src := by
  constructor <;> linarith

end AxisFactors
