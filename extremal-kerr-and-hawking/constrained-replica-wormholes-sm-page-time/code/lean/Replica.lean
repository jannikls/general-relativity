import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace Replica

-- Trace of the free-end index form on three parallel normal fields.
theorem index_obstruction {I₁ I₂ I₃ H₁ H₂ J : ℝ}
    (i₁ : 0 ≤ I₁) (i₂ : 0 ≤ I₂) (i₃ : 0 ≤ I₃)
    (trace : I₁ + I₂ + I₃ = -H₁ - H₂ - J) (h₁ : 0 < H₁) (h₂ : 0 < H₂) :
    J < 0 := by
  linarith

theorem vacuum_no_go {I₁ I₂ I₃ H₁ H₂ J : ℝ}
    (i₁ : 0 ≤ I₁) (i₂ : 0 ≤ I₂) (i₃ : 0 ≤ I₃)
    (trace : I₁ + I₂ + I₃ = -H₁ - H₂ - J) (h₁ : 0 < H₁) (h₂ : 0 < H₂)
    (vac : J = 0) : False := by
  have neg := index_obstruction i₁ i₂ i₃ trace h₁ h₂
  linarith

theorem split_growth {c A : ℝ} (hc : 0 < c)
    (bound : ∀ R : ℝ, 1 ≤ R → c*R^3 ≤ A*R) : False := by
  obtain ⟨R,hR,h⟩ : ∃ R : ℝ, 1 ≤ R ∧ A < c*R := by
    refine ⟨max 1 (A/c+1), le_max_left _ _, ?_⟩
    rw [mul_comm, ← div_lt_iff₀ hc]
    exact lt_of_lt_of_le (by linarith : A/c < A/c+1) (le_max_right _ _)
  have hh : R ≤ R^2 := by nlinarith
  have strict := mul_lt_mul_of_pos_right (lt_of_lt_of_le h (mul_le_mul_of_nonneg_left hh hc.le))
    (show 0 < R by linarith)
  nlinarith [bound R hR]

theorem flare_out {a acc ric : ℝ} (ha : 0 < a) (h : 0 < acc)
    (eq : a * ric = -3 * acc) : ric < 0 := by
  by_contra! h'
  nlinarith [mul_nonneg ha.le h']

theorem magnetic_obstruction {z₁ z₂ : ℝ} (left : z₁ < 0) (right : 0 < z₂)
    (firstIntegral : z₁ = z₂) : False := by
  linarith

-- b is the area radius, d the normalized three-volume, Q the magnetic length.
def action (Q d b : ℝ) : ℝ := b + Q^2/b + d^2/b^3

theorem action_derivative (Q d : ℝ) {b : ℝ} (hb : 0 < b) :
    HasDerivAt (action Q d) (1 - Q^2/b^2 - 3*d^2/b^4) b := by
  have h := ((hasDerivAt_id' b).add ((hasDerivAt_const b (Q^2)).div
    (hasDerivAt_id' b) hb.ne')).add ((hasDerivAt_const b (d^2)).div
    ((hasDerivAt_id' b).pow 3) (pow_ne_zero _ hb.ne'))
  convert h using 1
  · rfl
  simp only [Pi.pow_apply]
  field_simp
  ring

theorem stationary_iff {Q d b : ℝ} (hb : 0 < b) :
    deriv (action Q d) b = 0 ↔ b^4 = Q^2*b^2 + 3*d^2 := by
  rw [(action_derivative Q d hb).deriv]
  field_simp
  constructor <;> intro h <;> linarith

theorem stationary_unique {b c Q d : ℝ} (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (u : deriv (action Q d) b = 0) (v : deriv (action Q d) c = 0) :
    b = c := by
  rw [stationary_iff hb] at u
  rw [stationary_iff hc] at v
  have t : 0 < b^2 * (b^2-Q^2) := by nlinarith [sq_pos_of_pos hd]
  have s : 0 < b^2-Q^2 := pos_of_mul_pos_right t (sq_nonneg _)
  have e : (b-c)*(b+c)*(b^2-Q^2+c^2) = 0 := by linarith
  have f := (mul_eq_zero.mp e).resolve_right (by positivity)
  exact sub_eq_zero.mp ((mul_eq_zero.mp f).resolve_right (by positivity))

theorem shell_action {b Q d : ℝ} (hb : 0 < b) (h : deriv (action Q d) b = 0) :
    action Q d b = (4*b + 2*Q^2/b)/3 := by
  rw [stationary_iff hb] at h
  unfold action
  field_simp
  linarith

theorem released_slope {b Q : ℝ} (hb : 0 < b) (h : Q^2 < b^2) :
    0 < 4/3 - 2*Q^2/(3*b^2) := by
  field_simp
  nlinarith

theorem renyi_exchange {A B S D C : ℝ} (h : 0 < B) (a : A = C*B)
    (d : D = S/B) : A < S ↔ C < D := by
  rw [d,lt_div_iff₀ h,a]

theorem swap_weights (I₁ I₂ Wc Wd : ℝ) :
    Real.exp (-(I₂ - 2*I₁ + Wc)) > Real.exp (-Wd) ↔ I₂ - 2*I₁ < Wd - Wc := by
  rw [gt_iff_lt,Real.exp_lt_exp]
  constructor <;> intro h <;> linarith

theorem crossover {k C y : ℝ} (hk : 0 < k) (hc : 0 < C) :
    C*y < k*(1-y) ↔ y < k/(k+C) := by
  rw [lt_div_iff₀ (by positivity : 0 < k+C)]
  constructor <;> intro h <;> nlinarith

theorem page_exclusion {x s : ℝ} (hx : 0 < x)
    (stable : 4 ≤ 3*x^2) (budget : s ≤ 1) : 3 < 16*x/3 - 2 - s := by
  have h : 9/8 < x := by
    by_contra! h'
    nlinarith
  linarith

theorem threshold {x : ℝ} (hx : 0 < x) (stable : 4 ≤ 3*x^2) :
    4 < 16*x/3 - 2 := by
  by_contra! h
  nlinarith

theorem exchange_unstable {x : ℝ} (equalCost : 16*x/3 - 2 = 1) :
    3*x^2/4 - 1 < 0 := by
  have h : x = 9/16 := by linarith
  rw [h]
  norm_num

theorem gs_positive {L u : ℝ} (h : 8 ≤ L) (hu : u ≤ 1) :
    4 ≤ 2*(L-3) - 6*u := by
  linarith

theorem eft_margin {cost gain shift : ℝ} (gap : 3 < cost - gain)
    (h : |shift| ≤ 3) : gain < cost + shift := by
  linarith [(abs_le.mp h).1]


-- Shape modes on S^1 x S^2. L is the angular eigenvalue.
theorem angular_gap {L y w : ℝ} (hl : 2 ≤ L) (hy : 0 ≤ y) (hw : 0 ≤ w) :
    1 ≤ L + 2*y - 1 + w := by
  linarith

theorem neutral_shape {x j : ℝ} (hj : 1 ≤ j) (stable : 4 ≤ 3*x^2) :
    0 ≤ 3*x^2*j^2/4 - 1 := by
  have h : 1 ≤ j^2 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr h)]

theorem volume_hessian {Q d b : ℝ} (hb : 0 < b) (h : deriv (action Q d) b = 0) :
    2*Q^2/b^3 + 12*d^2/b^5 = (4-2*Q^2/b^2)/b := by
  rw [stationary_iff hb] at h
  field_simp
  linarith

theorem charge_monotone {Q b : ℝ} (hb : 0 < b) (h : Q < b) :
    2*Q < (4*b + 2*Q^2/b)/3 := by
  field_simp
  nlinarith [mul_pos (sub_pos.mpr h) (show 0 < 2*b-Q by linarith)]

theorem smooth_constraint {C H : ℝ} (hc : 0 < C) (h : 0 < H) :
    deriv (fun v : ℝ => H/v) C = -H/C^2 ∧ -H/C^2 < 0 := by
  constructor
  · simp
  · exact div_neg_of_neg_of_pos (neg_neg_of_pos h) (by positivity)

-- The logarithmic derivative w=p*y'/y obeys w'=V-w^2/p.
theorem picone {p w dw V u du : ℝ} (hp : 0 < p) (e : dw = V - w^2/p) :
    p*du^2 + V*u^2 - (dw*u^2 + 2*w*u*du) = p*(du-w*u/p)^2 := by
  rw [e]
  field_simp
  ring

theorem gpy_sign {c k : ℝ} (hk : 0 < k) :
    -k * (1-c*k) < 0 ↔ c*k < 1 := by
  rw [neg_mul, neg_lt_zero, mul_pos_iff_of_pos_left hk, sub_pos]

theorem no_core_annulus {A L M k j : ℝ} (ha : 0 < A) (hl : 0 < L)
    (hm : 0 < M) (hk : k < 0) (hj : j < 0) :
    -A + k*L + j*M < 0 := by
  nlinarith [mul_neg_of_neg_of_pos hk hl, mul_neg_of_neg_of_pos hj hm]


-- Simultaneous perturbation of a single admissible mode and the normalized action.
theorem robust_exclusion {x a s e : ℝ} (hx : 0 < x)
    (mode : 0 ≤ 3*x^2/4 - 1 + a) (ha : a ≤ 1/2)
    (gain : s ≤ 1) (cost : -1 ≤ e) : 1/3 < 16*x/3 - 2 + e - s := by
  have h : 13/16 < x := by
    by_contra! h'
    nlinarith
  linarith

theorem released_obstruction {x : ℝ} {w : ℝ → ℝ}
    (h : DifferentiableAt ℝ w x) (hw : -16/3 < deriv w x) :
    0 < deriv (fun z : ℝ => 16*z/3 - 2 + w z) x := by
  have h₁ := ((((hasDerivAt_id' x).const_mul (16:ℝ)).div_const 3).sub_const 2).add h.hasDerivAt
  have h₂ : HasDerivAt (fun z : ℝ => 16*z/3 - 2 + w z) (16*1/3 + deriv w x) x := h₁
  rw [h₂.deriv]
  linarith

theorem forced_index {x : ℝ} (lo : 2/5 < x) (hi : x < 1/2) :
    3*x^2*2^2/4-1 < 0 ∧ 0 < 3*x^2*3^2/4-1 := by
  constructor <;> nlinarith

theorem gs_gap {L u : ℝ} (h : 8 ≤ L) (hu : 0 ≤ u) (hv : u ≤ 1) :
    L/7 ≤ L*((L-3)-3*u)/((L-3)+9*u) := by
  rw [le_div_iff₀ (by linarith : 0 < (L-3)+9*u)]
  have hs : 0 ≤ L-3-5*u := by linarith
  nlinarith [mul_nonneg (show 0 ≤ L by linarith) hs]

end Replica
