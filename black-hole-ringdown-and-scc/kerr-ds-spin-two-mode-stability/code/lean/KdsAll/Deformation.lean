import KdsAll.Geometry

/-! §4, fixed-geometry deformation of the real frequency pencils.
The same normalized angular vector defines L₀, k₁, k₂ at all arguments. -/
noncomputable section
namespace KdsAll.Geometry
variable {x c Ω m τ : ℝ}

def angular (x c L₀ k₁ k₂ τ ω : ℝ) :=
  L₀ + k₁*τ*a x c*ω + k₂*h x c*ω^2

def physicalV (x c ω p L y : ℝ) :=
  U x c ω p/y + n x c*L + Z x c + 1 - 3*y

def zeroPart (x c L₀ y : ℝ) := n x c*L₀ + Z x c + 1 - 3*y

def bendMin (x c ω p L : ℝ) := -physicalV x c ω p L (Z x c)/(2*A x c ω p*Q x c ω p)

theorem Triangle.static_margin (t : Triangle x c) :
    4*(1+d x c)*(c-x) < W x c*(5-α x c) := by
  have ha : α x c * W x c = h x c := div_mul_cancel₀ _ t.W_pos.ne'
  have hu : 4*(1+d x c)*(c-x) < 5*D₀ x c := by
    unfold D₀ d
    linarith only [sq_nonneg (2*c-3), t.x0, sq_nonneg x, mul_nonneg t.x0 t.c0.le]
  linarith only [ha, hu, t.W_eq, t.h_nn]

theorem Triangle.zero_margin (t : Triangle x c) {L₀ y : ℝ}
    (hL : 5-α x c ≤ L₀) (hy : y ≤ Z x c) :
    2*Z x c < zeroPart x c L₀ y := by
  have h : 4*Z x c < n x c * L₀ := by
    rw [t.Z_eq, n, ← mul_div_assoc, div_mul_eq_mul_div, div_lt_div_iff_of_pos_right t.N_pos]
    linarith only [t.static_margin, mul_le_mul_of_nonneg_left hL t.W_pos.le]
  unfold zeroPart
  linarith only [h,hy]

theorem ξ_scale (r : ℝ) :
    ξ x c r (τ*Ω) (τ*m) = τ*ξ x c r Ω m := by unfold ξ res; ring

theorem A_scale : A x c (τ*Ω) (τ*m) = τ*A x c Ω m := by
  unfold A
  rw [ξ_scale, ξ_scale]
  ring

theorem B_scale : B x c (τ*Ω) (τ*m) = τ*B x c Ω m := by
  unfold B
  rw [ξ_scale, ξ_scale]
  ring

theorem Q_scale : Q x c (τ*Ω) (τ*m) = τ*Q x c Ω m := by
  unfold Q
  rw [A_scale, B_scale]
  ring

theorem U_scale : U x c (τ*Ω) (τ*m) = τ^2*U x c Ω m := by
  unfold U
  rw [ξ_scale, ξ_scale]
  ring

theorem o_scale (ht : 0 < τ) : o x c (τ*Ω) (τ*m) = o x c Ω m := by
  unfold o
  rw [A_scale, B_scale, Q_scale, ← mul_sub, mul_left_comm, mul_div_mul_left _ _ ht.ne']

theorem gamma_scale (ht : 0 < τ) :
    U x c (τ*Ω) (τ*m) / Q x c (τ*Ω) (τ*m) ^ 2 = U x c Ω m / Q x c Ω m ^ 2 := by
  rw [U_scale, Q_scale, mul_pow, mul_div_mul_left _ _ (pow_pos ht 2).ne']

theorem angular_interpolate (L₀ k₁ k₂ : ℝ) :
    angular x c L₀ k₁ k₂ τ (τ*Ω) =
    τ^2*angular x c L₀ k₁ k₂ 1 Ω + (1-τ^2)*L₀ := by unfold angular; ring

theorem V_interpolate (L₀ k₁ k₂ y : ℝ) :
    physicalV x c (τ*Ω) (τ*m) (angular x c L₀ k₁ k₂ τ (τ*Ω)) y =
      τ^2*physicalV x c Ω m (angular x c L₀ k₁ k₂ 1 Ω) y + (1-τ^2)*zeroPart x c L₀ y := by
  unfold physicalV zeroPart
  rw [U_scale, angular_interpolate]
  ring

namespace Window
variable (w : Window x c Ω m)
include w

theorem scale (ht : 0 < τ) : Window x c (τ*Ω) (τ*m) := by
  refine ⟨w.toTriangle, w.rotating, mul_pos ht w.prograde, ?_, ?_⟩
  · rw [mul_assoc]
    exact mul_lt_mul_of_pos_left w.lower ht
  · rw [mul_assoc]
    exact mul_lt_mul_of_pos_left w.upper ht

theorem left_deform {L₀ k₁ k₂ : ℝ} (ht : 0 < τ) (ht' : τ ≤ 1) (hL : 5-α x c ≤ L₀)
    (hl : U x c Ω m/(2*o x c Ω m)+2*Z x c ≤ physicalV x c Ω m (angular x c L₀ k₁ k₂ 1 Ω) (o x c Ω m)) :
    U x c (τ*Ω) (τ*m)/(2*o x c (τ*Ω) (τ*m))+2*Z x c ≤
      physicalV x c (τ*Ω) (τ*m) (angular x c L₀ k₁ k₂ τ (τ*Ω)) (o x c (τ*Ω) (τ*m)) := by
  rw [o_scale ht, V_interpolate, U_scale, mul_div_assoc]
  have hτ : 0 ≤ 1-τ^2 := by nlinarith
  linarith only [mul_le_mul_of_nonneg_left hl (sq_nonneg τ),
    mul_le_mul_of_nonneg_left (w.toTriangle.zero_margin hL w.o_bounds.2.le).le hτ]

theorem bend_deform {L₀ k₁ k₂ : ℝ} (ht : 0 < τ) (ht' : τ ≤ 1) (hL : 5-α x c ≤ L₀) :
    bendMin x c (τ*Ω) (τ*m) (angular x c L₀ k₁ k₂ τ (τ*Ω)) ≤
      bendMin x c Ω m (angular x c L₀ k₁ k₂ 1 Ω) := by
  have hτ : 0 ≤ 1-τ^2 := by nlinarith
  have hz : 0 < zeroPart x c L₀ (Z x c) :=
    lt_trans (by linarith [w.toTriangle.Z_gt]) (w.toTriangle.zero_margin hL le_rfl)
  have := w.A_pos
  have := w.Q_pos
  unfold bendMin
  rw [V_interpolate, A_scale, Q_scale]
  field_simp
  linarith only [mul_nonneg hτ hz.le]

theorem plain_deform {L₀ k₁ k₂ : ℝ} (ht : 0 < τ) (ht' : τ ≤ 1) (hL : 5-α x c ≤ L₀)
    (hpos : 0 < physicalV x c Ω m (angular x c L₀ k₁ k₂ 1 Ω) (Z x c)) :
    0 < physicalV x c (τ*Ω) (τ*m) (angular x c L₀ k₁ k₂ τ (τ*Ω)) (Z x c) := by
  have hτ : 0 ≤ 1-τ^2 := by nlinarith
  have hz : 0 < zeroPart x c L₀ (Z x c) :=
    lt_trans (by linarith [w.toTriangle.Z_gt]) (w.toTriangle.zero_margin hL le_rfl)
  rw [V_interpolate]
  exact add_pos_of_pos_of_nonneg (mul_pos (pow_pos ht 2) hpos) (mul_nonneg hτ hz.le)

end Window
end KdsAll.Geometry
