import KdsAll.Geometry
import KdsAll.Comparisons

/-! Connect the physical residues and sharp frequency window to the
dimensionless variables used by the integer charts of §4. -/
noncomputable section
namespace KdsAll.Geometry
variable {x c ω p : ℝ}

theorem Triangle.J_eq (t : Triangle x c) :
    Charts.J x c / W x c = (4*Z x c-1)/n x c := by
  have := t.W_pos
  have := t.N_pos
  rw [t.Z_eq]
  unfold n
  field_simp
  unfold Charts.J Charts.d N d
  ring

namespace Window
variable (w : Window x c ω p)
include w

theorem chart :
    Charts.Window x c (h x c) (X x c) (W x c) (a x c) (a x c*ω/p) := by
  have t := w.toTriangle
  have ha := t.a_pos w.rotating
  have h1 := (div_lt_iff₀ t.DMinus_pos).mp w.frequency_bounds.2.1
  have h2 := (lt_div_iff₀ (add_pos_of_pos_of_nonneg zero_lt_one t.h_nn)).mp
    w.frequency_bounds.2.2.1
  exact ⟨t.x0,t.x1,t.c1,ha,t.a_sq,t.W_eq,t.hW,rfl,div_pos (mul_pos ha w.ω_pos) w.prograde,
    h1.le,h2.le⟩

theorem f_eq :
    Charts.f x c (h x c) (X x c) (W x c) (a x c) (a x c*ω/p) =
      ξ x c (-d x c) ω p/p := by
  have t := w.toTriangle
  have := t.a_pos w.rotating
  have := t.W_pos
  have := t.d_pos
  have := t.x0
  have := t.c0
  have := w.prograde
  unfold Charts.f Charts.den ξ res
  simp only [show Charts.d = d by rfl, D'_neg]
  field_simp
  rw [← t.a_sq]
  ring

set_option maxHeartbeats 1300000 in
theorem G_eq :
    Charts.G x c (h x c) (X x c) (a x c) (a x c*ω/p) =
      ξ x c x ω p/p/n x c + δ x c/n x c*(A x c ω p/p) := by
  have t := w.toTriangle
  have := t.a_pos w.rotating
  have := t.W_pos
  have := t.N_pos
  have := t.d_pos
  have := t.x0
  have := t.c0
  have := w.prograde
  have := sub_pos.mpr t.x1
  have := sub_pos.mpr t.c1
  have := sub_pos.mpr (lt_trans t.x1 t.c1)
  unfold Charts.G Charts.F Charts.E₀ A ξ
  rw [t.res_A]
  unfold n δ res
  simp only [show Charts.d = d by rfl, D'_x]
  field_simp
  unfold N DMinus d
  rw [← t.a_sq]
  ring

end Window

/-- The example in §1 lies beyond unit dimensionless angular momentum.
The only geometric hypotheses used by the sign proofs are the root inequalities. -/
theorem ultraspinning :
    Triangle (9/10) 2 ∧ 1 < a (9/10) 2 / M (9/10) 2 := by
  have t : Triangle (9/10) 2 := by constructor <;> norm_num
  have hw : 11 < W (9/10) 2 := by
    have h1 := t.W_eq
    have h2 := t.hW
    norm_num [D₀,d] at h1 h2
    by_contra! h3
    linarith only [h1,h2,h3,mul_le_mul_of_nonneg_left h3 t.h_nn]
  have hM : 0 < M (9/10) 2 := by unfold M; positivity
  refine ⟨t, (one_lt_div hM).mpr ?_⟩
  apply lt_of_pow_lt_pow_left₀ 2 (t.a_pos (by norm_num)).le
  rw [t.a_sq]
  unfold M h d
  field_simp
  linarith only [hw]

end KdsAll.Geometry
