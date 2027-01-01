import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/- Algebraic implications of the response coefficients. Real variables are
   dimensionless. The cubic octupoles below are logarithmic slopes. -/
noncomputable section
namespace Weyl

def E (x y : ℝ) := 28*x + 1008/25*y
def B (x y z : ℝ) := -20*x - 432/25*y + 96/5*z
def P (y : ℝ) := 1584*y
def Q (y z : ℝ) := -6672/7*y + 4128/7*z
def Lp (x : ℝ) := -960*x
def Lm (x : ℝ) := 4800/7*x
def sh (x y : ℝ) := -20/729*x - 832/19683*y
def ph (x y : ℝ) := -16/81*x - 2816/6561*y
def temp (x y : ℝ) := x/8+y/2
def entropy (x y : ℝ) := x/8+y/4
def spin (x y z : ℝ) := -x/7 + 152/5*y + 148/5*z
variable (x y z : ℝ)

theorem electric_eq : E x y = 28*(x + 36/25*y) := by unfold E; ring
theorem magnetic_eq : B x y z = (96/5)*(z - 9/10*y - 25/24*x) := by unfold B; ring
theorem oct_eq : Q y z = 48/7*(86*z-139*y) := by unfold Q; ring
theorem oct_e_ratio : 7*P y = 275*E 0 y := by unfold P E; ring
theorem oct_b_relation : 21*Q y z - 645*B 0 y z + 220*E 0 y = 0 := by unfold Q B E; ring
theorem electric_positive (hy : 0 < y) : 0 < E 0 y := by unfold E; linarith
theorem electric_oct_positive (hy : 0 < y) : 0 < P y := by unfold P; linarith
theorem b_zero : B 0 y z = 0 ↔ 10*z = 9*y := by unfold B; constructor <;> intro h <;> linarith
theorem q_zero : Q y z = 0 ↔ 86*z = 139*y := by unfold Q; constructor <;> intro h <;> linarith
theorem b_pos : 0 < B 0 y z ↔ 9*y < 10*z := by unfold B; constructor <;> intro h <;> linarith
theorem q_pos : 0 < Q y z ↔ 139*y < 86*z := by unfold Q; constructor <;> intro h <;> linarith
theorem b_neg : B 0 y z < 0 ↔ 10*z < 9*y := by unfold B; constructor <;> intro h <;> linarith
theorem q_neg : Q y z < 0 ↔ 86*z < 139*y := by unfold Q; constructor <;> intro h <;> linarith
theorem b_lower (hz : 0 < z) : -3 * E 0 y < 7 * B 0 y z := by unfold E B; linarith
theorem q_lower (hz : 0 < z) : -6672 * P y < 11088 * Q y z := by unfold P Q; linarith
theorem b_nonpos_forces_q_neg (hy : 0 < y) (h : B 0 y z ≤ 0) : Q y z < 0 := by
  unfold B at h; unfold Q; linarith
theorem q_nonneg_forces_b_pos (hy : 0 < y) (h : 0 ≤ Q y z) : 0 < B 0 y z := by
  unfold Q at h; unfold B; linarith
theorem magnetic_pair_ne (hy : 0 < y) : ¬ (B 0 y z = 0 ∧ Q y z = 0) := by
  rintro ⟨hb,hq⟩
  exact (b_nonpos_forces_q_neg y z hy hb.le).ne hq
theorem mixed_ray (hy : 0 < y) : 0 < B 0 y y ∧ Q y y < 0 := by unfold B Q; constructor <;> linarith
theorem negative_ray (hy : 0 < y) : B 0 y (y/2) < 0 ∧ Q y (y/2) < 0 := by
  unfold B Q; constructor <;> linarith
theorem positive_ray (hy : 0 < y) : 0 < B 0 y (2*y) ∧ 0 < Q y (2*y) := by
  unfold B Q; constructor <;> linarith
theorem dual_recover : 5 * (3*E 0 y + 7*B 0 y z) = 672*z := by unfold E B; ring
theorem cubic_direction : 5*E x 0 + 7*B x 0 0 = 0 := by unfold E B; ring
theorem combined_identity : 5*E x y + 7*B x y z = 2016/25*y + 672/5*z := by unfold E B; ring
theorem combined_strict (hy : 0 < y) (hz : 0 < z) : 0 < 5*E x y + 7*B x y z := by
  rw [combined_identity]; linarith
theorem no_joint_nonpositive (hy : 0 < y) (hz : 0 < z) : 0 < E x y ∨ 0 < B x y z := by
  by_cases h : 0 < E x y
  · exact Or.inl h
  · right; linarith [combined_strict x y z hy hz]
theorem e_cancel : E x y = 0 ↔ 25*x = -36*y := by unfold E; constructor <;> intro h <;> linarith
theorem b_cancel : B x y z = 0 ↔ 120*z = 125*x + 108*y := by unfold B; constructor <;> intro h <;> linarith
theorem no_quad_identity (u v : ℝ)
    (h : ∀ a b : ℝ, 0 < a → 0 < b → u*E 0 a + v*B 0 a b = 0) : u=0 ∧ v=0 := by
  have h1 := h 1 1 (by norm_num) (by norm_num)
  have h2 := h 1 2 (by norm_num) (by norm_num)
  unfold E B at h1 h2
  constructor <;> linarith
theorem log_invariant : 5*Lp x + 7*Lm x = 0 := by unfold Lp Lm; ring
theorem logs_nonzero (hx : x ≠ 0) : Lp x ≠ 0 ∧ Lm x ≠ 0 := by
  unfold Lp Lm; constructor <;> intro h <;> apply hx <;> linarith
theorem scale_invariant (a b t : ℝ) :
    5*(a+t*Lp x)+7*(b+t*Lm x) = 5*a+7*b := by unfold Lp Lm; ring
theorem scale_dependence (hx : x ≠ 0) (a t u : ℝ) (h : a+t*Lp x=a+u*Lp x) : t=u := by
  exact mul_right_cancel₀ (logs_nonzero x hx).1 (add_left_cancel h)
theorem ckms_B : B 0 (-y) (-4*z) = 432/25*y-384/5*z := by unfold B; ring
theorem ckms_E : E 0 (-y) = -1008/25*y := by unfold E; ring
theorem rw2 : (3/8)*B x y z = -15/2*x-162/25*y+36/5*z := by unfold B; ring
theorem rw3 : (5/96)*Q y z = -695/14*y+215/7*z := by unfold Q; ring
theorem raw_subtraction : (87/4 - 45/4 : ℝ) = 3/8*E 1 0 := by norm_num [E]
theorem electric_edge (t : ℝ) : 720*(t*(t+1)-6) = (-360*(t+3))*(4-2*t) := by ring

theorem shadow_sign (hy : 0 < y) : sh 0 y < 0 := by unfold sh; linarith
theorem orbit_sign (hy : 0 < y) : ph 0 y < 0 := by unfold ph; linarith
theorem conformal_orbit : ph x y - 4/81*x = -20/81*x - 2816/6561*y := by unfold ph; ring
theorem shadow_zero : sh x y = 0 ↔ 135*x = -208*y := by unfold sh; constructor <;> intro h <;> linarith
theorem optical_love (hy : 0 < y) : E x y + 5103/5*sh x y < 0 := by unfold E sh; linarith
theorem shadow_cancellation_cost (hy : 0 < y) (h : 0 ≤ sh x y) : E x y < 0 := by
  linarith [optical_love x y hy]
theorem tidal_cancellation_cost (hy : 0 < y) (h : 0 ≤ E x y) : sh x y < 0 := by
  linarith [optical_love x y hy]
theorem shadow_blind_ray : sh (-208/135*y) y = 0 := by unfold sh; ring
theorem temp_positive (hy : 0 < y) : 0 < temp 0 y := by unfold temp; linarith
theorem entropy_positive (hy : 0 < y) : 0 < entropy 0 y := by unfold entropy; linarith
theorem thermo_diff : temp x y - entropy x y = y/4 := by unfold temp entropy; ring
theorem thermo_order (hy : 0 < y) : entropy x y < temp x y := by unfold temp entropy; linarith
theorem thermal_inversion : 16*entropy x y - 8*temp x y = x := by unfold temp entropy; ring
theorem spin_positive (hy : 0 < y) (hz : 0 < z) : 0 < spin 0 y z := by unfold spin; linarith
theorem extremal_inversion : spin x y z = -2*(x/14-76/5*y-74/5*z) := by unfold spin; ring
theorem spin_zero : spin x y z = 0 ↔ 5*x=1064*y+1036*z := by unfold spin; constructor <;> intro h <;> linarith
theorem spin_shadow (hy : 0 < y) (hz : 0 < z) (h : 0 ≤ sh x y) : 0 < spin x y z := by
  unfold sh at h; unfold spin; linarith
theorem spin_temp (hy : 0 < y) (hz : 0 < z) (h : spin x y z ≤ 0) : 0 < temp x y := by
  unfold spin at h; unfold temp; linarith

/- The two splitting columns are complex numbers represented by their real pairs. -/
def det (a b c d : ℝ) := a*d-b*c
theorem eliminate (a b c d u v : ℝ) (h : a*x+c*y=u) (k : b*x+d*y=v) :
    det a b c d*x = d*u-c*v := by rw [← h, ← k]; unfold det; ring
theorem split_injective (a b c d : ℝ) (hn : det a b c d ≠ 0)
    (h : a*y+c*z=0) (k : b*y+d*z=0) : y=0 ∧ z=0 := by
  have e : det a b c d*y=0 := by rw [eliminate y z a b c d 0 0 h k]; ring
  have f : det a b c d*z=0 := by
    calc
      _ = a*(b*y+d*z)-b*(a*y+c*z) := by unfold det; ring
      _ = 0 := by rw [h,k]; ring
  exact ⟨(mul_eq_zero.mp e).resolve_left hn,(mul_eq_zero.mp f).resolve_left hn⟩
theorem split_forced (a b c d : ℝ) (hn : det a b c d ≠ 0) (hy : 0 < y) :
    a*y+c*z ≠ 0 ∨ b*y+d*z ≠ 0 := by
  by_cases h : a*y+c*z=0
  · exact Or.inr (fun k => hy.ne (split_injective y z a b c d hn h k).1.symm)
  · exact Or.inl h
theorem split_cramer (a b c d u v : ℝ) (h : u*x+a*y+c*z=0) (k : v*x+b*y+d*z=0) :
    det a b c d*y = (c*v-d*u)*x := by
  calc
    _ = d*(u*x+a*y+c*z)-c*(v*x+b*y+d*z)+(c*v-d*u)*x := by unfold det; ring
    _ = _ := by rw [h,k]; ring
theorem incompatible_tunings (p q : ℝ) (hp : 0 < p) (hq : q < 0)
    (h : y=p*x) (k : y=q*x) : x=0 ∧ y=0 := by
  have d : (p-q)*x=0 := by rw [sub_mul, ← h, ← k]; ring
  have hx := (mul_eq_zero.mp d).resolve_left (by linarith)
  exact ⟨hx,by rw [h,hx]; ring⟩

#print axioms electric_eq
#print axioms magnetic_eq
#print axioms oct_eq
#print axioms oct_e_ratio
#print axioms oct_b_relation
#print axioms electric_positive
#print axioms electric_oct_positive
#print axioms b_zero
#print axioms q_zero
#print axioms b_pos
#print axioms q_pos
#print axioms b_neg
#print axioms q_neg
#print axioms b_lower
#print axioms q_lower
#print axioms b_nonpos_forces_q_neg
#print axioms q_nonneg_forces_b_pos
#print axioms magnetic_pair_ne
#print axioms mixed_ray
#print axioms negative_ray
#print axioms positive_ray
#print axioms dual_recover
#print axioms cubic_direction
#print axioms combined_identity
#print axioms combined_strict
#print axioms no_joint_nonpositive
#print axioms e_cancel
#print axioms b_cancel
#print axioms no_quad_identity
#print axioms log_invariant
#print axioms logs_nonzero
#print axioms scale_invariant
#print axioms scale_dependence
#print axioms ckms_B
#print axioms ckms_E
#print axioms rw2
#print axioms rw3
#print axioms raw_subtraction
#print axioms electric_edge
#print axioms shadow_sign
#print axioms orbit_sign
#print axioms conformal_orbit
#print axioms shadow_zero
#print axioms optical_love
#print axioms shadow_cancellation_cost
#print axioms tidal_cancellation_cost
#print axioms shadow_blind_ray
#print axioms temp_positive
#print axioms entropy_positive
#print axioms thermo_diff
#print axioms thermo_order
#print axioms thermal_inversion
#print axioms spin_positive
#print axioms extremal_inversion
#print axioms spin_zero
#print axioms spin_shadow
#print axioms spin_temp
#print axioms eliminate
#print axioms split_injective
#print axioms split_forced
#print axioms split_cramer
#print axioms incompatible_tunings
end Weyl
