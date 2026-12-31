import Mesh
open MeasureTheory Set Finset
noncomputable section
namespace Ghost
set_option maxHeartbeats 600000
def K (z s : ℝ) := z / (s+z)
def D (P N : Measure ℝ) (z : ℝ) := 1 + (∫ s, K z s ∂P) - ∫ s, K z s ∂N
def J (a : ℝ) (j : ℕ) (s : ℝ) := K a s * R (2*a) s j
def T (a : ℝ) (M : Measure ℝ) (j : ℕ) := ∫ s, J a j s ∂M
def U (a : ℝ) (P N : Measure ℝ) (j : ℕ) := T a N j - T a P j
def denom (j : ℕ) : ℝ := 2*((j:ℝ)+1)^2 - 1
def node (a : ℝ) (j : ℕ) : ℝ := 2*a*((j:ℝ)+1)^2
variable {a s z : ℝ} {M P N : Measure ℝ}

theorem kernel_pos (hz : 0 < z) (hs : 0 < s) : 0 < K z s := by unfold K; positivity

theorem kernel_max (hz : 0 < z) (hs : 0 < s) : K z s ≤ 1 := by
  unfold K
  rw [div_le_one (by positivity)]
  linarith

theorem kernel_mono (hs : 0 < s) {y : ℝ} (hy : 0 < y) (hyz : y ≤ z) : K y s ≤ K z s := by
  have hz := hy.trans_le hyz
  unfold K
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith

theorem kernel_integrable [IsFiniteMeasure M] (hM : ∀ᵐ s ∂M, 0 < s) (hz : 0 < z) :
    Integrable (K z) M := by
  apply Integrable.of_bound (C := 1)
  · exact (measurable_const.div (measurable_id.add_const z)).aestronglyMeasurable
  · filter_upwards [hM] with s hs
    rw [Real.norm_eq_abs, abs_of_pos (kernel_pos hz hs)]
    exact kernel_max hz hs

theorem no_ghost [IsFiniteMeasure P] (hP : ∀ᵐ s ∂P, 0 < s) {y : ℝ}
    (hy : 0 < y) (hyz : y ≤ z) : D P 0 y ≤ D P 0 z := by
  have h : (∫ s, K y s ∂P) ≤ ∫ s, K z s ∂P := by
    refine integral_mono_ae (kernel_integrable hP hy) (kernel_integrable hP (hy.trans_le hyz)) ?_
    filter_upwards [hP] with s hs using kernel_mono hs hy hyz
  simpa [D] using h

theorem local_kernel (hz : 0 < z) (hs : 0 < s) : 4*z*s/(s+z)^2 ≤ 1 := by
  rw [div_le_one (by positivity)]
  nlinarith [sq_nonneg (s-z)]

theorem local_equality (hz : 0 < z) : 4*z*z/(z+z)^2 = 1 := by field_simp; ring

theorem denom_low (j : ℕ) : ((j:ℝ)+1)^2 ≤ denom j := by
  unfold denom
  nlinarith [Nat.cast_nonneg (α := ℝ) j]

theorem denom_pos (j : ℕ) : 0 < denom j := lt_of_lt_of_le (by positivity) (denom_low j)

theorem node_ge (ha : 0 < a) (j : ℕ) : a ≤ node a j := by
  have h : 1 ≤ ((j:ℝ)+1)^2 := by nlinarith [Nat.cast_nonneg (α := ℝ) j]
  unfold node
  nlinarith

theorem J_zero (a : ℝ) (hs : 0 < s) : J a 0 s = K a s := by simp [J, at_origin _ hs]

theorem J_diff (ha : 0 < a) (hs : 0 < s) (j : ℕ) :
    denom j * J a (j+1) s = K (node a j) s - K a s := by
  unfold J denom K node R
  push_cast
  field_simp
  ring

theorem J_unit (ha : 0 < a) (hs : 0 < s) (j : ℕ) : |J a j s| ≤ 1 := by
  have hr : R (2*a) s j ≤ 1 := by
    unfold R
    rw [div_le_one (by positivity)]
    nlinarith [mul_nonneg ha.le (sq_nonneg (j:ℝ))]
  have hp : 0 < R (2*a) s j := by unfold R; positivity
  unfold J
  rw [abs_of_pos (mul_pos (kernel_pos ha hs) hp)]
  exact (mul_le_of_le_one_left hp.le (kernel_max ha hs)).trans hr

theorem J_int [IsFiniteMeasure M] (ha : 0 < a) (hM : ∀ᵐ s ∂M, 0 < s) (j : ℕ) :
    Integrable (J a j) M := by
  apply Integrable.of_bound (C := 1)
  · unfold J K R
    fun_prop
  · filter_upwards [hM] with s hs
    rw [Real.norm_eq_abs]
    exact J_unit ha hs j

theorem T_zero (a : ℝ) (hM : ∀ᵐ s ∂M, 0 < s) : T a M 0 = ∫ s, K a s ∂M := by
  apply integral_congr_ae
  filter_upwards [hM] with s hs using J_zero a hs

theorem T_diff [IsFiniteMeasure M] (ha : 0 < a) (hM : ∀ᵐ s ∂M, 0 < s) (j : ℕ) :
    denom j * T a M (j+1) = (∫ s, K (node a j) s ∂M) - ∫ s, K a s ∂M := by
  unfold T
  rw [← integral_const_mul, ← integral_sub (kernel_integrable hM (ha.trans_le (node_ge ha j)))
    (kernel_integrable hM ha)]
  apply integral_congr_ae
  filter_upwards [hM] with s hs using J_diff ha hs j

theorem U_zero (a : ℝ) (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s) :
    U a P N 0 = 1 - D P N a := by
  unfold U D
  rw [T_zero a hP, T_zero a hN]
  ring

theorem U_diff [IsFiniteMeasure P] [IsFiniteMeasure N] (ha : 0 < a)
    (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s) (j : ℕ) :
    denom j * U a P N (j+1) = D P N a - D P N (node a j) := by
  unfold U D
  rw [mul_sub, T_diff ha hP, T_diff ha hN]
  ring

theorem J_mesh (ha : 0 < a) (hs : 0 < s) (n : ℕ) :
    S n (fun j => J a j s) = K a s * E (2*a) s n := by
  rw [← mesh_exact (by positivity) hs]
  unfold S J
  rw [mul_add, Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intros
  ring

theorem J_mesh_int [IsFiniteMeasure M] (ha : 0 < a) (hM : ∀ᵐ s ∂M, 0 < s) (n : ℕ) :
    Integrable (fun s => S n (fun j => J a j s)) M := by
  unfold S
  refine (J_int ha hM 0).add ?_
  exact integrable_finsetSum _ fun j _ => (J_int ha hM (j+1)).const_mul _

theorem T_mesh [IsFiniteMeasure M] (ha : 0 < a) (hM : ∀ᵐ s ∂M, 0 < s) (n : ℕ) :
    S n (T a M) = ∫ s, S n (fun j => J a j s) ∂M := by
  have h : ∀ j ∈ range n, Integrable (fun s => 2*w n (j+1)*J a (j+1) s) M :=
    fun j _ => (J_int ha hM (j+1)).const_mul _
  unfold S T
  rw [integral_add (J_int ha hM 0) (integrable_finsetSum _ h), integral_finsetSum _ h]
  simp_rw [integral_const_mul]

theorem T_nonneg [IsFiniteMeasure M] (ha : 0 < a) (hM : ∀ᵐ s ∂M, 0 < s) (n : ℕ) :
    0 ≤ S n (T a M) := by
  rw [T_mesh ha hM]
  apply integral_nonneg_of_ae
  filter_upwards [hM] with s hs
  rw [J_mesh ha hs]
  exact (mul_pos (kernel_pos ha hs) (err_pos (by positivity) hs n)).le

theorem T_bound [IsFiniteMeasure M] (ha : 0 < a) (hM : ∀ᵐ s ∂M, 0 < s) {n : ℕ}
    (hg : ∀ᵐ s ∂M, 2*a*(n:ℝ)^2 ≤ s) :
    S n (T a M) ≤ (1/2:ℝ)^n * M.real univ := by
  rw [T_mesh ha hM]
  calc _ ≤ ∫ _s, (1/2:ℝ)^n ∂M := by
         apply integral_mono_ae (J_mesh_int ha hM n) (integrable_const _)
         filter_upwards [hM, hg] with s hs h
         rw [J_mesh ha hs]
         exact (mul_le_of_le_one_left (err_pos (by positivity) hs n).le (kernel_max ha hs)).trans
           (geometric (by positivity) hs h)
       _ = _ := by simp [mul_comm]

theorem dual [IsFiniteMeasure P] [IsFiniteMeasure N] (ha : 0 < a)
    (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s) {n : ℕ}
    (hg : ∀ᵐ s ∂N, 2*a*(n:ℝ)^2 ≤ s) :
    S n (U a P N) ≤ (1/2:ℝ)^n * N.real univ := by
  have eq : S n (U a P N) = S n (T a N) - S n (T a P) := by
    simp only [U, S, mul_sub, Finset.sum_sub_distrib]
    ring
  rw [eq]
  exact (sub_le_self _ (T_nonneg ha hP n)).trans (T_bound ha hN hg)
end Ghost
