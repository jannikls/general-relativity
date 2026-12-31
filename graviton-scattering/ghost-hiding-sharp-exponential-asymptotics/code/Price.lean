import Spectral
open MeasureTheory Set Finset Real
noncomputable section
namespace Ghost
set_option maxHeartbeats 600000
def tail (j : ℕ) : ℝ := 4 / (9*((j:ℝ)+1))
def Small (d : ℝ → ℝ) (a : ℝ) := ∀ z, a ≤ z → |d z| ≤ 1/18
def Soft (d : ℝ → ℝ) (C γ : ℝ) := ∀ z : ℝ, 1 ≤ z → |d z| ≤ C / z ^ γ
variable {a C γ c : ℝ} {P N : Measure ℝ}

theorem telescoping (j : ℕ) : 2 / (9*denom j) ≤ tail j - tail (j+1) := by
  have hd := denom_pos j
  unfold tail
  push_cast
  field_simp
  nlinarith [denom_low j, Nat.cast_nonneg (α := ℝ) j]

theorem summable_cost (n : ℕ) :
    ∑ j ∈ range n, 2 / (9*denom j) ≤ 4/9 := by
  calc _ ≤ ∑ j ∈ range n, (tail j - tail (j+1)) :=
         Finset.sum_le_sum fun j _ => telescoping j
       _ ≤ _ := by
         rw [sum_range_sub']
         have h : 0 ≤ tail n := by unfold tail; positivity
         have h0 : tail 0 = 4/9 := by norm_num [tail]
         linarith

theorem node_cost [IsFiniteMeasure P] [IsFiniteMeasure N] (ha : 0 < a)
    (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s)
    (h : Small (D P N) a) (n j : ℕ) :
    |2*w n (j+1) * U a P N (j+1)| ≤ 2/(9*denom j) := by
  have hu : denom j * |U a P N (j+1)| ≤ 1/9 := by
    rw [← abs_of_pos (denom_pos j), ← abs_mul, U_diff ha hP hN]
    have h1 := h a le_rfl
    have h2 := h _ (node_ge ha j)
    linarith [abs_sub (D P N a) (D P N (node a j))]
  rw [abs_mul, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  calc _ ≤ 2 * |U a P N (j+1)| := by
          apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
          linarith [weight_abs n (j+1)]
       _ ≤ _ := by
          have hd := denom_pos j
          rw [le_div_iff₀ (by positivity)]
          linarith

theorem signal [IsFiniteMeasure P] [IsFiniteMeasure N] (ha : 0 < a)
    (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s)
    (h : Small (D P N) a) (n : ℕ) : 1/2 ≤ S n (U a P N) := by
  have hsum : |∑ j ∈ range n, 2*w n (j+1)*U a P N (j+1)| ≤ 4/9 :=
    (Finset.abs_sum_le_sum_abs _ _).trans
      ((Finset.sum_le_sum fun j _ => node_cost ha hP hN h n j).trans (summable_cost n))
  rw [S, U_zero a hP hN]
  linarith [(abs_le.mp hsum).1, (abs_le.mp (h a le_rfl)).2]

theorem dyadic [IsFiniteMeasure P] [IsFiniteMeasure N] (ha : 0 < a)
    (hP : ∀ᵐ s ∂P, 0 < s) (hN : ∀ᵐ s ∂N, 0 < s)
    (h : Small (D P N) a) (n : ℕ) (hg : ∀ᵐ s ∂N, 2*a*(n:ℝ)^2 ≤ s) :
    (2:ℝ)^n / 2 ≤ N.real univ := by
  have h1 := (signal ha hP hN h n).trans (dual ha hP hN hg)
  rw [one_div_pow, div_mul_eq_mul_div, one_mul, le_div_iff₀ (by positivity)] at h1
  linarith

theorem floor_gap (ha : 0 < a) (hc : 0 ≤ c) :
    2*a*(↑⌊c / √(2*a)⌋₊:ℝ)^2 ≤ c^2 := by
  have h := Nat.floor_le (show 0 ≤ c / √(2*a) by positivity)
  have he := (le_div_iff₀ (by positivity)).mp h
  have hp := pow_le_pow_left₀ (by positivity) he 2
  rw [mul_pow, Real.sq_sqrt (by positivity), mul_comm] at hp
  exact hp

theorem exp_floor (x : ℝ) : Real.exp (x * Real.log 2) / 4 ≤ (2:ℝ)^⌊x⌋₊ / 2 := by
  have h := mul_le_mul_of_nonneg_right (Nat.lt_floor_add_one x).le
    (Real.log_nonneg (by norm_num : (1:ℝ) ≤ 2))
  have e := Real.exp_le_exp.mpr h
  rw [add_mul, one_mul, Real.exp_add, Real.exp_natCast_mul, Real.exp_log (by norm_num)] at e
  linarith

/-- No condition on the location of positive states except strict positivity. -/
theorem exponential [IsFiniteMeasure P] [IsFiniteMeasure N] (ha : 0 < a)
    (hc : 0 < c) (hP : ∀ᵐ s ∂P, 0 < s) (hg : ∀ᵐ s ∂N, c^2 ≤ s)
    (h : Small (D P N) a) :
    Real.exp (c / √(2*a) * Real.log 2) / 4 ≤ N.real univ := by
  have hN : ∀ᵐ s ∂N, 0 < s := by
    filter_upwards [hg] with s hs using lt_of_lt_of_le (sq_pos_of_pos hc) hs
  refine (exp_floor _).trans (dyadic ha hP hN h _ ?_)
  filter_upwards [hg] with s hs using (floor_gap ha hc.le).trans hs

theorem tail_small {d : ℝ → ℝ} (hγ : 0 < γ) (ha : 1 ≤ a)
    (hC : 18*C ≤ a^γ) (h : Soft d C γ) : Small d a := by
  intro z hz
  have hz0 : 0 < z := by linarith
  refine (h z (ha.trans hz)).trans ?_
  rw [div_le_div_iff₀ (by positivity) (by norm_num)]
  linarith [Real.rpow_le_rpow (by linarith : 0 ≤ a) hz hγ.le]

def start (C γ : ℝ) := (max 1 (18*C)) ^ (1 / γ)
theorem start_ge (C : ℝ) (hγ : 0 < γ) : 1 ≤ start C γ :=
  Real.one_le_rpow (le_max_left _ _) (by positivity)

theorem start_pow (C : ℝ) (hγ : 0 < γ) : 18*C ≤ (start C γ)^γ := by
  have hp : (0:ℝ) ≤ max 1 (18*C) := by exact le_trans zero_le_one (le_max_left _ _)
  rw [start, ← Real.rpow_mul hp, one_div, inv_mul_cancel₀ hγ.ne', Real.rpow_one]
  exact le_max_right _ _

/-- A power envelope on the UV ray implies an explicit exponential in the ghost mass. -/
theorem power_price [IsFiniteMeasure P] [IsFiniteMeasure N]
    (hc : 0 < c) (hγ : 0 < γ) (hP : ∀ᵐ s ∂P, 0 < s) (hg : ∀ᵐ s ∂N, c^2 ≤ s)
    (h : Soft (D P N) C γ) :
    Real.exp (c / √(2*start C γ) * Real.log 2) / 4 ≤ N.real univ :=
  exponential (lt_of_lt_of_le zero_lt_one (start_ge C hγ)) hc hP hg
    (tail_small hγ (start_ge C hγ) (start_pow C hγ) h)

theorem unit_price [IsFiniteMeasure P] [IsFiniteMeasure N]
    (hc : 0 < c) (hP : ∀ᵐ s ∂P, 0 < s) (hg : ∀ᵐ s ∂N, c^2 ≤ s)
    (h : ∀ z : ℝ, 1 ≤ z → 0 ≤ D P N z ∧ D P N z ≤ 1/z) :
    Real.exp (c / 6 * Real.log 2) / 4 ≤ N.real univ := by
  have hs : Small (D P N) 18 := by
    intro z hz
    obtain ⟨hl,hu⟩ := h z (by linarith)
    rw [abs_of_nonneg hl]
    exact hu.trans (one_div_le_one_div_of_le (by norm_num) hz)
  have e := exponential (by norm_num : (0:ℝ) < 18) hc hP hg hs
  have hsqrt : √(2*18 : ℝ) = 6 := by norm_num
  rw [hsqrt] at e
  exact e

theorem rate_pos (C : ℝ) (hγ : 0 < γ) : 0 < Real.log 2 / √(2*start C γ) := by
  have ha := lt_of_lt_of_le zero_lt_one (start_ge C hγ)
  exact div_pos (Real.log_pos (by norm_num)) (by positivity)
end Ghost
