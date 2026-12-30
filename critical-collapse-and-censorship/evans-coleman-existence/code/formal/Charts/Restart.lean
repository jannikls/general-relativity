module
public import Reduction.Resolvent
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.SpecificLimits.Normed

/-! Ordinary subintervals of a singular patch. The argument keeps the
constant source F of the provisional sonic columns. -/
@[expose] public section
namespace Charts

theorem restart_derivative {X : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X]
    (Y : ℂ → X) (A : ℂ → X → X) (F : X)
    {j m v : ℂ} (hm : m ≠ 0)
    (h : HasDerivAt Y (((j+v)/m)⁻¹ • (A ((j+v)/m) (Y ((j+v)/m)) - F)) ((j+v)/m)) :
    HasDerivAt (fun z ↦ Y ((j+z)/m))
      ((j+v)⁻¹ • (A ((j+v)/m) (Y ((j+v)/m)) - F)) v := by
  have ha : HasDerivAt (fun z ↦ (j+z)/m) (1/m) v :=
    ((hasDerivAt_id' v).const_add j).div_const m
  have hc := h.scomp v ha
  have he : 1/m * ((j+v)/m)⁻¹ = (j+v)⁻¹ := by
    rw [inv_div, ← mul_div_assoc, one_div, inv_mul_cancel₀ hm, one_div]
  rw [smul_smul, he] at hc
  exact hc

noncomputable def reciprocal (j : ℝ) (n : ℕ) : ℂ := (-1/(j:ℂ))^n / (j:ℂ)

theorem restart_series {j : ℝ} (hj : 4 ≤ j) {v : ℂ} (hv : ‖v‖ ≤ 1) :
    HasSum (fun n ↦ reciprocal j n * v^n) ((j+v)⁻¹) ∧
    HasSum (fun n ↦ ‖reciprocal j n‖) (1/(j-1)) := by
  have hp : 0 < j := by linarith
  have h₀ : (j:ℂ) ≠ 0 := by exact_mod_cast hp.ne'
  have hu : 1/j < 1 := by rw [div_lt_iff₀ hp]; linarith
  have hn : ‖(-1/(j:ℂ)) * v‖ < 1 := by
    rw [norm_mul, norm_div, norm_neg, norm_one, Complex.norm_real, Real.norm_of_nonneg hp.le]
    exact (mul_le_of_le_one_right (by positivity) hv).trans_lt hu
  constructor
  · have hs := (hasSum_geometric_of_norm_lt_one hn).div_const (j:ℂ)
    have he : (1 - (-1/(j:ℂ))*v)⁻¹ / j = ((j:ℂ) + v)⁻¹ := by
      rw [div_eq_mul_inv, ← mul_inv]
      congr 1
      field_simp
      ring
    rw [he] at hs
    simp only [mul_pow] at hs
    simpa only [reciprocal, div_mul_eq_mul_div] using hs
  have hs := (hasSum_geometric_of_lt_one (by positivity) hu).div_const j
  have he : (1-1/j)⁻¹ / j = 1/(j-1) := by
    rw [div_eq_mul_inv, ← mul_inv, one_div (j-1)]
    congr 1
    field_simp
  rw [he] at hs
  simpa only [reciprocal, norm_div, norm_pow, norm_neg, norm_one, Complex.norm_real,
    Real.norm_of_nonneg hp.le] using hs

theorem restart_disk {j m : ℝ} (hj : 4 ≤ j) (hm : j+1 ≤ m)
    {v : ℂ} (hv : ‖v‖ ≤ 1) :
    3 ≤ ‖j+v‖ ∧ ‖(j+v)/(m:ℂ)‖ ≤ 1 := by
  have hj' : ‖(j:ℂ)‖ = j := by rw [Complex.norm_real, Real.norm_of_nonneg (by linarith)]
  constructor
  · have h := norm_sub_norm_le (j:ℂ) (-v)
    rw [sub_neg_eq_add, norm_neg, hj'] at h
    linarith
  rw [norm_div, Complex.norm_real, Real.norm_of_nonneg (by linarith : 0 ≤ m),
    div_le_iff₀ (by linarith : 0 < m)]
  linarith [norm_add_le (j:ℂ) v]

theorem restart_cover (D : ℕ) {u : ℝ} (h₀ : 1 / 2^D < u) (h₁ : u ≤ 1) :
    ∃ d : ℕ, 1 ≤ d ∧ d ≤ D ∧ ∃ j : ℕ, 4 ≤ j ∧ j ≤ 7 ∧
      ∃ v : ℝ, 0 ≤ v ∧ v ≤ 1 ∧ u = (j+v)/(4 * 2^d) := by
  induction D with
  | zero => norm_num at h₀; exact False.elim (h₀.not_ge h₁)
  | succ D ih =>
    rcases lt_or_ge (1/2^D) u with h|h
    · obtain ⟨d,a,b,c⟩ := ih h
      exact ⟨d,a,b.trans (Nat.le_succ _),c⟩
    refine ⟨D+1, by omega, le_rfl, ?_⟩
    have hu := (div_lt_iff₀ (by positivity : 0 < (2:ℝ)^(D+1))).mp h₀
    have hl := (le_div_iff₀ (by positivity : 0 < (2:ℝ)^D)).mp h
    let x := u * (4 * 2^(D+1))
    have hx : 4 ≤ x ∧ x ≤ 8 := by
      dsimp [x]
      rw [pow_succ] at hu ⊢
      constructor <;> linarith
    have choose : ∃ j : ℕ, 4 ≤ j ∧ j ≤ 7 ∧ (j:ℝ) ≤ x ∧ x ≤ j+1 := by
      rcases le_or_gt x 5 with e|e
      · exact ⟨4,by decide,by decide,by norm_num; linarith, by norm_num; exact e⟩
      rcases le_or_gt x 6 with e'|e'
      · exact ⟨5,by decide,by decide,by norm_num; linarith, by norm_num; exact e'⟩
      rcases le_or_gt x 7 with e''|e''
      · exact ⟨6,by decide,by decide,by norm_num; linarith, by norm_num; exact e''⟩
      exact ⟨7,by decide,by decide,by norm_num; linarith, by norm_num; linarith⟩
    obtain ⟨j,a,b,c,e⟩ := choose
    exact ⟨j,a,b,x-j,by linarith,by linarith,by rw [eq_div_iff (by positivity)]; dsimp [x]; ring⟩

end Charts
