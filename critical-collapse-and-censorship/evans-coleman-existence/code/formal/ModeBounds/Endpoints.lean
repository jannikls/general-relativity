module
public import ModeBounds.Bridge
public import Mathlib.Tactic.Module
public import Mathlib.Tactic.FieldSimp

/-!
Positive-index nonresonance, including the first derivative and the
ninth. All statement constants are one-sided assumptions on the
endpoint traces. The singular zeroth equations are kept separate.
-/
@[expose] public section
namespace ModeBounds

open Complex Matrix

theorem positive_index {j : ℕ} (hj : 0 < j) : 1 ≤ (j:ℝ) := by exact_mod_cast hj

theorem center_blocks (l j d : ℂ) (hd : d ≠ 0) :
    (j + l/2)*(j + (l+1)/2) - (d/2)*(l*(l+1)/(2*d)) = j*(j+l+1/2) ∧
    (j + (l+2)/2)*(j + (l-1)/2) - (d/2)*((l+2)*(l-1)/(2*d)) = j*(j+l+1/2) := by
  constructor <;> field_simp <;> ring

theorem center_denominators {s : ℂ} (hs : HalfPlane s) (l : ℕ) {j : ℕ} (hj : 0 < j) :
    (j : ℂ) ≠ 0 ∧ (j:ℂ) + l + 1/2 ≠ 0 ∧
    (j:ℂ) + ((l:ℂ)-1)/2 + s ≠ 0 ∧ (j:ℂ) + s ≠ 0 ∧ (j:ℂ) + 3/2 ≠ 0 := by
  have h := positive_index hj
  have hl : 0 ≤ (l:ℝ) := Nat.cast_nonneg _
  unfold HalfPlane at hs
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> apply Complex.ne_zero_of_re_pos <;>
    norm_num [Complex.div_re] <;> linarith

theorem no_resonance {t : ℂ} (ht : t.re < 1) {j : ℕ} (hj : 0 < j) :
    (j:ℂ) - t ≠ 0 := by
  apply Complex.ne_zero_of_re_pos
  rw [sub_re, natCast_re]
  linarith [positive_index hj]

theorem sound_trace {s : ℂ} (hs : HalfPlane s) {a : ℝ} (ha : 0 ≤ a)
    (hu : a ≤ 92/100) : ((a:ℂ)*(1-s)).re < 1 := by
  unfold HalfPlane at hs
  simp only [mul_re, ofReal_re, ofReal_im, sub_re, one_re, zero_mul, sub_zero]
  nlinarith [mul_le_mul_of_nonneg_left hs ha]

theorem falling_trace {s : ℂ} (hs : HalfPlane s) {b c : ℝ} (hb : b ≤ 0)
    (hl : -2 ≤ c) (hu : c ≤ 0) : ((b:ℂ) + (c:ℂ)*s).re < 1 := by
  unfold HalfPlane at hs
  simp only [add_re, ofReal_re, mul_re, ofReal_im, zero_mul, sub_zero]
  nlinarith [mul_le_mul_of_nonpos_left hs hu]

/-- At the centre the radial coefficients K and P are independent. The
first and third rows fix their partners, the final row fixes C. -/
theorem center_constants {l d n s K W C V P : ℂ}
    (hd : d ≠ 0) (hl : l+2 ≠ 0)
    (h1 : -l*K + d*W = 0)
    (h3 : -(l+2)*C + d*V = 0)
    (h5 : -n/3*K - d/2*V - ((l-1)/2+s)*P = 0) :
    W = l*K/d ∧ C = (-2*n/3*K - (l-1+2*s)*P)/(l+2) ∧
    V = (-2*n/3*K - (l-1+2*s)*P)/d ∧
    l*(l+1)/d*K + (-l-1)*W = 0 ∧ (l+2)*(l-1)/d*C + (1-l)*V = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [eq_div_iff hd]
    linear_combination h1
  · rw [eq_div_iff hl]
    linear_combination -h3 - 2*h5
  · rw [eq_div_iff hd]
    linear_combination -2*h5
  · field_simp
    linear_combination -(l+1)*h1
  · field_simp
    linear_combination -(l-1)*h3

/-- A rank-one matrix e*r has square (r e) times itself, including when
the row or its trace vanishes. -/
theorem rank_one_square {ι : Type*} [Fintype ι] (e r : ι → ℂ) :
    Matrix.vecMulVec e r * Matrix.vecMulVec e r = (r ⬝ᵥ e) • Matrix.vecMulVec e r := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.vecMulVec_apply, Matrix.smul_apply, smul_eq_mul, dotProduct]
  rw [Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k _
  ring

theorem dual_square {ι : Type*} [Fintype ι] [DecidableEq ι]
    (T : Matrix ι ι ℂ) (t : ℂ) (ht : T*T = t • T) :
    (t • (1 : Matrix ι ι ℂ) - Tᵀ)*(t • (1 : Matrix ι ι ℂ) - Tᵀ) =
      t • (t • (1 : Matrix ι ι ℂ) - Tᵀ) := by
  have he : Tᵀ * Tᵀ = t • Tᵀ := by rw [← transpose_mul, ht, transpose_smul]
  rw [sub_mul, mul_sub, mul_sub, Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul,
      Matrix.smul_mul, Matrix.one_mul, Matrix.mul_smul, Matrix.mul_one, he]
  module

theorem shifted_inverse {ι : Type*} [Fintype ι] [DecidableEq ι]
    (T : Matrix ι ι ℂ) (t j : ℂ) (ht : T*T = t • T)
    (hj : j ≠ 0) (hjt : j-t ≠ 0) :
    (j • (1 : Matrix ι ι ℂ) - T) * (j⁻¹ • (1 + (j-t)⁻¹ • T)) = 1 := by
  rw [Matrix.mul_smul, sub_mul, Matrix.smul_mul, Matrix.one_mul, mul_add, Matrix.mul_one,
    Matrix.mul_smul, ht]
  have hs : j * (j-t)⁻¹ = 1 + (j-t)⁻¹ * t := by field_simp; ring
  rw [smul_add, smul_smul, hs, add_smul, one_smul, smul_smul,
    add_sub_cancel_right, inv_smul_smul₀ hj]

theorem shift_injective {ι : Type*} [Fintype ι]
    (T : Matrix ι ι ℂ) (t j : ℂ) (ht : T*T = t • T)
    (hj : j ≠ 0) (hjt : j-t ≠ 0) {v : ι → ℂ}
    (hv : j • v = T *ᵥ v) : v = 0 := by
  have h : (j-t) • (T *ᵥ v) = 0 := by
    rw [sub_smul, ← Matrix.mulVec_smul, hv, Matrix.mulVec_mulVec, ht, Matrix.smul_mulVec,
        sub_self]
  have htv := (smul_eq_zero.mp h).resolve_left hjt
  exact (smul_eq_zero.mp (hv.trans htv)).resolve_left hj

/-- Once a compatible constant is chosen, no second formal series can
satisfy the shifted row equations with the same constant. This works
for a recurrence depending arbitrarily on all lower coefficients. -/
theorem frobenius_unique {ι : Type*} [Fintype ι] (T : Matrix ι ι ℂ) (t : ℂ)
    (ht : T*T = t • T) (htrace : t.re < 1)
    (a b : ℕ → ι → ℂ) (init : a 0 = b 0)
    (step : ∀ j > 0, (∀ i < j, a i = b i) →
      (j:ℂ) • a j - T *ᵥ a j = (j:ℂ) • b j - T *ᵥ b j) : a = b := by
  funext j
  induction j using Nat.strong_induction_on with
  | ind j ih =>
    by_cases hj : j = 0
    · exact hj.symm ▸ init
    have hp := Nat.pos_of_ne_zero hj
    have hn : (j:ℂ) ≠ 0 := by exact_mod_cast hj
    apply sub_eq_zero.mp
    apply shift_injective T t j ht hn (no_resonance htrace hp)
    rw [smul_sub, Matrix.mulVec_sub]
    have he := step j hp ih
    calc
      _ = ((j:ℂ) • a j - T *ᵥ a j) - ((j:ℂ) • b j - T *ᵥ b j) +
          (T *ᵥ a j - T *ᵥ b j) := by abel
      _ = _ := by rw [he, sub_self, zero_add]

theorem tail_charge {N G R E : ℝ} (h : G < N+1) (res : (N+1)*E ≤ R+G*E) :
    E ≤ R/(N+1-G) := by
  rw [le_div_iff₀ (sub_pos.mpr h)]
  linarith

end ModeBounds
