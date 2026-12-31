import Optical
import Mathlib.Analysis.SpecialFunctions.Log.Basic

noncomputable section
namespace Focusing
open Set Filter Topology MeasureTheory

def floorK : ℝ := 27/(256*Real.pi)

/- Q can be signed. M/d bounds just its f²-weighted mean. -/
theorem scaleReduction {Q : ℝ → ℝ} {M d g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hm : 0 < M) (hd : 0 < d)
    (h : 3/4 < 8*Real.pi*N*g*cost Q) (hc : cost Q ≤ 8/9*M/d) :
    floorK*d/M < N*g := by
  have he := h.trans_le (mul_le_mul_of_nonneg_left hc (by positivity))
  rw [← mul_div_assoc,lt_div_iff₀ hd] at he
  unfold floorK
  rw [div_lt_iff₀ hm,div_mul_eq_mul_div,div_lt_iff₀ (by positivity)]
  linarith

theorem fourthScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hc : 0 < C) (hr : 0 < r)
    (h : 3/4 < 8*Real.pi*N*g*cost Q) (hu : cost Q ≤ 8/9*C/r^4) :
    floorK*r^4/C < N*g := by
  exact scaleReduction hg hc (by positivity) h hu

theorem logScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hc : 0 < C) (hr : 0 < r) (h1 : r ≤ 1)
    (h : 3/4 < 8*Real.pi*N*g*cost Q)
    (hu : cost Q ≤ 8/9*(C*(1+Real.log (1/r)))/r^2) :
    floorK*r^2/(C*(1+Real.log (1/r))) < N*g := by
  have hn := Real.log_nonneg ((one_le_div hr).mpr h1)
  exact scaleReduction hg (by positivity) (by positivity) h hu

theorem speciesScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hc : 0 < C) (hr : 0 < r)
    (h : 3/4 < 8*Real.pi*N*g*cost Q) (hu : cost Q ≤ 8/9*C/r^2) :
    floorK*r^2/C < N*g := by
  exact scaleReduction hg hc (by positivity) h hu

/- Includes r greater than the fourth root. -/
theorem quarterTest {r C x : ℝ} (hc : 0 < C) (hr : 0 < r)
    (h : floorK*r^2/C < x) (h4 : x ≤ r^4) :
    (floorK/C)^2 < x := by
  have hp : 0 < floorK/C := by unfold floorK; positivity
  rw [mul_comm floorK,mul_div_assoc] at h
  have he : floorK/C < r^2 := by
    apply lt_of_mul_lt_mul_left _ (sq_pos_of_pos hr).le
    linarith
  linarith only [mul_lt_mul_of_pos_right he hp,h]

theorem quarterTestLog {r C x : ℝ} (hc : 0 < C) (hr : 0 < r) (h1 : r ≤ 1)
    (h : floorK*r^2/(C*(1+Real.log (1/r))) < x) (h4 : x ≤ r^4) :
    (floorK/C)^4 < x := by
  have hp : 0 < floorK/C := by unfold floorK; positivity
  have hn := Real.log_nonneg ((one_le_div hr).mpr h1)
  have he : 1+Real.log (1/r) ≤ 1/r :=
    by linarith [Real.log_le_sub_one_of_pos (by positivity : 0 < 1/r)]
  have he' : floorK/C*r^3 < x := by
    apply lt_of_le_of_lt _ h
    rw [le_div_iff₀ (by positivity)]
    rw [le_div_iff₀ hr] at he
    have hu := mul_le_mul_of_nonneg_left he
      (show 0 ≤ floorK by unfold floorK; positivity)
    field_simp
    linarith
  have ht : floorK/C < r := by
    apply lt_of_mul_lt_mul_right _ (by positivity : 0 ≤ r^3)
    linarith
  have hu : (floorK/C)^3 ≤ r^3 := pow_le_pow_left₀ hp.le ht.le 3
  linarith only [mul_le_mul_of_nonneg_left hu hp.le,he']

/- A finite sum, uniform in the number of transverse annuli. -/
def annuli (r : ℝ) (n : ℕ) : ℝ :=
  ∑ j ∈ Finset.range n, 1 / (r * (2^j*r))

theorem annuliExact {r : ℝ} (hr : 0 < r) (n : ℕ) :
    annuli r n = 2/r^2 - 2/(2^n*r^2) := by
  unfold annuli
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ,ih,pow_succ]
    field_simp
    ring

theorem annuliBound {r : ℝ} (hr : 0 < r) (n : ℕ) :
    annuli r n < 2/r^2 := by
  rw [annuliExact hr]
  linarith only [show 0 < 2/(2^n*r^2) by positivity]

theorem logBound {r : ℝ} (hr : 0 < r) :
    (1+Real.log (1/r))/r ≤ 1/r^2 := by
  have he : 1+Real.log (1/r) ≤ 1/r :=
    by linarith [Real.log_le_sub_one_of_pos (by positivity : 0 < 1/r)]
  apply (div_le_div_of_nonneg_right he hr.le).trans
  rw [div_div,← sq]

theorem speciesFromPieces {Q : ℝ → ℝ} {A B D r g : ℝ} {N n : ℕ}
    (hg : 0 ≤ g) (hp : 0 < A+2*B+D) (hb : 0 ≤ B) (hd : 0 ≤ D) (hr : 0 < r)
    (h : 3/4 < 8*Real.pi*N*g*cost Q)
    (hu : cost Q ≤ 8/9*(A/r^2+B*annuli r n+D*((1+Real.log (1/r))/r))) :
    floorK*r^2/(A+2*B+D) < N*g := by
  apply speciesScale hg hp hr h
  apply hu.trans
  rw [mul_div_assoc]
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  have hB := mul_le_mul_of_nonneg_left (annuliBound hr n).le hb
  have hD := mul_le_mul_of_nonneg_left (logBound hr) hd
  apply le_trans (add_le_add (add_le_add le_rfl hB) hD)
  exact le_of_eq (by ring)

end Focusing
