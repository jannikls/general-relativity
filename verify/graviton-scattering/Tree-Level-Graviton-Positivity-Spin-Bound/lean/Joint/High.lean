import Joint.Costs
noncomputable section
namespace QG.Grid
open MeasureTheory Set Real
set_option linter.concreteInstances false
set_option maxHeartbeats 5000000

def C : ℝ := 132648810372
theorem Cpos : 0 < C := by norm_num [C]

theorem high_poly (B : Bool) {L : ℝ} (h : 1332 ≤ L) :
    D B L ≤ L^2 ∧ 0 ≤ ordered B L 0 2 - ordered B L 2 0 ∧
    L^10/C ≤ 200*(ordered B L 0 10 - ordered B L 10 0) := by
  obtain ⟨x,hx,rfl⟩ := exists_nonneg_add_of_le h
  cases B <;> refine ⟨?_,?_,?_⟩
  all_goals norm_num [D,ordered,jac,C,Finset.sum_range_succ,Finset.prod_range_succ,Nat.factorial,Nat.choose]
  all_goals rw [← sub_nonneg]
  all_goals ring_nf
  all_goals positivity

def root (L : ℝ) : ℝ := L⁻¹ ^ ((↑(5 : ℕ) : ℝ)⁻¹)

theorem root_pow {L : ℝ} (h : 0 ≤ L) : root L ^ 5 = L⁻¹ :=
  rpow_inv_natCast_pow (inv_nonneg.mpr h) (by decide)

theorem root_step (j r : ℝ) (hj : 36 ≤ j) (hr : r = 1 ∨ r = 2) :
    r*(2*j+1) * (root (j*(j+1))/(j*(j+1))) ≤
      5 * (root ((j-r)*(j-r+1)) - root (j*(j+1))) := by
  have hp : 0 < j := by linarith
  have hq : 0 < j-r := by rcases hr with h|h <;> linarith
  have h : (1+r*(2*j+1)/(5*(j*(j+1)))) * root (j*(j+1)) ≤ root ((j-r)*(j-r+1)) := by
    apply le_of_pow_le_pow_left₀ (by decide : 5 ≠ 0) (by unfold root; positivity)
    rw [mul_pow, root_pow (by positivity),root_pow (by positivity)]
    field_simp
    rw [← sub_nonneg]
    obtain ⟨x,hx,rfl⟩ := exists_nonneg_add_of_le hj
    rcases hr with rfl|rfl <;> ring_nf <;> positivity
  field_simp at h ⊢
  linarith only [h]

theorem high_cost {L t : ℝ} (h : 0 < L) (e : t^10=C/L^8) :
    5/28 * L^2*t^4 ≤ 5023 * (root L/L) := by
  apply le_of_pow_le_pow_left₀ (by decide : 5 ≠ 0) (by unfold root; positivity)
  rw [mul_pow,mul_pow,mul_pow,div_pow (root L),root_pow h.le,show (t^4)^5 = (t^10)^2 by ring,e]
  field_simp
  norm_num [C]

variable [MeasurableSpace Atom] {μ : Measure Atom} {W : ℝ}
theorem high (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a) (hi : Integrable F μ)
    (B : Bool) (j : ℕ) (hj : 36 ≤ j) :
    slice μ W B j ≤ weight B j * (5023 * (root (cas j) / cas j)) := by
  have h : 36 ≤ (j:ℝ) := by exact_mod_cast hj
  let L := cas j
  have hL : 1332 ≤ L := by unfold L cas; nlinarith
  have hp : 0 < L := by linarith
  have cp := Cpos
  let b := L^10/C
  let t := (C/L^8)^((↑(10:ℕ) : ℝ)⁻¹)
  have ht : 0 ≤ t := by unfold t; positivity
  have e : t^10 = C/L^8 := rpow_inv_natCast_pow (by positivity) (by decide)
  have hu : t ≤ 1 := by
    apply le_of_pow_le_pow_left₀ (by decide : 10 ≠ 0) zero_le_one
    rw [e,one_pow]
    apply (div_le_one (by positivity)).mpr
    apply le_trans _ (pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1332) hL 8)
    norm_num [C]
  have hb : 0 < b := by unfold b; positivity
  have he : b*t^10 = L^2 := by rw [e]; unfold b; field_simp
  have bound : ∀ a ∈ part B j, Admiss a → F a ≤ L^2-b*a.x^10 := by
    rintro ⟨c,i,x⟩ ⟨rfl,rfl⟩ ha
    obtain ⟨hd,h2,h10⟩ := high_poly c hL
    have hx : 0 < x := ha.2.1
    change D c L - 1296 * diff 0 2 c L x - 200 * diff 0 10 c L x ≤ L^2 - b*x^10
    unfold diff b
    linarith only [hd, mul_nonneg (sq_nonneg x) h2, mul_le_mul_of_nonneg_right h10 (pow_nonneg hx.le 10)]
  have hh := clip hc hs hi B j 10 (L^2) b t ht hu
    (by intro x hx hh; rw [← he]; exact sub_nonneg.mpr (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx.le hh _) hb.le))
    (by intro x hx _; rw [← he]; exact sub_nonpos.mpr (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ht hx.le _) hb.le)) bound
  apply hh.trans
  apply mul_le_mul_of_nonneg_left _ (by unfold weight; split <;> positivity)
  apply le_trans _ (high_cost hp e)
  push_cast
  linarith only [congrArg (fun y => y * t^4) he]
end QG.Grid
