import Mathlib

/-! Local two-channel dispersion in units of orbital frequency. -/
namespace Axial
noncomputable section
open scoped Matrix
set_option maxHeartbeats 1000000

/-- The order of the columns is D,E. -/
def stream (s : ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![s,-1;1,s]

def stiff (u d w : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![1-6*u+d/u+2*d,0;0,1-6*u+d/u-d*w/2]

def localOperator (s u d w : ℝ) := stream s * stream s + stiff u d w

theorem a11 (s u d w : ℝ) :
    localOperator s u d w =
      !![s^2-6*u+d/u+2*d,-2*s;2*s,s^2-6*u+d/u-d*w/2] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [localOperator, stream, stiff] <;> ring

theorem a11_det (s u d w : ℝ) :
    (localOperator s u d w).det =
      (s^2-6*u+d/u+2*d)*(s^2-6*u+d/u-d*w/2)+4*s^2 := by
  rw [a11, Matrix.det_fin_two_of]
  ring

def mass (r : ℝ) := 1331/1536*(1-1/r)^2
def compactness (r : ℝ) := mass r/r
def density (r : ℝ) := 2*(1331/1536)*(1-1/r)/r^2
def velocitySq (r : ℝ) := compactness r / (1-2*compactness r)
def ringOperator (s r : ℝ) := localOperator s (compactness r) (density r) (velocitySq r)

theorem density_derivative (r : ℝ) (hr : r ≠ 0) : HasDerivAt mass (density r) r := by
  unfold mass density
  convert ((((hasDerivAt_id' r).inv hr).const_sub 1).pow 2).const_mul ((1331:ℝ)/1536) using 1
  · simp [one_div]
  · simp only [Pi.inv_apply, one_div]
    norm_num
    field_simp
    ring

theorem ring_coefficients :
    compactness (11/3) = 1/8 ∧ density (11/3) = 3/32 ∧ velocitySq (11/3) = 1/6 := by
  norm_num [compactness, mass, density, velocitySq]

def poly (s : ℝ) := (s^2+3/16)*(s^2-1/128)+4*s^2

theorem ring_det (s : ℝ) : (ringOperator s (11/3)).det = poly s := by
  obtain ⟨hu,hd,hw⟩ := ring_coefficients
  rw [ringOperator, a11_det, hu, hd, hw, poly]
  ring

def lo : ℝ := 18719986856918082396697034145496404397702303128047 / 10^51
def hi : ℝ := 18719986856918082396697034145496404397702303128048 / 10^51

theorem signs : 0 < lo ∧ lo < hi ∧ poly lo < 0 ∧ 0 < poly hi := by
  norm_num [lo, hi, poly]

theorem strict (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) : poly a < poly b := by
  rw [← sub_pos, poly, poly,
    show (b^2+3/16)*(b^2-1/128)+4*b^2-((a^2+3/16)*(a^2-1/128)+4*a^2)
      = (b-a)*(b+a)*(b^2+a^2+535/128) by ring]
  have hb := lt_of_le_of_lt ha hab
  exact mul_pos (mul_pos (sub_pos.mpr hab) (by positivity)) (by positivity)

/-- Unconditional local root with rational digits and global positive-axis uniqueness. -/
theorem ring_root :
    ∃ s ∈ Set.Ioo lo hi, (ringOperator s (11/3)).det = 0 ∧
      ∀ t : ℝ, 0 ≤ t → (ringOperator t (11/3)).det = 0 → t = s := by
  obtain ⟨hl,hh,hn,hp⟩ := signs
  have hc : Continuous poly := by unfold poly; fun_prop
  obtain ⟨s,hs,he⟩ := intermediate_value_Ioo hh.le hc.continuousOn
    (show (0 : ℝ) ∈ Set.Ioo (poly lo) (poly hi) from ⟨hn,hp⟩)
  refine ⟨s,hs,(ring_det _).trans he,?_⟩
  intro t ht hz
  rw [ring_det] at hz
  rcases lt_trichotomy t s with h|h|h
  · exact False.elim ((strict _ _ ht h).ne (hz.trans he.symm))
  · exact h
  · exact False.elim ((strict _ _ (hl.trans hs.1).le h).ne (he.trans hz.symm))

theorem ring_null (s : ℝ) (hs : (ringOperator s (11/3)).det = 0) :
    ringOperator s (11/3) *ᵥ ![2*s,s^2+3/16] = 0 ∧
      (![2*s,s^2+3/16] : Fin 2 → ℝ) ≠ 0 := by
  obtain ⟨hu,hd,hw⟩ := ring_coefficients
  rw [ring_det,poly] at hs
  rw [ringOperator, a11, hu, hd, hw]
  constructor
  · ext i
    fin_cases i <;> simp [Matrix.mulVec, dotProduct, Fin.sum_univ_two]
    · ring
    · linear_combination hs
  · intro h
    have e := congrFun h 1
    simp at e
    nlinarith [sq_nonneg s]

end
end Axial
