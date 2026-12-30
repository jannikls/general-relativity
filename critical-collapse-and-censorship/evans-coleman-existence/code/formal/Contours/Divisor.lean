module
public import Contours.Wide

/-! Integer certificate for each centered divisor. The physical 
slope is bracketed in units of 10⁻²⁴. The divisor is rounded down in
units of 10⁻¹². The vertical center is Y/2000 and R is the doubled
radius in units of 10⁻³. The constant shift is a/2. -/
@[expose] public section
namespace Contours

noncomputable def characteristic (d h : ℝ) (s : ℂ) : ℂ :=
  ((d-h:ℝ):ℂ) - d*s

theorem divisor_square (n : ℕ) (d h y : ℝ) :
    ‖(n:ℂ)-characteristic d h (4.5 + Complex.I*y)‖^2 =
      ((n:ℝ) + h + 7/2*d)^2 + (d*y)^2 := by
  rw [Complex.sq_norm, Complex.normSq_apply]
  norm_num [characteristic,Complex.mul_re,Complex.mul_im]
  ring

theorem square_test {n j : ℕ} (hj : n ≤ j)
    {d h y r u v b : ℝ} (hh : 0 ≤ h) (hy : 0 ≤ y) (hr : 0 ≤ r)
    (hu : 0 ≤ u) (hl : u ≤ d) (hd : d ≤ v)
    (ht : (b + v*r)^2 < ((n:ℝ) + h + 7/2*u)^2 + (u*y)^2)
    {s : ℂ} (hs : ‖s-(4.5+Complex.I*y)‖ ≤ r) :
    b < ‖(j:ℂ) - characteristic d h s‖ := by
  have hp := hu.trans hl
  have hx : (b + v*r)^2 < ‖(n:ℂ)-characteristic d h (4.5 + Complex.I*y)‖^2 := by
    rw [divisor_square]
    refine ht.trans_le (add_le_add ?_ ?_)
    · exact pow_le_pow_left₀ (by positivity) (by linarith) _
    exact pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_right hl hy) _
  have hb : b+v*r < ‖(n:ℂ)-characteristic d h (4.5 + Complex.I*y)‖ :=
    lt_of_pow_lt_pow_left₀ 2 (norm_nonneg _) hx
  have hre : (characteristic d h (4.5+Complex.I*y)).re ≤ 0 := by
    norm_num [characteristic,Complex.mul_re]
    linarith
  have ha := affine_variation (a := (d:ℂ)) hs ((d-h:ℝ):ℂ)
  rw [Complex.norm_real,Real.norm_eq_abs,abs_of_nonneg hp] at ha
  have hw : ‖characteristic d h s - characteristic d h (4.5+Complex.I*y)‖ ≤ d*r := ha
  exact lt_of_lt_of_le (by linarith [mul_le_mul_of_nonneg_right hd hr])
    (centered_divisor hj hre hw)

def slopeUnit : ℕ := 10^24
def gapUnit : ℕ := 10^12

def certifiedGap (n a Y R u v B : ℕ) : Bool := decide (
  u ≤ v ∧ v ≤ 1481 * 10^21 ∧ 0 < B ∧ (n = 313 → 281 * gapUnit < B) ∧
    (2000*gapUnit*B + 2*v*R)^2 <
      ((2*n+a)*1000*slopeUnit + 7000*u)^2 + (u*Y)^2)

theorem certifiedGap.sound {n a Y R u v B : ℕ} (h : certifiedGap n a Y R u v B = true)
    {d : ℝ} (hl : (u:ℝ)/slopeUnit ≤ d) (hd : d ≤ (v:ℝ)/slopeUnit)
    {s : ℂ} (hs : ‖s-(4.5+Complex.I*(Y/2000:ℝ))‖ ≤ (R:ℝ)/1000)
    {j : ℕ} (hj : n ≤ j) :
    0 < (B:ℝ)/gapUnit ∧ (n = 313 → 281 < (B:ℝ)/gapUnit) ∧
    (B:ℝ)/gapUnit < ‖(j:ℂ) - characteristic d ((a:ℝ)/2) s‖ := by
  simp only [certifiedGap,decide_eq_true_eq] at h
  obtain ⟨_,_,hb,hg,ht⟩ := h
  have hp : (0:ℝ) < gapUnit := by norm_num [gapUnit]
  refine ⟨by positivity, fun he ↦ (lt_div_iff₀ hp).mpr (by exact_mod_cast hg he), ?_⟩
  apply square_test (y := (Y:ℝ)/2000) (r := (R:ℝ)/1000) hj (by positivity) (by positivity) (by positivity)
    (by unfold slopeUnit; positivity) hl hd _ hs
  have he : (2000*(gapUnit:ℝ)*B + 2*v*R)^2 <
      ((2*(n:ℝ)+a)*1000*slopeUnit + 7000*u)^2 + ((u:ℝ)*Y)^2 := by exact_mod_cast ht
  norm_num [slopeUnit,gapUnit] at he ⊢
  linear_combination he / (2000*10^24)^2

abbrev Slope := ℕ × ℕ
abbrev PairGaps := ℕ × ℕ

def checkPair (d : Slope) (a Y R : ℕ) (b : PairGaps) : Bool :=
  certifiedGap 1 a Y R d.1 d.2 b.1 && certifiedGap 313 a Y R d.1 d.2 b.2

structure AnchorRow where
  id : ℕ
  l : ℕ
  Y : ℕ
  R : ℕ
  center : PairGaps
  sound : PairGaps
  outer : PairGaps
  light : PairGaps

def AnchorRow.check (a b c : Slope) (g : AnchorRow) : Bool :=
  decide (5000 ≤ g.id ∧ 2*g.R+40000 < g.Y ∧ g.R ≤ 21460) &&
  checkPair (slopeUnit,slopeUnit) (g.l+1) g.Y g.R g.center &&
  checkPair a (if g.l = 0 then 2 else 0) g.Y g.R g.sound &&
  (if 2 ≤ g.l then
      checkPair b 0 g.Y g.R g.outer && checkPair c 6 g.Y g.R g.light
   else decide (g.outer = (0,0) ∧ g.light = (0,0)))

end Contours
