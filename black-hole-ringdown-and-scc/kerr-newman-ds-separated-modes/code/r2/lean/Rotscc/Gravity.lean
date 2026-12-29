module

public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-! Event units on the exact b = 63/64, c = 3 slice. The normalized gap
bounds take a damping bound on a nonempty spectrum as an explicit input. -/
@[expose] public section
noncomputable section
namespace Rotscc

def b : ℝ := 63/64
def d : ℝ := -4-b
def scale : ℝ := d^2 - 4*b - 3
def delta (a r : ℝ) : ℝ := (r-b)*(r-1)*(3-r)*(r-d)/(scale+a^2)
def chargeSq (a : ℝ) : ℝ := -3*b*d/(scale+a^2)-a^2
def kappa (a : ℝ) : ℝ := |deriv (delta a) b| / (2*(b^2+a^2))
def G : ℝ := 7/2500

theorem scale_eq : scale = 73345/4096 := by norm_num [scale, d, b]

theorem chargeSq_pos {a : ℝ} (ha : |a| ≤ 87/200) : 0 < chargeSq a := by
  have hw : a^2 ≤ (87/200 : ℝ)^2 := by
    rw [← sq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) ha 2
  rw [chargeSq, sub_pos, scale_eq, lt_div_iff₀ (by positivity)]
  unfold d b
  nlinarith [mul_self_le_mul_self (sq_nonneg a) hw]

theorem inner_deriv (a : ℝ) :
    HasDerivAt (delta a) ((b-1)*(3-b)*(b-d)/(scale+a^2)) b := by
  have h := hasDerivAt_id' b
  convert ((((h.sub_const b).mul (h.sub_const 1)).mul
    (h.const_sub 3)).mul (h.sub_const d)).div_const (scale+a^2) using 1
  · rfl
  simp only [Pi.mul_apply]
  ring

theorem kappa_eq (a : ℝ) :
    kappa a = (1-b)*(3-b)*(b-d) / ((scale+a^2)*(2*(b^2+a^2))) := by
  have hp : 0 < scale+a^2 := by rw [scale_eq]; positivity
  rw [kappa, (inner_deriv a).deriv, abs_div, abs_of_pos hp, abs_of_neg
    (show (b-1)*(3-b)*(b-d) < 0 by norm_num [d,b]), div_div]
  ring

theorem kappa_pos (a : ℝ) : 0 < kappa a := by
  rw [kappa_eq, scale_eq]
  exact div_pos (by norm_num [d,b]) (by unfold b; positivity)

theorem kappa_antitone {a₁ a₂ : ℝ} (ha : 0 ≤ a₁) (h : a₁ < a₂) :
    kappa a₂ < kappa a₁ := by
  have hw := pow_lt_pow_left₀ h ha (by decide : (2 : ℕ) ≠ 0)
  rw [kappa_eq, kappa_eq, scale_eq]
  apply div_lt_div_of_pos_left (by norm_num [d,b]) (by unfold b; positivity)
  exact mul_lt_mul_of_pos_of_nonneg' (by linarith) (by linarith)
    (by unfold b; positivity) (by positivity)

theorem kappa_anchor : kappa 0 = 525632/97035435 := by
  norm_num [kappa_eq, scale_eq, d, b]

theorem kappa_max (a : ℝ) : kappa a ≤ 525632/97035435 := by
  rw [← kappa_anchor]
  have h : kappa |a| = kappa a := by rw [kappa_eq, kappa_eq, sq_abs]
  rw [← h]
  rcases (abs_nonneg a).eq_or_lt with hz | hp
  · rw [← hz]
  · exact (kappa_antitone (le_refl 0) hp).le

theorem ratio_anchor : G / kappa 0 = 135849609/262816000 := by
  norm_num [G, kappa_anchor]

theorem ratio_dyadic :
    568337638211/2^40 < G / kappa 0 ∧ G / kappa 0 < 568337638212/2^40 ∧
    (129/250 : ℝ) < 568337638211/2^40 := by norm_num [ratio_anchor]

theorem ratio_uniform (a : ℝ) : 568337638211/2^40 < G / kappa a := by
  exact ratio_dyadic.1.trans_le
    (div_le_div_of_nonneg_left (by norm_num [G]) (kappa_pos a)
      (by rw [kappa_anchor]; exact kappa_max a))

theorem damping_loss {a loss : ℝ} (hloss : loss ≤ 1/2^14) :
    555948860872/2^40 < (G-loss) / kappa a := by
  rw [lt_div_iff₀ (kappa_pos a)]
  unfold G
  linarith [kappa_max a]

/-- Every damping in Γ obeys a lower bound. The infimum need not be attained. -/
theorem spectral_floor {Γ : Set ℝ} {a L : ℝ}
    (hne : Γ.Nonempty) (hg : ∀ g ∈ Γ, L ≤ g) :
    L / kappa a ≤ sInf Γ / kappa a :=
  div_le_div_of_nonneg_right (le_csInf hne hg) (kappa_pos a).le

theorem spectral_gap {Γ : Set ℝ} (a : ℝ)
    (hne : Γ.Nonempty) (hstrip : ∀ g ∈ Γ, G < g) :
    129/250 < sInf Γ / kappa a := by
  exact (ratio_dyadic.2.2.trans (ratio_uniform a)).trans_le
    (spectral_floor hne fun g hg => (hstrip g hg).le)

theorem spectral_gap_with_loss {Γ : Set ℝ} {loss : ℝ} (a : ℝ)
    (hne : Γ.Nonempty) (hloss : loss ≤ 1/2^14) (hstrip : ∀ g ∈ Γ, G-loss ≤ g) :
    1/2 < sInf Γ / kappa a := by
  exact lt_of_lt_of_le ((show (1/2 : ℝ) < 555948860872/2^40 by norm_num).trans
    (damping_loss hloss)) (spectral_floor hne hstrip)

end Rotscc
