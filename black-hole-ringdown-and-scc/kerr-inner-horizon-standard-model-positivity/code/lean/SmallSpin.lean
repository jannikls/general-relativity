import Mathlib
open Set
namespace SmallSpin
set_option maxHeartbeats 4000000
set_option maxRecDepth 8192

abbrev Profile := ℝ → ℝ
def InRange (n : ℕ) := n = 1 ∨ n = 3
noncomputable def sm (G P W : Profile) (n : ℕ) (r : ℝ) :=
  G r + P r + n * W r

theorem one (G P W : Profile) (r : ℝ) :
    sm G P W 1 r = G r + P r + W r := by simp [sm]
theorem three (G P W : Profile) (r : ℝ) :
    sm G P W 3 r = G r + P r + 3*W r := by norm_num [sm]

/-- Enclosures of the limiting integrals, in the common normalization. -/
structure Landau (g p w : ℝ) : Prop where
  grav : g ∈ Icc 0.195353728 0.195353732
  photon : p ∈ Icc (-0.000814921) (-0.000814917)
  weyl : w ∈ Icc (-0.000337934) (-0.000337930)

variable {g p w : ℝ}
theorem landauOne (h : Landau g p w) :
    0.194200873 ≤ g+p+w := by linarith [h.grav.1,h.photon.1,h.weyl.1]
theorem landauThree (h : Landau g p w) :
    0.193525005 ≤ g+p+3*w := by linarith [h.grav.1,h.photon.1,h.weyl.1]
theorem bothMatterNegative (h : Landau g p w) :
    p < 0 ∧ w < 0 := by constructor <;> linarith [h.photon.2,h.weyl.2]

noncomputable def threshold : ℝ := 10^156
noncomputable def allowance : ℝ := 1/10^10
def Matches (F : Profile) (c : ℝ) :=
  ∀ r : ℝ, threshold ≤ r → |r^3*F r-c| ≤ allowance

variable {G P W : Profile} {r : ℝ}
theorem thresholdPositive : 0 < threshold := by unfold threshold; positivity
theorem scaledLower (h : Matches G g) (hr : threshold ≤ r) :
    g - allowance ≤ r^3*G r := by
  linarith [(abs_le.mp (h r hr)).1]
theorem scaledUpper (h : Matches G g) (hr : threshold ≤ r) :
    r^3*G r ≤ g + allowance := by
  linarith [(abs_le.mp (h r hr)).2]
theorem matterFar (h : Landau g p w) (hp : Matches P p) (hw : Matches W w)
    (hr : threshold ≤ r) : P r < 0 ∧ W r < 0 := by
  have hu := scaledUpper hp hr
  have hv := scaledUpper hw hr
  unfold allowance at hu hv
  have pos := thresholdPositive.trans_le hr
  have k : 0 < r^3 := by positivity
  constructor
  · apply neg_of_mul_neg_right _ k.le
    linarith [h.photon.2]
  · apply neg_of_mul_neg_right _ k.le
    linarith [h.weyl.2]
theorem far (h : Landau g p w) (hg : Matches G g) (hp : Matches P p)
    (hw : Matches W w) (hr : threshold ≤ r) :
    0.194200872 < r^3*sm G P W 1 r ∧ 0.193525004 < r^3*sm G P W 3 r := by
  have a := scaledLower hg hr
  have b := scaledLower hp hr
  have c := scaledLower hw hr
  unfold allowance at a b c
  rw [one,three]
  constructor <;> linarith [landauOne h,landauThree h]
theorem farSign (h : Landau g p w) (hg : Matches G g) (hp : Matches P p)
    (hw : Matches W w) (hr : threshold ≤ r) {n : ℕ} (hn : InRange n) :
    0 < sm G P W n r := by
  have pos := thresholdPositive.trans_le hr
  have k : 0 < r^3 := by positivity
  obtain ⟨a,b⟩ := far h hg hp hw hr
  apply pos_of_mul_pos_right _ k.le
  rcases hn with rfl|rfl <;> linarith

/-- Only the lowest angular index on a strict subrectangle of the integral. -/
structure Window (D E H : Profile) : Prop where
  grav : ∀ x ∈ Icc (0:ℝ) (1/2), D x ∈ Icc 0.00608454 0.01734350
  photon : ∀ x ∈ Icc (0:ℝ) (1/2), E x ∈ Icc 0.00034282 0.00045685
  weyl : ∀ x ∈ Icc (0:ℝ) (1/2), H x ∈ Icc 0.00000933 0.00003195

variable {D E H : Profile}
theorem windowOne (h : Window D E H) (hr : r ∈ Icc (0:ℝ) (1/2)) :
    0.00643669 ≤ sm D E H 1 r := by
  rw [one]
  linarith [(h.grav r hr).1,(h.photon r hr).1,(h.weyl r hr).1]
theorem windowThree (h : Window D E H) (hr : r ∈ Icc (0:ℝ) (1/2)) :
    0.00645535 ≤ sm D E H 3 r := by
  rw [three]
  linarith [(h.grav r hr).1,(h.photon r hr).1,(h.weyl r hr).1]
theorem windowSign (h : Window D E H) (hr : r ∈ Icc (0:ℝ) (1/2))
    {n : ℕ} (hn : InRange n) : 0 < sm D E H n r := by
  rcases hn with rfl|rfl <;> linarith [windowOne h hr,windowThree h hr]
theorem deficitOne (h : Window D E H) (hr : r ∈ Icc (0:ℝ) (1/2))
    (hf : sm G P W 1 r ≤ 0) : sm G P W 1 r - sm D E H 1 r ≤ -0.00643669 := by
  linarith [windowOne h hr]
theorem deficitThree (h : Window D E H) (hr : r ∈ Icc (0:ℝ) (1/2))
    (hf : sm G P W 3 r ≤ 0) : sm G P W 3 r - sm D E H 3 r ≤ -0.00645535 := by
  linarith [windowThree h hr]
theorem compactReduction (h : Landau g p w) (hg : Matches G g) (hp : Matches P p)
    (hw : Matches W w) {n : ℕ} (hn : InRange n) :
    (∀ x ≥ 0, 0 < sm G P W n x) ↔
    (∀ x ∈ Ico (0:ℝ) threshold, 0 < sm G P W n x) := by
  constructor
  · exact fun a x hx => a x hx.1
  · intro a x hx
    rcases lt_or_ge x threshold with h'|h'
    · exact a x ⟨hx,h'⟩
    · exact farSign (r := x) (n := n) h hg hp hw h' hn
theorem concentration (u q t p B g v d : ℝ)
    (hx : u = B + g*v) (hq : q = d+2*B*v+g*v^2)
    (hd : g*d = B^2+p^2/4-t) :
    u^2 = g*q + t - p^2/4 := by rw [hx,hq]; linear_combination -hd
theorem shellRatio (x : ℝ) (h : 160 ≤ x) :
    (2*x)^4*Real.exp (-(2*x)/2) ≤ 16*Real.exp (-80)*(x^4*Real.exp (-x/2)) := by
  have p := Real.exp_le_exp.mpr (show -(2*x)/2 ≤ -80 + -x/2 by linarith)
  rw [Real.exp_add] at p
  convert mul_le_mul_of_nonneg_left p (show 0 ≤ 16*x^4 by positivity) using 1 <;> ring
end SmallSpin
#print axioms SmallSpin.far
#print axioms SmallSpin.farSign
#print axioms SmallSpin.windowSign
#print axioms SmallSpin.compactReduction
