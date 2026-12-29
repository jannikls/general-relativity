module

public import NoHair.Geometry.Potential

@[expose] public section
noncomputable section
namespace NoHair.Geometry
open Complex

/-- Bianchi algebra for the CKY candidate. F and H in the definitions of
rootF and rootH are scaled by √2, so the last anticommutator has factor 4. -/
theorem cky_algebra (v : Cov) :
    U (U v) = v ∧ U (rootF v) + rootF (U v) = 0 ∧
    U (rootH v) + rootH (U v) = 0 ∧
    rootF (rootH v) + rootH (rootF v) = scale 4 v := by
  refine ⟨?_, ?_, ?_, ?_⟩
  all_goals
    refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;>
      simp only [U, rootF, rootH, scale, Prod.fst_add, Prod.snd_add, Prod.fst_zero,
        Prod.snd_zero] <;> ring_nf
  all_goals (simp only [I_sq]; ring)

/-- Once a real skew derivative is known, the contracted CKY commutator
fixes its coefficient. The argument works component by component. -/
theorem primary_coefficient {z M h u : ℂ} {d : ℝ} (hz : z ≠ 0)
    (hc : -2*d = (z*(3*h*u - (2*(M/z^3)+h)*u)).re) :
    d = ((M/z^2-h*z)*u).re := by
  have he : z*(3*h*u - (2*(M/z^3)+h)*u) = -2*((M/z^2-h*z)*u) := by
    field_simp
    ring
  rw [he] at hc
  simpa using hc

/-- Event-root estimate independent of a numerical parameter box. -/
theorem event_gap {r a h M : ℝ} (hr : 0 < r) (hh : 0 < h) (hm : 0 < M)
    (hq : radial r a h M = 0) (hd : 0 < radialD r a h M) :
    h * (Real.sqrt (r^2+a^2))^3 < M := by
  unfold radial at hq
  unfold radialD at hd
  have hs : 0 < r^2+a^2 := by positivity
  have hp : 0 < 1-h*r^2 := by
    apply pos_of_mul_pos_right _ hs.le
    linarith [show 0 < 2*M*r by positivity]
  have he : r^2*(1-h*r^2-2*h*(r^2+a^2)) =
      r*(2*r*(1-h*(2*r^2+a^2))-2*M) + a^2*(1-h*r^2) := by
    linear_combination -hq
  have h₁ : 0 < 1-h*r^2-2*h*(r^2+a^2) := by
    apply pos_of_mul_pos_right _ (sq_nonneg r)
    rw [he]
    exact add_pos_of_pos_of_nonneg (mul_pos hr hd) (mul_nonneg (sq_nonneg a) hp.le)
  let t := Real.sqrt (r^2+a^2)
  have ht : t^2 = r^2+a^2 := Real.sq_sqrt hs.le
  have hrt : r*t ≤ r^2+a^2 := by nlinarith [sq_nonneg (t-r),sq_nonneg a]
  have hc : 2*h*(r*t) < 1-h*r^2 :=
    (mul_le_mul_of_nonneg_left hrt (by positivity : 0 ≤ 2*h)).trans_lt (sub_pos.mp h₁)
  have hj := mul_lt_mul_of_pos_left hc hs
  have heq : (r^2+a^2)*(2*h*(r*t)) = (2*r)*(h*t^3) := by rw [← ht]; ring
  rw [heq] at hj
  change h*t^3 < M
  apply lt_of_mul_lt_mul_left _ (by positivity : 0 ≤ 2*r)
  linarith

theorem killing_regular {z : ℂ} {h M : ℝ} (hz : z ≠ 0) (hh : 0 < h) (hm : 0 < M)
    (hgap : h*‖z‖^3 < M) :
    ((M:ℂ)/z^2-h*z) * (-2*M/z^3-h) ≠ 0 := by
  apply mul_ne_zero
  · intro hzero
    have H : (M:ℂ) = h*z^3 := by
      field_simp at hzero
      linear_combination hzero
    have e := congrArg (fun x : ℂ => ‖x‖) H
    simp [norm_pow, abs_of_pos hh, abs_of_pos hm] at e
    linarith
  · intro hzero
    have H : -2*(M:ℂ) = h*z^3 := by
      field_simp at hzero
      linear_combination hzero
    have e := congrArg (fun x : ℂ => ‖x‖) H
    simp [norm_pow, abs_of_pos hh, abs_of_pos hm] at e
    linarith

/-- The horizon and equatorial matching equations with A = L a². -/
def matchData (R H M h L A : ℝ) : Prop :=
  (R^2+A)*(L-h*R^2)=2*M*R ∧ A*L=R^2*H

def shift (R H M h : ℝ) := h*R^2 + 2*M/R - H

theorem reduce_match (R H M h L A : ℝ) (hr : 0 < R) :
    matchData R H M h L A ↔
      L = shift R H M h + h*A ∧ h*A^2+shift R H M h*A = R^2*H := by
  have e : (R^2+A)*(L-h*R^2)-2*M*R =
      R^2*(L-(shift R H M h+h*A)) + (A*L-R^2*H) := by
    unfold shift
    field_simp
    ring
  constructor
  · rintro ⟨h₁,h₂⟩
    rw [h₁, h₂, sub_self, sub_self, add_zero, eq_comm] at e
    have hL := sub_eq_zero.mp ((mul_eq_zero.mp e).resolve_left (pow_ne_zero 2 hr.ne'))
    rw [hL] at h₂
    exact ⟨hL, by linarith⟩
  · rintro ⟨hL,hA⟩
    rw [hL, sub_self, mul_zero] at e
    rw [hL]
    constructor <;> linarith

theorem positive_root {h B : ℝ} (d : ℝ) (hh : 0 < h) (hb : 0 < B) :
    ∃! A : ℝ, 0 < A ∧ h*A^2+d*A = B := by
  let t := Real.sqrt (d^2+4*h*B)
  have ht : t^2 = d^2+4*h*B := Real.sq_sqrt (by positivity)
  have htd : d < t := by
    have htn : 0 ≤ t := Real.sqrt_nonneg _
    by_contra! h
    nlinarith [sq_le_sq' (show -d ≤ t by linarith) h, mul_pos hh hb]
  let a := (t-d)/(2*h)
  have ha : 0 < a := div_pos (sub_pos.mpr htd) (by positivity)
  have he : h*a^2+d*a = B := by
    unfold a
    field_simp
    linear_combination ht
  refine ⟨a, ⟨ha, he⟩, ?_⟩
  rintro A ⟨hA, H⟩
  have hd : 0 < h*a+d := by
    apply pos_of_mul_pos_left _ ha.le
    linarith
  have H' : (A-a)*(h*A+(h*a+d)) = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp H').resolve_right (by positivity))

theorem unique_parameters (R H M h : ℝ) (hr : 0 < R) (hH : 0 < H) (hh : 0 < h) :
    ∃! p : ℝ × ℝ, 0 < p.1 ∧ 0 < p.2 ∧ matchData R H M h p.1 p.2 := by
  have hp : 0 < R^2*H := by positivity
  obtain ⟨a, ⟨ha,he⟩, hu⟩ := positive_root (shift R H M h) hh hp
  let L := shift R H M h + h*a
  have hmatch := (reduce_match R H M h L a hr).mpr ⟨rfl,he⟩
  have hl : 0 < L := pos_of_mul_pos_right (hmatch.2.symm ▸ hp : 0 < a*L) ha.le
  refine ⟨(L,a), ⟨hl,ha,hmatch⟩, ?_⟩
  rintro ⟨l,u⟩ ⟨_,hU,hu'⟩
  obtain ⟨h₁,h₂⟩ := (reduce_match R H M h l u hr).mp hu'
  have e := hu u ⟨hU,h₂⟩
  exact Prod.ext (h₁.trans (by rw [e])) e

end NoHair.Geometry
