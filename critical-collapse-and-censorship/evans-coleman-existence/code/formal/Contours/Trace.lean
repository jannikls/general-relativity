module
public import Contours.Local

/-! Composition from analytic sample errors, through rounded subsegment
charges and polynomial Taylor bounds, to the exact determinant winding. -/
@[expose] public section
namespace Contours

open Function Set ModeBounds Reduction
open scoped unitInterval

theorem rounded_charge {m : ℕ} (hm : 0 < m) {d D r scale : ℝ} (hr : 0 ≤ r)
    (hs : 2*r/m ≤ scale) (hd : d ≤ D) :
    charge m r D ≤ (if scale < d then scale/d else 1) := by
  by_cases h : scale < d
  · have h0 : 0 ≤ scale := (by positivity : 0 ≤ 2*r/(m:ℝ)).trans hs
    rw [ite_eq_left h]
    apply (native_charge (d := D) hm hr hs).trans
    rw [ite_eq_left (h.trans_le hd)]
    exact div_le_div_of_nonneg_left h0 (h0.trans_lt h) hd
  rw [ite_eq_right h]
  exact charge_le_one _ _ _

/-- v denotes true samples and w the exact midpoints. d contains all m
transformed coefficients after setting the discarded ones to zero. -/
structure SeriesTrace (F P : I → ℂ) where
  m : ℕ
  ω : ℂ
  hm : 0 < m
  hω : IsPrimitiveRoot ω m
  c : ℂ
  ρ : ℂ
  z : I → ℂ
  a : ℕ → ℂ
  d : ℕ → ℂ
  v : ℕ → ℂ
  w : ℕ → ℂ
  e : ℕ → ℝ
  b : ℕ → ℝ
  M : ℝ
  ha : ∀ j, ‖a j‖ ≤ M*(1/2)^j
  hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i)
  hf : ∀ t, HasSum (fun j ↦ a j * z t^j) (F t)
  hp : ∀ t, P t = synth m d (z t)
  he : ∀ i < m, ‖v i - w i‖ ≤ e i
  hb : ∀ t i, i < m → b i ≤ ‖c + ρ*z t - (c + ρ*ω^i)‖
  hz : ∀ t, ‖z t‖ ≤ 1

variable {F P : I → ℂ} {n : ℤ}

noncomputable def SeriesTrace.fixed (S : SeriesTrace F P) : ℝ :=
  4*S.M*(1/2)^S.m + ∑ j ∈ Finset.range S.m, ‖fourier S.ω S.m S.w j - S.d j‖

theorem SeriesTrace.rounded (S : SeriesTrace F P)
    {t : I} {p : ℂ} {h scale : ℝ} (hs : ‖S.c + S.ρ*S.z t - p‖ ≤ h)
    (hu : 2*‖S.ρ‖ / S.m ≤ scale) {dist chargeUp : ℕ → ℝ}
    (hd : ∀ i < S.m, dist i ≤ max (S.b i) (‖p - (S.c + S.ρ*S.ω^i)‖ - h))
    (hw : ∀ i < S.m, (if scale < dist i then scale / dist i else 1) ≤ chargeUp i) :
    ‖F t - P t‖ ≤ S.fixed + ∑ i ∈ Finset.range S.m, S.e i * chargeUp i := by
  rw [S.hp]
  apply (subsegment_error S.hm S.hω (S.hz t) hs S.d S.he (S.hb t) S.hv (S.hf t)
    (by norm_num) (by norm_num) S.ha).trans
  unfold SeriesTrace.fixed
  rw [add_right_comm, show 2*S.M*(1/2)^S.m/(1-1/2) = 4*S.M*(1/2)^S.m by ring]
  apply add_le_add_right
  apply Finset.sum_le_sum
  intro i hi
  have hi' := Finset.mem_range.mp hi
  have h0 := (norm_nonneg _).trans (S.he i hi')
  exact mul_le_mul_of_nonneg_left
    ((rounded_charge S.hm (norm_nonneg _) hu (hd i hi')).trans (hw i hi')) h0

/-- A successful leaf supplies the gap with a local input cost, and
the polynomial centered at its midpoint. -/
structure Leaf (S : SeriesTrace F P) (u v : I) (C : ℂ) (ε : ℝ) where
  p : ℂ
  half : ℝ
  scale : ℝ
  dist : ℕ → ℝ
  chargeUp : ℕ → ℝ
  band : ∀ t ∈ Icc u v, ‖S.c + S.ρ*S.z t - p‖ ≤ half
  hu : 2*‖S.ρ‖ / S.m ≤ scale
  hd : ∀ i < S.m, dist i ≤ max (S.b i) (‖p - (S.c + S.ρ*S.ω^i)‖ - half)
  hw : ∀ i < S.m, (if scale < dist i then scale / dist i else 1) ≤ chargeUp i
  budget : S.fixed + (∑ i ∈ Finset.range S.m, S.e i * chargeUp i) ≤ ε
  radius : ℝ
  r : ℕ
  q : ℕ → ℂ
  shift : ∀ t ∈ Icc u v, ∃ w : ℂ, ‖w‖ ≤ radius ∧
    P t = C + ∑ k ∈ Finset.range r, q k * w^(k+1)
  gap : (∑ k ∈ Finset.range r, ‖q k‖ * radius^(k+1)) + ε < ‖C‖

theorem Leaf.checked {S : SeriesTrace F P} {u v t : I} {C : ℂ} {ε : ℝ}
    (L : Leaf S u v C ε) (ht : t ∈ Icc u v) :
    ‖F t - P t‖ ≤ ε ∧ ‖P t - C‖ + ε < ‖C‖ := by
  obtain ⟨_, hw, he⟩ := L.shift t ht
  exact ⟨(S.rounded (L.band t ht) L.hu L.hd L.hw).trans L.budget,
    chord_disk L.q he hw L.gap⟩

/-- No uniform leaf cost is required for the transfer. -/
noncomputable def fromLeaves (S : SeriesTrace F P)
    (N : ℕ) (v : ℕ → I) (c : ℕ → ℂ) (ε : ℕ → ℝ)
    (start : v 0 = 0) (finish : v N = 1) (order : ∀ i < N, v i ≤ v (i+1))
    (pcont : Continuous P) (pLoop : P 1 = P 0) (fcont : Continuous F) (fLoop : F 1 = F 0)
    (leaves : ∀ i < N, Leaf S (v i) (v (i+1)) (c i) (ε i))
    (lo : n - 1 < angle P v N) (hi : angle P v N < n + 1) : LocalTest F P n where
  D := {
    N := N, v := v, c := c, ε := 0, start := start, finish := finish,
    order := order, cont := pcont, closedLoop := pLoop, err := le_rfl, lo := lo, hi := hi,
    margin := by
      intro i hi t ht
      obtain ⟨hx, hy⟩ := (leaves i hi).checked ht
      exact lt_of_le_of_lt (add_le_add_right ((norm_nonneg _).trans hx) _) hy }
  ε := ε
  cont := fcont
  closedLoop := fLoop
  err := fun i hi t ht ↦ ((leaves i hi).checked ht).1
  margin := fun i hi t ht ↦ ((leaves i hi).checked ht).2

end Contours
