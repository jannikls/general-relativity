import Audit

noncomputable section
open Real MeasureTheory Set
namespace Audit
set_option maxHeartbeats 800000

/-- Assembly for a fixed representative distinct from H at critical density.
The analytic inputs retained here are stated for every positive area in this shape.
The finite strip needs one Epstein bound. Outside the strip use the row estimate. -/
theorem critical_nonhex
    (D W GH G : ℝ → ℝ) (L B T k y Y z : ℝ) (hL : 0 < L)
    (conv : ConvexOn ℝ univ W) (anti : Antitone W)
    (mont : ∀ u ∈ Ioo (0:ℝ) 1, 0 < D u)
    (dual : ∀ u ∈ Ioo (0:ℝ) 1, D u⁻¹ = D u/u)
    (hi : IntegrableOn (fun u => D u * unit u) (Ioo 0 1))
    (hr : ∀ a, 0 < a → IntegrableOn (raw D W a) (Ioi 0))
    (ht : ∀ a, 0 < a → IntegrableOn (fun u => D u * W (a/u)) (Ioo 0 1))
    (hf : ∀ a, 0 < a → IntegrableOn (fun u => D u * fold W a u) (Ioo 0 1))
    (heat : ∀ a, 0 < a → G a - GH a = ∫ u in Ioi (0:ℝ), raw D W a u)
    (tangent : ∀ a, 0 < a → W T-k*(a-T) ≤ W a)
    (turn : ∀ a, 0 < a → 2*L*(a-B)^2 ≤ GH a)
    (env : y ≤ Y → (∫ u in Ioo (0:ℝ) 1, D u * unit u) ≤ z)
    (margin : 0 < W T+k*(T-B)-k^2*z/(8*L))
    (rows : Y ≤ y → ∀ a, 0 < a → 0 < G a) :
    ∀ a, 0 < a → 0 < G a := by
  intro a ha
  rcases le_total y Y with hy|hy
  · have hg := integrated_gap D W conv anti ha.le (fun u hu => (mont u hu).le) hi (hf a ha)
    rw [← folded_integral D W a dual (hr a ha) (ht a ha),← heat a ha] at hg
    exact strict_strip hL (epstein_strict D mont hi) (env hy) margin (GH a) (G a) (W a)
      (turn a ha) hg (strip_intercept (tangent a ha))
  · exact rows hy a ha

theorem critical_zero_set {Shape : Type*} (H : Shape) (G : Shape → ℝ → ℝ)
    (B L : ℝ) (hl : 0 < L) (hz : G H B = 0)
    (turn : ∀ a, 0 < a → 2*L*(a-B)^2 ≤ G H a)
    (others : ∀ t, t ≠ H → ∀ a, 0 < a → 0 < G t a)
    (t : Shape) (a : ℝ) (ha : 0 < a) :
    0 ≤ G t a ∧ (G t a = 0 ↔ t = H ∧ a = B) := by
  by_cases e : t = H
  · subst t
    have h := turn a ha
    constructor
    · exact le_trans (by positivity) h
    · constructor
      · intro hg
        refine ⟨rfl, ?_⟩
        by_contra hn
        have hpos : 0 < 2*L*(a-B)^2 :=
          mul_pos (by positivity) (sq_pos_of_ne_zero (sub_ne_zero.mpr hn))
        linarith
      · rintro ⟨_,rfl⟩
        exact hz
  · have h := others t e a ha
    simp [e,h.ne',h.le]

theorem below_threshold {Shape : Type*} (G F : Shape → ℝ → ℝ)
    (critical : ∀ t a, 0 < a → 0 ≤ G t a)
    (strict : ∀ t a, 0 < a → G t a < F t a) :
    ∀ t a, 0 < a → 0 < F t a :=
  fun t a ha => (critical t a ha).trans_lt (strict t a ha)

/-- Either the old critical area or an earlier zero of W supplies a negative
witness on the nonnegative-weight side. -/
theorem contact_witness (W F : ℝ → ℝ) (B : ℝ) (hb : 0 < B) (hw : 0 < W 0)
    (hc : ContinuousOn W (Icc 0 B)) (h : F B < 0)
    (boxes : ∀ b ∈ Icc 0 B, W b = 0 → F b < 0) :
    ∃ b, 0 < b ∧ b ≤ B ∧ 0 ≤ W b ∧ F b < 0 := by
  rcases le_or_gt 0 (W B) with hp|hn
  · exact ⟨B,hb,le_rfl,hp,h⟩
  obtain ⟨b,hm,he⟩ := root_exists W hb.le hc hw hn
  have p := hm.1
  have ne : 0 ≠ b := by intro e; subst b; linarith
  exact ⟨b,lt_of_le_of_ne p ne,hm.2,he.ge,boxes b hm he⟩

theorem descending_contact (F W : ℝ → ℝ) (L b : ℝ) (hL : 0 < L) (hb : 0 < b)
    (hc : ContinuousOn F (Icc 0 b)) (hf : 0 < F 0) (hn : F b < 0)
    (hw : 0 ≤ W b) (ha : StrictAnti W) (g : ℝ → ℝ)
    (ht : ∀ a, 0 < a → ∀ x, 0 < x → F a + g a*(x-a) + 2*L*(x-a)^2 ≤ F x) :
    ∃ a, 0 < a ∧ a < b ∧ F a = 0 ∧ g a < 0 ∧ 0 < W a ∧
        ∀ x, 0 < x → x < a → 0 < F x := by
  obtain ⟨a,h,he⟩ := root_exists F hb.le hc hf hn
  have ha0 : 0 < a := lt_of_le_of_ne h.1 (by intro eq; subst a; linarith)
  have hab : a < b := lt_of_le_of_ne h.2 (by intro eq; subst a; linarith)
  have hg := descending_root hL (F b) (g a) hab hn (by linarith [ht a ha0 b hb])
  refine ⟨a,ha0,hab,he,hg,hw.trans_lt (ha hab),?_⟩
  intro x hx hxa
  have hp := mul_pos_of_neg_of_neg hg (sub_neg.mpr hxa)
  linarith [ht a ha0 x hx,mul_nonneg hL.le (sq_nonneg (x-a))]

end Audit
#print axioms Audit.critical_nonhex
#print axioms Audit.critical_zero_set
#print axioms Audit.below_threshold
#print axioms Audit.contact_witness
#print axioms Audit.descending_contact
