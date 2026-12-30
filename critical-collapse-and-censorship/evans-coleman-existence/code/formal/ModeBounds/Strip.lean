module
public import ModeBounds.Axial

/-!
The uniform strip is the common height of three families of rectangles.
All bounds below are exact decimal rationals. The contour and current
inputs retain their distinct geometric domains.
-/
@[expose] public section
namespace ModeBounds

/-- Each finite input includes the count and the map from physical
solutions to the analytic test. Each current input includes the
gauge reduction and both sphere tests. -/
structure StripData (P : ℕ → ℂ → Prop) (r : ℂ) : Prop where
  first : ∀ l s, HalfPlane s → l < 16 → s.re ≤ 8.9 → |s.im| ≤ 15.495 →
    FiniteLink r s (P l s) l
  second : ∀ l s, HalfPlane s → 16 ≤ l → l < 28 → s.re ≤ 8.45 → |s.im| ≤ 15.63 →
    FiniteLink r s (P l s) l
  third : ∀ l s, HalfPlane s → 28 ≤ l → l < 108 → s.re ≤ 8.9 → |s.im| ≤ 15.74 →
    FiniteLink r s (P l s) l
  growth : ∀ l (s : ℂ), 8.9 ≤ s.re → Nonempty (GaugeProblem s (P l s))
  right : ∀ l (s : ℂ), 16 ≤ l → 8.45 ≤ s.re → Nonempty (GaugeProblem s (P l s))
  capped : ∀ l s, HalfPlane s → 108 ≤ l → ‖s‖ ≤ 35 → Nonempty (GaugeProblem s (P l s))

/-- The order-16 cap can be used throughout the strip once the
large-real-part alternative has been removed. -/
theorem strip_modulus {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9)
    (hi : |s.im| ≤ 15.495) : ‖s‖ ≤ 35 := by
  unfold HalfPlane at hs
  obtain ⟨hl, hu⟩ := abs_le.mp hi
  have hx : s.re^2 ≤ (8.9:ℝ)^2 := by nlinarith
  have hy : s.im^2 ≤ (15.495:ℝ)^2 := by nlinarith
  apply le_of_sq_le_sq _ (by norm_num)
  rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]
  nlinarith only [hx, hy]

theorem StripData.cover {P : ℕ → ℂ → Prop} {r : ℂ} (data : StripData P r)
    (l : ℕ) (s : ℂ) (hs : HalfPlane s) (hi : |s.im| ≤ 15.495) : Covered P r l s := by
  rcases le_or_gt 8.9 s.re with hg|hg
  · exact Or.inl (data.growth l s hg)
  rcases lt_or_ge l 16 with h16|h16
  · exact Or.inr (data.first l s hs h16 hg.le hi)
  rcases le_or_gt 8.45 s.re with hr|hr
  · exact Or.inl (data.right l s h16 hr)
  rcases lt_or_ge l 28 with h28|h28
  · exact Or.inr (data.second l s hs h16 h28 hr.le (hi.trans (by norm_num)))
  rcases lt_or_ge l 108 with h108|h108
  · exact Or.inr (data.third l s hs h28 h108 hg.le (hi.trans (by norm_num)))
  exact Or.inl (data.capped l s hs h108 (strip_modulus hs hg hi))

/-- All angular degrees and both parities, including the boundary
of the strip. Only the six local analytic inputs above are needed
for polar coverage. The mode existence and axial reduction are separate. -/
theorem strip_spectrum {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (growth : 0 < r.re) (realMode : r.im = 0)
    (data : StripData P r) (axial : AxialReduction A) :
    (0 < r.re ∧ P 0 r ∧ HalfPlane r ∧ |r.im| ≤ 15.495) ∧
      ∀ l s, HalfPlane s → |s.im| ≤ 15.495 →
        (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨growth, existsMode, ?_, ?_⟩, ?_⟩
  · unfold HalfPlane
    linarith
  · rw [realMode, abs_zero]
    norm_num
  intro l s hs hi
  refine ⟨⟨(data.cover l s hs hi).classify, ?_⟩, axial_exclusion axial l s hs⟩
  rintro ⟨rfl, rfl⟩
  exact existsMode

end ModeBounds
