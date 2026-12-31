import Mathlib
open Set
namespace KerrAngleQES

/-- Weak maximum principle for the angular QES equation `-((1-x²)y')' + q y = -g` on `[-1,1]`, regular at both poles. -/
theorem weak_max {y dy q g : ℝ → ℝ}
    (hy : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt y (dy x) x)
    (hP : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt (fun t => (1 - t^2) * dy t) (q x * y x + g x) x)
    (hq : ∀ x ∈ Icc (-1:ℝ) 1, 0 < q x) (hg : ∀ x ∈ Icc (-1:ℝ) 1, 0 ≤ g x) :
    ∀ x ∈ Icc (-1:ℝ) 1, y x ≤ 0 := by
  have hc : ContinuousOn y (Icc (-1:ℝ) 1) := fun x hx => (hy x hx).continuousAt.continuousWithinAt
  obtain ⟨z, hz, hmax⟩ := isCompact_Icc.exists_isMaxOn (⟨0, by norm_num⟩ : (Icc (-1:ℝ) 1).Nonempty) hc
  intro x hx
  refine le_trans (hmax hx) ?_
  by_contra hcon
  have hpos : 0 < y z := not_le.mp hcon
  have hPz : (1 - z^2) * dy z = 0 := by
    rcases eq_or_lt_of_le hz.1 with h | h
    · rw [← h]; norm_num
    rcases eq_or_lt_of_le hz.2 with h' | h'
    · rw [h']; norm_num
    have hl : IsLocalMax y z := hmax.isLocalMax (Icc_mem_nhds h h')
    rw [hl.hasDerivAt_eq_zero (hy z hz)]; ring
  obtain ⟨d, hd, hball⟩ := Metric.eventually_nhds_iff.mp
    ((hy z hz).continuousAt.eventually (lt_mem_nhds hpos))
  have mono : ∀ u v : ℝ, -1 ≤ u → v ≤ 1 → (∀ t ∈ Icc u v, 0 < y t) →
      StrictMonoOn (fun t => (1 - t^2) * dy t) (Icc u v) := by
    intro u v hu hv hyp
    refine strictMonoOn_of_deriv_pos (convex_Icc _ _)
      (fun t ht => (hP t ⟨hu.trans ht.1, ht.2.trans hv⟩).continuousAt.continuousWithinAt) ?_
    intro t ht
    rw [interior_Icc] at ht
    have ht1 : t ∈ Icc (-1:ℝ) 1 := ⟨by linarith [ht.1], by linarith [ht.2]⟩
    rw [(hP t ht1).deriv]
    have := mul_pos (hq t ht1) (hyp t ⟨ht.1.le, ht.2.le⟩)
    linarith [hg t ht1]
  rcases eq_or_lt_of_le hz.2 with h1 | h1
  · set w := max (1 - d/2) 0 with hw
    have w0 : 0 ≤ w := le_max_right _ _
    have w1 : w < 1 := max_lt (by linarith) (by norm_num)
    have hyp : ∀ t ∈ Icc w 1, 0 < y t := by
      intro t ht; apply hball
      have : 1 - d/2 ≤ t := (le_max_left _ _).trans ht.1
      rw [Real.dist_eq, h1, abs_lt]; constructor <;> linarith [ht.2]
    have hm := mono w 1 (by linarith) le_rfl hyp
    have ha : StrictAntiOn y (Icc w 1) := by
      refine strictAntiOn_of_deriv_neg (convex_Icc _ _)
        (fun t ht => (hy t ⟨by linarith [ht.1], ht.2⟩).continuousAt.continuousWithinAt) ?_
      intro t ht
      rw [interior_Icc] at ht
      rw [(hy t ⟨by linarith [ht.1], ht.2.le⟩).deriv]
      have h2 := hm ⟨ht.1.le, ht.2.le⟩ ⟨w1.le, le_rfl⟩ ht.2
      simp only at h2
      have h3 : (1 - t^2) * dy t < 0 := by simpa using h2
      have h4 : 0 < 1 - t^2 := by nlinarith [ht.1, ht.2]
      by_contra h5
      have := mul_nonneg h4.le (not_lt.mp h5)
      linarith
    have h6 := ha ⟨le_rfl, w1.le⟩ ⟨w1.le, le_rfl⟩ w1
    have h7 : y w ≤ y z := hmax ⟨by linarith, w1.le⟩
    rw [h1] at h7; linarith
  · set w := min (z + d/2) 1 with hw
    have w1 : w ≤ 1 := min_le_right _ _
    have zw : z < w := lt_min (by linarith) h1
    have hyp : ∀ t ∈ Icc z w, 0 < y t := by
      intro t ht; apply hball
      have : t ≤ z + d/2 := ht.2.trans (min_le_left _ _)
      rw [Real.dist_eq, abs_lt]; constructor <;> linarith [ht.1]
    have hm := mono z w hz.1 w1 hyp
    have ha : StrictMonoOn y (Icc z w) := by
      refine strictMonoOn_of_deriv_pos (convex_Icc _ _)
        (fun t ht => (hy t ⟨hz.1.trans ht.1, ht.2.trans w1⟩).continuousAt.continuousWithinAt) ?_
      intro t ht
      rw [interior_Icc] at ht
      rw [(hy t ⟨by linarith [ht.1, hz.1], by linarith [ht.2]⟩).deriv]
      have h2 := hm ⟨le_rfl, zw.le⟩ ⟨ht.1.le, ht.2.le⟩ ht.1
      simp only at h2
      rw [hPz] at h2
      have h4 : 0 < 1 - t^2 := by nlinarith [ht.1, ht.2, hz.1]
      exact (pos_iff_pos_of_mul_pos h2).mp h4
    have h6 := ha ⟨le_rfl, zw.le⟩ ⟨zw.le, le_rfl⟩ zw
    have h7 : y w ≤ y z := hmax ⟨by linarith [hz.1], w1⟩
    linarith

/-- Quantitative form: if `g ≥ g0 ≥ 0` and `0 < q ≤ Q` then `y ≤ -g0/Q` at every angle. -/
theorem strict_inside {y dy q g : ℝ → ℝ} {g0 Q : ℝ} (hQ : 0 < Q) (h0 : 0 ≤ g0)
    (hy : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt y (dy x) x)
    (hP : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt (fun t => (1 - t^2) * dy t) (q x * y x + g x) x)
    (hq : ∀ x ∈ Icc (-1:ℝ) 1, 0 < q x) (hqQ : ∀ x ∈ Icc (-1:ℝ) 1, q x ≤ Q)
    (hg : ∀ x ∈ Icc (-1:ℝ) 1, g0 ≤ g x) :
    ∀ x ∈ Icc (-1:ℝ) 1, y x ≤ -(g0 / Q) := by
  intro x hx
  have h := weak_max (y := fun t => y t + g0 / Q) (dy := dy) (q := q) (g := fun t => g t - q t * (g0 / Q))
    (fun t ht => (hy t ht).add_const _)
    (fun t ht => by
      have := hP t ht
      convert this using 1; ring)
    hq (fun t ht => by
      have h1 : q t * (g0 / Q) ≤ Q * (g0 / Q) := by
        have : 0 ≤ g0 / Q := by positivity
        exact mul_le_mul_of_nonneg_right (hqQ t ht) this
      have h2 : Q * (g0 / Q) = g0 := by field_simp
      linarith [hg t ht]) x hx
  linarith

/-- Opposite source sign: if the horizon flux obeys `T ≤ 0` at every angle the apparent horizon is not inside the event horizon. -/
theorem ah_outside_of_nec_violation {y dy q g : ℝ → ℝ}
    (hy : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt y (dy x) x)
    (hP : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt (fun t => (1 - t^2) * dy t) (q x * y x + g x) x)
    (hq : ∀ x ∈ Icc (-1:ℝ) 1, 0 < q x) (hg : ∀ x ∈ Icc (-1:ℝ) 1, g x ≤ 0) :
    ∀ x ∈ Icc (-1:ℝ) 1, 0 ≤ y x := by
  intro x hx
  have h := weak_max (y := fun t => -y t) (dy := fun t => -dy t) (q := q) (g := fun t => -g t)
    (fun t ht => (hy t ht).neg)
    (fun t ht => by
      have := (hP t ht).neg
      convert this using 1
      · funext s; simp only [Pi.neg_apply]; ring
      · ring)
    hq (fun t ht => by linarith [hg t ht]) x hx
  linarith

/-- A QES outside the apparent horizon at one angle forces `T_kk > 0` somewhere on the horizon. -/
theorem protrusion_needs_positive_flux {yQ dQ yH dH q G T : ℝ → ℝ}
    (hQ : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt yQ (dQ x) x)
    (hQ' : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt (fun t => (1 - t^2) * dQ t) (q x * yQ x + G x) x)
    (hH : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt yH (dH x) x)
    (hH' : ∀ x ∈ Icc (-1:ℝ) 1, HasDerivAt (fun t => (1 - t^2) * dH t) (q x * yH x + T x) x)
    (hq : ∀ x ∈ Icc (-1:ℝ) 1, 0 < q x) (hG : ∀ x ∈ Icc (-1:ℝ) 1, 0 ≤ G x)
    {x0 : ℝ} (hx0 : x0 ∈ Icc (-1:ℝ) 1) (hp : yH x0 < yQ x0) : ∃ x ∈ Icc (-1:ℝ) 1, 0 < T x := by
  by_contra hcon
  push Not at hcon
  have h1 := weak_max hQ hQ' hq hG x0 hx0
  have h2 := ah_outside_of_nec_violation hH hH' hq hcon x0 hx0
  linarith

/-- The Kerr potential `q/s = 1 - s(1-s)/(4(1+s)) sin²θ` lies in `[(1+2√2)/4, 1]`; here with `w = √2`. -/
theorem kerr_potential_bounds {s u w : ℝ} (hs : 0 < s) (hs1 : s ≤ 1) (hu : 0 ≤ u) (hu1 : u ≤ 1)
    (_hw : 0 ≤ w) (hw2 : w^2 = 2) :
    (1 + 2*w)/4 ≤ 1 - s*(1-s)/(4*(1+s))*u ∧ 1 - s*(1-s)/(4*(1+s))*u ≤ 1 := by
  have hp : 0 < 4*(1+s) := by linarith
  have h0 : 0 ≤ s*(1-s)/(4*(1+s)) := div_nonneg (mul_nonneg hs.le (by linarith)) hp.le
  have h1 : s*(1-s)/(4*(1+s)) ≤ (3 - 2*w)/4 := by
    rw [div_le_div_iff₀ hp (by norm_num)]
    nlinarith [sq_nonneg (s - (w - 1))]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left hu1 h0]
  · linarith [mul_nonneg h0 hu]

/-- `r = r₊ + Y e^{κv}` is null at first order: `(r₊-r₋) = 2κ(r₊²+a²)`. -/
theorem null_at_first_order {rp rm a k : ℝ} (h : 0 < rp^2 + a^2) (hk : k = (rp - rm)/(2*(rp^2+a^2))) :
    (rp - rm) - 2*k*(rp^2+a^2) = 0 := by
  rw [hk]; field_simp; ring

/-- Steady-state nesting: the QES world-tube tangent has norm `-2κyc`, `c>0`; it is spacelike iff `y<0`. -/
theorem nested_iff_inside {k c y : ℝ} (hk : 0 < k) (hc : 0 < c) : 0 < -2*k*y*c ↔ y < 0 := by
  have h : 0 < k*c := mul_pos hk hc
  constructor
  · intro h1; by_contra h2
    have := mul_nonneg h.le (not_lt.mp h2); nlinarith
  · intro h1; have := mul_pos_of_neg_of_neg (neg_neg_of_pos h) h1; nlinarith

/-- Steady-state quantum focusing: `Θ_λ = (L + Θ/λ)/κ` is nonincreasing in `λ>0` iff `Θ ≥ 0`. -/
theorem qfc_iff_gsl {L T k l1 l2 : ℝ} (hk : 0 < k) (h1 : 0 < l1) (h12 : l1 < l2) :
    (L + T/l2)/k ≤ (L + T/l1)/k ↔ 0 ≤ T := by
  have h2 : 0 < l2 := h1.trans h12
  rw [div_le_div_iff_of_pos_right hk, add_le_add_iff_left, div_le_div_iff₀ h2 h1]
  constructor
  · intro h; nlinarith
  · intro h; nlinarith

/-- Areas: with `Q = SEH - G`, `H = SEH - T` and `A = G - T`, the QES is outside the AH and inside the EH iff `A < 0`, given `G > 0`; then `T > 0`. -/
theorem ordering {Q H E G T : ℝ} (hG : 0 < G) (hQ : Q = E - G) (hH : H = E - T) :
    (H < Q ↔ G - T < 0) ∧ Q < E ∧ (H < Q → 0 < T) := by
  subst hQ hH
  refine ⟨⟨fun h => by linarith, fun h => by linarith⟩, by linarith, fun h => by linarith⟩

/-- Parity-summed `ℓ=m=2` graviton profile `(1+x)⁴+(1-x)⁴` is smallest at the equator (2) and largest at the poles (16). -/
theorem graviton_polar {x : ℝ} (h : x^2 ≤ 1) : 2 ≤ (1+x)^4 + (1-x)^4 ∧ (1+x)^4 + (1-x)^4 ≤ 16 := by
  have e : (1+x)^4 + (1-x)^4 = 2 + 12*x^2 + 2*(x^2)^2 := by ring
  rw [e]; constructor <;> nlinarith [sq_nonneg x, sq_nonneg (x^2)]
end KerrAngleQES
#print axioms KerrAngleQES.weak_max
#print axioms KerrAngleQES.strict_inside
#print axioms KerrAngleQES.protrusion_needs_positive_flux
#print axioms KerrAngleQES.kerr_potential_bounds
#print axioms KerrAngleQES.null_at_first_order
#print axioms KerrAngleQES.nested_iff_inside
#print axioms KerrAngleQES.qfc_iff_gsl
#print axioms KerrAngleQES.ordering
#print axioms KerrAngleQES.graviton_polar
