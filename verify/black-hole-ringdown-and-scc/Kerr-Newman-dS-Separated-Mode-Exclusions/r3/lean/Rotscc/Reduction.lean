module

public import Rotscc.FirstContact
public import Rotscc.Escape

/-! Compactness at infinity and conditional reduction to the half-index line. -/

public section
namespace Rotscc
open Filter Set Metric Topology

/-- A convergent sequence of scaled parameters at a trapped limit has the
positive inverse-frequency gain. At an escaping limit the integrated
identity and small error imply the contradiction. The existence of those
estimates is explicitly an input. -/
theorem high_frequency_bound {X : Type*} [TopologicalSpace X] [FirstCountableTopology X]
    {K trapped : Set X} (hK : IsCompact K) (pole : ℝ → ℝ → X → Prop)
    (ht : ∀ (t β : ℕ → ℝ) (x : ℕ → X) (p : X), p ∈ K → p ∈ trapped →
      Tendsto t atTop atTop → Tendsto x atTop (𝓝 p) →
      (∀ n, pole (t n) (β n) (x n) ∧ β n ≤ 1 / 2) →
      ∃ c : ℝ, 0 < c ∧ ∀ᶠ n in atTop, 1 / 2 + c / t n ≤ β n)
    (he : ∀ (t β : ℕ → ℝ) (x : ℕ → X) (p : X), p ∈ K → p ∉ trapped →
      Tendsto t atTop atTop → Tendsto x atTop (𝓝 p) →
      (∀ n, pole (t n) (β n) (x n) ∧ β n ≤ 1 / 2) →
      ∃ α δ C : ℝ, 0 < α ∧ 0 < δ ∧ 0 ≤ C ∧
        ∀ᶠ n in atTop, ∃ U V : ℝ, 0 < U ^ 2 + V ^ 2 ∧
          α * δ / 2 * (U ^ 2 + V ^ 2) ≤ C * α * (1 / t n) * U * V) :
    ∃ T : ℝ, ∀ t β x, x ∈ K → pole t β x → β ≤ 1 / 2 → t ≤ T := by
  by_contra! h
  choose t β x hx hp hb hlarge using (fun n : ℕ => h n)
  have htend : Tendsto t atTop atTop :=
    tendsto_atTop_mono (fun n => (hlarge n).le) tendsto_natCast_atTop_atTop
  obtain ⟨p, hpk, φ, hm, hlim⟩ := hK.tendsto_subseq hx
  have ht' := htend.comp hm.tendsto_atTop
  have hseq : ∀ n, pole ((t ∘ φ) n) ((β ∘ φ) n) ((x ∘ φ) n) ∧ (β ∘ φ) n ≤ 1 / 2 :=
    fun n => ⟨hp _, hb _⟩
  by_cases hpt : p ∈ trapped
  · obtain ⟨c, hc, hgain⟩ := ht _ _ _ p hpk hpt ht' hlim hseq
    obtain ⟨n, hn, hn'⟩ := (hgain.and (ht'.eventually (eventually_gt_atTop 0))).exists
    exact (not_le_of_gt (lt_add_of_pos_right (1/2 : ℝ) (div_pos hc hn')))
      (hn.trans (hseq n).2)
  · obtain ⟨α, δ, C, ha, hd, hc, hesc⟩ := he _ _ _ p hpk hpt ht' hlim hseq
    obtain ⟨n, ⟨U, V, hpos, hi⟩, hn⟩ :=
      (hesc.and (ht'.eventually (eventually_gt_atTop (C / δ)))).exists
    have htn := lt_of_le_of_lt (div_nonneg hc hd.le) hn
    have hsmall : C * (1 / (t ∘ φ) n) < δ := by
      rw [← mul_div_assoc, mul_one, div_lt_iff₀ htn, mul_comm]
      exact (div_lt_iff₀ hd).mp hn
    exact escape_absorb ha (mul_nonneg hc (one_div_pos.mpr htn).le) hsmall hpos hi

/-- A real-frequency bound and the angular estimates in (15) give a
literal compact box, including signed azimuth. -/
theorem joint_bounds {l u a G T : ℝ} {m : ℤ} {z L : ℂ} (ha : a ∈ Icc l u)
    (hg : |z.re| ≤ G) (ht : |z.im| ≤ T) (hm : |(m : ℝ)| ≤ 100 / 3 * |z.im|)
    (hL : ‖L‖ ≤ 10 + 4037 * z.im ^ 2) :
    (a, m, z, L) ∈ bounds l u (G + T) (10 + 4037 * T ^ 2) ⌈100 / 3 * T⌉ := by
  have hm' : |(m : ℝ)| ≤ ↑⌈100 / 3 * T⌉ := hm.trans
    ((mul_le_mul_of_nonneg_left ht (by norm_num : (0 : ℝ) ≤ 100 / 3)).trans (Int.le_ceil _))
  have hm'' := abs_le.mp hm'
  have hL' := pow_le_pow_left₀ (abs_nonneg z.im) ht 2
  rw [sq_abs] at hL'
  refine ⟨ha, ⟨?_, ?_⟩, mem_closedBall_zero_iff.mpr
    ((Complex.norm_le_abs_re_add_abs_im z).trans (add_le_add hg ht)),
    mem_closedBall_zero_iff.mpr (by linarith)⟩
  · exact_mod_cast hm''.1
  · exact_mod_cast hm''.2

theorem line_suffices {S : Set (ℝ × ℂ)} {g : ℝ → ℝ} {l u : ℝ}
    (hK : IsCompact S) (hg : Continuous g)
    (hbox : ∀ p ∈ S, l < p.1 ∧ p.1 ≤ u ∧ 0 < p.2.re ∧ p.2.re ≤ g p.1)
    (hc : ∀ p ∈ S, p.2.re < g p.1 → hasChart S g l u p.1 p.2)
    (hline : ∀ p ∈ S, p.2.re ≠ g p.1) : S = ∅ := by
  by_contra hn
  obtain ⟨p, hp, he, _⟩ := first_contact hK (ne_empty_iff_nonempty.mp hn) hg hbox hc
  exact hline p hp he

theorem onset_infimum {O : Set ℝ} {u v : ℝ} (hu : u < v)
    (hleft : ∀ a ∈ O, u < a) (hright : Ioc u v ⊆ O) :
    sInf O = u ∧ u ∉ O := by
  have hglb : IsGLB O u := by
    refine ⟨fun a ha => (hleft a ha).le, ?_⟩
    intro b hb
    by_contra! h
    obtain ⟨x, hx, hx'⟩ := exists_between (lt_min hu h)
    exact (not_le_of_gt (lt_of_lt_of_le hx' (min_le_right _ _)))
      (hb (hright ⟨hx, (hx'.trans_le (min_le_left _ _)).le⟩))
  exact ⟨hglb.sInf_eq, fun h => (lt_irrefl _) (hleft u h)⟩

end Rotscc
