module
public import ModeBounds.Fourier

/-! Local input-error charge for a full complex DFT. The complex scale ρ
allows a rotated sampling circle. Distances use physical frequency units. -/
@[expose] public section
namespace Contours

open ModeBounds

noncomputable def cardinal (m : ℕ) (q : ℂ) : ℂ :=
  (∑ k ∈ Finset.range m, q^k) / (m:ℂ)

theorem cardinal_expansion (ω : ℂ) (m : ℕ) (v : ℕ → ℂ) (z : ℂ) :
    synth m (fourier ω m v) z =
      ∑ i ∈ Finset.range m, v i * cardinal m (z/ω^i) := by
  simp only [synth, fourier, cardinal, Finset.sum_div, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro k _
  rw [div_pow, ← pow_mul, ← pow_mul, mul_comm k i]
  ring

theorem cardinal_one {m : ℕ} (hm : 0 < m) {q : ℂ} (hq : ‖q‖ ≤ 1) :
    ‖cardinal m q‖ ≤ 1 := by
  rw [cardinal, norm_div, Complex.norm_natCast, div_le_iff₀ (by positivity), one_mul]
  apply (norm_sum_le _ _).trans
  calc
    _ ≤ ∑ _ ∈ Finset.range m, (1:ℝ) := by
      exact Finset.sum_le_sum (fun k _ ↦ by
        rw [norm_pow]
        exact pow_le_one₀ (norm_nonneg _) hq)
    _ = _ := by simp

theorem cardinal_distance {m : ℕ} (hm : 0 < m) {q : ℂ} (hq : ‖q‖ ≤ 1) :
    ‖cardinal m q‖ * m * ‖q-1‖ ≤ 2 := by
  rw [cardinal, norm_div, Complex.norm_natCast, div_mul_cancel₀ _ (by positivity),
    ← norm_mul, geom_sum_mul]
  have h : ‖q‖ ^ m ≤ 1 := pow_le_one₀ (norm_nonneg _) hq
  have he := norm_sub_le (q^m) 1
  rw [norm_one, norm_pow] at he
  linarith

noncomputable def charge (m : ℕ) (r d : ℝ) : ℝ :=
  if 0 < d then min 1 (2*r / (m*d)) else 1

theorem cardinal_weight {m : ℕ} (hm : 0 < m) {c ρ u z : ℂ}
    (hu : ‖u‖ = 1) (hz : ‖z‖ ≤ 1) {d : ℝ} (hd : d ≤ ‖c + ρ*z - (c + ρ*u)‖) :
    ‖cardinal m (z/u)‖ ≤ charge m ‖ρ‖ d := by
  have hq : ‖z/u‖ ≤ 1 := by rwa [norm_div, hu, div_one]
  have h := cardinal_one hm hq
  unfold charge
  split
  next hp =>
    refine le_min h ((le_div_iff₀ (by positivity)).mpr ?_)
    have hn : u ≠ 0 := by intro e; simp [e] at hu
    have he : c + ρ*z - (c + ρ*u) = ρ * ((z/u-1)*u) := by
      rw [sub_mul, div_mul_cancel₀ _ hn]
      ring
    rw [he, norm_mul, norm_mul, hu, mul_one] at hd
    calc
      _ = ‖cardinal m (z/u)‖ * m * d := by ring
      _ ≤ ‖cardinal m (z/u)‖ * m * (‖ρ‖ * ‖z/u-1‖) :=
        mul_le_mul_of_nonneg_left hd (by positivity)
      _ = (‖cardinal m (z/u)‖ * m * ‖z/u-1‖) * ‖ρ‖ := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (cardinal_distance hm hq) (norm_nonneg _)
  exact h

theorem segment_distance {s t p : ℂ} {h b : ℝ}
    (hs : ‖s-t‖ ≤ h) (hb : b ≤ ‖s-p‖) :
    max b (‖t-p‖ - h) ≤ ‖s-p‖ := by
  apply max_le hb
  have he := norm_sub_le_norm_sub_add_norm_sub t s p
  rw [norm_sub_rev t s] at he
  linarith

theorem rectangle_distance {s p : ℂ} {a b c d : ℝ}
    (ha : a ≤ s.re) (hb : s.re ≤ b) (hc : c ≤ s.im) (hd : s.im ≤ d) :
    max (max (a-p.re) (p.re-b)) (max (c-p.im) (p.im-d)) ≤ ‖s-p‖ := by
  have hr := abs_le.mp (Complex.abs_re_le_norm (s-p))
  have hi := abs_le.mp (Complex.abs_im_le_norm (s-p))
  rw [Complex.sub_re] at hr
  rw [Complex.sub_im] at hi
  refine max_le (max_le ?_ ?_) (max_le ?_ ?_) <;> linarith

/-- b is any lower bound from the whole rectangle. The midpoint distance
is recomputed separately on each edge piece. A nonpositive maximum uses 1. -/
noncomputable def segmentCharge (m : ℕ) (ω c ρ t : ℂ) (h : ℝ) (e b : ℕ → ℝ) : ℝ :=
  ∑ i ∈ Finset.range m, e i * charge m ‖ρ‖ (max (b i) (‖t-(c + ρ*ω^i)‖-h))

theorem subsegment_cardinal {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    {c ρ t z : ℂ} {h : ℝ} (hz : ‖z‖ ≤ 1) (hs : ‖c + ρ*z - t‖ ≤ h)
    {v w : ℕ → ℂ} {e b : ℕ → ℝ} (he : ∀ i < m, ‖v i - w i‖ ≤ e i)
    (hb : ∀ i < m, b i ≤ ‖c + ρ*z - (c + ρ*ω^i)‖) :
    ‖synth m (fourier ω m v) z - synth m (fourier ω m w) z‖ ≤
      segmentCharge m ω c ρ t h e b := by
  rw [cardinal_expansion, cardinal_expansion, ← Finset.sum_sub_distrib]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  have hi' := Finset.mem_range.mp hi
  rw [← sub_mul, norm_mul]
  have hu : ‖ω^i‖ = 1 := by rw [norm_pow, hω.norm'_eq_one hm.ne', one_pow]
  exact mul_le_mul (he i hi') (cardinal_weight hm hu hz (segment_distance hs (hb i hi')))
    (norm_nonneg _) ((norm_nonneg _).trans (he i hi'))

/-- The arithmetic term uses the full midpoint transform, even if d k
is set to zero above the retained order. No alias saving is assumed. -/
theorem subsegment_error {ω : ℂ} {m : ℕ} (hm : 0 < m) (hω : IsPrimitiveRoot ω m)
    {c ρ t z f : ℂ} {h : ℝ} (hz : ‖z‖ ≤ 1) (hs : ‖c + ρ*z - t‖ ≤ h)
    {a v w : ℕ → ℂ} (d : ℕ → ℂ) {e b : ℕ → ℝ} (he : ∀ i < m, ‖v i - w i‖ ≤ e i)
    (hb : ∀ i < m, b i ≤ ‖c + ρ*z - (c + ρ*ω^i)‖)
    (hv : ∀ i < m, HasSum (fun j ↦ a j * (ω^i)^j) (v i))
    (hf : HasSum (fun j ↦ a j * z^j) f)
    {M r : ℝ} (hr : 0 ≤ r) (hr1 : r < 1) (ha : ∀ j, ‖a j‖ ≤ M*r^j) :
    ‖f - synth m d z‖ ≤ 2*M*r^m/(1-r) + segmentCharge m ω c ρ t h e b +
      (∑ k ∈ Finset.range m, ‖fourier ω m w k - d k‖) := by
  apply (norm_sub_le_norm_sub_add_norm_sub f (synth m (fourier ω m w) z) _).trans
  apply add_le_add _ (synthesis_error _ _ hz)
  apply (norm_sub_le_norm_sub_add_norm_sub f (synth m (fourier ω m v) z) _).trans
  exact add_le_add (alias_error hm hω a v hv hz hf hr hr1 ha)
    (subsegment_cardinal hm hω hz hs he hb)

/-- The native test branches on the outward-rounded scale, avoiding
division if the lower bound is too small. -/
theorem native_charge {m : ℕ} (hm : 0 < m) {d r scale : ℝ} (hr : 0 ≤ r)
    (hs : 2*r/m ≤ scale) :
    charge m r d ≤ (if scale < d then scale/d else 1) := by
  have he : 0 ≤ scale := (by positivity : 0 ≤ 2*r/(m:ℝ)).trans hs
  unfold charge
  split
  next h =>
    split
    · apply (min_le_right _ _).trans
      rw [show 2*r/((m:ℝ)*d) = 2*r/m/d by field_simp]
      exact div_le_div_of_nonneg_right hs h.le
    exact min_le_left _ _
  next h =>
    rw [ite_eq_right (not_lt.mpr ((le_of_not_gt h).trans he))]

theorem charge_le_one (m : ℕ) (r d : ℝ) : charge m r d ≤ 1 := by
  unfold charge
  split
  · exact min_le_left _ _
  exact le_rfl

theorem charge_uniform (m : ℕ) (ω c ρ t : ℂ) (h : ℝ) (e b : ℕ → ℝ)
    (he : ∀ i < m, 0 ≤ e i) :
    segmentCharge m ω c ρ t h e b ≤ ∑ i ∈ Finset.range m, e i := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_of_le_one_right (he i (Finset.mem_range.mp hi)) (charge_le_one _ _ _)

theorem chord_half {a b : ℂ} {u : ℝ} (hu : 0 ≤ u) (hv : u ≤ 1) :
    ‖a + u*(b-a) - (a+b)/2‖ ≤ ‖a-b‖/2 := by
  rw [show a + u*(b-a) - (a+b)/2 = (((1/2-u:ℝ):ℂ))*(a-b) by
      push_cast; ring, norm_mul, Complex.norm_real, Real.norm_eq_abs]
  have h : |1/2-u| ≤ 1/2 := abs_le.mpr ⟨by linarith, by linarith⟩
  linarith only [mul_le_mul_of_nonneg_right h (norm_nonneg (a-b))]

end Contours
