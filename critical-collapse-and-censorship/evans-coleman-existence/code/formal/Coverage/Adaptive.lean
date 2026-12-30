module
public import Charts.Envelope

/-! A sampled transfer may choose any stopping order. All inverse costs
are evaluated at the first discarded index. The defect of the product
and the entire coefficient uncertainty both enter the forcing term. -/
@[expose] public section
namespace Coverage

open Charts

theorem clip_gap {a j : ℕ} (hj : a ≤ j) (t : ℂ) :
    Real.sqrt ((max 0 ((a:ℝ)-t.re))^2 + t.im^2) ≤ ‖(j:ℂ)-t‖ := by
  apply Real.sqrt_le_iff.mpr
  refine ⟨norm_nonneg _,?_⟩
  rw [Complex.sq_norm, Complex.normSq_apply,Complex.sub_re,Complex.sub_im,
    Complex.natCast_re,Complex.natCast_im,zero_sub]
  have h : (a:ℝ) ≤ j := by exact_mod_cast hj
  rw [← sq,← sq,neg_sq]
  apply add_le_add_left
  rcases le_total 0 ((a:ℝ)-t.re) with ha|ha
  · rw [max_eq_right ha]
    exact pow_le_pow_left₀ ha (by linarith) _
  rw [max_eq_left ha,zero_pow (by decide)]
  exact sq_nonneg _

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem variable_inverse {T : Matrix ι ι ℂ} {U : Matrix ι ι ℝ} (h : Bounds T U)
    {t : ℂ} (ht : T*T = t • T) {a j : ℕ} (ha : 0 < a) (hj : a ≤ j)
    {g : ℝ} (hg : 0 < g) (htg : g ≤ ‖(j:ℂ)-t‖) :
    ∃ B, ((j:ℂ) • (1 : Matrix ι ι ℂ) - T) * B = 1 ∧
      Bounds B ((a:ℝ)⁻¹ • (1 + g⁻¹ • U)) := by
  have hn : (a:ℝ) ≤ ‖(j:ℂ)‖ := by rw [Complex.norm_natCast]; exact_mod_cast hj
  obtain ⟨h0,h1⟩ := divisor_cost (by positivity) hn
  obtain ⟨h2,h3⟩ := divisor_cost hg htg
  exact ⟨_, ModeBounds.shifted_inverse T t j ht h0 h2,
    (Bounds.one.add (h.scale h3)).scale h1⟩

theorem variable_center {T : Matrix ι ι ℂ} {U V : Matrix ι ι ℝ} (h : Bounds T U)
    {u : ℝ} (hu : 0 ≤ u) {t : ℂ}
    (hv : Bounds (T*T + (u:ℂ) • T) V)
    (ht : T * (T*T + (u:ℂ) • T) = t • (T*T + (u:ℂ) • T))
    {a j : ℕ} (ha : 0 < a) (hj : a ≤ j) {g : ℝ} (hg : 0 < g) (htg : g ≤ ‖(j:ℂ)-t‖) :
    ∃ B, ((j:ℂ) • (1 : Matrix ι ι ℂ) - T) * B = 1 ∧
      Bounds B ((a:ℝ)⁻¹ • (1 + ((a:ℝ)+u)⁻¹ • (U + g⁻¹ • V))) := by
  have hn : (a:ℝ) ≤ ‖(j:ℂ)‖ := by rw [Complex.norm_natCast]; exact_mod_cast hj
  obtain ⟨h0,h1⟩ := divisor_cost (by positivity) hn
  obtain ⟨h2,h3⟩ := divisor_cost hg htg
  have hz : (a:ℝ)+u ≤ ‖(j:ℂ)+u‖ := by
    rw [← Complex.ofReal_natCast, ← Complex.ofReal_add, Complex.norm_real,
        Real.norm_of_nonneg (by positivity)]
    exact add_le_add_left (by exact_mod_cast hj) _
  obtain ⟨h4,h5⟩ := divisor_cost (by positivity) hz
  exact ⟨_, Reduction.center_inverse T _ t u j rfl ht h0 h4 h2,
    (Bounds.one.add ((h.add (hv.scale h3)).scale h5)).scale h1⟩

noncomputable def suffix (a : ℕ) (u : Tail ℂ) : Tail ℂ :=
  ⟨fun n ↦ u (n+a),
   mem_of_envelope ((summable_nat_add_iff a).mpr (norm_sum u).summable) (fun _ ↦ le_rfl)⟩

theorem suffix_norm (a : ℕ) (u : Tail ℂ) : ‖suffix a u‖ ≤ ‖u‖ := by
  have he := (hasSum_nat_add_iff' a).mpr (norm_sum u)
  have he' : ‖suffix a u‖ = ‖u‖ - ∑ j ∈ Finset.range a, ‖u j‖ :=
    (norm_sum (suffix a u)).unique he
  rw [he']
  exact sub_le_self _ (Finset.sum_nonneg fun _ _ ↦ norm_nonneg _)

theorem suffix_sub (a : ℕ) (u v : Tail ℂ) :
    suffix a (u-v) = suffix a u - suffix a v := by
  apply lp.ext
  rfl

theorem conv_diff (u v p : Tail ℂ) : conv (u-v) p = conv u p - conv v p := by
  apply lp.ext
  funext n
  change (∑ k ∈ Finset.range (n+1), (u k-v k) * p (n-k)) =
    (∑ k ∈ Finset.range (n+1), u k * p (n-k)) -
    (∑ k ∈ Finset.range (n+1), v k * p (n-k))
  simp only [sub_mul, Finset.sum_sub_distrib]

omit [DecidableEq ι] in
theorem product_defect (a : ℕ) (u v p : ι → Tail ℂ)
    {err : ι → ℝ} (he : ∀ j, ‖u j - v j‖ ≤ err j) :
    ‖suffix a (∑ j, conv (u j) (p j))‖ ≤
      ‖suffix a (∑ j, conv (v j) (p j))‖ + ∑ j, err j * ‖p j‖ := by
  have h := norm_le_norm_add_norm_sub' (suffix a (∑ j, conv (u j) (p j)))
    (suffix a (∑ j, conv (v j) (p j)))
  apply h.trans
  apply add_le_add_right
  rw [← suffix_sub, ← Finset.sum_sub_distrib]
  apply (suffix_norm _ _).trans
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro j _
  rw [← conv_diff]
  exact (conv_norm _ _).trans (mul_le_mul_of_nonneg_right (he j) (norm_nonneg _))

omit [DecidableEq ι] in
theorem adaptive_transfer [Nonempty ι] (a : ℕ)
    {H G : ι → ι → ℝ} {w r : ι → ℝ} {k : ℝ}
    (D : ∀ i j, Entry ℂ (H i j)) (A U V : ι → ι → Tail ℂ) (p : ι → Tail ℂ)
    (err : ι → ι → ℝ) (he : ∀ i j, ‖U i j - V i j‖ ≤ err i j)
    (ha : ∀ i j, ‖A i j‖ ≤ G i j)
    (hb : ∀ i, ‖suffix a (∑ j, conv (V i j) (p j))‖ + ∑ j, err i j * ‖p j‖ ≤ r i)
    (hw : ∀ i, 0 < w i) (hk : 0 ≤ k) (hc : k < 1)
    (row : ∀ i, act H (act G w) i ≤ k * w i) :
    let b := fun i ↦ suffix a (∑ j, conv (U i j) (p j))
    ∃ e, recur D A b e = e ∧
      (∀ i, ‖∑' n : ℕ, (1:ℂ)^(a+n) • e i n‖ ≤ w i * weightedMax w (act H r) / (1 - k)) ∧
      ∀ u, recur D A b u = u → u = e := by
  intro b
  have ht (i : ι) : ‖b i‖ ≤ r i := (product_defect a (U i) (V i) p (he i)).trans (hb i)
  obtain ⟨e,he,hr,hu⟩ := series_tail D A b ha ht hw hk hc row
  exact ⟨e,he,fun i ↦ (tail_evaluation (e i) a (by simp : ‖(1:ℂ)‖ ≤ 1)).2.trans (hr i),hu⟩

end Coverage
