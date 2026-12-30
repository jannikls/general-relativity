module
public import Charts.Series

/-! Entrywise, index-independent majorants for the two singular
resolvents. A scalar divisor alone would not give these estimates. -/
@[expose] public section
namespace Charts

variable {ι : Type*}

def Bounds (A : Matrix ι ι ℂ) (U : Matrix ι ι ℝ) : Prop :=
  ∀ i j, ‖A i j‖ ≤ U i j

theorem Bounds.add {A B : Matrix ι ι ℂ} {U V : Matrix ι ι ℝ}
    (h : Bounds A U) (g : Bounds B V) : Bounds (A+B) (U+V) :=
  fun i j ↦ (norm_add_le _ _).trans (add_le_add (h i j) (g i j))

theorem Bounds.scale {A : Matrix ι ι ℂ} {U : Matrix ι ι ℝ} (h : Bounds A U)
    {c : ℂ} {r : ℝ} (hc : ‖c‖ ≤ r) : Bounds (c • A) (r • U) := by
  intro i j
  simp only [Matrix.smul_apply, smul_eq_mul, norm_mul]
  exact mul_le_mul hc (h i j) (norm_nonneg _) ((norm_nonneg c).trans hc)

theorem Bounds.mul [Fintype ι] {A B : Matrix ι ι ℂ} {U V : Matrix ι ι ℝ}
    (h : Bounds A U) (g : Bounds B V) : Bounds (A*B) (U*V) := by
  intro i j
  rw [Matrix.mul_apply, Matrix.mul_apply]
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro k _
  rw [norm_mul]
  exact mul_le_mul (h i k) (g k j) (norm_nonneg _) ((norm_nonneg _).trans (h i k))

variable [DecidableEq ι]

theorem Bounds.one : Bounds (1 : Matrix ι ι ℂ) 1 := by
  intro i j
  by_cases he : i = j <;> simp [Matrix.one_apply, he]

noncomputable def centerH [Fintype ι] (U : Matrix ι ι ℝ) (u : ℝ) : Matrix ι ι ℝ :=
  (313:ℝ)⁻¹ • (1 + (313+u)⁻¹ • (U + (283:ℝ)⁻¹ • (U*U+u • U)))

noncomputable def charH (U : Matrix ι ι ℝ) : Matrix ι ι ℝ :=
  (313:ℝ)⁻¹ • (1 + (283:ℝ)⁻¹ • U)

theorem divisor_cost {z : ℂ} {r : ℝ} (hr : 0 < r) (hz : r ≤ ‖z‖) :
    z ≠ 0 ∧ ‖z⁻¹‖ ≤ r⁻¹ := by
  refine ⟨norm_pos_iff.mp (hr.trans_le hz),?_⟩
  rw [norm_inv]
  simpa only [one_div] using one_div_le_one_div_of_le hr hz

theorem base_cost {j : ℕ} (hj : 313 ≤ j) :
    (j:ℂ) ≠ 0 ∧ ‖(j:ℂ)⁻¹‖ ≤ (313:ℝ)⁻¹ := by
  apply divisor_cost (by norm_num)
  rw [Complex.norm_natCast]
  exact_mod_cast hj

variable [Fintype ι]

theorem char_envelope {T : Matrix ι ι ℂ} {U : Matrix ι ι ℝ} (h : Bounds T U)
    {t : ℂ} (ht : T*T = t • T) {j : ℕ} (hj : 313 ≤ j)
    (hg : 283 < ‖(j:ℂ)-t‖) :
    ∃ B, ((j:ℂ) • (1 : Matrix ι ι ℂ) - T) * B = 1 ∧ Bounds B (charH U) := by
  obtain ⟨ha,hb⟩ := base_cost hj
  obtain ⟨hc,hd⟩ := divisor_cost (by norm_num) hg.le
  exact ⟨_, ModeBounds.shifted_inverse T t j ht ha hc,
    (Bounds.one.add (h.scale hd)).scale hb⟩

theorem center_envelope {T : Matrix ι ι ℂ} {U : Matrix ι ι ℝ} (h : Bounds T U)
    {u : ℝ} (hu : 0 ≤ u) {t : ℂ}
    (ht : T * (T*T + (u:ℂ) • T) = t • (T*T + (u:ℂ) • T))
    {j : ℕ} (hj : 313 ≤ j) (hg : 283 < ‖(j:ℂ)-t‖) :
    ∃ B, ((j:ℂ) • (1 : Matrix ι ι ℂ) - T) * B = 1 ∧ Bounds B (centerH U u) := by
  obtain ⟨ha,hb⟩ := base_cost hj
  obtain ⟨hc,hd⟩ := divisor_cost (by norm_num) hg.le
  have hz : (313:ℝ)+u ≤ ‖(j:ℂ)+u‖ := by
    rw [← Complex.ofReal_natCast, ← Complex.ofReal_add, Complex.norm_real,
        Real.norm_of_nonneg (by positivity)]
    exact add_le_add_left (by exact_mod_cast hj) _
  obtain ⟨he,hf⟩ := divisor_cost (by positivity) hz
  have hq := (h.mul h).add (h.scale (show ‖(u:ℂ)‖ ≤ u by
    rw [Complex.norm_real,Real.norm_of_nonneg hu]))
  exact ⟨_, Reduction.center_inverse T _ t u j rfl ht ha he hc,
    (Bounds.one.add ((h.add (hq.scale hd)).scale hf)).scale hb⟩

theorem envelope_family (M : ℕ → Matrix ι ι ℂ) (H : Matrix ι ι ℝ)
    (h : ∀ n, ∃ B, M n * B = 1 ∧ Bounds B H) :
    ∃ D : ∀ i j, Entry ℂ (H i j),
      ∀ n, M n * Matrix.of (fun i j ↦ (D i j).d n) = 1 := by
  let B (n : ℕ) := Classical.choose (h n)
  have he (n : ℕ) : M n * B n = 1 ∧ Bounds (B n) H := Classical.choose_spec (h n)
  exact ⟨fun i j ↦ ⟨fun n ↦ B n i j,fun n ↦ (he n).2 i j⟩,fun n ↦ (he n).1⟩

omit [DecidableEq ι] in
theorem tape_bound [Nonempty ι] {H G : ι → ι → ℝ} {w r : ι → ℝ}
    (D : ∀ i j, Entry ℂ (H i j)) (A : ι → ι → Tail ℂ) (b : ι → Tail ℂ)
    (ha : ∀ i j, ‖A i j‖ ≤ G i j) (hb : ∀ j, ‖b j‖ ≤ r j)
    (hw : ∀ i, 0 < w i) {p E : ℝ} (hp : 0 < p) (hu : p < 950000)
    (row : ∀ i, 1000000 * act H (act G w) i < p * w i)
    (resid : ∀ i, 1000000 * act H r i < (1000000 - p) * w i * E) :
    ∃ e, recur D A b e = e ∧ (∀ i, ‖e i‖ ≤ w i * E) ∧
      ∀ u, recur D A b u = u → u = e := by
  have hc : p/1000000 < 1 := by linarith
  have hr (i : ι) : act H (act G w) i ≤ p/1000000 * w i := by
    linarith only [row i]
  obtain ⟨e,he,hb',uniq⟩ := series_tail D A b ha hb hw (by positivity) hc hr
  have hm : weightedMax w (act H r) ≤ E*(1-p/1000000) := by
    apply (weightedMax_le hw).mpr
    intro i
    linarith only [resid i]
  refine ⟨e,he,fun i ↦ (hb' i).trans ?_,uniq⟩
  rw [mul_div_assoc]
  exact mul_le_mul_of_nonneg_left ((div_le_iff₀ (sub_pos.mpr hc)).mpr hm) (hw i).le

end Charts
