module
public import Charts.Light

/-! Exact de Casteljau recurrence. At x = 0 the quotient polynomial has
the same definition as at all other values of the parameter. -/
@[expose] public section
namespace Contours

noncomputable def bern : ℕ → (ℕ → ℝ) → ℝ → ℝ
  | 0, f, _ => f 0
  | n+1, f, x => (1-x)*bern n f x + x*bern n (fun i ↦ f (i+1)) x

theorem bern_add (n : ℕ) (f g : ℕ → ℝ) (x : ℝ) :
    bern n (fun i ↦ f i + g i) x = bern n f x + bern n g x := by
  induction n generalizing f g with
  | zero => rfl
  | succ n ih =>
    simp only [bern, ih]
    ring

theorem bern_const (n : ℕ) (a x : ℝ) : bern n (fun _ ↦ a) x = a := by
  induction n with
  | zero => rfl
  | succ n ih => rw [bern, ih]; ring

theorem bern_scale (n : ℕ) (a x : ℝ) (f : ℕ → ℝ) :
    bern n (fun i ↦ a*f i) x = a * bern n f x := by
  induction n generalizing f with
  | zero => rfl
  | succ n ih =>
    simp only [bern, ih]
    ring

theorem bern_endpoints (n : ℕ) (f : ℕ → ℝ) :
    bern n f 0 = f 0 ∧ bern n f 1 = f n := by
  induction n generalizing f with
  | zero => exact ⟨rfl,rfl⟩
  | succ n ih => simp [bern, (ih _).1, (ih _).2]

theorem bern_pos (n : ℕ) {f : ℕ → ℝ} (hf : ∀ i ≤ n, 0 < f i)
    {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1) : 0 < bern n f x := by
  induction n generalizing f with
  | zero => exact hf 0 le_rfl
  | succ n ih =>
    have h := ih (fun i hi ↦ hf i (by omega))
    have h' := ih (f := fun i ↦ f (i+1)) (fun i hi ↦ hf (i+1) (by omega))
    rw [bern]
    rcases hx.eq_or_lt with he|hp
    · rw [← he]; simpa [(bern_endpoints n f).1] using hf 0 (by omega)
    exact add_pos_of_nonneg_of_pos (mul_nonneg (by linarith) h.le) (mul_pos hp h')

theorem bern_extract (n : ℕ) (f : ℕ → ℝ) (x : ℝ) :
    bern (n+1) (fun i : ℕ ↦ (i:ℝ)*f i) x = ((n:ℝ)+1)*x*bern n (fun i ↦ f (i+1)) x := by
  induction n generalizing f with
  | zero => simp [bern]
  | succ n ih =>
    have he : (fun i : ℕ ↦ ((i+1:ℕ):ℝ)*f (i+1)) =
        fun i : ℕ ↦ (i:ℝ)*f (i+1) + f (i+1) := by
      funext i
      push_cast
      ring
    rw [bern, he, bern_add, ih, ih (fun i ↦ f (i+1)), bern]
    push_cast
    ring

noncomputable def quotientCoeff (n : ℕ) (f : ℕ → ℝ) (i : ℕ) : ℝ :=
  ((n:ℝ)+1)*(f (i+1)-f 0)/((i:ℝ)+1)

theorem bern_quotient (n : ℕ) (f : ℕ → ℝ) (x : ℝ) :
    bern (n+1) f x - f 0 = x*bern n (quotientCoeff n f) x := by
  let g (i : ℕ) := (f i-f 0)/(i:ℝ)
  have he : (fun i : ℕ ↦ (i:ℝ)*g i + f 0) = f := by
    funext i
    dsimp [g]
    by_cases h : i = 0
    · simp [h]
    rw [mul_div_cancel₀ _ (by exact_mod_cast h)]
    ring
  have hq : quotientCoeff n f = fun i ↦ ((n:ℝ)+1)*g (i+1) := by
    funext i
    simp [quotientCoeff, g, mul_div_assoc]
  have hw := bern_add (n+1) (fun i : ℕ ↦ (i:ℝ)*g i) (fun _ ↦ f 0) x
  rw [he, bern_const, bern_extract] at hw
  rw [hw, hq, bern_scale]
  ring

structure WeightData where
  degree : ℕ
  rows : List (List ℕ)

def WeightData.W (D : WeightData) (i j : ℕ) : ℕ :=
  (D.rows[i]?.getD [])[j]?.getD 0

def WeightData.valid (D : WeightData) : Bool :=
  decide (0 < D.degree ∧ D.rows.length = 4 ∧ D.W 0 0 = 1000 ∧ D.W 1 0 = 1000 ∧
    D.W 2 0 = D.W 3 0) &&
  (List.range 4).all (fun i ↦ decide (D.W i D.degree = 1000) &&
    (List.range (D.degree+1)).all (fun j ↦ decide (0 < D.W i j)))

noncomputable def WeightData.coeff (D : WeightData) (i j : ℕ) : ℝ := (D.W i j:ℝ)/1000

noncomputable def WeightData.poly (D : WeightData) (i : ℕ) : ℝ → ℝ :=
  bern D.degree (D.coeff i)

theorem WeightData.light {D : WeightData} (h : D.valid = true) {i : ℕ} (hi : i < 4)
    {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1) :
    0 < D.poly i x ∧ D.poly i 1 = 1 := by
  simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at h
  have he := List.all_eq_true.mp h.2 i (List.mem_range.mpr hi)
  simp only [Bool.and_eq_true, decide_eq_true_eq] at he
  unfold poly
  constructor
  · apply bern_pos _ _ hx hu
    intro j hj
    have hh := of_decide_eq_true (List.all_eq_true.mp he.2 j (List.mem_range.mpr (by omega)))
    unfold coeff
    positivity
  rw [(bern_endpoints _ _).2]
  norm_num [coeff, he.1]

theorem WeightData.center {D : WeightData} (h : D.valid = true) :
    D.poly 0 0 = 1 ∧ D.poly 1 0 = 1 ∧ D.poly 2 0 = D.poly 3 0 := by
  simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨_,_,ha,hb,hc⟩,_⟩ := h
  norm_num [poly, (bern_endpoints _ _).1, coeff, ha, hb, hc]

theorem WeightData.quotient {D : WeightData} (h : D.valid = true) (i : ℕ) (x : ℝ) :
    D.poly i x - D.poly i 0 =
      x*bern (D.degree-1) (quotientCoeff (D.degree-1) (D.coeff i)) x := by
  simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at h
  have hn := h.1.1
  unfold poly
  rw [(bern_endpoints _ _).1, ← bern_quotient, Nat.sub_add_cancel hn]

end Contours
