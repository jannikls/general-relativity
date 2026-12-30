module
public import ModeBounds.Matrix
public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.FieldSimp

/-!
Radial estimate. Jets are represented by their sphere norms. The radial
field in this file uses proper distance. Right derivatives allow corners
in the multiplier and at intermediate characteristic radii.
-/
@[expose] public section
namespace ModeBounds

open Set

/-- Difference of squared norms after moving a radial gradient to a
specified derivative slot. The exact remainder is (y - 2e)² / 3 when
the triangle inequality is saturated. -/
theorem radial_young {x y e : ℝ} (hx : 0 ≤ x) (h : x ≤ y+e) (hy : 0 ≤ y) (he : 0 ≤ e) :
    2/3*x^2 - 2*e^2 ≤ y^2 := by
  have hsq := mul_nonneg (sub_nonneg.mpr h) (add_nonneg (add_nonneg hy he) hx)
  nlinarith [sq_nonneg (y-2*e)]

theorem radial_sum {k : ℕ} {x e : ℝ} (y : Fin k → ℝ)
    (hx : 0 ≤ x) (he : 0 ≤ e) (hy : ∀ i, 0 ≤ y i) (h : ∀ i, x ≤ y i + e) :
    (k:ℝ) * (2/3*x^2 - 2*e^2) ≤ ∑ i, (y i)^2 := by
  simpa only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] using
    Finset.sum_le_sum (s := Finset.univ)
      (fun i _ ↦ radial_young hx (h i) (hy i) he)

/-- The gain in each radial slot is bounded below by d. The test
uses an outward-rounded bonus and charges the opposite rounding
direction for the loss on the full jet. -/
theorem radial_bonus {k : ℕ} {x N d err bonus loss : ℝ} (y : Fin k → ℝ)
    (hx : 0 ≤ x) (hN : 0 ≤ N) (hd : 0 ≤ d) (he : 0 ≤ err)
    (hy : ∀ i, 0 ≤ y i) (h : ∀ i, x ≤ y i + err*N)
    (hb : bonus ≤ 2*((k:ℝ)*d)/3) (hl : 2*((k:ℝ)*d)*err^2 ≤ loss) :
    bonus*x^2 - loss*N^2 ≤ d * ∑ i, (y i)^2 := by
  calc
    _ ≤ 2*((k:ℝ)*d)/3*x^2 - 2*((k:ℝ)*d)*err^2*N^2 :=
      sub_le_sub (mul_le_mul_of_nonneg_right hb (sq_nonneg _))
        (mul_le_mul_of_nonneg_right hl (sq_nonneg _))
    _ = d * ((k:ℝ) * (2/3*x^2 - 2*(err*N)^2)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (radial_sum y hx (mul_nonneg he hN) hy h) hd

theorem angular_ratio {N N' L m R spin gap : ℝ}
    (hn : 0 ≤ N) (hn' : 0 ≤ N') (hR : 0 ≤ R) (hs : 0 ≤ spin)
    (hg : spin < gap) (hg2 : gap ^ 2 ≤ L ^ 2 - m ^ 2)
    (hrot : L ^ 2 * N ^ 2 ≤ m ^ 2 * N ^ 2 + (R*N' + spin*N) ^ 2) :
    N ≤ R / (gap - spin) * N' := by
  have b : gap * N ≤ R*N' + spin*N := by
    have p : 0 ≤ R*N' + spin*N := by positivity
    have q := mul_le_mul_of_nonneg_right hg2 (sq_nonneg N)
    have t : (gap * N) ^ 2 ≤ (R*N' + spin*N) ^ 2 := by
      rw [mul_pow]
      linarith
    by_contra! h
    nlinarith
  rw [div_mul_eq_mul_div, le_div_iff₀ (sub_pos.mpr hg)]
  linarith

theorem temporal_ratios {s ν b A : ℝ} (N cost : ℕ → ℝ) (k : ℕ)
    (hs : ν ≤ s) (hν : A < ν) (hn : ∀ j, 0 ≤ N j)
    (hc : ∀ j ≤ k, cost j ≤ A)
    (hraw : ∀ j ≤ k, (∀ i < j, N i ≤ b / (ν - A) * N (i+1)) →
      (s - cost j) * N j ≤ b * N (j+1)) :
    ∀ j ≤ k, N j ≤ b / (ν - A) * N (j+1) := by
  intro j
  induction j using Nat.strong_induction_on with
  | ind j ih =>
    intro h
    have step := hraw j h fun i hi ↦ ih i hi (by omega)
    rw [div_mul_eq_mul_div, le_div_iff₀ (sub_pos.mpr hν), mul_comm]
    exact (mul_le_mul_of_nonneg_right (sub_le_sub hs (hc j h)) (hn j)).trans step

/-- Temporal induction with a different contraction and cost for each
jet order. N 0 represents the field, N (j+1) the order-j state. -/
theorem varying_ratios {s ν : ℝ} (N cost b δ : ℕ → ℝ) (k : ℕ)
    (hs : ν ≤ s) (hn : ∀ j, 0 ≤ N j)
    (hp : ∀ j ≤ k, cost j < ν)
    (hb : ∀ j ≤ k, b j / (ν - cost j) ≤ δ j)
    (hraw : ∀ j ≤ k, (∀ i < j, N i ≤ δ i * N (i+1)) →
      (s - cost j) * N j ≤ b j * N (j+1)) :
    ∀ j ≤ k, N j ≤ δ j * N (j+1) := by
  intro j
  induction j using Nat.strong_induction_on with
  | ind j ih =>
    intro h
    have step := hraw j h fun i hi ↦ ih i hi (by omega)
    apply le_trans _ (mul_le_mul_of_nonneg_right (hb j h) (hn _))
    rw [div_mul_eq_mul_div, le_div_iff₀ (sub_pos.mpr (hp j h)), mul_comm]
    exact (mul_le_mul_of_nonneg_right (sub_le_sub hs le_rfl) (hn j)).trans step

theorem all_lower_zero {N : ℕ → ℝ} {k : ℕ} {δ : ℕ → ℝ}
    (hn : ∀ j, 0 ≤ N j)
    (h : ∀ j ≤ k, N j ≤ δ j * N (j+1)) (hk : N (k+1) = 0) :
    ∀ j ≤ k+1, N j = 0 := by
  intro j hj
  induction hj using Nat.decreasingInduction with
  | self => exact hk
  | of_succ j hj ih =>
    have b := h j (by omega)
    rw [ih, mul_zero] at b
    exact le_antisymm b (hn _)

/-- The light characteristic form has one degenerating wave pair per field.
All unpaired slots enter through the nonnegative remainder. -/
theorem light_form {c V P u v r : ℝ} (hc : 0 ≤ c) (h1 : c ≤ 1) (hr : 0 ≤ r) :
    0 ≤ (V^2 + P^2 + u^2 + v^2 + r) + (-2*V*P + 2*c*u*v) := by
  have eq : (V^2 + P^2 + u^2 + v^2 + r) + (-2*V*P + 2*c*u*v) =
      (V-P)^2 + c*(u+v)^2 + (1-c)*(u^2+v^2) + r := by ring
  rw [eq]
  have h : 0 ≤ 1-c := sub_nonneg.mpr h1
  positivity

/-- A real Cholesky witness also tests complex components by applying the
same real factor to both parts and summing. The index may include all
derivative, sphere and real/imaginary slots. -/
theorem square_test {ι : Type*} [Fintype ι] {E q : ℝ} (L : ι → ℝ)
    (h : (∑ i, L i ^ 2) ≤ q)
    (hinj : (∀ i, L i = 0) → E = 0) : 0 ≤ q ∧ (0 < E → 0 < q) := by
  have hnn := Finset.sum_nonneg (s := Finset.univ) (fun i _ ↦ sq_nonneg (L i))
  refine ⟨hnn.trans h, fun hpos ↦ ?_⟩
  have hn : ∃ i, L i ≠ 0 := by
    by_contra! ha
    exact hpos.ne' (hinj ha)
  obtain ⟨i, hi⟩ := hn
  exact lt_of_lt_of_le (Finset.sum_pos' (fun j _ ↦ sq_nonneg (L j))
    ⟨i, Finset.mem_univ _, sq_pos_of_ne_zero hi⟩) h

/-- The nonpositive additions are tested only after imposing the gauge
and field constraints at each sphere. -/
theorem constrained_form {H lam gauge g err T E extra : ℝ}
    (hl : 0 ≤ lam) (hg : gauge ≤ g^2 * E) (he : err ≤ T*E) (hx : extra ≤ 0) :
    H + lam*gauge + extra - (T + lam*g^2)*E ≤ H - err := by
  linarith [mul_le_mul_of_nonneg_left hg hl]

theorem radial_rigidity {J d : ℝ → ℝ} {Z : ℝ}
    (hc : ContinuousOn J (Icc 0 Z))
    (hd : ∀ z ∈ Ico 0 Z, HasDerivWithinAt J (d z) (Ici z) z)
    (hs : ∀ z ∈ Ico 0 Z, d z ≤ 0)
    (h0 : J 0 = 0) (hZ : 0 ≤ J Z) : ∀ z ∈ Ioo 0 Z, d z = 0 := by
  have dec : AntitoneOn J (Icc 0 Z) := by
    intro x hx y hy hxy
    exact image_le_of_deriv_right_le_deriv_boundary (B := fun _ ↦ J x) (B' := fun _ ↦ 0)
      (hc.mono (Icc_subset_Icc hx.1 hy.2))
      (fun z hz ↦ hd z ⟨hx.1.trans hz.1, hz.2.trans_le hy.2⟩)
      le_rfl continuousOn_const (fun _ _ ↦ hasDerivWithinAt_const _ _ _)
      (fun z hz ↦ hs z ⟨hx.1.trans hz.1, hz.2.trans_le hy.2⟩) (right_mem_Icc.mpr hxy)
  intro z hz
  have hh : 0 ≤ Z := (hz.1.trans hz.2).le
  have eq : ∀ x ∈ Icc 0 Z, J x = 0 := by
    intro x hx
    apply le_antisymm
    · exact (dec (left_mem_Icc.mpr hh) hx hx.1).trans h0.le
    · exact hZ.trans (dec hx (right_mem_Icc.mpr hh) hx.2)
  have he : HasDerivWithinAt (fun _ ↦ (0 : ℝ)) (d z) (Icc z Z) z :=
    (hd z ⟨hz.1.le, hz.2⟩).congr_mono
      (fun x hx ↦ (eq x ⟨hz.1.le.trans hx.1, hx.2⟩).symm)
      (eq z ⟨hz.1.le, hz.2.le⟩).symm (fun _ hx ↦ hx.1)
  have hu := uniqueDiffOn_Icc hz.2 z (left_mem_Icc.mpr hz.2.le)
  exact (he.derivWithin hu).symm.trans ((hasDerivWithinAt_const z (Icc z Z) (0:ℝ)).derivWithin hu)

structure Jet where
  Z : ℝ
  k : ℕ
  σ : ℝ
  w : ℝ → ℝ
  R : ℝ → ℝ
  x : ℝ → ℝ
  A : ℝ → ℝ
  C : ℝ → ℝ
  μ : ℝ → ℝ
  p : ℝ → ℝ
  N : ℝ → ℕ → ℝ
  δ : ℝ → ℕ → ℝ
  principal : ℝ → ℝ
  kinetic : ℝ → ℝ
  raw : ℝ → ℝ
  err : ℝ → ℝ
  cross : ℝ → ℝ
  lam : ℝ → ℝ
  gauge : ℝ → ℝ
  extra : ℝ → ℝ
  g : ℝ → ℝ
  T : ℝ → ℝ

noncomputable def Jet.E (j : Jet) (z : ℝ) : ℝ := (j.N z (j.k+1))^2

noncomputable def Jet.base (j : Jet) (z : ℝ) : ℝ :=
  (j.σ + j.k * j.μ z - j.A z/2 - j.C z) * j.E z - j.kinetic z

noncomputable def Jet.H (j : Jet) (z : ℝ) : ℝ :=
  j.base z + j.p z * (j.x z * j.E z + j.principal z)

noncomputable def Jet.Q (j : Jet) (z : ℝ) : ℝ :=
  j.H z + j.lam z * j.gauge z + j.extra z - (j.T z + j.lam z * j.g z ^ 2) * j.E z

noncomputable def Jet.U (j : Jet) (z : ℝ) : ℝ :=
  j.R z ^ 2 * (j.x z * j.E z + j.principal z)

noncomputable def Jet.J (j : Jet) (z : ℝ) : ℝ := j.w z * j.U z + j.cross z

noncomputable def Jet.dJ (j : Jet) (z : ℝ) : ℝ :=
  -2 * j.w z * j.R z ^ 2 * (j.H z - j.err z)

structure FluxData (j : Jet) : Prop where
  cont : ContinuousOn j.J (Icc 0 j.Z)
  center : j.R 0 = 0
  crossCenter : j.cross 0 = 0
  cone : j.x j.Z = 1
  crossLight : j.cross j.Z = 0
  outward : 0 ≤ j.E j.Z + j.principal j.Z
  weight : ∀ z ∈ Icc 0 j.Z, 0 < j.w z
  radius : ∀ z ∈ Ioo 0 j.Z, 0 < j.R z
  dw : ∀ z ∈ Ico 0 j.Z, HasDerivWithinAt j.w (-2 * j.p z * j.w z) (Ici z) z
  du : ∀ z ∈ Ico 0 j.Z,
    HasDerivWithinAt j.U (-2 * j.R z ^ 2 * (j.base z - j.raw z)) (Ici z) z
  dx : ∀ z ∈ Ico 0 j.Z,
    HasDerivWithinAt j.cross (2 * j.w z * j.R z ^ 2 * (j.err z - j.raw z)) (Ici z) z

structure BulkData (j : Jet) : Prop where
  norms : ∀ z ∈ Ioo 0 j.Z, ∀ i, 0 ≤ j.N z i
  ratios : ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k, j.N z i ≤ j.δ z i * j.N z (i+1)
  scale : ∀ z ∈ Ico 0 j.Z, 0 ≤ j.lam z
  gauge : ∀ z ∈ Ico 0 j.Z, j.gauge z ≤ j.g z ^ 2 * j.E z
  remainder : ∀ z ∈ Ico 0 j.Z, j.err z ≤ j.T z * j.E z
  extra : ∀ z ∈ Ico 0 j.Z, j.extra z ≤ 0
  tested : ∀ z ∈ Ico 0 j.Z, MatrixBound (j.E z) (j.Q z)

theorem FluxData.current {j : Jet} (h : FluxData j) (z : ℝ) (hz : z ∈ Ico 0 j.Z) :
    HasDerivWithinAt j.J (j.dJ z) (Ici z) z := by
  have hd := ((h.dw z hz).mul (h.du z hz)).add (h.dx z hz)
  convert hd using 1
  · rfl
  unfold Jet.dJ Jet.H Jet.U
  ring

theorem BulkData.lower {j : Jet} (b : BulkData j) (z : ℝ) (hz : z ∈ Ico 0 j.Z) :
    j.Q z ≤ j.H z - j.err z :=
  constrained_form (b.scale z hz) (b.gauge z hz) (b.remainder z hz) (b.extra z hz)

theorem MatrixBound.weaken {E Q R : ℝ} (hb : MatrixBound E Q) (h : Q ≤ R) :
    MatrixBound E R := by
  obtain ⟨n,m,A,v,hpos,he,hq⟩ := hb
  exact ⟨n,m,A,v,hpos,he,hq.trans h⟩

/-- The gauge argument accepts this test for either an isotropic
or a block-dependent loss. -/
structure SphereData (j : Jet) : Prop where
  norms : ∀ z ∈ Ioo 0 j.Z, ∀ i, 0 ≤ j.N z i
  ratios : ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k, j.N z i ≤ j.δ z i * j.N z (i+1)
  tested : ∀ z ∈ Ico 0 j.Z, MatrixBound (j.E z) (j.H z - j.err z)

theorem BulkData.sphere {j : Jet} (b : BulkData j) : SphereData j :=
  ⟨b.norms, b.ratios, fun z hz ↦ (b.tested z hz).weaken (b.lower z hz)⟩

theorem multiplier_core {j : Jet} (h : FluxData j) (b : SphereData j) :
    ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k+1, j.N z i = 0 := by
  intro z hz
  have hh : 0 ≤ j.Z := (hz.1.trans hz.2).le
  have hc : j.J 0 = 0 := by simp [Jet.J, Jet.U, h.center, h.crossCenter]
  have hl : 0 ≤ j.J j.Z := by
    rw [Jet.J, h.crossLight, add_zero, Jet.U, h.cone, one_mul]
    exact mul_nonneg (h.weight _ (right_mem_Icc.mpr hh)).le (mul_nonneg (sq_nonneg _) h.outward)
  have hs : ∀ t ∈ Ico 0 j.Z, j.dJ t ≤ 0 := by
    intro t ht
    have hw := h.weight _ (Ico_subset_Icc_self ht)
    have hp := (b.tested t ht).positive.1
    rw [Jet.dJ, neg_mul, neg_mul, neg_mul]
    exact neg_nonpos.mpr (by positivity)
  have hd := radial_rigidity h.cont h.current hs hc hl z hz
  have hi : z ∈ Ico 0 j.Z := ⟨hz.1.le, hz.2⟩
  apply all_lower_zero (b.norms z hz) (b.ratios z hz)
  by_contra hn
  have hp := (b.tested z hi).positive.2 (sq_pos_of_ne_zero hn)
  have hw := h.weight _ (Ico_subset_Icc_self hi)
  have hr := h.radius _ hz
  have hlt : j.dJ z < 0 := by
    rw [Jet.dJ, neg_mul, neg_mul, neg_mul]
    exact neg_lt_zero.mpr (by positivity)
  exact hlt.ne hd

theorem multiplier {j : Jet} (h : FluxData j) (b : BulkData j) :
    ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k+1, j.N z i = 0 :=
  multiplier_core h b.sphere

end ModeBounds
