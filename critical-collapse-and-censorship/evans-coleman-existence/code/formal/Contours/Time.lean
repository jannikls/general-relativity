module
public import Contours.Caps
public import ModeBounds.Bridge

/-! High modulus. The first step uses the full frequency and the
higher steps use the imaginary part on the bounded growth strip. -/
@[expose] public section
namespace Contours
open ModeBounds Set

theorem large_imag {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9)
    {F : ℝ} (hf : 100 ≤ F) (hm : F ≤ ‖s‖) : F-1 < |s.im| := by
  have he := pow_le_pow_left₀ (by linarith : 0 ≤ F) hm 2
  rw [Complex.sq_norm,Complex.normSq_apply] at he
  unfold HalfPlane at hs
  by_contra! h
  have hi := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at hi
  nlinarith

theorem single_ratio {ν σ b t δ x y : ℝ} (hs : ν ≤ σ) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (ht : t < ν) (hd : b/(ν-t) ≤ δ) (h : (σ-t)*x ≤ b*y) :
    x ≤ δ*y := by
  apply le_trans _ (mul_le_mul_of_nonneg_right hd hy)
  rw [div_mul_eq_mul_div, le_div_iff₀ (sub_pos.mpr ht),mul_comm]
  exact (mul_le_mul_of_nonneg_right (sub_le_sub hs le_rfl) hx).trans h

/-- A step may use either of the two independently bounded lifted
operators. Only the chosen comparison is required at a given order. -/
structure TimeData (j : Jet) (s : ℂ) (F : ℝ) : Prop where
  norms : ∀ z ∈ Ioo 0 j.Z, ∀ i, 0 ≤ j.N z i
  base : ∀ z ∈ Ioo 0 j.Z, ∃ b, b/F ≤ j.δ z 0 ∧ ‖s‖*j.N z 0 ≤ b*j.N z 1
  step : ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k, 0 < i →
    (∀ m < i, j.N z m ≤ j.δ z m * j.N z (m+1)) →
    ∃ b t, t < F-1 ∧ b/(F-1-t) ≤ j.δ z i ∧ (|s.im|-t)*j.N z i ≤ b*j.N z (i+1)
  tested : ∀ z ∈ Ico 0 j.Z, MatrixBound (j.E z) (j.H z - j.err z)

theorem TimeData.sphere {s : ℂ} {F : ℝ} {j : Jet}
    (hs : HalfPlane s) (hr : s.re < 8.9) (hf : 100 ≤ F) (hm : F ≤ ‖s‖)
    (h : TimeData j s F) : SphereData j := by
  refine ⟨h.norms,?_,h.tested⟩
  intro z hz i
  induction i using Nat.strong_induction_on with
  | ind i ih =>
    intro hi
    rcases Nat.eq_zero_or_pos i with he|hp
    · subst i
      obtain ⟨b,hb,h0⟩ := h.base z hz
      exact single_ratio (t := 0) hm (h.norms z hz _) (h.norms z hz _) (by linarith)
        (by simpa using hb) (by simpa using h0)
    obtain ⟨b,t,ht,hb,h0⟩ := h.step z hz i hi hp (fun m hlt ↦ ih m hlt (by omega))
    exact single_ratio (large_imag hs hr hf hm).le (h.norms z hz _) (h.norms z hz _) ht hb h0

def TimeJet (s : ℂ) (F : ℝ) (k : ℕ) : Prop :=
  ∃ j : Jet, j.k = k ∧ j.σ = s.re ∧ FluxData j ∧ TimeData j s F ∧
    ∃ z ∈ Ioo 0 j.Z, ∃ i ≤ j.k+1, j.N z i ≠ 0

theorem time_jet {s : ℂ} {F : ℝ} {k : ℕ}
    (hs : HalfPlane s) (hr : s.re < 8.9) (hf : 100 ≤ F) (hm : F ≤ ‖s‖)
    (h : TimeJet s F k) : NonzeroJet s := by
  obtain ⟨j,_,hj,hf',hb,hn⟩ := h
  exact ⟨j,hj,hf',hb.sphere hs hr hf hm,hn⟩

structure TimeGauge (s : ℂ) (physical : Prop) (F : ℝ) (metricOrder vectorOrder : ℕ) where
  dim : ℕ
  equations : ℕ
  size : equations ≤ dim
  L : (Fin dim → ℂ) →ₗ[ℂ] (Fin equations → ℂ)
  rhs : Fin equations → ℂ
  vector : ∀ a, L a = 0 → a ≠ 0 → TimeJet s F vectorOrder
  metric : ∀ a, L a = rhs → physical → TimeJet s F metricOrder

def TimeGauge.system {s : ℂ} {physical : Prop} {F : ℝ} {m v : ℕ}
    (G : TimeGauge s physical F m v) (hs : HalfPlane s) (hr : s.re < 8.9)
    (hf : 100 ≤ F) (hm : F ≤ ‖s‖) : GaugeProblem s physical where
  dim := G.dim
  equations := G.equations
  size := G.size
  L := G.L
  rhs := G.rhs
  vector := fun a ha hn ↦ time_jet hs hr hf hm (G.vector a ha hn)
  metric := fun a ha hp ↦ time_jet hs hr hf hm (G.metric a ha hp)

end Contours
