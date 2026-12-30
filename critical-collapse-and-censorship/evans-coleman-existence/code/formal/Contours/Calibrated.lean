module
public import Contours.Optimized

/-! Composition of the two spin denominators and the variable radial
Young estimates with the jet multiplier on the uncapped degree band. -/
@[expose] public section
namespace Contours
open ModeBounds Set

/-- The fallback denominator uses W ≥ max(r,S/L), including r ≥ 1. -/
theorem linear_spin_gap {L S r W m t d : ℝ} (ht : 0 ≤ t) (hS : 0 ≤ S)
    (ht' : t^2 ≤ S^2-m^2) (hr : 0 ≤ r) (hw : r ≤ W) (hL : S ≤ L*W)
    (hd : 0 < d) (hd' : d ≤ L-W*S) : (d+r*t)^2 ≤ L^2-m^2 := by
  have hw' := hr.trans hw
  have htS : t ≤ S := by nlinarith [sq_nonneg m]
  have hdt : d+r*t ≤ L-W*(S-t) := by
    linarith only [hd',mul_le_mul_of_nonneg_right hw ht]
  apply le_trans (pow_le_pow_left₀ (by positivity) hdt 2)
  have he : 0 ≤ 2*L*W-S-t-W^2*(S-t) := by
    rcases le_total (W^2) 1 with h|h
    · linarith only [hL,mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr htS)]
    · linarith only [mul_nonneg hw' (hd.trans_le hd').le,
        mul_nonneg (sub_nonneg.mpr h) (add_nonneg hS ht)]
  linarith only [ht',mul_nonneg he (sub_nonneg.mpr htS)]

/-- The rotation inequality and the rounded denominator choice at
one order. The denominator may be rounded down in either branch. -/
structure RotationStep (N M δ : ℝ) where
  L : ℝ
  S : ℝ
  m : ℝ
  t : ℝ
  r : ℝ
  R : ℝ
  d : ℝ
  ht : 0 ≤ t
  hS : 0 ≤ S
  ht' : t^2 ≤ S^2-m^2
  hr : 0 ≤ r
  hR : 0 ≤ R
  hd : 0 < d
  hδ : R/d ≤ δ
  choice : (∃ W, r ≤ W ∧ S ≤ L*W ∧ d ≤ L-W*S) ∨
    (r^2 < 1 ∧ d^2 ≤ (1-r^2)*(L^2-S^2))
  rot : L^2*N^2 ≤ m^2*N^2 + (R*M+r*t*N)^2

theorem RotationStep.bound {N M δ : ℝ} (s : RotationStep N M δ)
    (hn : 0 ≤ N) (hm : 0 ≤ M) : N ≤ δ*M := by
  have hb : (s.d+s.r*s.t)^2 ≤ s.L^2-s.m^2 := by
    rcases s.choice with ⟨W,hw,hL,hd⟩|⟨hr,hd⟩
    · exact linear_spin_gap s.ht s.hS s.ht' s.hr hw hL s.hd hd
    exact spin_gap hr s.ht' hd
  have he := angular_ratio hn hm s.hR (mul_nonneg s.hr s.ht)
    (lt_add_of_pos_left _ s.hd) hb s.rot
  rw [add_sub_cancel_right] at he
  exact he.trans (mul_le_mul_of_nonneg_right s.hδ hm)

/-- An arbitrary finite list of velocity/momentum cross terms. -/
structure CrossList where
  n : ℕ
  p : Fin n → ℝ
  v : Fin n → ℝ
  α : Fin n → ℝ
  c : Fin n → ℝ
  hα : ∀ i, 0 < α i
  hc : ∀ i, 0 ≤ c i

noncomputable def CrossList.raw (s : CrossList) : ℝ :=
  ∑ i, s.c i * s.v i * s.p i

noncomputable def CrossList.cost (s : CrossList) : ℝ :=
  ∑ i, (s.c i*s.α i/2*s.v i^2 + s.c i/(2*s.α i)*s.p i^2)

theorem CrossList.control (s : CrossList) : s.raw ≤ s.cost := by
  apply Finset.sum_le_sum
  intro i _
  have hm := mul_le_mul_of_nonneg_left (young_cross (s.hα i) (s.v i) (s.p i)) (s.hc i)
  rw [show s.c i/(2*s.α i)*s.p i^2 = s.c i*(s.p i^2/s.α i)/2 by ring]
  linarith

structure CalibratedSite (k : ℕ) (E H err : ℝ) where
  x : ℝ
  N : ℝ
  d : ℝ
  y : Fin k → ℝ
  e : Fin k → ℝ
  bonus : ℝ
  loss : ℝ
  c : ℝ
  hc : 0 < c
  hx : 0 ≤ x
  hN : 0 ≤ N
  hd : 0 ≤ d
  he : ∀ i, 0 ≤ e i
  hy : ∀ i, 0 ≤ y i
  exchange : ∀ i, x ≤ y i + e i*N
  hb : bonus ≤ c/(1+c) * ((k:ℝ)*d)
  hl : c*d*(∑ i, e i^2) ≤ loss
  principal : ℝ
  hrad : principal + d*(∑ i, y i^2) ≤ H
  rest : ℝ
  cross : CrossList
  mixed : err ≤ rest + cross.raw
  gauge : ℝ
  cg : gauge ≤ 0
  tested : MatrixBound E (principal + bonus*x^2 - loss*N^2 + gauge - (rest + cross.cost))

theorem CalibratedSite.safe {k : ℕ} {E H err : ℝ}
    (s : CalibratedSite k E H err) : MatrixBound E (H-err) := by
  have h := slots_parameter s.y s.e s.hc s.hx s.hN s.hd s.he s.hy s.exchange s.hb s.hl
  exact s.tested.weaken (by linarith only [h,s.hrad,s.mixed,s.cg,s.cross.control])

structure CalibratedData (j : Jet) : Prop where
  norms : ∀ z ∈ Ioo 0 j.Z, ∀ i, 0 ≤ j.N z i
  step : ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k, Nonempty (RotationStep (j.N z i) (j.N z (i+1)) (j.δ z i))
  site : ∀ z ∈ Ico 0 j.Z, Nonempty (CalibratedSite j.k (j.E z) (j.H z) (j.err z))

theorem CalibratedData.sphere {j : Jet} (h : CalibratedData j) : SphereData j :=
  ⟨h.norms,fun z hz i hi ↦ (h.step z hz i hi).elim
    (fun s ↦ s.bound (h.norms z hz _) (h.norms z hz _)),
    fun z hz ↦ (h.site z hz).elim CalibratedSite.safe⟩

def CalibratedJet (s : ℂ) (k : ℕ) : Prop :=
  ∃ j : Jet, j.k = k ∧ j.σ = s.re ∧ FluxData j ∧ CalibratedData j ∧
    ∃ z ∈ Ioo 0 j.Z, ∃ i ≤ j.k+1, j.N z i ≠ 0

theorem calibrated_nonzero {s : ℂ} {k : ℕ} (h : CalibratedJet s k) : NonzeroJet s := by
  obtain ⟨j,_,hs,hf,hb,hn⟩ := h
  exact ⟨j,hs,hf,hb.sphere,hn⟩

structure CalibratedGauge (s : ℂ) (physical : Prop) (metricOrder vectorOrder : ℕ) where
  dim : ℕ
  equations : ℕ
  size : equations ≤ dim
  L : (Fin dim → ℂ) →ₗ[ℂ] (Fin equations → ℂ)
  rhs : Fin equations → ℂ
  vector : ∀ a, L a = 0 → a ≠ 0 → CalibratedJet s vectorOrder
  metric : ∀ a, L a = rhs → physical → CalibratedJet s metricOrder

def CalibratedGauge.system {s : ℂ} {physical : Prop} {m v : ℕ}
    (G : CalibratedGauge s physical m v) : GaugeProblem s physical where
  dim := G.dim
  equations := G.equations
  size := G.size
  L := G.L
  rhs := G.rhs
  vector := fun a ha hn ↦ calibrated_nonzero (G.vector a ha hn)
  metric := fun a ha hp ↦ calibrated_nonzero (G.metric a ha hp)

theorem CalibratedGauge.excludes {s : ℂ} {physical : Prop} {m v : ℕ}
    (G : CalibratedGauge s physical m v) : ¬physical := G.system.excludes

end Contours
