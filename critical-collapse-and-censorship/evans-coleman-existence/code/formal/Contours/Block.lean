module
public import Contours.Refinements
public import ModeBounds.Bridge

/-! Block-dependent jet loss and the bridge to radial rigidity.
The sharp velocity and momentum costs may depend on the block.
The rest of the comparison includes the other diagonal entries,
the weighted skew loss and any unused-slot credits. -/
@[expose] public section
namespace Contours

open ModeBounds Set

/-- Sphere-wise input to the degree test. The order-k exchanges are
used individually. N can be the norm on the affected blocks alone. -/
structure Site (k : ℕ) (E H err : ℝ) where
  x : ℝ
  N : ℝ
  d : ℝ
  y : Fin k → ℝ
  e : Fin k → ℝ
  bonus : ℝ
  loss : ℝ
  hx : 0 ≤ x
  hN : 0 ≤ N
  hd : 0 ≤ d
  he : ∀ i, 0 ≤ e i
  hy : ∀ i, 0 ≤ y i
  exchange : ∀ i, x ≤ y i + e i*N
  hb : bonus ≤ 4*((k:ℝ)*d)/5
  hl : 4*d*(∑ i, e i^2) ≤ loss
  principal : ℝ
  hrad : principal + d*(∑ i, y i^2) ≤ H
  V : ℝ
  P : ℝ
  vp : ℝ
  a : ℝ
  rest : ℝ
  mixed : err ≤ rest + vp*V*P
  av : 0 < a
  cv : 0 ≤ vp
  gauge : ℝ
  cg : gauge ≤ 0
  tested : MatrixBound E (principal + bonus*x^2 - loss*N^2 + gauge -
    (rest + vp*a/2*V^2 + vp/(2*a)*P^2))

theorem Site.safe {k : ℕ} {E H err : ℝ} (s : Site k E H err) : MatrixBound E (H-err) := by
  have hm := mul_le_mul_of_nonneg_left (young_cross s.av s.V s.P) s.cv
  have hv : s.vp*s.V*s.P ≤ s.vp*s.a/2*s.V^2 + s.vp/(2*s.a)*s.P^2 := by
    rw [show s.vp/(2*s.a)*s.P^2 = s.vp*(s.P^2/s.a)/2 by ring]
    linarith
  have ht := slot_four s.y s.e s.hx s.hN s.hd s.he s.hy s.exchange s.hb s.hl
  exact s.tested.weaken (by linarith only [hv,ht,s.mixed,s.hrad,s.cg])

structure BlockData (j : Jet) : Prop where
  norms : ∀ z ∈ Ioo 0 j.Z, ∀ i, 0 ≤ j.N z i
  ratios : ∀ z ∈ Ioo 0 j.Z, ∀ i ≤ j.k, j.N z i ≤ j.δ z i * j.N z (i+1)
  site : ∀ z ∈ Ico 0 j.Z, Nonempty (Site j.k (j.E z) (j.H z) (j.err z))

theorem BlockData.sphere {j : Jet} (h : BlockData j) : SphereData j :=
  ⟨h.norms,h.ratios,fun z hz ↦ (h.site z hz).elim Site.safe⟩

def ActiveJet (s : ℂ) (k : ℕ) : Prop :=
  ∃ j : Jet, j.k = k ∧ j.σ = s.re ∧ FluxData j ∧ BlockData j ∧
    ∃ z ∈ Ioo 0 j.Z, ∃ i ≤ j.k+1, j.N z i ≠ 0

theorem active_nonzero {s : ℂ} {k : ℕ} (h : ActiveJet s k) : NonzeroJet s := by
  obtain ⟨j,_,hs,hf,hb,hn⟩ := h
  exact ⟨j,hs,hf,hb.sphere,hn⟩

/-- The matching system and the analytic jet estimates are external
inputs for the given frequency. -/
structure BlockGauge (s : ℂ) (physical : Prop) (metricOrder vectorOrder : ℕ) where
  dim : ℕ
  equations : ℕ
  size : equations ≤ dim
  L : (Fin dim → ℂ) →ₗ[ℂ] (Fin equations → ℂ)
  rhs : Fin equations → ℂ
  vector : ∀ a, L a = 0 → a ≠ 0 → ActiveJet s vectorOrder
  metric : ∀ a, L a = rhs → physical → ActiveJet s metricOrder

def BlockGauge.system {s : ℂ} {physical : Prop} {m v : ℕ}
    (G : BlockGauge s physical m v) : GaugeProblem s physical where
  dim := G.dim
  equations := G.equations
  size := G.size
  L := G.L
  rhs := G.rhs
  vector := fun a ha hn ↦ active_nonzero (G.vector a ha hn)
  metric := fun a ha hp ↦ active_nonzero (G.metric a ha hp)

theorem BlockGauge.excludes {s : ℂ} {physical : Prop} {m v : ℕ}
    (G : BlockGauge s physical m v) : ¬physical := G.system.excludes

end Contours
