module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Star
public import Mathlib.Analysis.Calculus.DerivativeTest

@[expose] public section
noncomputable section
namespace NoHair
open Complex Filter Topology
open scoped ComplexConjugate

/-- A twice differentiable germ at zero. -/
def Jet (f : ℝ → ℂ) : Prop :=
  (∀ᶠ t in 𝓝 (0:ℝ), DifferentiableAt ℝ f t) ∧ DifferentiableAt ℝ (deriv f) 0

def D (g : ℝ → ℂ) := deriv g 0
def L (b : ℝ) (g : ℝ → ℂ) := deriv (deriv g) 0 + (b:ℂ)*D g

variable {f g : ℝ → ℂ}

theorem Jet.first (hf : Jet f) : HasDerivAt f (D f) 0 :=
  hf.1.self_of_nhds.hasDerivAt

theorem Jet.mul_second (hf : Jet f) (hg : Jet g) :
    HasDerivAt (deriv (fun t => f t * g t))
      ((deriv (deriv f) 0 * g 0 + D f * D g) +
       (D f * D g + f 0 * deriv (deriv g) 0)) 0 := by
  apply ((hf.2.hasDerivAt.fun_mul hg.first).fun_add
    (hf.first.fun_mul hg.2.hasDerivAt)).congr_of_eventuallyEq
  filter_upwards [hf.1, hg.1] with t ht hu
  exact (ht.hasDerivAt.fun_mul hu.hasDerivAt).deriv

theorem Jet.mul (hf : Jet f) (hg : Jet g) : Jet (fun t => f t * g t) := by
  refine ⟨?_, (hf.mul_second hg).differentiableAt⟩
  filter_upwards [hf.1, hg.1] with t ht hu
  exact (ht.hasDerivAt.fun_mul hu.hasDerivAt).differentiableAt

theorem product (b : ℝ) (hf : Jet f) (hg : Jet g) :
    L b (fun t => f t * g t) = L b f * g 0 + 2 * D f * D g + f 0 * L b g := by
  unfold L D
  rw [(hf.mul_second hg).deriv, (hf.first.fun_mul hg.first).deriv]
  unfold D
  ring

theorem Jet.conjugate (hf : Jet f) : Jet (fun t => conj (f t)) ∧
    D (fun t => conj (f t)) = conj (D f) ∧
    deriv (deriv (fun t => conj (f t))) 0 = conj (deriv (deriv f) 0) := by
  have H : HasDerivAt (deriv (fun t => conj (f t))) (conj (deriv (deriv f) 0)) 0 := by
    apply hf.2.hasDerivAt.star.congr_of_eventuallyEq
    filter_upwards [hf.1] with t ht
    exact ht.hasDerivAt.star.deriv
  refine ⟨⟨?_, H.differentiableAt⟩, hf.first.star.deriv, H.deriv⟩
  filter_upwards [hf.1] with t ht
  exact ht.hasDerivAt.star.differentiableAt

theorem real_deriv {h : ℝ → ℂ} {t : ℝ} (hd : DifferentiableAt ℝ h t) :
    HasDerivAt (fun s => (h s).re) (deriv h t).re t :=
  reCLM.hasFDerivAt.comp_hasDerivAt t hd.hasDerivAt

theorem real_trace (b : ℝ) (hf : Jet f) :
    let u := fun t => (f t).re
    deriv (deriv u) 0 + b * deriv u 0 = (L b f).re := by
  have h : HasDerivAt (deriv (fun t => (f t).re)) (deriv (deriv f) 0).re 0 := by
    apply (real_deriv hf.2).congr_of_eventuallyEq
    filter_upwards [hf.1] with t ht
    exact (real_deriv ht).deriv
  dsimp only
  rw [h.deriv, (real_deriv hf.1.self_of_nhds).deriv]
  simp [L, D]

def normTrace (b : ℝ) (f : ℝ → ℂ) :=
  let u := fun t => normSq (f t)
  deriv (deriv u) 0 + b * deriv u 0

theorem norm_identity (b : ℝ) (hf : Jet f) :
    normTrace b f / 2 = normSq (D f) + (conj (f 0) * L b f).re := by
  obtain ⟨h, d, dd⟩ := hf.conjugate
  have H := real_trace b (hf.mul h)
  have he : (fun t => (f t * conj (f t)).re) = (fun t => normSq (f t)) := by
    funext t
    rw [mul_conj, ofReal_re]
  change deriv (deriv (fun t => (f t * conj (f t)).re)) 0 +
    b * deriv (fun t => (f t * conj (f t)).re) 0 = _ at H
  rw [he, product b hf h, d] at H
  unfold normTrace
  dsimp only
  rw [H]
  unfold L
  rw [dd, d]
  simp [normSq_apply]
  ring

theorem second_nonpos {u : ℝ → ℝ} (h : IsLocalMax u 0) (hc : ContinuousAt u 0) :
    deriv (deriv u) 0 ≤ 0 := by
  by_contra! hpos
  have hm := isLocalMin_of_deriv_deriv_pos hpos h.deriv_eq_zero hc
  have he : u =ᶠ[𝓝 0] (fun _ => u 0) := by
    filter_upwards [show ∀ᶠ t in 𝓝 0, u t ≤ u 0 from h,
      show ∀ᶠ t in 𝓝 0, u 0 ≤ u t from hm] with t ht hs
    exact le_antisymm ht hs
  have hn := he.deriv.deriv_eq
  simp at hn
  exact hpos.ne' hn

theorem norm_max (b : ℝ) (hf : Jet f)
    (h : IsLocalMax (fun t => normSq (f t)) 0) : normTrace b f ≤ 0 := by
  unfold normTrace
  dsimp only
  rw [h.deriv_eq_zero, mul_zero, add_zero]
  exact second_nonpos h (continuous_normSq.continuousAt.comp hf.first.continuousAt)

/-- Two local horizontal directions in sum-of-squares form.
The b terms include both frame acceleration and the logarithmic density drift. -/
structure Frame (X : Type*) (x : X) where
  e : ℝ → X
  f : ℝ → X
  e0 : e 0 = x
  f0 : f 0 = x
  b : ℝ
  c : ℝ

variable {X : Type*} {x : X}
def Regular (F : Frame X x) (v : X → ℂ) :=
  Jet (v ∘ F.e) ∧ Jet (v ∘ F.f)
def box (F : Frame X x) (v : X → ℂ) :=
  L F.b (v ∘ F.e) + L F.c (v ∘ F.f)
def dotD (F : Frame X x) (z v : X → ℂ) :=
  D (z ∘ F.e)*D (v ∘ F.e) + D (z ∘ F.f)*D (v ∘ F.f)
def gradSq (F : Frame X x) (v : X → ℂ) :=
  normSq (D (v ∘ F.e)) + normSq (D (v ∘ F.f))
def energy (F : Frame X x) (v : X → ℂ) (V : ℂ) :=
  gradSq F v - V.re * normSq (v x)

theorem chiral_identity {F : Frame X x} {v : X → ℂ} {V : ℂ}
    (hv : Regular F v) (hpde : box F v + V * v x = 0) :
    (normTrace F.b (v ∘ F.e) + normTrace F.c (v ∘ F.f)) / 2 = energy F v V := by
  rw [add_div, norm_identity _ hv.1, norm_identity _ hv.2]
  simp only [Function.comp_apply, F.e0, F.f0]
  have h := congrArg (fun w : ℂ => (conj (v x)*w).re) hpde
  simp only [box, mul_add, add_re, mul_zero, zero_re] at h
  have he : (conj (v x)*(V*v x)).re = V.re * normSq (v x) := by
    rw [show conj (v x)*(V*v x) = V*(v x*conj (v x)) by ring, mul_conj]
    simp
  rw [he] at h
  unfold energy gradSq
  linarith

theorem energy_positive {F : Frame X x} {v : X → ℂ} {V : ℂ}
    (hn : V.re < 0) (hv : v x ≠ 0) : 0 < energy F v V := by
  unfold energy gradSq
  exact sub_pos.mpr ((mul_neg_of_neg_of_pos hn (normSq_pos.mpr hv)).trans_le
    (add_nonneg (normSq_nonneg _) (normSq_nonneg _)))

theorem maximum_principle [TopologicalSpace X] [CompactSpace X]
    (v : X → ℂ) (V : X → ℂ) (ordinary : Set X) (hv : Continuous v)
    (hz : ∀ x, x ∉ ordinary → v x = 0)
    (hn : ∀ x ∈ ordinary, (V x).re < 0)
    (he : ∀ x ∈ ordinary, ∃ F : Frame X x, Regular F v ∧ box F v + V x * v x = 0) :
    ∀ x, v x = 0 := by
  intro y
  by_contra hy
  obtain ⟨x, _, hm⟩ := isCompact_univ.exists_isMaxOn ⟨y, Set.mem_univ _⟩
    (continuous_normSq.comp hv).continuousOn
  have hp := (normSq_pos.mpr hy).trans_le (hm (Set.mem_univ y))
  have hx : v x ≠ 0 := normSq_pos.mp hp
  have ho : x ∈ ordinary := by by_contra h; exact hx (hz x h)
  obtain ⟨F, hF, H⟩ := he x ho
  have hmax (g : ℝ → X) (hg : g 0 = x) : IsLocalMax (fun t => normSq ((v ∘ g) t)) 0 := by
    change ∀ᶠ t in 𝓝 (0:ℝ), normSq (v (g t)) ≤ normSq (v (g 0))
    rw [hg]
    exact Eventually.of_forall fun t => hm (Set.mem_univ (g t))
  have h₁ := norm_max F.b hF.1 (hmax F.e F.e0)
  have h₂ := norm_max F.c hF.2 (hmax F.f F.f0)
  have h₃ := energy_positive (F := F) (hn x ho) hx
  linarith only [h₁, h₂, h₃, chiral_identity hF H]
end NoHair
