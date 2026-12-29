module
public import KerrAdS.Basic
public import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-! A pointwise version of integration by parts. A current with equal endpoint
limits and nonnegative derivative is constant, by the mean value theorem. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set Filter

/-- Two real components of a complex scalar field and their derivative data. -/
structure Wave where
  f : ℝ → ℝ
  g : ℝ → ℝ
  df : ℝ → ℝ
  dg : ℝ → ℝ

def Live (s : Wave) (x : ℝ) : Prop := s.f x ≠ 0 ∨ s.g x ≠ 0

/-- The divergence-form equation (A v')' = (V+iW)v. -/
structure SolvesAt (s : Wave) (A : ℝ → ℝ) (V W x : ℝ) : Prop where
  f : HasDerivAt s.f (s.df x) x
  g : HasDerivAt s.g (s.dg x) x
  df : HasDerivAt (fun z => A z*s.df z) (V*s.f x-W*s.g x) x
  dg : HasDerivAt (fun z => A z*s.dg z) (V*s.g x+W*s.f x) x

/-- Here J is the product A j, taken before endpoint extension. -/
def current (s : Wave) (A J : ℝ → ℝ) (x : ℝ) :=
  s.f x*(A x*s.df x)+s.g x*(A x*s.dg x)-J x*(s.f x^2+s.g x^2)

def Closes (I : ℝ → ℝ) (l r : ℝ) : Prop :=
  ∃ K : ℝ → ℝ, ContinuousOn K (Icc l r) ∧ K l = K r ∧ EqOn K I (Ioo l r)

def Rise (I : ℝ → ℝ) (x : ℝ) (p : Prop) : Prop :=
  ∃ d : ℝ, HasDerivAt I d x ∧ 0 ≤ d ∧ (p → 0 < d)

theorem rise_add {I J : ℝ → ℝ} {x : ℝ} {p q : Prop} (hi : Rise I x p) (hj : Rise J x q) :
    Rise (fun y => I y + J y) x (p ∨ q) := by
  obtain ⟨d,hd,hd₀,hd'⟩ := hi
  obtain ⟨e,he,he₀,he'⟩ := hj
  refine ⟨d+e, hd.add he, add_nonneg hd₀ he₀, ?_⟩
  rintro (hp|hq)
  · exact add_pos_of_pos_of_nonneg (hd' hp) he₀
  · exact add_pos_of_nonneg_of_pos hd₀ (he' hq)

theorem closed_current {I : ℝ → ℝ} {l r : ℝ} {p : ℝ → Prop} (hc : Closes I l r)
    (hi : ∀ x ∈ Ioo l r, Rise I x (p x)) :
    ¬ ∃ x ∈ Ioo l r, p x := by
  obtain ⟨K,hK,he,hKI⟩ := hc
  have hd : ∀ x ∈ Ioo l r, DifferentiableAt ℝ K x ∧
      0 ≤ deriv K x ∧ (p x → 0 < deriv K x) := by
    intro x hx
    obtain ⟨d,hD,h0,h1⟩ := hi x hx
    have hk : HasDerivAt K d x := hD.congr_of_eventuallyEq
      (eventuallyEq_iff_exists_mem.mpr ⟨Ioo l r,Ioo_mem_nhds hx.1 hx.2,hKI⟩)
    rw [hk.deriv]
    exact ⟨hk.differentiableAt,h0,h1⟩
  have hm : MonotoneOn K (Icc l r) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc l r) hK
    · rw [interior_Icc]
      exact fun x hx => (hd x hx).1.differentiableWithinAt
    · rw [interior_Icc]
      exact fun x hx => (hd x hx).2.1
  have hk : EqOn K (fun _ => K l) (Ioo l r) := by
    intro y hy
    have h := le_trans hy.1.le hy.2.le
    have hy' : y ∈ Icc l r := ⟨hy.1.le,hy.2.le⟩
    exact le_antisymm ((hm hy' ⟨h,le_rfl⟩ hy.2.le).trans he.ge)
      (hm ⟨le_rfl,h⟩ hy' hy.1.le)
  rintro ⟨x,hx,hp⟩
  have hk0 : HasDerivAt K 0 x := (hasDerivAt_const x (K l)).congr_of_eventuallyEq
    (eventuallyEq_iff_exists_mem.mpr ⟨Ioo l r,Ioo_mem_nhds hx.1 hx.2,hk⟩)
  exact ((hd x hx).2.2 hp).ne' hk0.deriv

theorem current_derivative {s : Wave} {A J : ℝ → ℝ} {V W x J' j : ℝ}
    (hs : SolvesAt s A V W x) (hj : J x = A x*j) (hd : HasDerivAt J J' x) :
    HasDerivAt (current s A J)
      (A x*((s.df x-j*s.f x)^2+(s.dg x-j*s.g x)^2) +
         (V-J'-A x*j^2)*(s.f x^2+s.g x^2)) x := by
  unfold current
  convert ((hs.f.mul hs.df).add (hs.g.mul hs.dg)).sub
    (hd.mul ((hs.f.pow 2).add (hs.g.pow 2))) using 1
  simp only [Pi.add_apply, Pi.pow_apply, hj]
  ring

theorem current_rise {s : Wave} {A J : ℝ → ℝ} {V W x J' j : ℝ}
    (hs : SolvesAt s A V W x) (hj : J x = A x*j) (hd : HasDerivAt J J' x)
    (ha : 0 < A x) (hv : 0 < V-J'-A x*j^2) :
    Rise (current s A J) x (Live s x) := by
  refine ⟨_, current_derivative hs hj hd, by positivity, ?_⟩
  rintro (hf|hg)
  · exact add_pos_of_nonneg_of_pos (by positivity)
      (mul_pos hv (add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hf) (sq_nonneg _)))
  · exact add_pos_of_nonneg_of_pos (by positivity)
      (mul_pos hv (add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hg)))

end KerrAdS
