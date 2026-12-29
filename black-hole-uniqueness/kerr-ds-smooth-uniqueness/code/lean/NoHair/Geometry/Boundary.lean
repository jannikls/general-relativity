module

public import NoHair.Geometry.Potential
public import Mathlib.LinearAlgebra.Matrix.Trace

@[expose] public section
noncomputable section
namespace NoHair.Geometry
open Complex Filter Topology

abbrev Mat := Matrix (Fin 3) (Fin 3) ℂ

def weyl (w f g : ℂ) : Mat := !![-2*w,0,0; 0,w,-f; 0,-g,w]
def isotropy (s : ℂ) : Mat := !![0,0,0; 0,s,0; 0,0,-s]
def disc (W : Mat) (w : ℂ) : ℂ := Matrix.trace (W^2)/2 - 3*w^2

/-- Without reflection, the invariant is the product of the two weights. -/
theorem disc_product (w f g : ℂ) : disc (weyl w f g) w = f*g := by
  simp [disc, weyl, pow_two, Matrix.trace, Fin.sum_univ_succ]
  ring

theorem reflected_square (w f : ℂ) : disc (weyl w f f) w = f^2 := by
  rw [disc_product, pow_two]

theorem invariant_norm (w f : ℂ) : ‖f‖^2 = ‖disc (weyl w f f) w‖ := by
  rw [reflected_square, norm_pow]

/-- At a fixed set the infinitesimal isotropy has nonzero opposite
weights on the two null lines. This proof allows unequal f and g. -/
theorem fixed_weights {w f g s : ℂ} (hs : s ≠ 0)
    (h : isotropy s * weyl w f g = weyl w f g * isotropy s) : f = 0 ∧ g = 0 := by
  have h₁ := congrArg (fun M : Mat => M 1 2) h
  have h₂ := congrArg (fun M : Mat => M 2 1) h
  simp [isotropy, weyl, Matrix.mul_apply, Fin.sum_univ_succ] at h₁ h₂
  apply And.intro
  · apply (mul_eq_zero.mp (show s*f = 0 by linear_combination -h₁/2)).resolve_left hs
  · apply (mul_eq_zero.mp (show s*g = 0 by linear_combination h₂/2)).resolve_left hs

theorem fixed_disc {w f g s : ℂ} (hs : s ≠ 0)
    (h : isotropy s * weyl w f g = weyl w f g * isotropy s) :
    disc (weyl w f g) w = 0 := by
  rw [disc_product, (fixed_weights hs h).1, zero_mul]

/-- No continuity of a chosen frame, phase or square-root branch enters.
Here D is the globally continuous curvature scalar tr(W²)/2 − 3w². -/
theorem weighted_norm {T : Type*} [TopologicalSpace T] {z f D : T → ℂ}
    (hz : Continuous z) (hd : Continuous D) (hs : ∀ x, f x ^ 2 = D x) :
    Continuous (fun x => normSq (weighted z f x)) ∧
    ∀ x, D x = 0 → weighted z f x = 0 := by
  have he : (fun x => normSq (weighted z f x)) =
      (fun x => ‖z x‖^4 * ‖D x‖) := by
    funext x
    rw [← hs x, normSq_eq_norm_sq, weighted, norm_mul, norm_pow, norm_pow]
    ring
  rw [he]
  refine ⟨(hz.norm.pow 4).mul hd.norm, ?_⟩
  intro x h
  have hf : f x = 0 := sq_eq_zero_iff.mp ((hs x).trans h)
  simp [weighted, hf]

/-- Maximum argument on the compact section. Smoothness is confined to
the two one-dimensional horizontal jets at each ordinary point. -/
theorem vanishing {T : Type*} [TopologicalSpace T] [CompactSpace T]
    {z f D : T → ℂ} (ordinary : Set T)
    (hz : Continuous z) (hd : Continuous D) (hs : ∀ x, f x ^ 2 = D x)
    (hbd : ∀ x, x ∉ ordinary → D x = 0)
    (F : ∀ p ∈ ordinary, Frame T p) (B : ∀ p ∈ ordinary, Basis)
    (P : ∀ p (h : p ∈ ordinary), Projection (F p h) z f)
    (hy : ∀ p h, (P p h).y = reverseOrbit (P p h).x)
    (hneg : ∀ p h, (atJet (B p h) (P p h)).re < 0) : ∀ p, f p = 0 := by
  obtain ⟨hc, hzero⟩ := weighted_norm hz hd hs
  intro y
  by_contra hf
  have hyo : y ∈ ordinary := by
    by_contra h
    exact hf (sq_eq_zero_iff.mp ((hs y).trans (hbd y h)))
  have hv : weighted z f y ≠ 0 := mul_ne_zero (pow_ne_zero 2 (P y hyo).zne) hf
  obtain ⟨x, _, hm⟩ := isCompact_univ.exists_isMaxOn ⟨y, Set.mem_univ _⟩ hc.continuousOn
  have hx : weighted z f x ≠ 0 := normSq_pos.mp
    ((normSq_pos.mpr hv).trans_le (hm (Set.mem_univ y)))
  have ho : x ∈ ordinary := by by_contra h; exact hx (hzero x (hbd x h))
  have hreg := weighted_regular (P x ho).rz (P x ho).rf
  have he := equation (B x ho) (P x ho) (hy x ho)
  have hmax (g : ℝ → T) (hg : g 0 = x) :
      IsLocalMax (fun t => normSq ((weighted z f ∘ g) t)) 0 := by
    change ∀ᶠ t in 𝓝 (0:ℝ), normSq (weighted z f (g t)) ≤ normSq (weighted z f (g 0))
    rw [hg]
    exact Eventually.of_forall fun t => hm (Set.mem_univ (g t))
  have h₁ := norm_max (F x ho).b hreg.1 (hmax _ (F x ho).e0)
  have h₂ := norm_max (F x ho).c hreg.2 (hmax _ (F x ho).f0)
  have h₃ := energy_positive (F := F x ho) (hneg x ho) hx
  linarith only [h₁, h₂, h₃, chiral_identity hreg he]

end NoHair.Geometry
