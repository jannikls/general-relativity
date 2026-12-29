import KdsAll.Escape
import KdsAll.RightBentPhase

/-! §2. Real-frequency conserved flux, its endpoint dichotomy and the
positive energy at the coincident thresholds. Raw oscillating modes need
only be differentiable in the interior. Only their flux extends to the ends. -/
noncomputable section
namespace KdsAll.Flux
open Set KdsAll.Geometry

variable {P R a b c d F : ℝ → ℝ} {y l r : ℝ}

/-- a+ib is the solution, c+id its derivative. The ODE is in divergence form. -/
structure SolvesAt (P R a b c d : ℝ → ℝ) (y : ℝ) : Prop where
  re : HasDerivAt a (c y) y
  im : HasDerivAt b (d y) y
  reODE : HasDerivAt (fun t => P t*c t) (R y*a y) y
  imODE : HasDerivAt (fun t => P t*d t) (R y*b y) y

def flux (P a b c d : ℝ → ℝ) (y : ℝ) := P y*(d y*a y-c y*b y)

/-- P Im(u' ū) has zero derivative, for any real potential R. -/
theorem derivative (h : SolvesAt P R a b c d y) :
    HasDerivAt (flux P a b c d) 0 y := by
  convert (h.imODE.mul h.re).sub (h.reODE.mul h.im) using 1
  · funext t
    simp only [flux, Pi.sub_apply, Pi.mul_apply]
    ring
  · ring

theorem conserved (hs : ∀ t ∈ Ioo l r, SolvesAt P R a b c d t)
    (hc : ContinuousOn F (Icc l r)) (he : EqOn F (flux P a b c d) (Ioo l r))
    {u v : ℝ} (hu : u ∈ Icc l r) (hv : v ∈ Icc l r) : F u = F v := by
  have hd : ∀ t ∈ interior (Icc l r), HasDerivAt F 0 t := by
    rw [interior_Icc]
    intro t ht
    apply (derivative (hs t ht)).congr_of_eventuallyEq
    exact Filter.eventually_of_mem (isOpen_Ioo.mem_nhds ht) (fun _ hw => he hw)
  have diff : DifferentiableOn ℝ F (interior (Icc l r)) :=
    fun t ht => (hd t ht).differentiableAt.differentiableWithinAt
  have hm := monotoneOn_of_deriv_nonneg (convex_Icc l r) hc diff
    (fun t ht => (hd t ht).deriv.ge)
  have ha := antitoneOn_of_deriv_nonpos (convex_Icc l r) hc diff
    (fun t ht => (hd t ht).deriv.le)
  rcases le_total u v with h | h
  · exact le_antisymm (hm hu hv h) (ha hu hv h)
  · exact le_antisymm (ha hv hu h) (hm hv hu h)

/-- Equation (3) and nonzero divided endpoint amplitudes give the exact
superradiant window or the double-zero case. -/
theorem dichotomy {x C ω p L left right : ℝ} (t : Triangle x C) (hp : 0 ≤ p)
    (hs : ∀ y ∈ Ioo 1 (Z x C), SolvesAt (Right.P (Z x C))
      (fun z => U x C ω p/z + n x C*L+Z x C+1-3*z -
        (Z x C*A x C ω p*(z-1)+B x C ω p*(Z x C-z))^2/Right.P (Z x C) z) a b c d y)
    (hc : ContinuousOn F (Icc 1 (Z x C)))
    (he : EqOn F (flux (Right.P (Z x C)) a b c d) (Ioo 1 (Z x C)))
    (hl : 0 < left) (hr : 0 < right)
    (hlf : F 1 = -(δ x C*B x C ω p)*left)
    (hrf : F (Z x C) = δ x C*Z x C*A x C ω p*right) :
    Window x C ω p ∨ (ω = 0 ∧ Geometry.a x C*p = 0 ∧ A x C ω p = 0 ∧ B x C ω p = 0) := by
  apply t.flux hp hl hr
  rw [← hlf, ← hrf]
  exact conserved hs hc he (left_mem_Icc.mpr t.Z_gt.le) (right_mem_Icc.mpr t.Z_gt.le)

theorem zero_energy {x C p : ℝ} (t : Triangle x C) (hp : Geometry.a x C*p = 0)
    (u z K₀ ℓ k₂ : ℝ) :
    energy x C u z K₀ ℓ k₂ p 0 = Complex.ofReal (constantCoeff x C z K₀) := by
  have hh (r : ℝ) : ξℂ x C r p 0 = 0 := by
    have ha : Geometry.a x C*X x C*p = 0 := by rw [mul_right_comm, hp, zero_mul]
    simpa [ξ, res, ha] using ξ_real x C r p 0
  rw [t.constant_eq]
  simp only [energy, Aℂ, Bℂ, hh]
  push_cast
  ring

theorem zero_positive {x C p z K₀ : ℝ} (t : Triangle x C) (hp : Geometry.a x C*p = 0)
    (hz : 1 ≤ z) (hk : 0 ≤ K₀) (u ℓ k₂ : ℝ) :
    0 < (energy x C u z K₀ ℓ k₂ p 0).re := by
  rw [zero_energy t hp, Complex.ofReal_re]
  exact t.constant_pos hz hk

end KdsAll.Flux
