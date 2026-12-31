import Mathlib

/-! Weak material moment identity, radial wave correction and smooth packet bounds. -/
namespace MomentsAux
noncomputable section
open Real MeasureTheory Set Topology Filter
set_option maxHeartbeats 600000

variable {Ω : Type*}

def flux (X A α β : ℝ → Ω → ℝ) (ψ : ℝ → ℝ) (t : ℝ) (i : Ω) : ℝ :=
  α t i * (β t i * A t i) * ψ (X t i)

def rest (X R : ℝ → Ω → ℝ) (φ : ℝ → ℝ) (t : ℝ) (i : Ω) : ℝ :=
  R t i * φ (X t i)

/-- Lagrangian form of S10, component by component. X is the background
radial coordinate, A the full weighted shift and μ invariant label measure. -/
theorem weak_transport [MeasurableSpace Ω] {μ : Measure Ω}
    (X A α β R : ℝ → Ω → ℝ) (φ ψ : ℝ → ℝ) (t : ℝ) (s : Set ℝ)
    (bound : Ω → ℝ) (hs : s ∈ 𝓝 t) (hφ : ∀ x, HasDerivAt φ (ψ x) x)
    (hx : ∀ᵐ i ∂μ, ∀ u ∈ s, HasDerivAt (fun v => X v i) (α u i*β u i) u)
    (ha : ∀ᵐ i ∂μ, ∀ u ∈ s, HasDerivAt (fun v => A v i) (R u i) u)
    (hm : ∀ᶠ u in 𝓝 t, AEStronglyMeasurable (fun i => A u i*φ (X u i)) μ)
    (hi : Integrable (fun i => A t i*φ (X t i)) μ)
    (hf : Integrable (flux X A α β ψ t) μ)
    (hr : Integrable (rest X R φ t) μ)
    (hb : Integrable bound μ)
    (hd : ∀ᵐ i ∂μ, ∀ u ∈ s, |flux X A α β ψ u i + rest X R φ u i| ≤ bound i) :
    HasDerivAt (fun u => ∫ i, A u i*φ (X u i) ∂μ)
      ((∫ i, flux X A α β ψ t i ∂μ) + (∫ i, rest X R φ t i ∂μ)) t := by
  let F := fun u i => A u i*φ (X u i)
  let G := fun u i => flux X A α β ψ u i + rest X R φ u i
  have hder : ∀ᵐ i ∂μ, ∀ u ∈ s, HasDerivAt (fun v => F v i) (G u i) u := by
    filter_upwards [hx, ha] with i hxi hai
    intro u hu
    apply ((hai u hu).fun_mul ((hφ _).comp u (hxi u hu))).congr_deriv
    simp only [Function.comp_apply, G, flux, rest]
    ring
  rw [← integral_add hf hr]
  exact (hasDerivAt_integral_of_dominated_loc_of_deriv_le (F := F) (F' := G) hs hm hi
    (hf.add hr).aestronglyMeasurable (by simpa only [Real.norm_eq_abs] using hd) hb hder).2

def c (β : Ω → ℝ) (i : Ω) : ℝ := (1-(β i)^2)⁻¹
def bc (β : Ω → ℝ) (i : Ω) : ℝ := β i*c β i
def bbc (β : Ω → ℝ) (i : Ω) : ℝ := β i*bc β i

theorem velocity_correction (β : Ω → ℝ) (hβ : ∀ i, |β i| < 1) :
    c β - 1 = bbc β := by
  funext i
  have hh : 0 < 1-(β i)^2 := by nlinarith [abs_lt.mp (hβ i)]
  simp only [Pi.sub_apply, Pi.one_apply, bbc, bc, c]
  field_simp
  ring

/-- D is the linear functional of the weights testing the radial derivative
of the moment. The bounded lapse derivative is included in the remainders. -/
theorem corrected_wave (β : Ω → ℝ) (hβ : ∀ i, |β i| < 1)
    (D : (Ω → ℝ) →ₗ[ℝ] ℝ)
    (α n dV dW w₀ v₀ mt nt r₁ r₂ r₃ r₄ : ℝ)
    (hw : w₀ = α*dV + r₁) (hv : v₀ = α*dW - α*D 1 + r₂)
    (hm : mt = -α*D (bc β) + r₃) (hn : nt = -α*D (bbc β) + r₄) :
    w₀ - n*mt = α*(dV + n*D (bc β)) + r₁ - n*r₃ ∧
    v₀ + nt = α*(dW - D (c β)) + r₂ + r₄ := by
  rw [hw, hv, hm, hn, ← velocity_correction β hβ, map_sub]
  constructor <;> ring

theorem inv_sqrt_band (t : ℝ) (ht : |t| ≤ 1/10) :
    |(√(1+t))⁻¹-1| ≤ (3/5)*|t| := by
  have hp : 0 < 1+t := by linarith [abs_le.mp ht]
  have hs : (9/10:ℝ) ≤ √(1+t) :=
    (Real.le_sqrt (by norm_num) hp.le).mpr (by linarith [abs_le.mp ht])
  have hy : 0 < √(1+t) := by positivity
  have hh : 1 ≤ 3/5*(√(1+t)*(√(1+t)+1)) := by nlinarith
  have he : |(√(1+t))⁻¹-1| * (√(1+t)*(√(1+t)+1)) = |t| := by
    rw [← abs_of_pos (show 0 < √(1+t)*(√(1+t)+1) by positivity), ← abs_mul]
    have h : ((√(1+t))⁻¹-1)*(√(1+t)*(√(1+t)+1)) = -t := by
      field_simp
      nlinarith [Real.sq_sqrt hp.le]
    rw [h, abs_neg]
  apply le_of_mul_le_mul_right _ (show 0 < √(1+t)*(√(1+t)+1) by positivity)
  rw [he]
  linarith [mul_le_mul_of_nonneg_right hh (abs_nonneg t)]

theorem ellipse_band (t s : ℝ) (ht : |t| ≤ 1/10) (hs : |s| ≤ 1/10) :
    |(√(1+t))⁻¹ * (√(1+s))⁻¹ - 1| ≤ 3/5*|t| + |s| := by
  have h := inv_sqrt_band t ht
  have g := inv_sqrt_band s hs
  have hb : |(√(1+t))⁻¹| ≤ 5/3 := by
    apply abs_le.mpr
    constructor <;> linarith [abs_le.mp h]
  rw [show (√(1+t))⁻¹ * (√(1+s))⁻¹ - 1 =
    ((√(1+t))⁻¹-1) + (√(1+t))⁻¹*((√(1+s))⁻¹-1) by ring]
  apply (abs_add_le _ _).trans
  apply add_le_add h
  rw [abs_mul]
  exact (mul_le_mul hb g (abs_nonneg _) (by norm_num)).trans_eq (by ring)

theorem observable {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedAddCommGroup F] [NormedSpace ℝ F]
    (O : E →L[ℝ] F) (x y : E) (ltime a δ : ℝ)
    (h₀ : 2*a ≤ ‖O x‖) (h₁ : ‖exp (-ltime) • y - x‖ ≤ δ)
    (h₂ : ‖O‖*δ ≤ a) : a*exp ltime ≤ ‖O y‖ := by
  have he := (O.le_opNorm (exp (-ltime) • y - x)).trans
    ((mul_le_mul_of_nonneg_left h₁ (norm_nonneg O)).trans h₂)
  rw [map_sub, map_smul] at he
  have hh := norm_sub_norm_le (O x) (exp (-ltime) • O y)
  rw [norm_sub_rev] at hh
  rw [norm_smul, Real.norm_of_nonneg (exp_pos _).le, exp_neg, inv_mul_eq_div] at hh
  rw [exp_neg] at he
  exact (le_div_iff₀ (exp_pos ltime)).mp (by linarith)

end
end MomentsAux
