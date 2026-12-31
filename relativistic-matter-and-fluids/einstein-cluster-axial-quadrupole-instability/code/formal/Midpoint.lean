import Mathlib

/-! Midpoint defect and exact angular cut deficit on a positive radial atom. -/
namespace MidpointAux
noncomputable section
open Real MeasureTheory Set Filter
set_option maxHeartbeats 600000

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}

theorem centered_angle [IsFiniteMeasure μ] (θ : Ω → ℝ) (m : ℝ)
    (hi : Integrable θ μ) (hm : ∫ i, θ i ∂μ = μ.real univ * m) :
    ∫ i, θ i-m ∂μ = 0 := by
  rw [integral_sub hi (integrable_const m), hm, integral_const, smul_eq_mul, sub_self]

theorem net_force (θ : Ω → ℝ) (m c : ℝ) (hm : ∫ i, θ i-m ∂μ = 0) :
    ∫ i, c*(m-θ i) ∂μ = 0 := by
  simp_rw [show ∀ i, m-θ i = -(θ i-m) from fun i => by ring]
  rw [integral_const_mul, integral_neg, hm, neg_zero, mul_zero]

theorem variance_test (θ : Ω → ℝ) (m c : ℝ)
    (hi : Integrable (fun i => θ i-m) μ)
    (hv : Integrable (fun i => (θ i-m)^2) μ)
    (hm : ∫ i, θ i-m ∂μ = 0) :
    ∫ i, θ i*(c*(m-θ i)) ∂μ = -c*(∫ i, (θ i-m)^2 ∂μ) := by
  have he (i : Ω) : θ i*(c*(m-θ i)) = -c*(θ i-m)^2 - (c*m)*(θ i-m) := by ring
  simp_rw [he]
  rw [integral_sub (hv.const_mul (-c)) (hi.const_mul (c*m)), integral_const_mul,
    integral_const_mul, hm, mul_zero, sub_zero]

theorem variance_positive (θ : Ω → ℝ) (m : ℝ)
    (hv : Integrable (fun i => (θ i-m)^2) μ) (hne : ¬ ∀ᵐ i ∂μ, θ i = m) :
    0 < ∫ i, (θ i-m)^2 ∂μ := by
  have hp : 0 ≤ᵐ[μ] fun i => (θ i-m)^2 := Eventually.of_forall (fun _ => sq_nonneg _)
  apply lt_of_le_of_ne (integral_nonneg_of_ae hp)
  intro h
  have hh := (integral_eq_zero_iff_of_nonneg_ae hp hv).mp h.symm
  apply hne
  filter_upwards [hh] with i hi
  change (θ i-m)^2 = 0 at hi
  exact sub_eq_zero.mp (sq_eq_zero_iff.mp hi)

theorem defect_iff (θ : Ω → ℝ) (m A b S r : ℝ) (hr : 0 < r)
    (hi : Integrable (fun i => θ i-m) μ)
    (hv : Integrable (fun i => (θ i-m)^2) μ)
    (hm : ∫ i, θ i-m ∂μ = 0) (hne : ¬ ∀ᵐ i ∂μ, θ i = m) :
    (∫ i, θ i*((A+b*S)/(2*r)*(m-θ i)) ∂μ) = 0 ↔ A+b*S = 0 := by
  rw [variance_test θ _ _ hi hv hm, mul_eq_zero, neg_eq_zero,
    div_eq_zero_iff, or_iff_left (by positivity : 2*r ≠ 0),
    or_iff_left (variance_positive θ m hv hne).ne']

/-- The factor 2 in front of the cross rectangle is kept explicit.
C is the high-side integral of 1+2θ. T is the total integral. -/
theorem cut_slack (A n b T C L H R : ℝ) (hn : 0 < n)
    (hc : C = b*(1+2*H)) (ht : T-C = (n-b)*(1+2*L))
    (hk : (2*A+n)*b*(n-b)*(H-L)/n = b*(n-b)*(1+H+L)-2*R) :
    2*R = b*(A+n)*T/n-(A+b)*C := by
  have he : T = (n-b)*(1+2*L)+b*(1+2*H) := by linarith
  rw [hc,he]
  field_simp at hk ⊢
  linarith

theorem rectangle_identity (W K : Ω → ℝ)
    (hw : Integrable W μ) (hk : Integrable (fun z => W z*K z) μ) :
    (∫ z, W z*(2*K z-1) ∂μ) = (∫ z, W z ∂μ)-2*(∫ z, W z*(1-K z) ∂μ) := by
  have hf i : W i*(2*K i-1) = 2*(W i*K i)-W i := by ring
  have hg i : W i*(1-K i) = W i-W i*K i := by ring
  simp_rw [hf, hg]
  rw [integral_sub (hk.const_mul 2) hw, integral_const_mul, integral_sub hw hk]
  ring

end
end MidpointAux
