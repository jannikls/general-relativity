module
public import Contours.Residual
public import Mathlib.Analysis.Complex.TaylorSeries
public import Mathlib.Analysis.Complex.Liouville

/-! Derivation of the geometric majorant and all sampling identities
from a single analytic bound on the boundary of the doubled disk. -/
@[expose] public section
namespace Contours

open ModeBounds Metric
open scoped unitInterval

structure Outer (f : ℂ → ℂ) (c ρ : ℂ) (T : ℕ) : Prop where
  analytic : DifferentiableOn ℂ f (closedBall c (2*‖ρ‖))
  bound : ∀ s ∈ sphere c (2*‖ρ‖), ‖f s‖ ≤ (2:ℝ)^T

noncomputable def scaleFunction (f : ℂ → ℂ) (c ρ : ℂ) : ℂ → ℂ :=
  fun z ↦ f (c + ρ*z)

noncomputable def coefficient (g : ℂ → ℂ) (n : ℕ) :=
  iteratedDeriv n g 0 / (n.factorial:ℂ)

variable {f : ℂ → ℂ} {c ρ : ℂ} {T : ℕ}

theorem Outer.scaled (o : Outer f c ρ T) :
    DiffContOnCl ℂ (scaleFunction f c ρ) (ball 0 2) := by
  have hd : Differentiable ℂ (fun z : ℂ ↦ c + ρ*z) := by fun_prop
  have hs : Set.MapsTo (fun z : ℂ ↦ c + ρ*z) (closedBall 0 2) (closedBall c (2*‖ρ‖)) := by
    intro z hz
    rw [mem_closedBall,dist_zero_right] at hz
    rw [mem_closedBall,dist_eq_norm,add_sub_cancel_left,norm_mul,mul_comm]
    exact mul_le_mul_of_nonneg_right hz (norm_nonneg _)
  exact (o.analytic.comp hd.differentiableOn hs).diffContOnCl_ball Set.Subset.rfl

theorem Outer.coeff (o : Outer f c ρ T) (n : ℕ) :
    ‖coefficient (scaleFunction f c ρ) n‖ ≤ (2:ℝ)^T * (1/2)^n := by
  have hm : ∀ z ∈ sphere (0:ℂ) 2, ‖scaleFunction f c ρ z‖ ≤ (2:ℝ)^T := by
    intro z hz
    apply o.bound
    rw [mem_sphere,dist_zero_right] at hz
    rw [mem_sphere,dist_eq_norm,add_sub_cancel_left,norm_mul,hz,mul_comm]
  have hc := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le n
    (by norm_num) o.scaled hm
  have hp : (0:ℝ) < n.factorial := by exact_mod_cast n.factorial_pos
  rw [coefficient,norm_div,Complex.norm_natCast,div_le_iff₀ hp]
  apply hc.trans_eq
  rw [div_pow, one_pow]
  ring

theorem Outer.expansion (o : Outer f c ρ T) {z : ℂ} (hz : ‖z‖ ≤ 1) :
    HasSum (fun n ↦ coefficient (scaleFunction f c ρ) n * z^n) (f (c+ρ*z)) := by
  have h : z ∈ ball (0:ℂ) 2 := by rw [mem_ball,dist_zero_right]; linarith
  have he := Complex.hasSum_taylorSeries_on_ball o.scaled.differentiableOn h
  convert he with n
  · simp only [coefficient,sub_zero,smul_eq_mul]
    ring
  rfl

theorem Outer.samples (o : Outer f c ρ T) {m : ℕ} (hm : 0 < m)
    {ω : ℂ} (hω : IsPrimitiveRoot ω m) (i : ℕ) :
    HasSum (fun n ↦ coefficient (scaleFunction f c ρ) n * (ω^i)^n) (f (c+ρ*ω^i)) :=
  o.expansion (by rw [norm_pow,hω.norm'_eq_one hm.ne',one_pow])

theorem Outer.nodal (o : Outer f c ρ T) {m : ℕ} (hm : 0 < m)
    {ω : ℂ} (hω : IsPrimitiveRoot ω m)
    {P : Polynomial ℂ} (hp : P.natDegree < m)
    {t z : ℂ} {h : ℝ} (hz : ‖z‖ ≤ 1) (hs : ‖c + ρ*z - t‖ ≤ h)
    {e b : ℕ → ℝ} (he : ∀ i < m, ‖f (c+ρ*ω^i) - P.eval (ω^i)‖ ≤ e i)
    (hb : ∀ i < m, b i ≤ ‖c + ρ*z - (c + ρ*ω^i)‖) :
    ‖f (c+ρ*z) - P.eval z‖ ≤ (2:ℝ)^((T:ℤ)+2-(m:ℤ)) + segmentCharge m ω c ρ t h e b := by
  apply (residual_cardinal hm hω hp hz hs he hb
    (fun i _ ↦ o.samples hm hω i) (o.expansion hz) (by norm_num) (by norm_num) o.coeff).trans_eq
  rw [← alias_bits]
  ring

noncomputable def Outer.trace (o : Outer f c ρ T) {m : ℕ} (hm : 0 < m)
    {ω : ℂ} (hω : IsPrimitiveRoot ω m) {z : I → ℂ} (hz : ∀ t, ‖z t‖ ≤ 1)
    (d w : ℕ → ℂ) (e b : ℕ → ℝ) (he : ∀ i < m, ‖f (c+ρ*ω^i) - w i‖ ≤ e i)
    (hb : ∀ t i, i < m → b i ≤ ‖c + ρ*z t - (c + ρ*ω^i)‖) :
    SeriesTrace (fun t ↦ f (c+ρ*z t)) (fun t ↦ synth m d (z t)) where
  m := m
  ω := ω
  hm := hm
  hω := hω
  c := c
  ρ := ρ
  z := z
  a := coefficient (scaleFunction f c ρ)
  d := d
  v := fun i ↦ f (c+ρ*ω^i)
  w := w
  e := e
  b := b
  M := (2:ℝ)^T
  ha := o.coeff
  hv := fun i _ ↦ o.samples hm hω i
  hf := fun t ↦ o.expansion (hz t)
  hp := fun _ ↦ rfl
  he := he
  hb := hb
  hz := hz


theorem Outer.inserted (o : Outer f c ρ T) (hr : ρ ≠ 0) :
    Outer (fun s ↦ f s * ((s-c)/ρ)) c ρ (T+1) := by
  constructor
  · exact o.analytic.mul (by fun_prop)
  intro z hz
  have hn := o.bound z hz
  have he : ‖(z-c)/ρ‖ = 2 := by
    rw [norm_div, ← dist_eq_norm,mem_sphere.mp hz,mul_div_cancel_right₀ _ (norm_ne_zero_iff.mpr hr)]
  rw [norm_mul,he,pow_succ]
  exact mul_le_mul_of_nonneg_right hn (by norm_num)

theorem Outer.rotate (o : Outer f c ρ T) {a : ℂ} (ha : ‖a‖ = 1) : Outer f c (ρ*a) T := by
  constructor
  · simpa only [norm_mul,ha,mul_one] using o.analytic
  simpa only [norm_mul,ha,mul_one] using o.bound

theorem rotated_node {m : ℕ} {ω : ℂ} (hω : IsPrimitiveRoot ω m)
    (ρ c : ℂ) (i : ℕ) {k : ℕ} (hk : k ≤ m) :
    c + (ρ*ω^k) * ω^((i+m-k)%m) = c + ρ*ω^i := by
  have he := hω.pow_eq_one
  have hp (n : ℕ) : ω^(n%m) = ω^n := by
    calc
      _ = ω^(n%m)*(ω^m)^(n/m) := by rw [he,one_pow,mul_one]
      _ = _ := by rw [← pow_mul,← pow_add,Nat.mod_add_div]
  rw [hp, mul_assoc,← pow_add,show k+(i+m-k) = i+m by omega,pow_add,he,mul_one]

theorem rotated_radius {m : ℕ} (hm : 0 < m) {ω : ℂ} (hω : IsPrimitiveRoot ω m)
    (o : Outer f c ρ T) (k : ℕ) : Outer f c (ρ*ω^k) T :=
  o.rotate (by rw [norm_pow,hω.norm'_eq_one hm.ne',one_pow])

end Contours
