import Mathlib
set_option autoImplicit false
set_option maxHeartbeats 1200000
noncomputable section
namespace RingLaw
open Real

def y (x e : ℝ) := (x+1)*x^2/(x^3+e)
def q (v : ℝ) := 3*v/2-1
def v (s : ℝ) := Real.sqrt ((4*s^2-1)/3)
def rad (s t : ℝ) := ((1+(sin t)^2)*v s+(cos t)^2*s)/2
def kernel (s t : ℝ) := 1 / Real.sqrt (rad s t)
def gamma (s : ℝ) := 2 * ∫ t in (0:ℝ)..(Real.pi/2), kernel s t

theorem rad_pos {s : ℝ} (hs : 1 ≤ s) (t : ℝ) : 0 < rad s t := by
  have hp : 0 < s := by linarith
  have h : 0 < v s := Real.sqrt_pos.2 (by nlinarith)
  unfold rad
  positivity

theorem kernel_cont {s : ℝ} (hs : 1 ≤ s) : Continuous (kernel s) := by
  unfold kernel
  apply Continuous.div continuous_const
  · unfold rad
    fun_prop
  · intro t
    exact (Real.sqrt_pos.2 (rad_pos hs t)).ne'

theorem kernel_lt {s w : ℝ} (hs : 1 ≤ s) (h : s < w) (t : ℝ) :
    kernel w t < kernel s t := by
  have hv : v s < v w := Real.sqrt_lt_sqrt (by nlinarith) (by nlinarith)
  have hr : rad s t < rad w t := by
    unfold rad
    have hu := mul_lt_mul_of_pos_left hv (show 0 < 1+(sin t)^2 by positivity)
    have hz := mul_le_mul_of_nonneg_left h.le (sq_nonneg (cos t))
    linarith
  exact one_div_lt_one_div_of_lt (Real.sqrt_pos.2 (rad_pos hs t))
    (Real.sqrt_lt_sqrt (rad_pos hs t).le hr)

theorem gamma_lt {s w : ℝ} (hs : 1 ≤ s) (h : s < w) : gamma w < gamma s := by
  unfold gamma
  apply mul_lt_mul_of_pos_left _ (by norm_num)
  apply intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt
    (by positivity) (kernel_cont (hs.trans h.le)).continuousOn (kernel_cont hs).continuousOn
  · exact fun t _ => (kernel_lt hs h t).le
  · exact ⟨0, ⟨le_rfl, by positivity⟩, kernel_lt hs h 0⟩

theorem schwarz : gamma 1 = Real.pi := by
  have h : kernel 1 = fun _ => 1 := by
    funext t
    have hv : v 1 = 1 := by norm_num [v]
    have hr : rad 1 t = 1 := by unfold rad; rw [hv]; linarith [sin_sq_add_cos_sq t]
    simp [kernel, hr]
  rw [gamma, h, intervalIntegral.integral_const]
  simp
  ring

theorem shell_identity (x e : ℝ) :
    3*((x+1)*x^2)-4*(x^3+e) = 4*(1-e)-(x+1)*(x-2)^2 := by ring

theorem optimizer (x t : ℝ) (ht : 0 < t) :
    (3*t+2)*(x^3+t^3/(3*t+2)) - 3*t*((x+1)*x^2)
      = (x-t)^2*(2*x+t) := by
  field_simp
  ring

theorem envelope {x t e : ℝ} (hx : 0 < x) (ht : 0 < t)
    (he : t^3/(3*t+2) ≤ e) :
    y x e ≤ (3*t+2)/(3*t) := by
  have h0 : 0 < e := lt_of_lt_of_le (by positivity) he
  rw [y, div_le_div_iff₀ (by positivity) (by positivity)]
  have hn : 0 ≤ (x-t)^2*(2*x+t) := by positivity
  have hm := mul_le_mul_of_nonneg_left he (show 0 ≤ 3*t+2 by positivity)
  linarith [optimizer x t ht]

theorem global_band {x t e : ℝ} (hx : 0 < x) (ht : 0 < t)
    (he : t^3/(3*t+2) ≤ e) (hη : 0 ≤ 4*(1-e)-(x+1)*(x-2)^2) :
    gamma (q ((3*t+2)/(3*t))) ≤ gamma (q (y x e)) ∧ gamma (q (y x e)) ≤ Real.pi := by
  have h0 : 0 < e := lt_of_lt_of_le (by positivity) he
  have hy : (4:ℝ)/3 ≤ y x e := by
    rw [y, div_le_div_iff₀ (by norm_num) (by positivity)]
    linarith [shell_identity x e]
  have hs : 1 ≤ q (y x e) := by unfold q; linarith
  have hb : q (y x e) ≤ q ((3*t+2)/(3*t)) := by unfold q; linarith [envelope hx ht he]
  constructor
  · rcases hb.eq_or_lt with h|h
    · rw [h]
    · exact (gamma_lt hs h).le
  · rw [← schwarz]
    rcases hs.eq_or_lt with h|h
    · rw [h]
    · exact (gamma_lt le_rfl h).le

theorem saturation {t : ℝ} (ht : 0 < t) :
    y t (t^3/(3*t+2)) = (3*t+2)/(3*t) := by
  unfold y
  field_simp
  ring

theorem polar_order {r s : ℝ} (hr : 2 < r) (hs : r < s) (h3 : s ≤ 3) :
    gamma (q ((r^2-1)/(r^2-3))) < gamma (q ((s^2-1)/(s^2-3))) := by
  have h : 0 < r^2-3 := by nlinarith
  have i : 0 < s^2-3 := by nlinarith
  have hq : (4:ℝ)/3 ≤ (s^2-1)/(s^2-3) := by
    rw [div_le_div_iff₀ (by norm_num) i]; nlinarith
  have hlt : (s^2-1)/(s^2-3) < (r^2-1)/(r^2-3) := by
    rw [div_lt_div_iff₀ i h]; nlinarith
  apply gamma_lt <;> unfold q <;> linarith

theorem separation {D U K : ℝ}
    (hk : 21/10*(1-D) < 1-K ∧ 1-K < 3*(1-D))
    (hm : 1-U ≤ 21/10*(1-D) ∨ 3*(1-D) ≤ 1-U) : U ≠ K := by
  intro h
  rcases hm with hm|hm <;> linarith [hk.1,hk.2]

theorem hayward_strict {t : ℝ} (h : 0 < t) (u : t ≤ 8/125) :
    3*(1-1/((1+t)^4*(1-2*t))) < 6*t/(1+t) := by
  have hh : 0 < 1-2*t := by linarith
  have hh2 : 0 < 1-t*2 := by linarith
  field_simp
  have h1 : t^3 ≤ t^2 := by nlinarith [mul_le_mul_of_nonneg_right (show t ≤ 1 by linarith) (sq_nonneg t)]
  have h2 : t^2 ≤ t := by nlinarith
  have h3 : 0 < t^2*(4+2*t-3*t^2-2*t^3) := mul_pos (by positivity) (by linarith)
  nlinarith only [h3]

theorem exp_separates {g k : ℝ} (h : g ≠ k) : Real.exp (-g) ≠ Real.exp (-k) := by
  exact fun e => h (neg_injective (Real.exp_injective e))

theorem finite_width {b c u v : ℝ} (hb : 0 < b) (hu : 0 < u) (hv : u ≠ v)
    (hc : 0 < c) : (b*c^2*v)/(b*c*u) ≠ c := by
  intro h
  apply hv
  field_simp at h
  linarith

theorem rn_strict {t : ℝ} (h : 0 < t) (u : t ≤ 1/4) :
    2*t < 21/10*(1-1/((1+2*t)^2*(1-t))) := by
  have hh : 0 < 1-t := by linarith
  have h1 : t^2 ≤ t/4 := by nlinarith
  have h2 : t^3 ≤ t^2/4 := by nlinarith [mul_le_mul_of_nonneg_right u (sq_nonneg t)]
  have h3 : 0 < t*(43-60*t-84*t^2+80*t^3) := mul_pos h (by linarith [pow_pos h 3])
  field_simp
  nlinarith only [h3]

theorem kerr_factors (x e : ℝ) :
    let H := x^3+e
    let C := (x+1)*x^2
    let Z := 4*(1-e)-(x+1)*(x-2)^2
    3*C*Z = (3*C-2*H)^2 - 4*H^2 := by
  dsimp
  ring

theorem transverse {u d : ℝ} (h : u - 5/2*d ≠ 0) : u ≠ 5/2*d := by
  exact sub_ne_zero.mp h

theorem bardeen_strict {t : ℝ} (h : 0 < t) (u : t ≤ 14/125) :
    5*t/(1+t) < 21/10*(1-1/((1+t)^5*(1-2*t))) := by
  have hh : 0 < 1-2*t := by linarith
  have hh2 : 0 < 1-t*2 := by linarith
  have h1 : t^2 ≤ 14*t/125 := by nlinarith
  have h2 : 0 < t*(13-100*t-110*t^2+85*t^3+161*t^4+58*t^5) :=
    mul_pos h (by linarith [pow_pos h 3, pow_pos h 4, pow_pos h 5])
  field_simp
  nlinarith only [h2]

abbrev Vec := Fin 3 → ℝ
theorem twin_exists (F : Vec → Vec) (P : Vec →ₗ[ℝ] Vec) (hp : Function.Injective P)
    (m : Vec) {ρ : ℝ} (hr : 0 < ρ)
    (g : Vec → Vec) (hg : ∀ x, g x = x - P (F x))
    (h0 : dist (g m) m ≤ ρ/2)
    (hc : ∀ x ∈ Metric.closedBall m ρ, ∀ y ∈ Metric.closedBall m ρ,
      dist (g x) (g y) ≤ dist x y / 2) :
    ∃ x ∈ Metric.closedBall m ρ, F x = 0 := by
  have hm := Metric.mem_closedBall_self (x := m) hr.le
  have hf : Set.MapsTo g (Metric.closedBall m ρ) (Metric.closedBall m ρ) := by
    intro x hx
    apply Metric.mem_closedBall.mpr
    linarith [dist_triangle (g x) (g m) m, hc x hx m hm, Metric.mem_closedBall.mp hx]
  have contr : ContractingWith (1/2) (hf.restrict g _ _) := by
    constructor
    · norm_num
    · apply LipschitzWith.of_dist_le_mul
      intro x y
      change dist (g x.val) (g y.val) ≤ _ * dist x.val y.val
      push_cast
      linarith [hc x.val x.property y.val y.property]
  obtain ⟨x,hx,hfix,_⟩ := ContractingWith.exists_fixedPoint'
    Metric.isClosed_closedBall.isComplete hf contr hm (edist_ne_top _ _)
  refine ⟨x,hx,hp ?_⟩
  have hh : x - P (F x) = x := (hg x).symm.trans hfix
  rw [map_zero]
  exact sub_eq_self.mp hh

#print axioms bardeen_strict
#print axioms twin_exists
#print axioms rn_strict
#print axioms kerr_factors
#print axioms transverse
#print axioms rad_pos
#print axioms kernel_cont
#print axioms kernel_lt
#print axioms gamma_lt
#print axioms schwarz
#print axioms shell_identity
#print axioms optimizer
#print axioms envelope
#print axioms global_band
#print axioms saturation
#print axioms polar_order
#print axioms separation
#print axioms hayward_strict
#print axioms exp_separates
#print axioms finite_width
end RingLaw
