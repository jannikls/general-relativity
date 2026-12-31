import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

noncomputable section
namespace Audit
open Filter Topology

theorem mode (k : ℝ) (b d : ℝ → ℝ) (x e : ℝ)
    (b' : HasDerivAt b (d x) x) (d' : HasDerivAt d e x) :
    HasDerivAt (fun t => k * (d t ^ 2 - k ^ 2 * b t ^ 2))
      (2 * k * d x * (e - k ^ 2 * b x)) x := by
  convert ((d'.pow 2).sub ((b'.pow 2).const_mul (k ^ 2))).const_mul k using 1
  ring

theorem ledger (c z : ℝ) (N G W p f : ℝ → ℝ)
    (hN : ∀ t, HasDerivAt N (c * p t + z * f t) t)
    (hG : ∀ t, HasDerivAt G (p t) t)
    (hW : ∀ t, HasDerivAt W (f t) t) (s t : ℝ) :
    N t - c * G t - z * W t = N s - c * G s - z * W s := by
  have h : ∀ x, HasDerivAt (fun y => N y - c * G y - z * W y) 0 x := by
    intro x
    convert ((hN x).sub ((hG x).const_mul c)).sub ((hW x).const_mul z) using 1
    ring
  exact is_const_of_deriv_eq_zero (fun x => (h x).differentiableAt)
    (fun x => (h x).deriv) t s

theorem gravity (c : ℝ) (N G p : ℝ → ℝ)
    (hN : ∀ t, HasDerivAt N (c * p t) t)
    (hG : ∀ t, HasDerivAt G (p t) t) (s t : ℝ) :
    N t - c * G t = N s - c * G s := by
  simpa using ledger c 0 N G G p p (by simpa using hN) hG hG s t

theorem free_envelope (p q h : ℝ) :
    |(q - h*p)^2 - p^2| ≤ (1+h^2)*(p^2+q^2) := by
  rw [abs_le]
  constructor
  · nlinarith [sq_nonneg (q-h*p), sq_nonneg q, sq_nonneg (h*p), sq_nonneg (h*q)]
  · nlinarith [sq_nonneg (p+h*q), sq_nonneg p]

theorem redshift (a p q h : ℝ) (ha : 0 < a) (hh : h^2 ≤ 1) :
    |((q-h*p)/a)^2 - (p/a)^2| ≤ 2*(p^2+q^2)/a^2 := by
  rw [div_pow, div_pow, ← sub_div, abs_div, abs_of_pos (sq_pos_of_pos ha)]
  apply div_le_div_of_nonneg_right _ (sq_nonneg a)
  exact (free_envelope p q h).trans (mul_le_mul_of_nonneg_right
    (by linarith) (by positivity))

theorem vanish (a G : ℝ → ℝ) (C : ℝ) (ha : Tendsto a atTop atTop)
    (bound : ∀ᶠ t in atTop, |G t| ≤ C / (a t)^2) :
    Tendsto G atTop (𝓝 0) := by
  have h : Tendsto (fun t => C / (a t)^2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (ha.atTop_pow₀ (by decide : (2:ℕ) ≠ 0))
  exact squeeze_zero_norm' (by simpa only [Real.norm_eq_abs] using bound) h

theorem erased (c : ℝ) (N G p a : ℝ → ℝ) (s C : ℝ)
    (hN : ∀ t, HasDerivAt N (c * p t) t) (hG : ∀ t, HasDerivAt G (p t) t)
    (init : N s = c * G s) (ha : Tendsto a atTop atTop)
    (bound : ∀ᶠ t in atTop, |G t| ≤ C / (a t)^2) :
    Tendsto N atTop (𝓝 0) := by
  have eq : N = fun t => c * G t := by
    funext t
    linarith [gravity c N G p hN hG s t]
  rw [eq]
  simpa using (vanish a G C ha bound).const_mul c

theorem split (c Gi Ge q : ℝ) (initial : q = c*Gi) :
    q + c*(Ge-Gi) = c*Ge := by rw [initial]; ring

theorem onset (A b a : ℝ) :
    (A*b/a)^2 + (0 - (A*b/a)^2) = 0 := by ring

theorem wash (w c Gi : ℝ) : w*(c*Gi) + c*(0-Gi) = (w-1)*c*Gi := by ring

theorem weighted {ι : Type*} (S : Finset ι) (D K : ι → ℝ) (M : ℝ)
    (hk : ∀ i ∈ S, |K i| ≤ M) :
    |∑ i ∈ S, D i * K i| ≤ M * ∑ i ∈ S, |D i| := by
  rw [Finset.mul_sum]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply Finset.sum_le_sum
  intro i hi
  rw [abs_mul, mul_comm]
  exact mul_le_mul_of_nonneg_right (hk i hi) (abs_nonneg _)

-- Nonlinear helical CS functional from the orthonormal connection.
theorem helical (n m x y : ℝ) :
    -2*((m+n)*(m-n)^2 + m*(2*(x+y)^2+2*(x+y)*(x-y)-4*(x-y)^2)
         + n*(2*(x-y)^2+2*(x+y)*(x-y)-4*(x+y)^2)) =
    8*(n+m)*(y^2-(n-m)^2/4) + 24*(n-m)*x*y := by ring

theorem nonlinear_bound (n m x y : ℝ) (hm : |n+m| ≤ 17) (hs : |n-m| ≤ |n+m|) :
    |8*(n+m)*(y^2-(n-m)^2/4) + 24*(n-m)*x*y| ≤
      272*(3*x^2+y^2+(n-m)^2/4) := by
  apply (abs_add_le _ _).trans
  have a : |y^2-(n-m)^2/4| ≤ y^2+(n-m)^2/4 := by
    rw [abs_le]; constructor <;> nlinarith [sq_nonneg (n-m), sq_nonneg y]
  have b : 3*|x*y| ≤ 3*x^2+y^2 := by
    rw [← abs_of_nonneg (show (0:ℝ) ≤ 3 by norm_num), ← abs_mul, abs_le]
    norm_num
    constructor <;> nlinarith [sq_nonneg (3*x-2*y), sq_nonneg (3*x+2*y), sq_nonneg x]
  rw [show 24*(n-m)*x*y = 24*(n-m)*(x*y) by ring, abs_mul, abs_mul,
    abs_mul (24*(n-m)), abs_mul (24:ℝ)]
  norm_num
  have ha := mul_le_mul_of_nonneg_right hm (abs_nonneg (y^2-(n-m)^2/4))
  have hb := mul_le_mul_of_nonneg_right (hs.trans hm) (abs_nonneg (x*y))
  rw [abs_mul] at hb b
  nlinarith [sq_nonneg (n-m), sq_nonneg x]

theorem helical_decay (n m x y a J : ℝ) (ha : 0 < a)
    (hm : |n+m| ≤ 17) (hs : |n-m| ≤ |n+m|)
    (energy : a^2*(3*x^2+y^2+(n-m)^2/4) ≤ 2*J) :
    |8*(n+m)*(y^2-(n-m)^2/4) + 24*(n-m)*x*y| ≤ 544*J/a^2 := by
  apply (nonlinear_bound n m x y hm hs).trans
  apply (le_div_iff₀ (sq_pos_of_pos ha)).2
  linarith

theorem finite_erasure (c N G S a J : ℝ) (hs : 0 < S)
    (matched : N = c*G) (decay : |G| ≤ 544*J/a^2) :
    |N/S| ≤ |c| *544*J/(S*a^2) := by
  rw [matched, abs_div, abs_of_pos hs, abs_mul]
  calc
    _ ≤ |c| *(544*J/a^2)/S :=
      div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left decay (abs_nonneg _)) hs.le
    _ = _ := by ring

-- After substituting the shear and wave equations, factor the corrected energy derivative.
theorem corrected_energy (a h hp b v u V force : ℝ) :
    2*h*a^2*(V-v^2-3*u^2) + 4*a^2*h^2*b*v + 2*a^2*hp*b*v +
      2*a^2*h*(v^2+b*(-2*h*v-force)) =
      2*a^2*hp*b*v + 2*h*a^2*(V-b*force-3*u^2) := by ring

end Audit
#print axioms Audit.mode
#print axioms Audit.ledger
#print axioms Audit.gravity
#print axioms Audit.free_envelope
#print axioms Audit.redshift
#print axioms Audit.vanish
#print axioms Audit.erased
#print axioms Audit.split
#print axioms Audit.onset
#print axioms Audit.wash
#print axioms Audit.weighted
#print axioms Audit.helical
#print axioms Audit.nonlinear_bound
#print axioms Audit.helical_decay
#print axioms Audit.finite_erasure
#print axioms Audit.corrected_energy
