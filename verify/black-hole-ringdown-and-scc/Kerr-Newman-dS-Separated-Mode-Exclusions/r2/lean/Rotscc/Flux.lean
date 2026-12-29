module

public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-! The two real component pairs (x,y), (z,w) represent the two complex
spin amplitudes. Signed flux is taken in the separated radial basis. -/
@[expose] public section
noncomputable section
namespace Rotscc
open Filter Topology

def energy (x y z w : ℝ) : ℝ := x^2 + y^2 + z^2 + w^2

def current (s : ℝ) (x y z w : ℝ → ℝ) (X : ℝ) : ℝ :=
  s * ((x X)^2 + (y X)^2 - ((z X)^2 + (w X)^2))

def mixing (P V x y z w : ℝ) : ℝ :=
  2 * P * (x*z + y*w) + 2 * V * (x*w - y*z)

theorem mixing_identity (P V x y z w : ℝ) :
    (P^2 + V^2) * (energy x y z w)^2 - (mixing P V x y z w)^2 =
    (P^2 + V^2) * (x^2 + y^2 - z^2 - w^2)^2 +
    4 * (V * (x*z + y*w) - P * (x*w - y*z))^2 := by
  unfold energy mixing
  ring

theorem mixing_norm (P V x y z w : ℝ) :
    |mixing P V x y z w| ≤ Real.sqrt (P^2 + V^2) * energy x y z w := by
  have he : 0 ≤ energy x y z w := by unfold energy; positivity
  apply le_of_sq_le_sq _ (by positivity)
  rw [sq_abs, mul_pow, Real.sq_sqrt (by positivity)]
  have hid := mixing_identity P V x y z w
  exact sub_nonneg.mp (hid.ge.trans' (by positivity))

theorem energy_strict {A P V x y z w : ℝ}
    (hne : 0 < energy x y z w) (ha : A < 0) (hd : P^2 + V^2 < A^2) :
    A * energy x y z w + mixing P V x y z w < 0 := by
  have hs : Real.sqrt (P^2 + V^2) < -A := by
    apply (Real.sqrt_lt' (by linarith : 0 < -A)).mpr
    rwa [neg_sq]
  have hb := lt_of_le_of_lt (mixing_norm P V x y z w) (mul_lt_mul_of_pos_right hs hne)
  linarith [le_abs_self (mixing P V x y z w)]

/-- A = s c₀ + F g, P = s √f T − J g, V = s √f Im λ.
B, Q, U represent the other three real coefficients. Their size is unrestricted. -/
def SpinAt (s : ℝ) (x y z w : ℝ → ℝ) (X A B P Q U V : ℝ) : Prop :=
  HasDerivAt x (s*A*x X - B*y X + (s*P-U)*z X - (Q-s*V)*w X) X ∧
  HasDerivAt y (s*A*y X + B*x X + (s*P-U)*w X + (Q-s*V)*z X) X ∧
  HasDerivAt z ((-s*P-U)*x X + (Q+s*V)*y X - s*A*z X + B*w X) X ∧
  HasDerivAt w ((-s*P-U)*y X - (Q+s*V)*x X - s*A*w X - B*z X) X

theorem current_deriv {s X A B P Q U V : ℝ} {x y z w : ℝ → ℝ}
    (hs : s^2 = 1) (ode : SpinAt s x y z w X A B P Q U V) :
    HasDerivAt (current s x y z w)
      (2 * (A * energy (x X) (y X) (z X) (w X) +
         mixing P V (x X) (y X) (z X) (w X))) X := by
  obtain ⟨hx,hy,hz,hw⟩ := ode
  convert (((hx.pow 2).add (hy.pow 2)).sub ((hz.pow 2).add (hw.pow 2))).const_mul s using 1
  · rfl
  unfold energy mixing
  linear_combination -2 * (A * ((x X)^2 + (y X)^2 + (z X)^2 + (w X)^2) +
    2*P*(x X*z X + y X*w X) + 2*V*(x X*w X - y X*z X)) * hs

theorem current_strictAnti {s : ℝ} {x y z w : ℝ → ℝ}
    (hs : s^2 = 1) (hne : ∀ X, 0 < energy (x X) (y X) (z X) (w X))
    (h : ∀ X, ∃ A B P Q U V, SpinAt s x y z w X A B P Q U V ∧ A < 0 ∧ P^2+V^2 < A^2) :
    StrictAnti (current s x y z w) := by
  apply strictAnti_of_deriv_neg
  intro X
  obtain ⟨A,B,P,Q,U,V,ode,ha,hd⟩ := h X
  rw [(current_deriv hs ode).deriv]
  exact mul_neg_of_pos_of_neg (by norm_num) (energy_strict (hne X) ha hd)

theorem exclude_zero_flux {J : ℝ → ℝ} (h : StrictAnti J)
    (hm : Tendsto J atBot (𝓝 0)) (hp : Tendsto J atTop (𝓝 0)) : False := by
  have h₀ : J 0 ≤ 0 := ge_of_tendsto hm ((eventually_le_atBot 0).mono
    fun _ hx => h.antitone hx)
  have h₁ : 0 ≤ J 1 := le_of_tendsto hp ((eventually_ge_atTop 1).mono
    fun _ hx => h.antitone hx)
  exact (not_lt.mpr (h₀.trans h₁)) (h zero_lt_one)

theorem spin_exclusion {s : ℝ} {x y z w : ℝ → ℝ}
    (hs : s^2 = 1) (hne : ∀ X, 0 < energy (x X) (y X) (z X) (w X))
    (h : ∀ X, ∃ A B P Q U V, SpinAt s x y z w X A B P Q U V ∧ A < 0 ∧ P^2+V^2 < A^2)
    (hm : Tendsto (current s x y z w) atBot (𝓝 0))
    (hp : Tendsto (current s x y z w) atTop (𝓝 0)) : False :=
  exclude_zero_flux (current_strictAnti hs hne h) hm hp

end Rotscc
