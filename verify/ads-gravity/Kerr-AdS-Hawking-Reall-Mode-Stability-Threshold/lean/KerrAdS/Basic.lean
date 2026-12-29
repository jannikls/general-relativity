module
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Mul

/-! Parameters in AdS units. The variable q represents the squared horizon radius. -/
@[expose] public section
noncomputable section
namespace KerrAdS

def b (a : ℝ) := 1+a^2

def sync (a q m : ℝ) := m*a*(1-a^2)/(q+a^2)

structure HR (a q : ℝ) : Prop where
  a0 : 0 ≤ a
  a1 : a < 1
  q0 : 0 < q
  aq : a ≤ q

theorem sync_range {a q m : ℝ} (h : HR a q) (hm : 0 ≤ m) :
    0 ≤ sync a q m ∧ sync a q m ≤ m*(1-a) := by
  have ha := h.a0
  have hq := h.q0
  have hx : 0 < 1-a^2 := by nlinarith [h.a1]
  have hd : 0 < 1-a := sub_pos.mpr h.a1
  unfold sync
  refine ⟨by positivity, (div_le_iff₀ (by positivity)).mpr ?_⟩
  have := mul_nonneg (mul_nonneg hm hd.le) (sub_nonneg.mpr h.aq)
  linarith

theorem zero_spin_or_axis {a q m : ℝ} (h : HR a q) (ht : sync a q m = 0) :
    a = 0 ∨ m = 0 := by
  have hx : 0 < 1-a^2 := by nlinarith [h.a1, h.a0]
  have hq := h.q0
  unfold sync at ht
  have hh := (div_eq_zero_iff.mp ht).resolve_right (by positivity)
  have := (mul_eq_zero.mp hh).resolve_right hx.ne'
  exact (mul_eq_zero.mp this).symm

/-- Scalar square completion with the derivative of the flux written out. -/
theorem square_complete (A V j Aj' f g : ℝ) :
    A*g^2 + V*f^2 - (Aj'*f^2 + 2*A*j*f*g) =
      A*(g-j*f)^2 + (V-Aj'-A*j^2)*f^2 := by ring

end KerrAdS
