import Mathlib
namespace Extension
-- Every statement below is independent of the upstream Lean code.
theorem prolate (u s p : ℝ) (hu : 0 ≤ u) (hs : 0 ≤ s) (hp : 0 ≤ p)
    (h : u*p ≤ 1) (j : s ≤ u^2) :
    p^5 * (u * s^2) ≤ 1 := by
  calc
    _ ≤ p^5 * (u * (u^2)^2) := by gcongr
    _ = (u*p)^5 := by ring
    _ ≤ 1^5 := by gcongr
    _ = 1 := by norm_num

theorem geometry (a b : ℝ) :
    a^4+b^4-a*b*(a^2+b^2-1) ≥ a*b*(1-(a-b)^2) := by
  nlinarith [sq_nonneg (a^2-b^2)]

theorem odd_higgs (q h : ℝ) :
    -(1/4:ℝ) ≤ (q-1)/4 - h/2 ↔ 2*h ≤ q := by
  constructor <;> intro H <;> linarith

theorem vector_bf (q h : ℝ) :
    -(1/4:ℝ) ≤ h - q/2 ↔ q ≤ 2*h + 1/2 := by
  constructor <;> intro H <;> linarith

theorem passivity (g e f : ℝ) (a : 0 ≤ g) (b : 0 ≤ e)
    (c : 0 ≤ f) (w : g + e + f = 0) : g = 0 ∧ e = 0 ∧ f = 0 := by
  constructor
  · linarith
  constructor <;> linarith

theorem flare (r g t d : ℝ) (hr : 0 < r) (hg : 0 < g) (hd : 0 < d)
    (e : d = -4 * Real.pi * g * r * t) : t < 0 := by
  by_contra! h
  have : 0 ≤ 4 * Real.pi * g * r * t := by positivity
  linarith

theorem radial_integral (g I D K : ℝ) (hg : 0 < g) (hD : 0 ≤ D) (hK : 0 < K)
    (eq : 4 * Real.pi * g * I = -D - K) : I < 0 := by
  by_contra! h
  have : 0 ≤ 4 * Real.pi * g * I := by positivity
  linarith

theorem qfc_necessary (a g s t : ℝ) (ha : 0 < a) (hg : 0 < g)
    (q : -8 * Real.pi * g * t + 4*g/a*s ≤ 0) :
    s ≤ 2*Real.pi*a*t := by
  apply le_of_mul_le_mul_left _ (show 0 < 4*g/a by positivity)
  have he : 4*g/a * (2*Real.pi*a*t) = 8*Real.pi*g*t := by field_simp; ring
  rw [he]
  linarith

theorem budget (C y z n D : ℝ) (hC : 0 < C) (h : z ≤ y)
    (eq : 16*C*y = D - 16*n) : 16*n ≤ D - 16*C*z := by
  nlinarith [mul_le_mul_of_nonneg_left h hC.le]

theorem edge (C z n D : ℝ) (e : 16*C*z = D)
    (hb : 16*n ≤ D - 16*C*z) (hn : 0 ≤ n) : n = 0 := by linarith

theorem orbit (χ r C D κ d : ℝ) (hd : 0 < d) (hc : 0 < D) :
    4*χ*r / d^3 * (16*C/D)^2 ≤ κ^2 ↔
    1024*χ*r*C^2 ≤ κ^2*d^3*D^2 := by
  field_simp
  constructor <;> intro h <;> linarith

theorem beta_transfer (a b L H : ℝ) (ha : -L ≤ 4*a) (hb : |b| ≤ H) :
    -(L + 3*H) ≤ 4*a - 3*b := by
  linarith [(abs_le.mp hb).2]

end Extension
#print axioms Extension.prolate
#print axioms Extension.geometry
#print axioms Extension.odd_higgs
#print axioms Extension.vector_bf
#print axioms Extension.passivity
#print axioms Extension.flare
#print axioms Extension.radial_integral
#print axioms Extension.qfc_necessary
#print axioms Extension.budget
#print axioms Extension.edge
#print axioms Extension.orbit
#print axioms Extension.beta_transfer
