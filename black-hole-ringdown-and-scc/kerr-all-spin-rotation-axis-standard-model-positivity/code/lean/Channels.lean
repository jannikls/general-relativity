import Mathlib
namespace Channels
set_option maxHeartbeats 1500000

-- q is the coefficient of a real polarization's squared null derivative.
def boson (q : ℚ) : ℚ := 2*q/(2*q)
def chiral : ℚ := (1+1)/2
def pair (x y : ℚ) : ℚ := (x+y)/2
def grav := pair (boson (2/32)) (boson (2/32))
def light := pair (boson (1/4)) (boson (1/4))
def weyl := pair chiral chiral
def dirac := pair (chiral+chiral) (chiral+chiral)

theorem cancellation (q : ℚ) (hq : 0 < q) : boson q = 1 := by
  unfold boson
  apply div_self
  positivity

theorem weights : grav = 1 ∧ light = 1 ∧ weyl = 1 ∧ dirac = 2 ∧ weyl = dirac/2 := by
  norm_num [grav, light, weyl, dirac, pair, boson, chiral]

theorem areaDensity (r k : ℝ) (hr : 0 < r) (hk : 0 < k) :
    1/(2*Real.pi) * (1/(2*Real.pi)) * (1/(2*r)) / k^2 =
    1/(8*Real.pi^2*r*k^2) := by
  have hp := Real.pi_pos
  field_simp
  ring

theorem shear (x y : ℝ) :
    ((x/2)^2 + (y/2)^2 + (y/2)^2 + (-x/2)^2)/8 = (x^2 + y^2)/16 := by ring

-- W times the two scaled outgoing solutions gives the inner ingoing power.
theorem spinorW (W d F t L : ℝ) (hd : 0 < d) (hF : 0 < F) :
    W * (d/2)^2 / (2*d*(1/4+t^2)) / (d*(1+4*L^2)/(2*F)) =
    W*F/(4*(1+4*L^2)*(1/4+t^2)) := by
  field_simp
  ring

theorem vectorW (W d F t L : ℝ) (hd : 0 < d) (hF : 0 < F) (ht : t ≠ 0) (hL : L ≠ 0) :
    W * (d/2)^4 / (d^2*(1+t^2)) / (d*t) / (4*d*L*(1+L^2)/F) =
    W*F/(64*t*L*(1+L^2)*(1+t^2)) := by
  field_simp
  ring

-- Multiplied current balances, valid before identifying Debye or spinor modes.
theorem fermiPower (X T R Γ V W : ℝ) (hX : 0 < X) (hT : 0 < T)
    (hR : R + Γ = 1) (h1 : (V+W)*(X+1)=R*X+1) (h2 : (T*W-V)*(X+1)=Γ*T) :
    V = R * T/(T+1) := by
  rw [eq_div_iff (by positivity : T+1 ≠ 0)]
  apply mul_right_cancel₀ (by positivity : X+1 ≠ 0)
  linear_combination T*h1 - h2 - T*hR

theorem fermiIdentity (p Γ R n y : ℝ) (hR : R + Γ = 1) :
    p*((1-y)-R*(1-y)-Γ*(1-n)) = p*Γ*(n-y) := by
  linear_combination p*(y-1)*hR

-- x = exp X and t = exp Y. r = 1 for bosons, -1 for fermions.
theorem traceIdentity (x t r N : ℝ) (hx : x ≠ 0) (ht : t ≠ 0) (hr : t^2-r ≠ 0)
    (hd : (x-r/x)*(t-r/t) ≠ 0) :
    (t/x + r/(x*t) - (x/t + t/x - (x-r/x)*(t-r/t)*N)) /
      ((x-r/x)*(t-r/t)) = N - 1/(t^2-r) := by
  rw [div_eq_iff hd]
  field_simp
  ring

theorem opposite (p Γ n t : ℝ) (ht : t^2 ≠ 1) :
    p*Γ*(-(1+n)-1/(t^2-1)) = (-p)*Γ*(n-t^2/(1-t^2)) := by
  have h : t^2-1 ≠ 0 := sub_ne_zero.mpr ht
  have k : 1-t^2 ≠ 0 := sub_ne_zero.mpr (Ne.symm ht)
  field_simp
  ring

theorem superradiant (p Γ n t : ℝ) (ht : t^2 ≠ 1) :
    p*Γ*(n-1/(t^2-1)) = (-p)*(-Γ)*(1+n+t^2/(1-t^2)) := by
  have h : t^2-1 ≠ 0 := sub_ne_zero.mpr ht
  have k : 1-t^2 ≠ 0 := sub_ne_zero.mpr (Ne.symm ht)
  field_simp
  ring

theorem fermiLoss (p Γ n y : ℝ) (hΓ : 0 ≤ Γ) (hn : 0 ≤ n) (hu : n ≤ 1) :
    -(|p| *Γ*(if 0 ≤ p then y else 1-y)) ≤ p*Γ*(n-y) := by
  split_ifs with h
  · rw [abs_of_nonneg h]
    nlinarith [mul_nonneg (mul_nonneg h hΓ) hn]
  · have a := le_of_not_ge h
    rw [abs_of_nonpos a]
    nlinarith [mul_nonneg (mul_nonneg (neg_nonneg.mpr a) hΓ) (sub_nonneg.mpr hu)]

end Channels
#print axioms Channels.weights
#print axioms Channels.cancellation
#print axioms Channels.areaDensity
#print axioms Channels.shear
#print axioms Channels.spinorW
#print axioms Channels.vectorW
#print axioms Channels.fermiPower
#print axioms Channels.fermiIdentity
#print axioms Channels.traceIdentity
#print axioms Channels.opposite
#print axioms Channels.superradiant
#print axioms Channels.fermiLoss

namespace Channels
-- The diagonal monodromy factors give the two bilinear terms below.
theorem monodromy (x t N r : ℝ) (hr : r^2 = 1) :
    (1+r*N)*(x/t+t/x) - r*N*(r*x*t+r/(x*t)) =
    x/t+t/x - (x-r/x)*(t-r/t)*N := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  linear_combination -N*x*t*hr

-- The equality behind the bosonic incoming current after clearing denominators.
theorem bosePower (X T R Γ V W : ℝ) (hX : X ≠ 1) (hT : T ≠ 1)
    (hR : R + Γ = 1) (h1 : (W-V)*(X-1)=1-R*X) (h2 : (T*W-V)*(X-1)=Γ*T) :
    V = R * T/(T-1) := by
  rw [eq_div_iff (sub_ne_zero.mpr hT)]
  apply mul_right_cancel₀ (sub_ne_zero.mpr hX)
  linear_combination h2 - T*h1 + T*hR

theorem fermiRatio (E Γ R M : ℝ) (hG : 0 < Γ) (hR : R+Γ = 1)
    (h : M = (E*R+1)/Γ) :
    (M-1)*Γ = (E+1)*R := by
  rw [h]
  field_simp
  linarith

theorem thermalFermi (p Γ n y : ℝ) (hp : p < 0) (hΓ : 0 ≤ Γ) (hn : 0 ≤ n) (hu : n ≤ 1) :
    -((-p)*Γ*(1-y)) ≤ p*Γ*(n-y) := by
  simpa [abs_of_neg hp, not_le.mpr hp] using fermiLoss p Γ n y hΓ hn hu

end Channels
#print axioms Channels.monodromy
#print axioms Channels.bosePower
#print axioms Channels.fermiRatio
#print axioms Channels.thermalFermi
