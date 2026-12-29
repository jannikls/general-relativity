module
public import KerrAdS.Angular

/-! Explicit Bernstein sums. Their coefficients include the binomial factors. -/
@[expose] public section
noncomputable section
namespace KerrAdS

def dipole0 (a z : ℝ) :=
  (1-a)^4 * (32*(1-z)^5 + 112*z*(1-z)^4 + 148*z^2*(1-z)^3 +
    92*z^3*(1-z)^2 + 28*z^4*(1-z) + 4*z^5) +
  a*(1-a)^3 * (128*(1-z)^5 + 528*z*(1-z)^4 + 896*z^2*(1-z)^3 +
    744*z^3*(1-z)^2 + 272*z^4*(1-z) + 24*z^5) +
  a^2*(1-a)^2 * (160*(1-z)^5 + 832*z*(1-z)^4 + 1872*z^2*(1-z)^3 +
    1952*z^3*(1-z)^2 + 800*z^4*(1-z) + 48*z^5) +
  a^3*(1-a) * (64*(1-z)^5 + 544*z*(1-z)^4 + 1568*z^2*(1-z)^3 +
    2080*z^3*(1-z)^2 + 928*z^4*(1-z) + 32*z^5) +
  a^4 * (128*z*(1-z)^4 + 448*z^2*(1-z)^3 + 768*z^3*(1-z)^2 + 384*z^4*(1-z))

def dipole1 (a z : ℝ) :=
  (1-a)^3 * (8*(1-z)^3 + 18*z*(1-z)^2 + 12*z^2*(1-z) + 2*z^3) +
  a*(1-a)^2 * (32*(1-z)^3 + 88*z*(1-z)^2 + 64*z^2*(1-z) + 8*z^3) +
  a^2*(1-a) * (24*(1-z)^3 + 136*z*(1-z)^2 + 96*z^2*(1-z) + 8*z^3) +
  a^3 * (64*z*(1-z)^2 + 48*z^2*(1-z))

variable {a t u z : ℝ}

theorem dipole0_nonneg (ha : 0 ≤ a) (ha' : a ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1) :
    0 ≤ dipole0 a z := by
  have hd := sub_nonneg.mpr ha'
  have he := sub_nonneg.mpr hz'
  unfold dipole0
  positivity

theorem dipole1_nonneg (ha : 0 ≤ a) (ha' : a ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1) :
    0 ≤ dipole1 a z := by
  have hd := sub_nonneg.mpr ha'
  have he := sub_nonneg.mpr hz'
  unfold dipole1
  positivity

set_option maxHeartbeats 2500000 in
/-- Both endpoint identities and the concavity correction in one equality. -/
theorem dipole_identity (h : Polar a u) (t : ℝ) :
    remA a 1 t u (H₁ a t u) (H₁' a t u) =
      ((1-a-t)*dipole0 a ((1+u)/2) + t*(1+u)*(1+a*u)*dipole1 a ((1+u)/2)
        + 8*(1-u)*(1+a)*t*(1-a-t)) / (4*(1-u)*(1+u)*(1+a*u)) := by
  have hp := h.left
  have hm := h.right
  have hs := h.s
  unfold remA H₁' H₁ H₀' H₀
  field_simp
  unfold B B' b dipole0 dipole1
  ring

theorem dipole_nonneg (h : Polar a u) (ht : 0 ≤ t) (hd : t ≤ 1-a) :
    0 ≤ remA a 1 t u (H₁ a t u) (H₁' a t u) := by
  rw [dipole_identity h]
  have hp := h.left
  have hm := h.right
  have hs := h.s
  have ha := h.a0
  have hz : 0 ≤ (1+u)/2 := by linarith
  have hz' : (1+u)/2 ≤ 1 := by linarith
  have h0 := dipole0_nonneg ha h.a1.le hz hz'
  have h1 := dipole1_nonneg ha h.a1.le hz hz'
  have he := sub_nonneg.mpr hd
  positivity

end KerrAdS
