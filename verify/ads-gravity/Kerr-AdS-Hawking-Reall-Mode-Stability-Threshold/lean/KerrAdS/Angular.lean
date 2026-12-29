module
public import KerrAdS.Basic

/-! Angular multiplier, zeroth-order potential and exact identities. -/
@[expose] public section
noncomputable section
namespace KerrAdS

def B (a u : ℝ) := (1-u^2)*(1-a^2*u^2)
def B' (a u : ℝ) := -2*b a*u + 4*a^2*u^3
def B'' (a u : ℝ) := -2*b a + 12*a^2*u^2
def F₀ (a m t u : ℝ) := m*(1-a^2)-a*t+a*t*u^2+B' a u
def Vang (a m t u : ℝ) := F₀ a m t u ^ 2 / B a u - 8*a*t*u - 3/2*B'' a u
def offset (a t : ℝ) := t^2+b a-6*a

def H₀ (a t u : ℝ) := (3*a+(2*(1-a)+t)/(1+u))/(1+a*u)
def H₀' (a t u : ℝ) :=
  -(2*(1-a)+t)/((1+u)^2*(1+a*u)) - a*H₀ a t u/(1+a*u)
def H₁ (a t u : ℝ) := H₀ a t u - (1-a)/(2*(1-u))
def H₁' (a t u : ℝ) := H₀' a t u - (1-a)/(2*(1-u)^2)

def ja (a m t u H : ℝ) := H - F₀ a m t u / B a u
def fluxA' (a t u H H' : ℝ) := B' a u*H+B a u*H'-(2*a*t*u+B'' a u)

def remA (a m t u H H' : ℝ) :=
  6*a-6*a^2*u^2-6*a*t*u-t^2 +
    (B' a u+2*(m*(1-a^2)-a*t+a*t*u^2))*H - B a u*(H^2+H')

structure Polar (a u : ℝ) : Prop where
  a0 : 0 ≤ a
  a1 : a < 1
  um : -1 < u
  up : u < 1

variable {a m t u : ℝ}

theorem Polar.left (h : Polar a u) : 0 < 1+u := by linarith [h.um]
theorem Polar.right (h : Polar a u) : 0 < 1-u := by linarith [h.up]
theorem Polar.s (h : Polar a u) : 0 < 1+a*u := by
  nlinarith [h.a0,h.a1,h.um]
theorem Polar.r (h : Polar a u) : 0 < 1-a*u := by
  nlinarith [h.a0,h.a1,h.up]
theorem Polar.pos (h : Polar a u) : 0 < B a u := by
  rw [show B a u = (1-u)*(1+u)*(1-a*u)*(1+a*u) by unfold B; ring]
  exact mul_pos (mul_pos (mul_pos h.right h.left) h.r) h.s

theorem deriv_B (a u : ℝ) : HasDerivAt (B a) (B' a u) u := by
  unfold B B' b
  convert ((hasDerivAt_const u (1:ℝ)).sub ((hasDerivAt_id' u).pow 2)).mul
    ((hasDerivAt_const u (1:ℝ)).sub (((hasDerivAt_id' u).pow 2).const_mul (a^2))) using 1
  simp only [Pi.sub_apply, Pi.pow_apply]
  ring

theorem deriv_B' (a u : ℝ) : HasDerivAt (B' a) (B'' a u) u := by
  unfold B' B''
  convert ((hasDerivAt_id' u).const_mul (-2*b a)).add
    (((hasDerivAt_id' u).pow 3).const_mul (4*a^2)) using 1
  ring

theorem deriv_H₀ (h : Polar a u) (t : ℝ) :
    HasDerivAt (H₀ a t) (H₀' a t u) u := by
  have hp := h.left
  have hs := h.s
  unfold H₀' H₀
  convert ((((hasDerivAt_const u (2*(1-a)+t)).div
    ((hasDerivAt_id' u).const_add 1) hp.ne').const_add (3*a)).div
    (((hasDerivAt_id' u).const_mul a).const_add 1) hs.ne') using 1
  simp only [Pi.div_apply]
  field_simp
  ring

theorem deriv_H₁ (h : Polar a u) (t : ℝ) :
    HasDerivAt (H₁ a t) (H₁' a t u) u := by
  have hm := h.right
  unfold H₁ H₁'
  convert (deriv_H₀ h t).sub ((hasDerivAt_const u (1-a)).div
    (((hasDerivAt_const u (1:ℝ)).sub (hasDerivAt_id' u)).const_mul 2) (by change 2*(1-u) ≠ 0; positivity)) using 1
  simp only [Pi.sub_apply]
  field_simp
  ring

theorem deriv_fluxA {H : ℝ → ℝ} {H' : ℝ} (h : HasDerivAt H H' u) (a m t : ℝ) :
    HasDerivAt (fun v => B a v*H v-F₀ a m t v) (fluxA' a t u (H u) H') u := by
  unfold fluxA' F₀
  convert ((deriv_B a u).mul h).sub
    (((((hasDerivAt_id' u).pow 2).const_mul (a*t)).const_add (m*(1-a^2)-a*t)).add
      (deriv_B' a u)) using 1
  ring

theorem angularCompletion (h : Polar a u) (m t H H' : ℝ) :
    Vang a m t u - offset a t - fluxA' a t u H H' - B a u * ja a m t u H ^ 2 =
      remA a m t u H H' := by
  have hb := h.pos
  unfold Vang offset fluxA' ja remA
  field_simp
  unfold F₀ B'' b
  ring

def cA (a u : ℝ) := (1+a)*(1-a*u)/(1+a*u)
def bracket (a t u : ℝ) := 2*(1+a)*H₀ a t u-cA a u

set_option maxHeartbeats 1500000 in
theorem H₀_identity (h : Polar a u) (m t : ℝ) :
    remA a m t u (H₀ a t u) (H₀' a t u) =
      2*a*(1-a)*(1-u)/(1+a*u)+cA a u*(m-2)*(1-a)+
        bracket a t u*(m*(1-a)-t) := by
  have hp := h.left
  have hs := h.s
  unfold remA H₀' bracket H₀ cA B B' b
  field_simp
  ring

theorem bracket_pos (h : Polar a u) (ht : 0 ≤ t) : 0 < bracket a t u := by
  have hp := h.left
  have hs := h.s
  have hm := h.right
  have hd : 0 < 1-a := sub_pos.mpr h.a1
  have ha := h.a0
  rw [show bracket a t u = (1+a)/(1+a*u) *
      (1+3*a+(1+u)*a+2*((1-a)*(1-u)+t)/(1+u)) by
    unfold bracket H₀ cA
    field_simp
    ring]
  positivity

theorem H₀_nonneg (h : Polar a u) (hm : 2 ≤ m) (ht : 0 ≤ t) (hmt : t ≤ m*(1-a)) :
    0 ≤ remA a m t u (H₀ a t u) (H₀' a t u) := by
  rw [H₀_identity h]
  have hbr := bracket_pos h ht
  have hs := h.s
  have hr := h.r
  have ha := h.a0
  have hd : 0 < 1-a := sub_pos.mpr h.a1
  have hm' := sub_nonneg.mpr hm
  have ht' := sub_nonneg.mpr hmt
  have hu := h.right
  unfold cA
  positivity

theorem axis_identity (h : Polar a u) :
    remA a 0 0 u (3*a/(1+a*u)) (-3*a^2/(1+a*u)^2) =
      6*a*(1-a)*(1-u)/(1+a*u) := by
  have hs := h.s
  unfold remA B B' b
  field_simp
  ring

theorem axis_lower (h : Polar a u) (hm : a = 0 ∨ m = 0) : 3+a^2 ≤ Vang a m 0 u := by
  have hb := h.pos
  rcases hm with ha | hm
  · subst a
    unfold Vang
    have := div_nonneg (sq_nonneg (F₀ 0 m 0 u)) hb.le
    unfold B'' b
    linarith
  · subst m
    rw [show Vang a 0 0 u = 3*b a-2*a^2*u^2+4*u^2*(1-a^2)^2/B a u by
      unfold Vang F₀
      field_simp
      unfold B B' B'' b
      ring]
    have hn : 0 ≤ 4*u^2*(1-a^2)^2/B a u := by positivity
    have hu := mul_pos h.left h.right
    unfold b
    linarith [mul_nonneg (sq_nonneg a) hu.le]

def Q (a u : ℝ) :=
  -a^3*u^2-a^3*u+5*a^2*u^2-10*a^2*u+a^2-5*a*u+3*a+8

theorem Q_nonneg (ha : 0 ≤ a) (ha' : a ≤ 1) (hu : u ≤ 1) : 0 ≤ Q a u := by
  have h1 := sub_nonneg.mpr ha'
  have h2 := sub_nonneg.mpr hu
  have h3 : 0 ≤ 5-a := by linarith
  rw [show Q a u = 2*(1-a)*(a^2+3*a+4) + (1-u)*(3*a^3+5*a)
       + a^2*(5-a)*(1-u)^2 by unfold Q; ring]
  positivity

set_option maxHeartbeats 1500000 in
theorem sharp_identity (h : Polar a u) :
    let e := a*(1-a)/(4*(1+a*u))
    let t := 2*(1-a)
    remA a 2 t u (H₀ a t u+e) (H₀' a t u-a*e/(1+a*u)) =
      a*(1-a)^2/2+a*(1-a)*(1-u)/(16*(1+a*u))*Q a u := by
  have hp := h.left
  have hs := h.s
  dsimp only
  unfold remA H₀' H₀ B B' b Q
  field_simp
  ring

end KerrAdS
