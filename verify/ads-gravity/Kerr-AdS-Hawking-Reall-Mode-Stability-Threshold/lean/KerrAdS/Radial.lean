module
public import KerrAdS.Angular

/-! Compact exterior x=R/r. The parameter L is the shifted eigenvalue Λ. -/
@[expose] public section
noncomputable section
namespace KerrAdS

def F (a q x : ℝ) :=
  q+b a*x^2-(q+b a+a^2/q)*x^3+a^2/q*x^4
def F' (a q x : ℝ) :=
  2*b a*x-3*(q+b a+a^2/q)*x^2+4*(a^2/q)*x^3
def F'' (a q x : ℝ) :=
  2*b a-6*(q+b a+a^2/q)*x+12*(a^2/q)*x^2
def F''' (a q x : ℝ) :=
  -6*(q+b a+a^2/q)+24*(a^2/q)*x

def weight (a q x : ℝ) := (1-x)^2*(1+2*x)/F a q x
def logP (x : ℝ) := -2/(1-x)+2/(1+2*x)
def logP' (x : ℝ) := -2/(1-x)^2-4/(1+2*x)^2
def j₀ (a q x : ℝ) := logP x-F' a q x/F a q x
def fluxR' (a q x : ℝ) := F' a q x*logP x+F a q x*logP' x-F'' a q x
def Vrad (a q t L x : ℝ) :=
  F' a q x ^ 2/F a q x-3/2*F'' a q x+L-q*t^2*(1-x^2)^2/F a q x
def gap (a q x : ℝ) := x^2*(1-x)*(b a+2*q+(q-a^2/q)*x)
def remR (a q t L x : ℝ) :=
  L-offset a t+(6*(q-a)+3*x*((1-a)^2+(q-a)^2/q))/(1+2*x) +
    t^2*gap a q x/F a q x

variable {a q t L x : ℝ}

theorem deriv_F (a q x : ℝ) : HasDerivAt (F a q) (F' a q x) x := by
  unfold F F'
  convert (((((hasDerivAt_id' x).pow 2).const_mul (b a)).const_add q).sub
    (((hasDerivAt_id' x).pow 3).const_mul (q+b a+a^2/q))).add
      (((hasDerivAt_id' x).pow 4).const_mul (a^2/q)) using 1
  ring

theorem deriv_F' (a q x : ℝ) : HasDerivAt (F' a q) (F'' a q x) x := by
  unfold F' F''
  convert (((hasDerivAt_id' x).const_mul (2*b a)).sub
    (((hasDerivAt_id' x).pow 2).const_mul (3*(q+b a+a^2/q)))).add
      (((hasDerivAt_id' x).pow 3).const_mul (4*(a^2/q))) using 1
  ring

theorem deriv_F'' (a q x : ℝ) : HasDerivAt (F'' a q) (F''' a q x) x := by
  unfold F'' F'''
  convert ((hasDerivAt_const x (2*b a)).sub
    ((hasDerivAt_id' x).const_mul (6*(q+b a+a^2/q)))).add
      (((hasDerivAt_id' x).pow 2).const_mul (12*(a^2/q))) using 1
  ring

theorem F_gap (a q x : ℝ) : F a q x = q*(1-x^2)^2+gap a q x := by
  unfold F gap
  ring

theorem gap_nonneg (h : HR a q) (hx : 0 ≤ x) (hx' : x < 1) : 0 ≤ gap a q x := by
  have hq := h.q0
  have hp := sub_pos.mpr hx'
  have hy : 0 ≤ q-a^2/q := by
    apply sub_nonneg.mpr
    apply (div_le_iff₀ hq).mpr
    nlinarith [h.a0, h.aq]
  unfold gap b
  positivity

theorem F_pos (h : HR a q) (hx : 0 ≤ x) (hx' : x < 1) : 0 < F a q x := by
  have hp : 0 < 1-x^2 := by nlinarith
  rw [F_gap]
  exact add_pos_of_pos_of_nonneg (mul_pos h.q0 (by positivity)) (gap_nonneg h hx hx')

theorem deriv_weight (h : HR a q) (hx : 0 ≤ x) (hx' : x < 1) :
    HasDerivAt (weight a q) (weight a q x*j₀ a q x) x := by
  have hf := F_pos h hx hx'
  have hn := sub_pos.mpr hx'
  have hp : 0 < 1+2*x := by positivity
  unfold weight j₀ logP
  convert (((((hasDerivAt_const x (1:ℝ)).sub (hasDerivAt_id' x)).pow 2).mul
    (((hasDerivAt_id' x).const_mul 2).const_add 1))).div (deriv_F a q x) hf.ne' using 1
  simp only [Pi.pow_apply, Pi.sub_apply, Pi.mul_apply]
  field_simp
  ring

theorem deriv_logP (hx : 0 ≤ x) (hx' : x < 1) : HasDerivAt logP (logP' x) x := by
  have hn := sub_pos.mpr hx'
  have hp : 0 < 1+2*x := by positivity
  unfold logP logP'
  convert ((hasDerivAt_const x (-2:ℝ)).div
    ((hasDerivAt_const x (1:ℝ)).sub (hasDerivAt_id' x)) hn.ne').add
    ((hasDerivAt_const x (2:ℝ)).div
      (((hasDerivAt_id' x).const_mul 2).const_add 1) hp.ne') using 1
  simp only [Pi.sub_apply]
  ring

theorem deriv_fluxR (hx : 0 ≤ x) (hx' : x < 1) (a q : ℝ) :
    HasDerivAt (fun v => F a q v*logP v-F' a q v) (fluxR' a q x) x :=
  ((deriv_F a q x).mul (deriv_logP hx hx')).sub (deriv_F' a q x)

theorem fluxR_identity (h : HR a q) (hx : 0 ≤ x) (hx' : x < 1) :
    F a q x*j₀ a q x = F a q x*logP x-F' a q x := by
  have hf := F_pos h hx hx'
  unfold j₀
  field_simp

theorem j₀_zero (a q : ℝ) : j₀ a q 0 = 0 := by
  unfold j₀ logP F'
  simp

set_option maxHeartbeats 2500000 in
theorem radialCompletion (h : HR a q) (hx : 0 ≤ x) (hx' : x < 1) (t L : ℝ) :
    Vrad a q t L x-fluxR' a q x-F a q x*j₀ a q x ^ 2 = remR a q t L x := by
  have hf := F_pos h hx hx'
  have hn := sub_pos.mpr hx'
  have hp : 0 < 1+2*x := by positivity
  have hq := h.q0
  unfold Vrad fluxR' j₀ remR logP logP' offset
  field_simp
  unfold F F' F'' gap b
  field_simp
  ring

theorem radial_lower (h : HR a q) (hx : 0 < x) (hx' : x < 1)
    (hL : offset a t ≤ L) :
    3*x*(1-a)^2/(1+2*x) ≤ remR a q t L x := by
  have hf := F_pos h hx.le hx'
  have hg := gap_nonneg h hx.le hx'
  have hq := h.q0
  have ha := sub_nonneg.mpr h.aq
  have hn := sub_nonneg.mpr hL
  have he : 0 ≤ t^2*gap a q x/F a q x := by positivity
  unfold remR
  apply le_add_of_le_of_nonneg _ he
  apply le_add_of_nonneg_of_le hn
  apply div_le_div_of_nonneg_right _ (by positivity)
  have hk : 0 ≤ x*((q-a)^2/q) := by positivity
  linarith

theorem radial_strict (h : HR a q) (hx : 0 < x) (hx' : x < 1)
    (hL : offset a t ≤ L) : 0 < remR a q t L x := by
  have hd := sub_pos.mpr h.a1
  exact lt_of_lt_of_le (by positivity) (radial_lower h hx hx' hL)

end KerrAdS
