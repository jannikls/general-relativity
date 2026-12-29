import Front
noncomputable section
namespace Turn
set_option autoImplicit false
set_option maxHeartbeats 1300000
open Set MeasureTheory Exterior

def g (x : ℝ) := x^3*(1+x)/(1+x+x^2)
def gp (x : ℝ) := x^2*(3+6*x+4*x^2+2*x^3)/(1+x+x^2)^2

theorem normalized (a x : ℝ) (hx : 0 ≤ x) :
    1-(1+a)*x^3+a*x^5 = (1-x^3)*(1-a*g x) ∧ HasDerivAt g (gp x) x := by
  have P : 0 < 1+x+x^2 := by positivity
  constructor
  · unfold g
    field_simp
    ring
  · have D := hasDerivAt_id' x
    have H := D.const_add 1
    convert ((D.pow 3).mul H).div (H.add (D.pow 2)) P.ne' using 1
    · rfl
    simp only [gp,Pi.add_apply,Pi.mul_apply,Pi.pow_apply]
    ring

theorem bounds (a x : ℝ) (ha : a ∈ Icc 0 (11/10)) (hx : x ∈ Icc 0 1) :
    0 < 1-a*g x ∧ 1-a*g x ≤ 1 ∧ 0 ≤ gp x := by
  obtain ⟨A,B⟩ := ha
  obtain ⟨L,R⟩ := hx
  have P : 0 ≤ g x := by unfold g; positivity
  have Q : g x ≤ 2/3 := by
    rw [g,div_le_iff₀ (by positivity)]
    nlinarith [mul_nonneg (sub_nonneg.mpr R) (show 0 ≤ 2+4*x+6*x^2+3*x^3 by positivity)]
  exact ⟨by nlinarith,by nlinarith,by unfold gp; positivity⟩

theorem first_root (a x : ℝ) (ha : a ∈ Icc 0 (11/10)) (hx : x ∈ Ico 0 1) :
    0 < 1-(1+a)*x^3+a*x^5 ∧ -3*(1+a)+5*a < 0 := by
  rw [(normalized a x hx.1).1]
  have h := (bounds a x ha ⟨hx.1,hx.2.le⟩).1
  exact ⟨mul_pos (sub_pos.mpr (pow_lt_one₀ hx.1 hx.2 (by decide))) h,by linarith [ha.2]⟩

def weight (a v : ℝ) :=
  let z := 1-v^2
  let x := z^2
  let t := 1-a*g x
  4*z*(z^5*(7*t+3*x*a*gp x)/(2*t^2*Real.sqrt t)) / Real.sqrt ((1+z)*(1+x+x^2))

theorem integrand_bound (a v : ℝ) (ha : a ∈ Icc 0 (11/10)) (hv : v ∈ Icc 0 1) :
    14*v*(1-v^2)^6 ≤ weight a v := by
  let z := 1-v^2
  let x := z^2
  let t := 1-a*g x
  let R := Real.sqrt ((1+z)*(1+x+x^2))
  have V := hv.1
  have Z : 0 ≤ z := by unfold z; nlinarith [hv.2]
  have X : x ∈ Icc (0:ℝ) 1 := ⟨sq_nonneg _,by
    have : z ≤ 1 := by unfold z; nlinarith
    unfold x
    nlinarith⟩
  obtain ⟨P,Q,G⟩ := bounds a x ha X
  change 0 < t at P
  change t ≤ 1 at Q
  have U : 0 < R := by unfold R x; positivity
  have E : (v*R)^2 = 1-x^3 := by
    rw [mul_pow,show R^2 = (1+z)*(1+x+x^2) by
      exact Real.sq_sqrt (by unfold x; positivity)]
    unfold x z
    ring
  have J : v*R ≤ 1 := by nlinarith [show 0 ≤ x^3 by unfold x; positivity]
  have S : Real.sqrt t ≤ 1 := by nlinarith [Real.sq_sqrt P.le]
  have T : v*R*(t*Real.sqrt t) ≤ 1*1*(1:ℝ) := by
    have i : t*Real.sqrt t ≤ 1 := by simpa using mul_le_mul Q S (Real.sqrt_nonneg _) zero_le_one
    simpa using mul_le_mul J i (by positivity) zero_le_one
  have A := ha.1
  have B := X.1
  change 14*v*z^6 ≤ 4*z*(z^5*(7*t+3*x*a*gp x)/(2*t^2*Real.sqrt t))/R
  field_simp
  nlinarith [mul_nonneg (show 0 ≤ z^6*t by positivity)
    (show 0 ≤ 1-v*R*(t*Real.sqrt t) by linarith),
    show 0 ≤ z^6*x*a*gp x by positivity]

theorem weight_integrable (a : ℝ) (ha : a ∈ Icc 0 (11/10)) :
    IntervalIntegrable (weight a) volume 0 1 := by
  apply ContinuousOn.intervalIntegrable
  rw [uIcc_of_le zero_le_one]
  intro v hv
  apply ContinuousAt.continuousWithinAt
  have V := hv.1
  have Z : 0 ≤ 1-v^2 := by nlinarith [hv.2]
  have X : (1-v^2)^2 ∈ Icc (0:ℝ) 1 := ⟨sq_nonneg _,by
    have : 1-v^2 ≤ 1 := by nlinarith
    nlinarith⟩
  have h := (bounds a _ ha X).1
  have S := Real.sqrt_pos.mpr h
  have G : Continuous g := by unfold g; fun_prop (disch := intro x; nlinarith [sq_nonneg (x+1/2)])
  have T : Continuous gp := by
    unfold gp
    fun_prop (disch := intro x; exact pow_ne_zero 2 (show 1+x+x^2 ≠ 0 by nlinarith [sq_nonneg (x+1/2)]))
  unfold weight
  dsimp only
  fun_prop (disch := first | positivity | exact mul_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 h.ne')) S.ne')

theorem finite_part (a : ℝ) (ha : a ∈ Icc 0 (11/10))
    :
    1 ≤ ∫ v in (0:ℝ)..1, weight a v := by
  have ok := weight_integrable a ha
  have D (v : ℝ) : HasDerivAt (fun u : ℝ => -(1-u^2)^7) (14*v*(1-v^2)^6) v := by
    convert ((((hasDerivAt_id' v).pow 2).const_sub 1).pow 7).neg using 1
    simp only [Pi.pow_apply]
    ring
  have i : IntervalIntegrable (fun v : ℝ => 14*v*(1-v^2)^6) volume 0 1 :=
    Continuous.intervalIntegrable (by fun_prop) _ _
  have E := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => D x) i
  norm_num at E
  exact E.ge.trans (intervalIntegral.integral_mono_on zero_le_one i ok (fun x hx => integrand_bound a x ha hx))

theorem return_sign (p A b I B R : ℝ) (h : 0 < p) (e : 1 ≤ R)
    (bound : R/4 ≤ p*A) (init : p*b ≤ 16/1000) (lo : 1 ≤ I) (out : 0 < B) :
    p*(b-2*A*I/3) < -R/8 ∧ 2*(b-2*A*I/3)-B < 0 := by
  have u : p*(b-2*A*I/3) < -R/8 := by nlinarith [mul_le_mul_of_nonneg_left lo (show 0 ≤ p*A by linarith)]
  exact ⟨u,by nlinarith⟩

theorem residue (r c Y Fr Fp C : ℝ)
    (h : 0 < r) (s : Fr < 0) (b : c < 0) (y : Y < 0) (w : 0 < r+c)
    (P : Fp=2*(r+c)*Y) (A : C*Fr=2*r*c*Y) :
    (1+c/r)*C*Fr-c*Fp=0 ∧ C < 0 ∧ 0 < 2*C/Fp := by
  have H : 0 < 2*r*c*Y := mul_pos_of_neg_of_neg (mul_neg_of_pos_of_neg (by positivity) b) y
  have Q : C < 0 := by nlinarith
  have Z : Fp < 0 := P.symm ▸ mul_neg_of_pos_of_neg (by positivity) y
  refine ⟨?_,Q,div_pos_of_neg_of_neg (by linarith) Z⟩
  rw [P,mul_assoc _ C Fr,A]
  field_simp
  ring

theorem regular_frame (f C r c Fr Fp A J : ℝ) (h : 0 < r) (s : Fp < 0)
    (e : f = 1+c/r) (rem : A*J*Fp = c*Fp-f*C*Fr) :
    (2*f*C/Fp)*(1-C*Fr/(r*Fp)) - A*(2*J*C/(r*Fp)) = 2*C/Fp := by
  have nn := s.ne
  field_simp at e ⊢
  linear_combination -C*rem + C*Fp*e

end Turn
