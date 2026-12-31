import Mathlib
namespace Polar
noncomputable section
open Real Finset
set_option maxHeartbeats 800000
/-- Spin and colatitude geometry. -/
theorem discLower {a : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/20) : 399/400 ≤ 1-a^2 := by
  nlinarith
theorem discRoot {a : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/20) :
    499/500 < √(1-a^2) := by
  have h := discLower ha hb
  have e := sq_sqrt (show 0 ≤ 1-a^2 by linarith)
  nlinarith [sqrt_nonneg (1-a^2)]
theorem discUpper {a : ℝ} : √(1-a^2) ≤ 1 := by
  exact Real.sqrt_le_one.mpr (by nlinarith)
theorem rationalize {a d : ℝ} (hd : d^2 = 1-a^2) (hp : 0 ≤ d) :
    1-d = a^2/(1+d) := by
  rw [eq_div_iff (by positivity : 1+d ≠ 0)]
  nlinarith
theorem tiltDomain {a d : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1/20) (hd : 499/500 < d) :
    2*a^2/((1+d)*d) ≤ 251/100000 := by
  have dp : 0 < d := by linarith
  rw [div_le_iff₀ (by positivity)]
  nlinarith
theorem polarCos {t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1/4) : 31/32 ≤ cos t := by
  nlinarith [one_sub_sq_div_two_le_cos (x := t)]
theorem cosCap {t : ℝ} (ht : 0 ≤ t) (hu : t ≤ 1/4) : cos (1/4) ≤ cos t :=
  cos_le_cos_of_nonneg_of_le_pi ht (by linarith [pi_gt_three]) hu
theorem reflection (t : ℝ) : cos (π-t)^2 = cos t^2 := by
  rw [cos_pi_sub]; ring
theorem capDepth {x : ℝ} (h : 31/32 ≤ x) : 1-x ≤ 1/32 := by linarith
theorem capArea {y : ℝ} (h : 0 ≤ y) (k : y ≤ 1) : y ≤ 2*y-y^2 := by nlinarith
theorem capSin {x : ℝ} : 1-x^2 ≤ 2*(1-x) := by nlinarith [sq_nonneg (1-x)]
theorem poissonScale {u a t : ℝ} (hu : 0 ≤ u) (ha : 0 < a) :
    2*(u/a)*(1-cos t) ≤ u*t^2/a := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left (one_sub_sq_div_two_le_cos (x := t)) hu]
theorem poissonEscape {u a b y : ℝ} (hp : 0 < a) (h : b*a < 2*u*y) :
    b < 2*(u/a)*y := by
  field_simp; linarith
theorem scaledCentre {u a x k : ℝ} (ha : a ≠ 0) : a*(k-(u/a)*(1-x^2)) = a*k-u*(1-x^2) := by
  field_simp
theorem fixedRadius (K : ℝ) (h : 0 < K) : ∃ a : ℝ, 0 < a ∧ a ≤ 1/20 ∧ K*a < 1/4 := by
  refine ⟨min (1/20) (1/(8*K)), by positivity, min_le_left _ _, ?_⟩
  have h1 := mul_le_mul_of_nonneg_left (min_le_right (1/20) (1/(8*K))) h.le
  have h2 : K*(1/(8*K))=1/8 := by field_simp
  linarith
/-- Trial centres and conversion to a common Poisson majorant. -/
theorem squareTilt {P m x c δ : ℝ} :
    (m-2*x-c*P)^2-P*δ*m = (m-2*x-(c+δ/2)*P)^2-P*(2*δ*x+δ*(c+δ/4)*P) := by ring
theorem formStep {m x c b P : ℝ} (hp : 0 ≤ P) (hx : x ≤ 1) (hc : 0 ≤ c) (hb : c ≤ b) :
    -(2*m+4)*(b-c) ≤ -2*m*(b-c)-4*x*(b-c)+(b^2-c^2)*P := by
  nlinarith [mul_nonneg (sub_nonneg.mpr (show c^2 ≤ b^2 by nlinarith)) hp,
    mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hx)]
theorem centreEquation {c τ k : ℝ} (h : k=c*τ*(2-τ)) : c*(1-τ)^2=c-k := by rw [h]; ring
theorem rateEquation {c τ k A r : ℝ} (h : k=c*τ*(2-τ))
    (hA : A=c*τ+2/(2-τ)-r/2) (ht : τ < 1) :
    2*(c-A)+(k+4)/(2-τ)=c*(2-τ)+r := by
  rw [h,hA]
  have hn : 2-τ ≠ 0 := by linarith
  field_simp; ring
theorem centreShift {c τ k r y : ℝ} (h : k=c*τ*(2-τ)) :
    c*(2-τ)*(y-τ)=(c*(2-τ)+r)*y-k-r*y := by rw [h]; ring
theorem slope {u v s : ℝ} (hu : u ≤ 1-s) (hv : v ≤ 1-s) :
    2*s ≤ 2-u-v := by linarith
theorem slopeIdentity (u v : ℝ) : u*(2-u)-v*(2-v)=(u-v)*(2-u-v) := by ring
theorem poissonPenalty {z : ℝ} (h : z ≤ 1) :
    1-z^2 ≤ (1-z)*exp z := by
  nlinarith [mul_le_mul_of_nonneg_left (Real.add_one_le_exp z) (sub_nonneg.mpr h)]
theorem kernelWeight {z : ℝ}  : (1-z)*exp z ≤ 1 := by
  rw [← le_div_iff₀ (exp_pos z),one_div,← Real.exp_neg]
  linarith [Real.add_one_le_exp (-z)]
theorem momentTwo (y z : ℝ) : (y+z)^2 ≤ 2*(y^2+z^2) := by nlinarith [sq_nonneg (y-z)]
theorem momentFour (y z : ℝ) : 2*y^2*z^2 ≤ y^4+z^4 := by nlinarith [sq_nonneg (y^2-z^2)]
theorem centredThird (k b : ℝ) :
    (k+4)*(k-b)^2=k*(k-1)*(k-2)+(7-2*b)*k*(k-1)+(5-10*b+b^2)*k+4*b^2 := by ring
theorem factorialMoment (b : ℝ) :
    b^3+(7-2*b)*b^2+(5-10*b+b^2)*b+4*b^2=b^2+5*b := by ring
theorem densityDebit {D p f z : ℝ} (hD : 0 ≤ D) (hp : 0 ≤ p) 
    (hf1 : f ≤ 1) (hz1 : 1-z ≤ f) :
    D*p*(1-z) ≤ D*p*f ∧ D*p*f ≤ D*p := by
  constructor
  · exact mul_le_mul_of_nonneg_left hz1 (by positivity)
  · simpa using mul_le_mul_of_nonneg_left hf1 (show 0 ≤ D*p by positivity)
theorem tiltBan {M K : ℝ} (h : 0 < M) (hK : M < K) :
    0 ≤ K*log (K/M)-K+M := by
  have hk : 0 < K := by linarith
  have t := Real.log_le_sub_one_of_pos (show 0 < M/K by positivity)
  rw [Real.log_div h.ne' hk.ne'] at t
  rw [Real.log_div hk.ne' h.ne']
  have m := mul_le_mul_of_nonneg_left t hk.le
  have : K*(M/K)=M := by field_simp
  nlinarith
theorem chernoffUniform {a A B : ℝ} (ha : 0 < a) (h : a ≤ A) (hb : 0 ≤ B) :
    exp (-B/a) ≤ exp (-B/A) := by
  have hp := lt_of_lt_of_le ha h
  rw [Real.exp_le_exp, div_le_div_iff₀ ha hp]; nlinarith
/-- Converting residual and heat bounds into gain credit. -/
theorem gapDivide {g r f : ℝ} (h : 0 < g) (k : g*f ≤ r) : f ≤ r/g := by
  rw [le_div_iff₀ h]; linarith
theorem templeWindow {g r w δ : ℝ} (hg : 0 < g) (hr : g*δ ≤ r^2) (hw : r^2/g ≤ w) :
    δ ≤ w := by
  apply le_trans _ hw
  rw [le_div_iff₀ hg]; linarith
theorem residualPoint {B f e r q : ℝ} (hb : 0 ≤ B) (hf : f ≤ B*(r+q*e))
    (hq : 0 ≤ q) {z : ℝ} (he : e ≤ z) : f ≤ B*(r+q*z) := by
  exact hf.trans (mul_le_mul_of_nonneg_left (by nlinarith) hb)
theorem rowWeighted {x y u L : ℝ} (h : x ≤ y) (hy : 0 ≤ u) (hu : u ≤ L) :
    u*x ≤ L*max y 0 := by
  exact mul_le_mul_of_nonneg_left (h.trans (le_max_left _ _)) hy |>.trans
    (mul_le_mul_of_nonneg_right hu (le_max_right _ _))
theorem triangleCredit {S P R : ℝ} (hp : 0 ≤ P) (h : √S ≤ √P+R) (he : R ≤ √S) :
    (√S-R)^2 ≤ P := by
  calc (√S-R)^2 ≤ (√P)^2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
    _ = P := Real.sq_sqrt hp
theorem momentVolume (x y : ℝ) : (y^2-x^2)/2=x*(y-x)+(y-x)^2/2 := by ring
theorem spectralWindow {x y u : ℝ} (hu : 0 ≤ u) :
    x*(y-x)*u ≤ ((y^2-x^2)/2)*u := by
  apply mul_le_mul_of_nonneg_right _ hu
  rw [momentVolume]
  nlinarith
/-- Heat majorants and the two infinite tails. -/
theorem sphereDefect {t y : ℝ} (ht : 0 < t) :
    0 ≤ 1-1/t+y/(2*t^2)-((2*y-y^2)/(4*t^2)-(1-y)/t) := by
  have k : 1-1/t+y/(2*t^2)-((2*y-y^2)/(4*t^2)-(1-y)/t) = (1-y/(2*t))^2 := by
    field_simp; ring
  rw [k]; exact sq_nonneg _
theorem bridgeSign {T r : ℝ} (h : T ≤ 2/5) (k : 0 ≤ T) (hr : 0 ≤ r) :
    1/5 ≤ 1-2*T*(1-r) := by nlinarith
theorem bridgeFrame (w x K : ℝ) : (w-K*x)^2+K^2*(1-x^2)=w^2-2*w*K*x+K^2 := by ring
theorem bridgeFraction {w p U : ℝ} (hw : w^2=p^2+U) (hp : 0 < p) :
    w-p ≤ U/(2*p) := by
  rw [le_div_iff₀ (by positivity : (0:ℝ)<2*p)]
  nlinarith [sq_nonneg (w-p)]
theorem bridgeCorrection {q r : ℝ} (hq : 0 ≤ q) (hr : 0 ≤ r) :
    1-(1-r)/(1+q) ≤ r+q/(1+q) := by
  have hh : 0 < 1+q := by linarith
  field_simp; nlinarith
theorem tiltPay {l n t b : ℝ} (h : l*exp (n*t) ≤ b) : l ≤ b*exp (-(n*t)) := by
  rw [Real.exp_neg,← div_eq_mul_inv,le_div_iff₀ (Real.exp_pos _)]; exact h
theorem levelSum (L : ℕ → ℝ) (k n : ℕ) :
    ∑ i ∈ range n, (L (k+i)-L (k+i+1))=L k-L (k+n) := by
  simpa [Nat.add_assoc] using Finset.sum_range_sub' (fun i => L (k+i)) n
theorem tiltMaximum {a b c : ℝ} (ha : a ≤ c) (hb : b ≤ c) : max a b ≤ c := max_le ha hb
theorem thermalMix {l b h : ℝ} (hl : 0 ≤ l) (hb : l ≤ b) (hh : l ≤ h) :
    l^2 ≤ b*h := by rw [sq]; exact mul_le_mul hb hh hl (hl.trans hb)
theorem largeKappa {w d M : ℝ} (h : 16*w*d < M) : w*d < M/16 := by linarith
theorem smallKappa {w d M : ℝ} (hd : d ≤ 1) (hw : 0 ≤ w) (hm : M ≤ 16*w*d) :
    M/16 ≤ w := by nlinarith
theorem verticalThreshold {E w : ℝ} (he : 0 ≤ E) (hw : 0 ≤ w) (h : (16*w)^3 < E^2) :
    64*w*√w < E := by
  have hs := Real.sq_sqrt hw
  have hp : (64*w*√w)^2 < E^2 := by
    rw [mul_pow,mul_pow,hs]
    nlinarith
  nlinarith
theorem geometricBudget {b r : ℝ} (h : 0 ≤ b) (hr : r ≤ 1/2) :
    b+b*r ≤ 3*b/2 := by nlinarith
theorem dyadicComparison {E U : ℝ} (h : 0 ≤ U) (he : 3*U*√U ≤ E) :
    9*U^3 ≤ E^2 := by
  have h1 := pow_le_pow_left₀ (by positivity) he 2
  rw [mul_pow,mul_pow,Real.sq_sqrt h] at h1
  linarith
end
end Polar
#print axioms Polar.discLower
#print axioms Polar.discRoot
#print axioms Polar.discUpper
#print axioms Polar.rationalize
#print axioms Polar.tiltDomain
#print axioms Polar.polarCos
#print axioms Polar.cosCap
#print axioms Polar.reflection
#print axioms Polar.capDepth
#print axioms Polar.capArea
#print axioms Polar.capSin
#print axioms Polar.poissonScale
#print axioms Polar.poissonEscape
#print axioms Polar.scaledCentre
#print axioms Polar.fixedRadius
#print axioms Polar.squareTilt
#print axioms Polar.formStep
#print axioms Polar.centreEquation
#print axioms Polar.rateEquation
#print axioms Polar.centreShift
#print axioms Polar.slope
#print axioms Polar.slopeIdentity
#print axioms Polar.poissonPenalty
#print axioms Polar.kernelWeight
#print axioms Polar.momentTwo
#print axioms Polar.momentFour
#print axioms Polar.centredThird
#print axioms Polar.factorialMoment
#print axioms Polar.densityDebit
#print axioms Polar.tiltBan
#print axioms Polar.chernoffUniform
#print axioms Polar.gapDivide
#print axioms Polar.templeWindow
#print axioms Polar.residualPoint
#print axioms Polar.rowWeighted
#print axioms Polar.triangleCredit
#print axioms Polar.momentVolume
#print axioms Polar.spectralWindow
#print axioms Polar.sphereDefect
#print axioms Polar.bridgeSign
#print axioms Polar.bridgeFrame
#print axioms Polar.bridgeFraction
#print axioms Polar.bridgeCorrection
#print axioms Polar.tiltPay
#print axioms Polar.levelSum
#print axioms Polar.tiltMaximum
#print axioms Polar.thermalMix
#print axioms Polar.largeKappa
#print axioms Polar.smallKappa
#print axioms Polar.verticalThreshold
#print axioms Polar.geometricBudget
#print axioms Polar.dyadicComparison
