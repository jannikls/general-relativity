import Analytic
namespace Polar
noncomputable section
open Real
set_option maxHeartbeats 800000
/-- Teukolsky and Press energy ratio, with L the logarithm of the normalized amplitude. -/
def transmission (w k e L : ℝ) := exp (-2*L)*w^3/(k*(k^2+4*e^2))
def ExtFloor (b : ℝ) : Prop :=
  ∀ w k e L : ℝ, 48 ≤ w → 0 < k → k ≤ w → 0 ≤ e → e ≤ 1/8 →
    L ≤ 6062/1000000 → b ≤ transmission w k e L

theorem hArea {rp a : ℝ} (h : rp^2-2*rp+a^2=0) : rp^2+a^2=2*rp := by linarith
theorem horizonRate {d : ℝ} (h : 0 ≤ d) (k : d ≤ 1) :
    0 ≤ d/(4*(1+d)) ∧ d/(4*(1+d)) ≤ 1/8 := by
  constructor
  · positivity
  · rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    linarith
theorem incident {z r w : ℝ} (h : 0 ≤ z) (u : z ≤ 12/1000) (k : 1 ≤ r) (hw : 48 ≤ w) :
    0 < w*(1-z/(2*r)) ∧ w*(1-z/(2*r)) ≤ w := by
  have hh : 0 < 2*r := by linarith
  have h1 : z/(2*r) < 1 := (div_lt_one hh).mpr (by linarith)
  have h2 := div_nonneg h hh.le
  constructor
  · exact mul_pos (by linarith) (by linarith)
  · nlinarith
theorem signedMode {d γ : ℝ} (hd : 0 ≤ d) (hg : 968/1000 ≤ γ) :
    968/1000*d ≤ γ*d := mul_le_mul_of_nonneg_right hg hd
theorem lostMode {d l γ : ℝ} (hd : -l ≤ d) (hl : 0 ≤ l) (hg : 0 ≤ γ) (hu : γ ≤ 1) :
    -l ≤ γ*d := by nlinarith
theorem barrierSum {R W J : ℝ} (hr : R ≤ 4646231/1000000000) (hw : 0 ≤ W)
    (hu : W ≤ 1965868/1000000000) (hj : J ≤ 7201697/10000000) :
    R+W*J ≤ 6062/1000000 := by
  nlinarith
theorem linearDecay {X j Y : ℝ} (hx : 197/100 ≤ X-j*Y) (hw : 0 < j) :
    197/(100*j) ≤ X/j-Y := by
  field_simp; linarith
theorem invariantBall {D B V : ℝ} (hd : 0 < D) (h : B/D ≤ V) : B-V*D ≤ 0 := by
  have := (div_le_iff₀ hd).mp h
  linarith
theorem residualCancel {A S w v : ℂ} (h : A*w = S) :
    A*(w+v)-S-(w+v)^2=A*v-(w+v)^2 := by rw [mul_add,h]; ring
theorem exponentialLower {L : ℝ} (hl : L ≤ 6062/1000000) : 987876/1000000 ≤ exp (-2*L) := by
  linarith [Real.add_one_le_exp (-2*L)]
theorem energyComparison {w k e : ℝ} (hw : 48 ≤ w) (hk : 0 < k)
    (hkw : k ≤ w) (he : 0 ≤ e) (heu : e ≤ 1/8) :
    k*(k^2+4*e^2) ≤ w^3*(1+1/36864) := by
  have hh : k^2+4*e^2 ≤ w^2+1/16 := by nlinarith
  have hw' : 0 ≤ w := by linarith
  calc k*(k^2+4*e^2) ≤ w*(w^2+1/16) := mul_le_mul hkw hh (by positivity) hw'
    _ ≤ w*(w^2*(1+1/36864)) := mul_le_mul_of_nonneg_left (by nlinarith) hw'
    _ = _ := by ring
theorem energyRatio : ExtFloor (9878/10000) := by
  intro w k e L hw hk hkw he heu hl
  have h := energyComparison hw hk hkw he heu
  have hp : 0 < w := by linarith
  unfold transmission
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right (exponentialLower hl) (show 0 ≤ w^3 by positivity),
    show 0 < w^3 by positivity]
theorem uniformTransmission : ExtFloor (968/1000) := by
  intro w k e L hw hk hkw he heu hl
  exact le_trans (by norm_num) (energyRatio w k e L hw hk hkw he heu hl)
theorem exactUnits {G L : ℝ} (hg : 0 ≤ G) :
    968/1000*G-L ≤ 9878/10000*G-L := by linarith
/-- Error propagation in the interior solver. -/
theorem inverseDefect {p x r : ℝ} (hx : x ≠ 0) (hr : p*x=1+r) :
    1/x-p = -r/x := by field_simp; linarith
theorem defectPositive {x : ℝ} (h : |x| < 1) : 0 < 1+x := by
  have := neg_abs_le x; linarith
theorem cubicAverage (a b c d : ℝ) :
    (a/2+b/8+c/24+d/64)-(-a/2+b/8-c/24+d/64)=a+c/12 := by ring
theorem zipErrors {a b e f : ℝ} (ha : |a| ≤ e) (hb : |b| ≤ f) : |a+b| ≤ e+f :=
  (abs_add_le a b).trans (add_le_add ha hb)
theorem bigRadius {n k : ℝ} (h : k < n-2) : 0 < n-1-k := by linarith
theorem tailDebit {V k r : ℝ} (hv : 0 ≤ V) (hk : 0 ≤ k) (hr : 0 ≤ r) :
    0 ≤ V/(3/2)+2*k*r := by positivity
end
end Polar
#print axioms Polar.hArea
#print axioms Polar.horizonRate
#print axioms Polar.incident
#print axioms Polar.signedMode
#print axioms Polar.lostMode
#print axioms Polar.barrierSum
#print axioms Polar.linearDecay
#print axioms Polar.invariantBall
#print axioms Polar.residualCancel
#print axioms Polar.exponentialLower
#print axioms Polar.energyComparison
#print axioms Polar.energyRatio
#print axioms Polar.uniformTransmission
#print axioms Polar.exactUnits
#print axioms Polar.inverseDefect
#print axioms Polar.defectPositive
#print axioms Polar.cubicAverage
#print axioms Polar.zipErrors
#print axioms Polar.bigRadius
#print axioms Polar.tailDebit
