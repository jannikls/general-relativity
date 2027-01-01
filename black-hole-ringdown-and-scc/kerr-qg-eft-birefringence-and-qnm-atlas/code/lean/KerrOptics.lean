import Mathlib.Tactic
import Mathlib.Analysis.Real.Sqrt
/- Theorems about the reduced algebra. Geometric and analytic inputs are explicit. -/
set_option autoImplicit false
set_option maxHeartbeats 1500000
namespace KerrOptics
noncomputable section
variable (a b c d t u v w x y z k r s E K W M P B q : ℝ)

def poly (r : ℝ) := 7*r^2-30*r+31
def spinSq (r : ℝ) := r*(3-r)^2/4
def lo := (15-2*Real.sqrt 2)/7
def hi := (15+2*Real.sqrt 2)/7
def small := (141-68*Real.sqrt 2)/343
def large := (141+68*Real.sqrt 2)/343

theorem sqTwo : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
theorem sqThree : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
theorem rootTwoBounds : 1 < Real.sqrt 2 ∧ Real.sqrt 2 < 2 := by
  constructor <;> nlinarith [sqTwo, Real.sqrt_nonneg 2]
theorem loInterior : 1 < lo ∧ lo < 2 := by
  unfold lo
  constructor <;> linarith [rootTwoBounds.1, rootTwoBounds.2]
theorem hiInterior : 2 < hi ∧ hi < 3 := by
  unfold hi
  constructor <;> linarith [rootTwoBounds.1, rootTwoBounds.2]
theorem factor : poly r = 7*(r-lo)*(r-hi) := by
  unfold poly lo hi
  linear_combination (4/7)*sqTwo
theorem ringRoots : poly r = 0 ↔ r = lo ∨ r = hi := by
  rw [factor]
  simp [sub_eq_zero]
theorem spinReduction : spinSq r = (651-238*r)/343 + (7*r-12)*poly r/196 := by
  unfold spinSq poly
  ring
theorem smallImage : spinSq hi = small := by
  rw [spinReduction, (ringRoots hi).mpr (Or.inr rfl)]
  unfold hi small
  ring
theorem largeImage : spinSq lo = large := by
  rw [spinReduction, (ringRoots lo).mpr (Or.inl rfl)]
  unfold lo large
  ring
theorem radicalIff : (∃ r, poly r = 0 ∧ spinSq r = x) ↔ x = small ∨ x = large := by
  constructor
  · rintro ⟨y,h,rfl⟩
    rcases (ringRoots y).mp h with rfl|rfl
    · exact Or.inr largeImage
    · exact Or.inl smallImage
  · rintro (rfl|rfl)
    · exact ⟨hi,(ringRoots hi).mpr (Or.inr rfl),smallImage⟩
    · exact ⟨lo,(ringRoots lo).mpr (Or.inl rfl),largeImage⟩
theorem physicalSpins : 0 < small ∧ small < large ∧ large < 1 := by
  unfold small large
  constructor
  · linarith [rootTwoBounds.2]
  constructor <;> linarith [rootTwoBounds.1, rootTwoBounds.2]
theorem spinProduct : small*large = 31/343 := by
  unfold small large
  linear_combination (-4624/117649)*sqTwo
theorem spinSum : small+large = 282/343 := by unfold small large; ring
theorem positiveProduct : Real.sqrt small * Real.sqrt large = Real.sqrt (31/343) := by
  rw [← Real.sqrt_mul physicalSpins.1.le, spinProduct]
theorem spinResultant : 343*x^2-282*x+31 = 343*(x-small)*(x-large) := by
  linear_combination (343*x)*spinSum - 343*spinProduct
theorem midSign (h : lo < r) (j : r < hi) : poly r < 0 := by
  rw [factor]
  exact mul_neg_of_pos_of_neg (by have := sub_pos.mpr h; positivity) (sub_neg.mpr j)
theorem leftSign (h : r < lo) : 0 < poly r := by
  rw [factor]
  have g : r < hi := by linarith [loInterior.2,hiInterior.1]
  exact mul_pos_of_neg_of_neg (by linarith) (by linarith)
theorem rightSign (h : hi < r) : 0 < poly r := by
  rw [factor]
  have g : 0 < r-lo := by linarith [loInterior.2,hiInterior.1]
  have := sub_pos.mpr h
  positivity
theorem ringIsOnlyZero (h : 1 < r) (j : 0 < d) :
    180*(r-1)*poly r/d = 0 ↔ r=lo ∨ r=hi := by
  have H := sub_pos.mpr h
  simp [div_eq_zero_iff,ne_of_gt H,ne_of_gt j,ringRoots]
theorem normalizedCone (h : 0 < d) : (0 ≤ d*x ↔ 0 ≤ x) := by
  exact mul_nonneg_iff_of_pos_left h
def PSD (a b c : ℝ) : Prop := 0 ≤ a ∧ 0 ≤ b ∧ c^2 ≤ 4*a*b
def Flat (a b c : ℝ) : Prop := Real.sqrt ((a-b)^2+c^2) ≤ a+b
def form (a b c x y : ℝ) := a*x^2+c*x*y+b*y^2
def Kerr (a b c : ℝ) : Prop := ∀ x y, 0 ≤ form a b c x y
theorem traceBound : Flat a b c ↔ 0 ≤ a+b ∧ c^2 ≤ 4*a*b := by
  unfold Flat
  rw [Real.sqrt_le_iff]
  constructor
  · rintro ⟨h,i⟩
    exact ⟨h,by nlinarith⟩
  · rintro ⟨h,i⟩
    exact ⟨h,by nlinarith⟩
theorem flatPSD : Flat a b c ↔ PSD a b c := by
  rw [traceBound]
  constructor
  · rintro ⟨h,i⟩
    have H : 0 ≤ a*b := by nlinarith [sq_nonneg c]
    exact ⟨by by_contra! p; have : 0 < b := by linarith
              exact (not_lt.mpr H) (mul_neg_of_neg_of_pos p this),
           by by_contra! p; have : 0 < a := by linarith
              exact (not_lt.mpr H) (mul_neg_of_pos_of_neg this p),i⟩
  · rintro ⟨h,j,k⟩
    exact ⟨add_nonneg h j,k⟩
theorem completeSquare : 4*a*form a b c x y = (2*a*x+c*y)^2+(4*a*b-c^2)*y^2 := by
  unfold form
  ring
theorem zeroPivot (h : PSD 0 b c) : c = 0 := by nlinarith [h.2.2,sq_nonneg c]
theorem psdForm (h : PSD a b c) : Kerr a b c := by
  intro u v
  rcases h.1.eq_or_lt with g|g
  · subst a
    unfold form
    rw [zeroPivot b c h]
    simpa using mul_nonneg h.2.1 (sq_nonneg v)
  apply (normalizedCone (4*a) _ (by positivity)).mp
  rw [completeSquare]
  exact add_nonneg (sq_nonneg _) (mul_nonneg (sub_nonneg.mpr h.2.2) (sq_nonneg _))
theorem testX (h : Kerr a b c) : 0 ≤ a := by simpa [form] using h 1 0
theorem testY (h : Kerr a b c) : 0 ≤ b := by simpa [form] using h 0 1
theorem singularTest (h : Kerr 0 b c) : c = 0 := by
  have j := h (-(b+1)) c
  unfold form at j
  nlinarith [sq_nonneg c]
theorem kerrPSD : Kerr a b c ↔ PSD a b c := by
  refine ⟨fun h => ⟨testX a b c h,testY a b c h,?_⟩,psdForm a b c⟩
  rcases (testX a b c h).eq_or_lt with p|p
  · subst a
    rw [singularTest b c h]
    norm_num
  have j := h (-c) (2*a)
  unfold form at j
  apply (mul_le_mul_iff_right₀ p).mp
  nlinarith
theorem coneEquivalence : Kerr a b c ↔ Flat a b c := by rw [kerrPSD,flatPSD]
theorem scaledKerr (h : 0 < d) : (∀ x y, 0 ≤ d*form a b c x y) ↔ Flat a b c := by
  simp only [normalizedCone d _ h]
  exact coneEquivalence a b c
theorem mapFactor : Flat a b (2*t) ↔ 0 ≤ a ∧ 0 ≤ b ∧ t^2 ≤ a*b := by
  rw [flatPSD]
  unfold PSD
  have : (2*t)^2 ≤ 4*a*b ↔ t^2 ≤ a*b := by constructor <;> intro H <;> nlinarith
  rw [this]
theorem falsePositive : Flat 1 1 (3/2) ∧ ¬Kerr 1 1 3 := by
  rw [flatPSD,kerrPSD]
  norm_num [PSD]
theorem strictGap (h : 0 < a) (j : 0 < b) (g : c^2 < 4*a*b) :
    Real.sqrt ((a-b)^2+c^2) < a+b := by
  apply (Real.sqrt_lt (by positivity) (by positivity)).mpr
  nlinarith
theorem noEscape (h : 0 < q) (j : 0 ≤ K) (f : v < 1)
    (e : 2*P*q = K*(1-v)) : 0 ≤ P := by
  have c := mul_nonneg j (sub_nonneg.mpr f.le)
  nlinarith
theorem strictInfall (h : 0 < q) (j : 0 < K) (f : v < 1)
    (e : 2*P*q = K*(1-v)) : 0 < P := by
  have c := mul_pos j (sub_pos.mpr f)
  nlinarith
theorem tangentIff (h : 0 < q) (f : v < 1) (e : 2*P*q = K*(1-v)) :
    P = 0 ↔ K = 0 := by
  have j := sub_pos.mpr f
  constructor <;> intro g <;> rw [g] at e <;> simp [h.ne',j.ne'] at e <;> tauto
theorem radialBarrier (h : 0 < q) (j : 0 ≤ K) (f : v < 1)
    (e : 2*P*q = K*(1-v)) (H : 0 < s) : -P/s ≤ 0 :=
  div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (noEscape v K P q h j f e)) H.le
theorem boostFixed (H : 1 < b) (e : b*x=x) : x=0 := by
  have j : (b-1)*x=0 := by linarith
  exact (mul_eq_zero.mp j).resolve_left (sub_pos.mpr H).ne'
theorem boundedScaling (h : 0 ≤ B) (e : ∀ t : ℝ, 0 < t → |x| ≤ B*t) : x=0 := by
  by_contra g
  have p := abs_pos.mpr g
  have f := e (|x|/(B+1)) (by positivity)
  rw [← mul_div_assoc,le_div_iff₀ (by positivity : 0 < B+1)] at f
  nlinarith
theorem dualBarrier (e : ∀ u v : ℝ, u^2+v^2 ≤ 1 → x*u+y*v ≤ z) : x ≤ z := by
  simpa using e 1 0 (by norm_num)
theorem dispersionCaveat : ∃ q K P v d : ℝ, 0 < q ∧ 0 < K ∧ v < 1 ∧
    2*P*q=K*(1-v) ∧ 0 < -2*P-K*d := by
  exact ⟨1,1,1/2,0,-2,by norm_num⟩
theorem logCoefficient (h : 0 < E) : 720*E^2/(Real.sqrt 3*E) = 240*Real.sqrt 3*E := by
  apply (div_eq_iff (by positivity)).mpr
  linear_combination (-240*E^2)*sqThree
theorem dimensionfulLog (h : 0 < E) (j : 0 < M) :
    90*8*a*E^2/(M^3*Real.sqrt 3*E) = 240*Real.sqrt 3*a*E/M^3 := by
  field_simp
  ring_nf
  rw [sqThree]
  ring
theorem quarticLog (h : 0 < E) : 576*E^4/(Real.sqrt 3*E) = 192*Real.sqrt 3*E^3 := by
  apply (div_eq_iff (by positivity)).mpr
  linear_combination (-192*E^4)*sqThree


-- Null-screen algebra and second variation. z and w may denote inverse radii.
theorem traceCube : (x+t*y)^3 = x^3+3*t*x^2*y+3*t^2*x*y^2+t^3*y^3 := by ring
theorem cubeMixed : 3*((a+b)^2-a^2-b^2)*c = 6*a*b*c := by ring
theorem quarticMixed : 6*((a+b)^2-a^2-b^2)*c^2 = 12*a*b*c^2 := by ring
theorem densityMixed : (a+b)*(u+v)-a*u-b*v = a*v+b*u := by ring
theorem inverseMixed : -(a*(-b)+b*(-a)) = 2*a*b := by ring
theorem volumeMixed : (a/2)*(b/2)-c/2 = (a*b-2*c)/4 := by ring
theorem bivectorScalar : 8*3*(a/12)*(b/4) = a*b/2 := by ring
theorem typeDTrace : (2*x)^2+(-x)^2+(-x)^2 = 6*x^2 := by ring
theorem typeDCube : (2*x)^3+(-x)^3+(-x)^3 = 6*x^3 := by ring
theorem minimalPoly : (t-2*x)*(t+x)=t^2-x*t-2*x^2 := by ring
theorem weylProjection : 3*(2*x*t+4*x^2)-12*x^2=6*x*t := by ring
theorem oddProjection : (a*x-b*y)^2+(a*y+b*x)^2=(a^2+b^2)*(x^2+y^2) := by ring
theorem screenNormalization : (2*K)^2*3/2 = 6*K^2 := by ring
theorem tidalNorm : 2*(-3*K)^2 = 18*K^2 := by ring
theorem nullDyad : (u^2-v^2)^2+(2*u*v)^2=(u^2+v^2)^2 := by ring
theorem tidalRotation : (a*x+b*y)^2+(-b*x+a*y)^2 = (a^2+b^2)*(x^2+y^2) := by ring
theorem doubleIBP : -2*t*(u*v+w*x)+2*t*w*x = -2*t*u*v := by ring
theorem transportIBP : -2*q*(x-c*y)+q^2*z - (-2*c*t-2*q*x+2*q*c*y+q^2*z) = 2*c*t := by ring
theorem covariantVertex : 6*(-2)*x = -12*x := by ring
theorem einsteinBalance : -(24*a*x)/2 + 12*a*x = 0 := by ring
theorem directionalHessian : 30*x^2-5*(y-k-x^2) = 5*(7*x^2-y+k) := by ring
theorem parallelCorrection : -3/2*(35*x^2-5*y^2-5*k)+15*E*W = -15/2*(7*x^2-y^2-k-2*E*W) := by ring
theorem kineticCoefficient : (-24)*(-15/2)*K*x=180*K*x := by ring
theorem rayReduction : E*(7*W^2*z^2-2*E*W-y^2-K*w) - (7*(E*W-K*(1-z-w))*W*z^2-(E^2-K*z^3)*W-E*((E*W-K*(1-z-w))+y^2)) = K*(W*z^2*(7-8*z-7*w)-E*(1-z)) := by ring
theorem schwarzschildZ : r*(7*r-15) - r*(r-1) = 2*r*(3*r-7) := by ring

-- Photon orbit and radial normal form
theorem spinParam : (s*(3-s^2)/2)^2=s^2*(3-s^2)^2/4 := by ring
theorem orbitImpact : s*(3-s^2)/2+s^3=s*(3+s^2)/2 := by ring
theorem orbitCarter : (s*(3+s^2)/2-s*(3-s^2)/2)^2=s^6 := by ring
theorem orbitDelta : s^4-2*s^2+(s*(3-s^2)/2)^2=s^2*(s^2-1)^2/4 := by ring
theorem orbitMomentum : s^4-s*(3-s^2)/2*s^3=s^4*(s^2-1)/2 := by ring
theorem orbitW : s^4+2*(s*(3-s^2)/2)^2-2*(s*(3-s^2)/2)*(s*(3+s^2)/2)=s^4*(s^2-2) := by ring
theorem orbitRadial : (r^2-s*(3-s^2)/2*s^3)^2-(r^2-2*r+(s*(3-s^2)/2)^2)*s^6=r*(r-s^2)^2*(r+2*s^2) := by ring
theorem radialTaylor : (q+x)*x^2*(3*q+x)=3*q^2*x^2+4*q*x^3+x^4 := by ring
theorem lyapunov : 12*r^2-4*r^2*(3-r)/2-2*r^3=6*r^2 := by ring
theorem orbitNumerator : (r-2)*(7*r-15)-(r-1)=7*r^2-30*r+31 := by ring
theorem orbitTime : (s^4+(s*(3-s^2)/2)^2)*2*s^2+s*(3-s^2)/2*s^3*(s^2-1)=s^4*(s^2+3) := by ring
theorem cubicShift : 90*s^6*s^4*2*(s^2-1)*(7*s^4-30*s^2+31)=180*s^10*(s^2-1)*(7*s^4-30*s^2+31) := by ring
theorem quarticShift : 576*s^12*2^3*(s^2-1)=4608*s^12*(s^2-1) := by ring
theorem extremePotential : (r^2+1-2)^2-(r-1)^2 = r*(r+2)*(r-1)^2 := by ring
theorem nearHorizonDelta : (1+x)^2-2*(1+x)+(1-u)^2=x^2-2*u+u^2 := by ring
theorem nearHorizonMomentum : (1+x)^2+(1-u)^2-(1-u)*(2+y)=2*x+x^2-y+u*y+u^2 := by ring
theorem nearHorizonQuadratic : (2*x-y)^2-(x^2-2*u)=3*x^2-4*x*y+y^2+2*u := by ring
theorem criticalDiscriminant : (-4*y)^2-12*(y^2+2*u)=4*(y^2-6*u) := by ring
theorem criticalSquare : 3*(3*x^2-4*x*y+y^2+2*u)=(3*x-2*y)^2-(y^2-6*u) := by ring
theorem scaledImpact : (s*b)^2-6*s^2=s^2*(b^2-6) := by ring
theorem extremeResidue : 90*E^2*(7-30+31)=720*E^2 := by ring
theorem enhancementCubic : (162:ℝ)*(7*3^2-30*3+31)=8*3^4 := by ring
theorem enhancementQuartic : 27*192=192*3^3 := by ring

-- Quartic symbol, duality and helicity
theorem quarticHessian : 2*(4*x)*(4*y)=32*x*y := by ring
theorem quarticSymbol : 2*32*18*K^2=1152*K^2 := by ring
theorem mixedHessian : 16*(x*y+y*x)=32*x*y := by ring
theorem matrixDet : (t-a*x)*(t-b*x)-(c*x/2)^2=t^2-t*x*(a+b)+x^2*(a*b-c^2/4) := by ring
theorem matrixDiscriminant : (a+b)^2-4*(a*b-c^2/4)=(a-b)^2+c^2 := by ring
theorem traceGap : (a+b)^2-((a-b)^2+c^2)=4*a*b-c^2 := by ring
theorem spectrumProduct : ((a+b+t)/2)*((a+b-t)/2)=((a+b)^2-t^2)/4 := by ring
theorem spectrumGap : ((a+b+t)/2)-((a+b-t)/2)=t := by ring
theorem rankOne : a^2*x^2+b^2*y^2+2*a*b*x*y=(a*x+b*y)^2 := by ring
theorem couplingRotation : ((a-b)*(u^2-v^2)+4*c*u*v)^2+(2*c*(u^2-v^2)-2*(a-b)*u*v)^2=((a-b)^2+4*c^2)*(u^2+v^2)^2 := by ring
theorem dualityTrace : (a*u^2+2*c*u*v+b*v^2)+(a*v^2-2*c*u*v+b*u^2)=(a+b)*(u^2+v^2) := by ring
theorem dualityDet : (a*u^2+2*c*u*v+b*v^2)*(a*v^2-2*c*u*v+b*u^2)-(c*(u^2-v^2)+(b-a)*u*v)^2=(a*b-c^2)*(u^2+v^2)^2 := by ring
theorem helicityA : (x+y)^2=x^2+2*x*y+y^2 := by ring
theorem helicityB : -(x-y)^2= -x^2+2*x*y-y^2 := by ring
theorem helicityCross : 2*t*(x+y)*(x-y)=2*t*x^2-2*t*y^2 := by ring
theorem helicityReal : a*(x+y)^2-b*(x-y)^2=(a-b)*(x^2+y^2)+2*(a+b)*x*y := by ring
theorem mapMismatch : ((a-b)^2+(2*t)^2)-((a-b)^2+t^2)=3*t^2 := by ring
theorem wedge : 4*a*b-(2*t)^2=4*(a*b-t^2) := by ring
theorem coherence : (x^2+y^2)*(u^2+v^2)-(x*u+y*v)^2=(x*v-y*u)^2 := by ring
theorem integratedGap : ((a+b)*s)^2-((a-b)^2+c^2)*d^2=(4*a*b-c^2)*s^2+((a-b)^2+c^2)*(s^2-d^2) := by ring

-- Horizon, parity, fixed-charge response
theorem horizonIdentity : (1+x)^2-2*(1+x)+a^2=x^2-(1-a^2) := by ring
theorem horizonPolynomial : -2*P*q+K-K*v=K*(1-v)-2*P*q := by ring
theorem horizonFeedback : (-2*P-K*d)*q+(2*P*q-K*(1-v))= -K*(1-v+q*d) := by ring
theorem parityDiagonal : (a*x+b*y)+(b*x+a*y)=(a+b)*(x+y) := by ring
theorem parityAnti : (a*x+b*y)-(b*x+a*y)=(a-b)*(x-y) := by ring
theorem parityOdd : (a*x+b*x)+(-b*x-a*x)=0 := by ring
theorem oddEigen : (x-a)*(x+a)+b^2=x^2-(a^2-b^2) := by ring
theorem evenSplit : ((a+b)-(a-b))/2=b := by ring
theorem commonCancel : ((a+c)-(b+c))/2=(a-b)/2 := by ring
theorem fixedCharges : x*(-w-2*a*d)+y*d= -(x*w+(2*a*x-y)*d) := by ring
theorem massParameter : x*(-w-a*d)-a*x*d=x*(-w-2*a*d) := by ring

-- Dependence on the conormal momentum can change the radial group velocity.
theorem velocityBound (H : 0 < q) (j : 0 ≤ K) (e : 2*P*q=K*(1-v))
    (p : 0 ≤ 1-v+q*d) : -2*P-K*d ≤ 0 := by
  apply (mul_le_mul_iff_left₀ H).mp
  have g := horizonFeedback d v K P q
  nlinarith [mul_nonneg j p]
theorem velocityStrict (H : 0 < q) (j : 0 < K) (e : 2*P*q=K*(1-v))
    (p : 0 < 1-v+q*d) : -2*P-K*d < 0 := by
  apply (mul_lt_mul_iff_left₀ H).mp
  have g := horizonFeedback d v K P q
  nlinarith [mul_pos j p]
theorem velocitySmall (p : |v|+|q*d| < 1) : 0 < 1-v+q*d := by
  linarith [le_abs_self v,neg_le_abs (q*d)]
theorem integratedPositive (h : PSD a b c) (j : |d| ≤ s) :
    ((a-b)^2+c^2)*d^2 ≤ ((a+b)*s)^2 := by
  have u := h.2.2
  have v : 0 ≤ s^2-d^2 := by nlinarith [sq_abs d,abs_nonneg d]
  apply sub_nonneg.mp
  rw [integratedGap]
  exact add_nonneg (mul_nonneg (sub_nonneg.mpr u) (sq_nonneg _)) (mul_nonneg (by positivity) v)
theorem outsideCone (h : ¬ Flat a b c) : ∃ x y, form a b c x y < 0 := by
  rw [← coneEquivalence] at h
  unfold Kerr at h
  push Not at h
  exact h
theorem principalDirection : (∀ x y : ℝ, 0 ≤ (0:ℝ)*form a b c x y) := by simp
theorem futureK (h : 0 < u) : 0 ≤ u*x^2+(B-a*E*u)^2/u := by positivity
theorem carterZero (h : 0 < u) : u*x^2+(B-a*E*u)^2/u=0 ↔ x=0 ∧ B=a*E*u := by
  rw [add_eq_zero_iff_of_nonneg (by positivity) (by positivity)]
  simp [h.ne',div_eq_zero_iff,sub_eq_zero]
theorem dampingDifference (h : a ≠ b) (p : x = y) : 0 < (x-y)^2+(a-b)^2 := by
  rw [p,sub_self]
  have := sub_ne_zero.mpr h
  positivity
theorem noJointNull (h : a ≠ b) (_g : 0 < u) (j : 0 < v) :
    0 < ((x-y)/u)^2+((a-b)/v)^2 := by
  have := div_ne_zero (sub_ne_zero.mpr h) j.ne'
  positivity
theorem unperturbedCone (h : a=0) (j : b=0) : PSD a b c ↔ c=0 := by
  subst a
  subst b
  simp [PSD]

theorem polarizationCauchy : (x*u+y*v)^2 ≤ (x^2+y^2)*(u^2+v^2) := by
  nlinarith [coherence u v x y, sq_nonneg (x*v-y*u)]
theorem rayModulus (h : x^2+y^2 ≤ s^2) (j : u^2+v^2 ≤ t^2)
    (p : 0 ≤ s) (q : 0 ≤ t) : (x+u)^2+(y+v)^2 ≤ (s+t)^2 := by
  have k := (polarizationCauchy u v x y).trans
    (mul_le_mul h j (by positivity) (by positivity))
  have g : x*u+y*v ≤ s*t := by nlinarith [mul_nonneg p q, mul_pow s t 2]
  nlinarith
theorem horizonConeSupport (h : x^2+y^2 ≤ z^2) (p : 0 ≤ z)
    (j : u^2+v^2 ≤ 1) : x*u+y*v ≤ z := by
  have k := (polarizationCauchy u v x y).trans
    (mul_le_mul h j (by positivity) (by positivity))
  nlinarith
theorem eikonalSign (h : 0 < x) (j : 0 < z) : 0 < 180*x*z := by positivity
theorem radialNonnegative (h : 0 < r) (j : 0 < s) : 0 ≤ r*(r-s^2)^2*(r+2*s^2) := by positivity
theorem spinDecreasing (h : 1 < r) (j : r < 3) : (3-r)*(3-3*r)/4 < 0 := by
  exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by linarith) (by linarith)) (by norm_num)


end
end KerrOptics

