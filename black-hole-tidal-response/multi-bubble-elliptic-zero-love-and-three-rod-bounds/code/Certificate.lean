import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.Polynomial.Div
import Mathlib.Algebra.Polynomial.AlgebraMap
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
set_option maxHeartbeats 1500000
namespace Audit
open Polynomial

def distN (t u a b c : ℝ) := (a-b)*(a-c)-(t-a)*(u-a)
def cubic (p q r x : ℝ) := x^3+p*x^2+q*x+r
def slope (p q x : ℝ) := 3*x^2+2*p*x+q

theorem interpolateR (t u a b c : ℝ) :
    distN t u a b c = 2*a^2+(t+u-2*(a+b+c))*a+(a*b+b*c+c*a)-t*u := by
  unfold distN
  ring

theorem linearC (t u a b c : ℝ) :
    (c-b)*distN t u a b c-(c-a)*distN t u b a c+(b-a)*distN t u c a b =
    2*(c-b)*(c-a)*(b-a) := by
  unfold distN
  ring

theorem affineRecover (t u a b c : ℝ) :
    distN t u a b c-distN t u b a c = (a-b)*(t+u-2*c) := by
  unfold distN
  ring

theorem distanceQuadratic (t u a b c : ℝ) :
    (c-b)*distN t u a b c^2-(c-a)*distN t u b a c^2+(b-a)*distN t u c a b^2 =
    (c-a)*(c-b)*(b-a)*(t-u)^2 := by
  unfold distN
  ring

theorem flipN (t u a b c : ℝ) : distN t u a b c = distN u t a b c := by
  unfold distN
  ring

theorem middlePositive (t u a b c : ℝ) (ha : u < a) (hb : a < b) (hc : b < c)
    (ht : c < t) : 0 < distN t u b a c := by
  have H := mul_lt_mul_of_pos_right ht (show 0 < b-u by linarith)
  have G := mul_lt_mul_of_pos_left ha (show 0 < c-b by linarith)
  unfold distN
  linarith

theorem cubicTaylor (p q r t u : ℝ) :
    cubic p q r t-cubic p q r u = (t-u)*(t^2+t*u+u^2+p*(t+u)+q) := by
  unfold cubic
  ring

theorem cauchyDefect (p q r t u n : ℝ) :
    2*(cubic p q r t-cubic p q r u)-(slope p q t+slope p q u)*(t-u)
      +(1-n^2)*(t-u)^3 = -n^2*(t-u)^3 := by
  unfold cubic slope
  ring

theorem transformedJet (D X Y A B f fx fy fxx fyy n : ℝ) :
    D*(X*(D*fxx+2*fx)-Y*(D*fyy-2*fy)+A*(f+D*fx)-B*(-f+D*fy)) -
    2*(X*(f+D*fx)+Y*(-f+D*fy))-n^2*D^3*f =
    D^2*(X*fxx-Y*fyy+A*fx-B*fy+(1-n^2)*D*f) +
    ((A+B)*D-2*(X-Y)-D^3)*f := by ring

theorem poleStep (k : ℕ) (h : 0 < k) : 0 < k*(k+1) := by positivity

theorem monomialAction (i n p q r x : ℝ) :
    i*(i-1)*cubic p q r x+i*x*slope p q x+(1-n^2)*x^3 =
    ((i+1)^2-n^2)*x^3+p*i*(i+1)*x^2+q*i^2*x+r*i*(i-1) := by
  unfold cubic slope
  ring

theorem evenCutoff (j : ℕ) : ((j:ℝ)+1)^2-(((2*(j+1):ℕ):ℝ)/2)^2=0 := by
  push_cast
  ring

theorem oddNoCutoff (i j : ℕ) : (2*(i+1))^2 ≠ (2*j+1)^2 := by
  intro h
  have e := (Nat.pow_left_injective (n := 2) (by decide)) h
  omega

theorem kernelPDE {A V : Type*} [CommRing A] [AddCommGroup V] [Module A V]
    (x y b : A) (v : V) (h : b • ((x-y) • v) = 0) : (x-y) • (b • v) = 0 := by
  rw [smul_comm, h]

theorem twoFactors {A V : Type*} [CommRing A] [AddCommGroup V] [Module A V]
    (x y : A) (v : V) (p g : A[X])
    (hx : p.eval x • ((x-y) • v) = 0) (hy : p.eval y • ((x-y) • v) = 0) :
    (p^2*g).eval x • v = (p^2*g).eval y • v := by
  have step (f : A[X]) (z : A) (hz : z • ((x-y) • v) = 0) :
      z • (f.eval x • v) = z • (f.eval y • v) := by
    obtain ⟨w, hw⟩ := Polynomial.sub_dvd_eval_sub x y f
    rw [← sub_eq_zero, ← smul_sub, ← sub_smul, hw, mul_comm, mul_smul,
        smul_comm z w, hz, smul_zero]
  simp only [eval_mul,pow_two,mul_smul]
  have e := step (p*g) _ hx
  simp only [eval_mul,mul_smul] at e
  rw [e, smul_comm (p.eval x) (p.eval y)]
  have h := step p _ hy
  rw [smul_comm (p.eval x) (g.eval y),smul_comm (p.eval y) (g.eval y),h]
  rw [smul_comm (p.eval y) (g.eval y),smul_comm (p.eval y) (g.eval y)]

theorem squareDifference (x y u v : ℝ) :
    x^2*u-y^2*v=x^2*(u-v)+v*(x+y)*(x-y) := by ring

theorem antisymmetricToPhi (t u f g : ℝ) (h : g = -f) :
    (t-u)*f=(u-t)*g := by rw [h]; ring

theorem parityTail (a b : ℝ) (h : a+b=a-b) : b=0 := by linarith

theorem parityPower (m : ℕ) : (-1:ℝ)^(2*m+1) = -1 := by
  rw [pow_succ,pow_mul]
  norm_num

theorem unipotentLog (a b j : ℂ) : (b+2*j*a)-2*(b+j*a)+b=0 := by ring

theorem negativeEigen (f g h : ℂ) (h1 : g = -f) (h2 : h = -g)
    (hu : h-2*g+f=0) : f=0 := by
  linear_combination hu/4 + (3*h1 - h2)/4

theorem logKilled (a j : ℂ) (h : j ≠ 0) (he : j*a=0) : a=0 :=
  (mul_eq_zero.mp he).resolve_left h

theorem kelvinParity (m k : ℕ) : (2*m+1+2*k)%2=1 := by omega

theorem monodromyShift (x y A B : ℝ) :
    2*A-(2*A-x)=x ∧ 2*B-(2*B-y)=y := by constructor <;> ring

theorem forceSum (X : ℕ → ℝ) (z : ℝ) (n : ℕ) :
    -z+(∑ i ∈ Finset.range n, (X (i+1)-X i))+z-X n = -X 0 := by
  rw [Finset.sum_range_sub]
  ring

theorem balanceIff (l r : ℝ) : -l+r=0 ↔ l=r := by constructor <;> intro h <;> linarith

theorem determinantConstraint (u v t : ℝ) : u+t+(v-t)=u+v := by ring

theorem quadraticRadial (r a b p q : ℝ) :
    r/2*(p^2-q^2+(a-p)^2-(b-q)^2-a^2+b^2)=r*(p^2-q^2-a*p+b*q) := by ring

theorem quadraticAxial (r a b p q : ℝ) :
    r*(p*q+(a-p)*(b-q)-a*b)=r*(2*p*q-a*q-b*p) := by ring

theorem periodCompensate (x L : ℝ) :
    Real.exp (-x)*(Real.exp x*L) = L := by
  rw [← mul_assoc, ← Real.exp_add,neg_add_cancel,Real.exp_zero,one_mul]

theorem ratioInvariance (s a b : ℝ) (hs : s ≠ 0) : (s*a)/(s*b) = a/b := by
  exact mul_div_mul_left _ _ hs

theorem lapseInvariant (v c : ℝ) (h : c=0) : v*c=0 := by rw [h,mul_zero]

end Audit

namespace Audit

theorem inverseForce (g r : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun x : ℝ => g/x) (-(g/r^2)) r := by
  simpa [div_eq_mul_inv] using (hasDerivAt_inv hr).const_mul g

theorem varyingPotential (G : ℝ → ℝ) (a g d h : ℝ)
    (hd : d ≠ 0) (hg : G d ≠ 0) (H : HasDerivAt G h d) :
    HasDerivAt (fun x => (a-g/x)^2/(8*G x))
    ((a-g/d)*(g/d^2)/(4*G d)-(a-g/d)^2*h/(8*(G d)^2)) d := by
  have K := (((inverseForce g d hd).const_sub a).pow 2).div (H.const_mul 8)
    (show (8:ℝ)*G d ≠ 0 by exact mul_ne_zero (by norm_num) hg)
  convert K using 1
  norm_num
  field_simp
  ring

theorem firstVariation (g d a : ℝ) (hd : d ≠ 0) (ha : g=a*d) : a-g/d=0 := by
  rw [ha,mul_div_cancel_right₀ _ hd,sub_self]

theorem variationOfSquare (x y z : ℝ) : 2*y*y+2*x*z=2*(y^2+x*z) := by ring

theorem hessianAtRoot (g d G a b : ℝ) (hd : d ≠ 0) (hG : G ≠ 0) :
    (2*(g/d^2)^2+2*0*a)/(8*G)+0*b=g^2/(4*G*d^4) := by
  field_simp
  ring

theorem springPositive (g d G : ℝ) (hg : g ≠ 0) (hd : 0 < d) (hG : 0 < G) :
    0 < g^2/(4*G*d^4) := by positivity

theorem radialDisplacement (g d G u E x : ℝ) (hg : g ≠ 0) (hd : d ≠ 0) (hG : G ≠ 0)
    (h : g^2/(4*G*d^4)*x+u*E*d=0) :
    x= -4*u*G*E*d^5/g^2 := by
  field_simp at h ⊢
  linarith

theorem quadrupoleJet (u d x : ℝ) :
    u*(d+x)^2-u*d^2=2*u*d*x+u*x^2 := by ring

theorem gravResponse (u d g M G E : ℝ) (he : E ≠ 0) (hm : M ≠ 0) (hg : g ≠ 0) :
    -(2*u*d*(-4*u*G*E*d^5/g^2))/(E/2)/(2*M^5)=8*u^2*G*d^6/(g^2*M^5) := by
  field_simp
  ring

theorem expandResponse (u d g M J : ℝ) (hu : u ≠ 0) (hd : d ≠ 0) (hg : g ≠ 0)
    (hm : M ≠ 0) :
    8*u^2*(u+J/d)*d^6/(g^2*M^5)=8*u^3*d^6/(g^2*M^5)*(1+J/(u*d)) := by
  field_simp

theorem leadingSign (u d g M : ℝ) (hu : 0 < u) (hd : 0 < d) (hg : g ≠ 0) (hm : 0 < M) :
    0 < 8*u^3*d^6/(g^2*M^5) := by positivity

theorem noForce (m n a b e f : ℝ) (h : e*f=m*n+a*b) :
    m*n+a*b-e*f=0 := by rw [h,sub_self]

theorem couplingAmbiguity (c j x : ℝ) :
    (1+c*x)^2*(1+j*x)=1+(j+2*c)*x+(c^2+2*c*j+c^2*j*x)*x^2 := by ring

theorem rankMinor (u d M g w : ℝ) (hm : M ≠ 0) (hg : g ≠ 0) :
    (4*u^3*d^6/g^2)*(w^2*u*d^4/(4*M^2))=(u^2*d^5*w/(M*g))^2 := by
  field_simp

theorem mixedEntry (u d M g w : ℝ) (hm : M ≠ 0) (hg : g ≠ 0) :
    (4*u*d^4/g^2)*(u*d)*(g*w/(4*M))=u^2*d^5*w/(M*g) := by
  field_simp

theorem equalDecouple (u d M g a : ℝ) : u^2*d^5*(a-a)/(M*g)=0 := by simp

theorem spinPole (u d g w : ℝ) (hg : g ≠ 0) (hw : w ≠ 0) :
    u*d^2*(u*d^2/((g/2)*w))=2*u^2*d^4/(g*w) := by
  field_simp

theorem torqueObstruction (u d E : ℝ) (hu : u ≠ 0) (hd : d ≠ 0) (he : E ≠ 0) :
    u*d^2*E ≠ 0 := mul_ne_zero (mul_ne_zero hu (pow_ne_zero _ hd)) he

theorem transverseNode (p q d : ℝ) :
    p*(0^2-0^2)+2*q*0*0+0*d=0 ∧ 2*p*0+2*q*0=0 ∧ -2*p*0+2*q*0=0 := by
  simp

theorem probeExpansion (i D p : ℝ) (hi : i ≠ 0) (hD : D ≠ 0) :
    (p^2/(4*i))/(2*(D/(4*i)))=p^2/(2*D) := by field_simp

theorem bindingExpansion (a b p : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (p/2)^2/(2*a)+(p/2)^2/(2*b)=p^2/(8*(a*b/(a+b))) := by
  field_simp
  ring

theorem massCenter (a b d : ℝ) :
    a*(-b*d/(a+b))+b*(a*d/(a+b))=0 := by
  rw [← mul_div_assoc,← mul_div_assoc,← add_div]
  ring_nf

theorem centeredQ (a b d : ℝ) (h : a+b ≠ 0) :
    a*(-b*d/(a+b))^2+b*(a*d/(a+b))^2=a*b/(a+b)*d^2 := by
  field_simp
  ring

theorem shiftQ (a b x y c : ℝ) :
    a*(x-c)^2+b*(y-c)^2=a*x^2+b*y^2-2*c*(a*x+b*y)+c^2*(a+b) := by ring

theorem midpointQ (a b d : ℝ) :
    a*(-d/2)^2+b*(d/2)^2=(a+b)*d^2/4 := by ring

theorem ratioDeficit (a b : ℝ) (h : a+b ≠ 0) :
    4*(a*b/(a+b))/(a+b)=1-((b-a)/(a+b))^2 := by field_simp; ring

theorem equalCriterion (a b : ℝ) (h : a+b ≠ 0) (he : 4*(a*b/(a+b))/(a+b)=1) :
    a=b := by
  rw [ratioDeficit _ _ h] at he
  have hz : ((b-a)/(a+b))^2=0 := by linarith
  have hq := (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp hz
  have hba := (div_eq_zero_iff.mp hq).resolve_right h
  linarith

theorem reducedPositive (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : 0 < a*b/(a+b) := by
  positivity

theorem susyRecenter (u M d : ℝ) : 4*u/M*(-(d/M)^4/16)= -(u/(4*M))*(d/M)^4 := by
  simp only [div_eq_mul_inv,mul_inv_rev]
  ring

theorem susyJacobian (u M d E : ℝ) (h : M ≠ 0) (he : E ≠ 0) :
    -(2*u*d*(E*d^3/8))/(E*M^5)= -(u/(4*M))*(d/M)^4 := by
  field_simp
  ring

theorem susySign (u M d : ℝ) (hu : 0 < u) (hm : 0 < M) (hd : 0 < d) :
    -(u/(4*M))*(d/M)^4 < 0 :=
  mul_neg_of_neg_of_pos (neg_neg_of_pos (by positivity)) (by positivity)

theorem exampleMass (t : ℝ) :
    -(3*t^2-9*t+4)/(2*(3*t^2+1))+(3*t^2+9*t+4)/(2*(3*t^2+1))=9*t/(3*t^2+1) := by
  have h : 0 < 3*t^2+1 := by positivity
  field_simp
  ring

theorem exampleTheta (t : ℝ) : 1/2-(-t/2-t^3)+3/2*(-t-1/3)=t*(t-1)*(t+1) := by ring

theorem pairingExample : (1:ℝ)/2+1/2+3/2*(1+1)=4 := by norm_num

theorem centerRatioTwo : 4*((1:ℝ)/13*(17/13)/(18/13))/(18/13)=17/81 := by norm_num

theorem wallLeading : 8*((1:ℝ)/4*2/(9/4))^3*(9/4)*(64/27)/4^2=64/2187 := by
  norm_num

theorem wallExplicit : ((16:ℝ)/3)/(64/27)/(1/4*2)=9/2 := by norm_num

theorem wallFamily : (61:ℝ)/16/(9/8)+9/2=71/9 := by norm_num

theorem wallQuotient : ((64:ℝ)/2187)/(-(1/9*(8/9)/4))= -32/27 := by norm_num

theorem atTwoDistance : ((4:ℝ)/(2*(2^2-1)))/(18/13)=13/27 := by norm_num

theorem rankKernel (u v a b : ℝ) : a*(u*a+v*b)+b*(v*a)-u*a^2=2*v*a*b := by ring

theorem prolateIdentity (x y : ℝ) :
    (x^2-1)*(1-y^2)+(x*y-1)^2=(x-y)^2 := by ring

theorem innerRadicand (w y a : ℝ) :
    (w*y-a)^2+(1-w^2)*(1-a^2)=(1-a*w*y)^2-(1-a^2)*w^2*(1-y^2) := by ring

theorem cornerBlowup (r u z a l : ℝ) :
    ((1-(r*u)^2/2)*(a+l*r*z)-a)^2+(1-a^2)*(1-(1-(r*u)^2/2)^2) =
    r^2*((l*z-r*u^2*(a+l*r*z)/2)^2+(1-a^2)*u^2*(1-(r*u)^2/4)) := by ring

theorem crossing (a b c d : ℝ) :
    (a*b-c*d)^2-(a*b+c*d)^2= -4*a*b*c*d := by ring

theorem potentialReduction (C e : ℝ) :
    (C-e)^2=C*(C-2*e)+e^2 := by ring

theorem innerProduct (u q : ℝ) :
    (1+u)^2*(1-q)-4*(u^2-q)=(1-u)*(1+3*u+(3+u)*q) := by ring

theorem angularReduction (y g f fy fyy : ℝ) :
    (1-y^2)*(-2*f-4*y*fy+(1-y^2)*fyy)-2*y*(-2*y*f+(1-y^2)*fy)-4*g*f =
    (1-y^2)*((1-y^2)*fyy-6*y*fy-6*f)+4*(1-g)*f := by ring

theorem radialCompactification (w f g : ℝ) :
    (1-w^2)*(2*w*f+w^2*g)-2*w*f=w^2*(1-w^2)*g-2*w^3*f := by ring

theorem farBalance (v : ℝ) : -2-6*(-(2+v)/6)-v=0 := by ring

theorem projectedWronskian (x : ℝ) (h : x ≠ 0) :
    x^2*(x^2*(-3/x^4)-2*x/x^3)= -5 := by field_simp; ring

theorem angularNorm : (5:ℝ)*2*(1-2/3+1/5)=16/3 := by norm_num

theorem dualSquare (R e G : ℝ) (h : 0 < G) : 2*R*e-G*e^2 ≤ R^2/G := by
  apply (le_div_iff₀ h).mpr
  nlinarith [sq_nonneg (R-G*e)]

theorem errorSandwich (K A B e : ℝ) (he : 0 ≤ e) (hb : e ≤ B)
    (hk : 16/3*K=A+e) : 3/16*A ≤ K ∧ K ≤ 3/16*(A+B) := by
  constructor <;> linarith

theorem positiveBreaking (K L : ℝ) (h : 0 < L) (hl : L ≤ K) : 0 < K :=
  lt_of_lt_of_le h hl

theorem panelTotal (e : ℝ) : 20*((1:ℝ)/2)^2*e=5*e := by ring

theorem normalizedError (e : ℝ) : (3:ℝ)/16*(2*e)=3/8*e := by ring

end Audit
#print axioms Audit.interpolateR
#print axioms Audit.linearC
#print axioms Audit.affineRecover
#print axioms Audit.distanceQuadratic
#print axioms Audit.flipN
#print axioms Audit.middlePositive
#print axioms Audit.cubicTaylor
#print axioms Audit.cauchyDefect
#print axioms Audit.transformedJet
#print axioms Audit.poleStep
#print axioms Audit.monomialAction
#print axioms Audit.evenCutoff
#print axioms Audit.oddNoCutoff
#print axioms Audit.kernelPDE
#print axioms Audit.twoFactors
#print axioms Audit.squareDifference
#print axioms Audit.antisymmetricToPhi
#print axioms Audit.parityTail
#print axioms Audit.parityPower
#print axioms Audit.unipotentLog
#print axioms Audit.negativeEigen
#print axioms Audit.logKilled
#print axioms Audit.kelvinParity
#print axioms Audit.monodromyShift
#print axioms Audit.forceSum
#print axioms Audit.balanceIff
#print axioms Audit.determinantConstraint
#print axioms Audit.quadraticRadial
#print axioms Audit.quadraticAxial
#print axioms Audit.periodCompensate
#print axioms Audit.ratioInvariance
#print axioms Audit.lapseInvariant
#print axioms Audit.inverseForce
#print axioms Audit.varyingPotential
#print axioms Audit.firstVariation
#print axioms Audit.variationOfSquare
#print axioms Audit.hessianAtRoot
#print axioms Audit.springPositive
#print axioms Audit.radialDisplacement
#print axioms Audit.quadrupoleJet
#print axioms Audit.gravResponse
#print axioms Audit.expandResponse
#print axioms Audit.leadingSign
#print axioms Audit.noForce
#print axioms Audit.couplingAmbiguity
#print axioms Audit.rankMinor
#print axioms Audit.mixedEntry
#print axioms Audit.equalDecouple
#print axioms Audit.spinPole
#print axioms Audit.torqueObstruction
#print axioms Audit.transverseNode
#print axioms Audit.probeExpansion
#print axioms Audit.bindingExpansion
#print axioms Audit.massCenter
#print axioms Audit.centeredQ
#print axioms Audit.shiftQ
#print axioms Audit.midpointQ
#print axioms Audit.ratioDeficit
#print axioms Audit.equalCriterion
#print axioms Audit.reducedPositive
#print axioms Audit.susyRecenter
#print axioms Audit.susyJacobian
#print axioms Audit.susySign
#print axioms Audit.exampleMass
#print axioms Audit.exampleTheta
#print axioms Audit.pairingExample
#print axioms Audit.centerRatioTwo
#print axioms Audit.wallLeading
#print axioms Audit.wallExplicit
#print axioms Audit.wallFamily
#print axioms Audit.wallQuotient
#print axioms Audit.atTwoDistance
#print axioms Audit.rankKernel
#print axioms Audit.prolateIdentity
#print axioms Audit.innerRadicand
#print axioms Audit.cornerBlowup
#print axioms Audit.crossing
#print axioms Audit.potentialReduction
#print axioms Audit.innerProduct
#print axioms Audit.angularReduction
#print axioms Audit.radialCompactification
#print axioms Audit.farBalance
#print axioms Audit.projectedWronskian
#print axioms Audit.angularNorm
#print axioms Audit.dualSquare
#print axioms Audit.errorSandwich
#print axioms Audit.positiveBreaking
#print axioms Audit.panelTotal
#print axioms Audit.normalizedError
