import Mathlib

/- Algebraic certificates for the harmonic and proper-time reductions.
   All curvature and response coefficients below are dimensionless. -/
noncomputable section
namespace Weyl24
set_option autoImplicit false
set_option maxHeartbeats 1500000

def D (u : ℝ) := 1 + u + u^2
def Z (u : ℝ) := u^2*(u+1)^2 / D u ^ 3
def p₁ (u : ℝ) := -u / D u
def p₂ (u : ℝ) := (u+1) / D u
def p₃ (u : ℝ) := u*(u+1) / D u
def E (p : ℝ) := p*(1-p)
def F3 (z : ℝ) := 48*z^2
def F4 (z : ℝ) := 256*z^2
def R3 (z : ℝ) := -8*z*(4-15*z)
def R4 (z : ℝ) := -1408*z^2
def G3 (z : ℝ) := 16*z*(2-9*z)/3
def G4 (z : ℝ) := 1152*z^2/5
def B (u : ℝ) := u^3*(u-1)*(u+1)^3*(u+2)*(2*u+1)/D u^5

theorem denom (u : ℝ) : 0 < D u := by unfold D; nlinarith [sq_nonneg (2*u+1)]

theorem kasnerSum (u : ℝ) : p₁ u+p₂ u+p₃ u=1 := by
  have hd := (denom u).ne'
  unfold p₁ p₂ p₃
  field_simp
  unfold D
  ring

theorem kasnerSquares (u : ℝ) : p₁ u^2+p₂ u^2+p₃ u^2=1 := by
  have hd := (denom u).ne'
  unfold p₁ p₂ p₃
  field_simp
  unfold D
  ring

theorem kasnerProduct (u : ℝ) : -(p₁ u*p₂ u*p₃ u)=Z u := by
  unfold p₁ p₂ p₃ Z
  ring

theorem orderedLeft (u : ℝ) (hu : 1 ≤ u) : p₁ u < 0 := by
  exact div_neg_of_neg_of_pos (by linarith) (denom u)

theorem orderedMid (u : ℝ) (hu : 1 ≤ u) : 0 < p₂ u := by
  exact div_pos (by linarith) (denom u)

theorem orderedRight (u : ℝ) (hu : 1 ≤ u) : p₂ u ≤ p₃ u := by
  exact div_le_div_of_nonneg_right (by nlinarith) (denom u).le

theorem taubBound (u : ℝ) : p₃ u < 1 := by
  unfold p₃
  exact (div_lt_one (denom u)).mpr (by unfold D; linarith)

theorem lrsGap (u : ℝ) :
    4*D u^3-27*u^2*(u+1)^2=(u-1)^2*(u+2)^2*(2*u+1)^2 := by
  unfold D
  ring

theorem zPos (u : ℝ) (hu : 1 ≤ u) : 0 < Z u := by
  have hp : 0 < u := by linarith
  have hd := denom u
  unfold Z
  positivity

theorem zMax (u : ℝ) : Z u ≤ 4/27 := by
  unfold Z
  have hd := denom u
  field_simp
  linarith [lrsGap u, show 0 ≤ (u-1)^2*(u+2)^2*(2*u+1)^2 by positivity]

theorem lrsValue : Z 1 = 4/27 := by norm_num [Z,D]

theorem eTrace (a b c : ℝ) (hs : a+b+c=1) (hq : a^2+b^2+c^2=1) :
    E a+E b+E c=0 := by unfold E; linarith

theorem ePair (a b c : ℝ) (hs : a+b+c=1) (hq : a^2+b^2+c^2=1) :
    E a = -b*c := by
  unfold E
  linear_combination ((1-a+b+c)/2)*hs - hq/2

theorem eMoment (a b c : ℝ) (hs : a+b+c=1) (hq : a^2+b^2+c^2=1) :
    a*E a = -(a*b*c) := by rw [ePair a b c hs hq]; ring

theorem eNorm (a b c z : ℝ) (hs : a+b+c=1)
    (ha : a*E a=z) (hb : b*E b=z) (hc : c*E c=z) :
    E a^2+E b^2+E c^2=2*z := by
  unfold E at *
  linear_combination (1-a)*ha + (1-b)*hb + (1-c)*hc - z*hs

theorem eCube (a b c : ℝ) (he : a+b+c=0) :
    a^3+b^3+c^3=3*a*b*c := by
  linear_combination (a^2+b^2+c^2-a*b-b*c-c*a)*he

theorem cubicInvariant (a b c : ℝ) :
    -16*(3*(-b*c)*(-c*a)*(-a*b))=F3 (-(a*b*c)) := by unfold F3; ring

theorem quadraticInvariant (z : ℝ) : 8*(2*z)=16*z := by ring

theorem quarticInvariant (z : ℝ) : (16*z)^2=F4 z := by unfold F4; ring

theorem electricDual (a b c : ℝ) : (16*(a*0+b*0+c*0))^2=0 := by ring

theorem dualVariation (d : ℝ) : 2*(0:ℝ)*d=0 := by ring

theorem cubicMoment (a b c x y w z : ℝ) (hs : a+b+c=1) (he : x+y+w=0)
    (ha : a*x=z) (hb : b*y=z) (hc : c*w=z) :
    -48*(a*(x^2-2*z/3)+b*(y^2-2*z/3)+c*(w^2-2*z/3))=32*z := by
  linear_combination -48*x*ha - 48*y*hb - 48*w*hc + 32*z*hs - 48*z*he

theorem quarticMoment (a b c x y w z : ℝ)
    (ha : a*x=z) (hb : b*y=z) (hc : c*w=z) :
    512*z*(a*x+b*y+c*w)=1536*z^2 := by
  linear_combination 512*z*ha + 512*z*hb + 512*z*hc

def lapse (k f m : ℝ) := ((k+1)*f-k*m/2)/2
def expansion (k f r : ℝ) := (r+(k-2)*f/4)/(1-k)

theorem cubicLapse (z : ℝ) : lapse 4 (F3 z) (32*z)=R3 z := by
  unfold lapse F3 R3
  ring

theorem quarticLapse (z : ℝ) : lapse 6 (F4 z) (1536*z^2)=R4 z := by
  unfold lapse F4 R4
  ring

theorem cubicExpansion (z : ℝ) : expansion 4 (F3 z) (R3 z)=G3 z := by
  unfold expansion F3 R3 G3
  ring

theorem quarticExpansion (z : ℝ) : expansion 6 (F4 z) (R4 z)=G4 z := by
  unfold expansion F4 R4 G4
  ring

theorem cubicNegative (z : ℝ) (hz : 0 < z) (hm : z ≤ 4/27) : R3 z < 0 := by
  exact mul_neg_of_neg_of_pos (by nlinarith) (by linarith)

theorem quarticNegative (z : ℝ) (hz : 0 < z) : R4 z < 0 := by
  unfold R4
  exact mul_neg_of_neg_of_pos (by norm_num) (by positivity)

theorem cubicGrowth (z : ℝ) (hz : 0 < z) (hm : z ≤ 4/27) : 0 < G3 z := by
  have : 0 < 2-9*z := by linarith
  unfold G3
  positivity

theorem quarticGrowth (z : ℝ) (hz : 0 < z) : 0 < G4 z := by
  unfold G4
  positivity

theorem allCubic (u : ℝ) (hu : 1 ≤ u) : R3 (Z u)<0 ∧ 0<G3 (Z u) := by
  exact ⟨cubicNegative _ (zPos u hu) (zMax u), cubicGrowth _ (zPos u hu) (zMax u)⟩

theorem allQuartic (u : ℝ) (hu : 1 ≤ u) : R4 (Z u)<0 ∧ 0<G4 (Z u) := by
  exact ⟨quarticNegative _ (zPos u hu), quarticGrowth _ (zPos u hu)⟩

theorem causalDensity (u c d : ℝ) (hu : 1 ≤ u) (hc : 0 < c) : c*R4 (Z u)+d*0<0 := by
  simpa using mul_neg_of_pos_of_neg hc (allQuartic u hu).1

theorem flatResponse : R3 0=0 ∧ R4 0=0 ∧ G3 0=0 ∧ G4 0=0 := by
  norm_num [R3,R4,G3,G4]

theorem radial (g dotH rho : ℝ) (hc : g-dotH=rho) : 2*(dotH-g) = -2*rho := by linarith

theorem outward (rho : ℝ) (hr : rho<0) : 0 < -2*rho := by linarith

theorem discriminant (u : ℝ) : 2*(D u)^2=(u^2-1)^2+(-u*(u+2))^2+(2*u+1)^2 := by
  unfold D
  ring

theorem tangentSum (u : ℝ) : u^2-1-u*(u+2)+(2*u+1)=0 := by ring

theorem tangentOrthogonal (u : ℝ) :
    (u^2-1)*(-u)-u*(u+2)*(u+1)+(2*u+1)*u*(u+1)=0 := by ring

theorem angularPos (u : ℝ) (hu : 1 < u) : 0 < B u := by
  have hp : 0 < u := by linarith
  have hd := denom u
  have hm : 0 < u-1 := by linarith
  unfold B
  positivity

theorem lrsTangent : B 1=0 := by norm_num [B]

theorem angularRatio (u : ℝ) : 3*(-256*B u) = -32*(24*B u) := by ring

theorem balance (a b t u : ℝ) (ht : 0 < t) (hu : 1 < u) :
    a/t^4*(24*B u)+b/t^6*(-256*B u)=0 ↔ 3*a*t^2=32*b := by
  have h : B u ≠ 0 := (angularPos u hu).ne'
  field_simp
  rw [mul_zero, mul_eq_zero, or_iff_right h]
  constructor <;> intro he <;> linarith

theorem volumePower (m : ℝ) : 2-2*m = -(2*m-2) := by ring

theorem wallWeight (a b c k x y z : ℝ) (h : x+y+z=1) :
    2*(a-k/2)*x+2*(b-k/2)*y+2*(c-k/2)*z=2*(a*x+b*y+c*z)-k := by
  linear_combination -k*h

theorem singleWall (m p : ℝ) : 2*(2*m)*p-(2*m-2)=4*m*p-2*m+2 := by ring

theorem electricWall (x : ℝ) : (x^2/3)^2+2*(-x^2/6)^2=x^4/6 := by ring

theorem pureCubicWall (x : ℝ) :
    -16*((x^2/3)^3+2*(-x^2/6)^3)= -4*x^6/9 := by ring

theorem pureQuarticWall (x : ℝ) : (8*(x^4/6))^2=16*x^8/9 := by ring

theorem coneGrowth (k p n : ℝ) (hk : 0 < k) (hp : p < 0) (hn : 0 ≤ n) :
    2*n*p-k<0 := by nlinarith [mul_nonpos_of_nonneg_of_nonpos hn hp.le]

theorem grReflectionSum (a b c : ℝ) (h : a+b+c=1) :
    -a+(b+2*a)+(c+2*a)=1+2*a := by linarith

theorem grReflectionNorm (a b c : ℝ) (hs : a+b+c=1) (hq : a^2+b^2+c^2=1) :
    (-a)^2+(b+2*a)^2+(c+2*a)^2=(1+2*a)^2 := by
  linear_combination 4*a*hs+hq

def pressure (k f p m pm : ℝ) :=
  (f+k*((1/2-2*p)*m+pm/2)-k*(k-1)*m/2)/2
def source (k f p m pm : ℝ) := pressure k f p m pm + (k-2)*f/4
def response (k f p m pm g : ℝ) := (p*g-source k f p m pm)/k
def m3 (p : ℝ) := -48*((E p)^2-2*(p*E p)/3)
def m4 (p : ℝ) := 512*(p*E p)*E p
def h3 (p : ℝ) := response 4 (F3 (p*E p)) p (m3 p) (32*(p*E p)) (G3 (p*E p))
def h4 (p : ℝ) := response 6 (F4 (p*E p)) p (m4 p) (1536*(p*E p)^2) (G4 (p*E p))
def H (p : ℝ) := 9*p^4+27*p^2+8*p-12
def L (p : ℝ) := 9*p^4-12*p^3-9*p^2+4

theorem cubicDirection (p : ℝ) : h3 p = 4*(p*E p)*H p/3 := by
  unfold h3 response source pressure F3 G3 m3 E H
  ring

theorem quarticDirection (p : ℝ) :
    h4 p = 64*(p*E p)*E p*(3*p^2+5*p+40)/5 := by
  unfold h4 response source pressure F4 G4 m4 E
  ring

theorem cubicNormalized (p : ℝ) :
    h3 p-p*G3 (p*E p) = -4*(p*E p)*L p := by
  rw [cubicDirection]
  unfold E G3 H L
  ring

theorem quarticNormalized (p : ℝ) :
    h4 p-p*G4 (p*E p) = 64*(p*E p)*E p*(8+p-3*p^2) := by
  rw [quarticDirection]
  unfold E G4
  ring

theorem quarticDirectionSign (p : ℝ) (hp : -1 ≤ p) (hp' : p < 1) (hn : p ≠ 0) :
    0 < p*h4 p := by
  rw [quarticDirection]
  have ha : 0 < 3*p^2+5*p+40 := by nlinarith
  have hb : 0 < p*E p := by
    rw [E, ← mul_assoc, ← sq]
    exact mul_pos (sq_pos_of_ne_zero hn) (by linarith)
  convert (show 0 < 64*(p*E p)^2*(3*p^2+5*p+40)/5 by positivity) using 1
  ring

theorem quarticNormalSign (p : ℝ) (hp : -1 ≤ p) (hp' : p < 1) (hn : p ≠ 0) :
    0 < p*(h4 p-p*G4 (p*E p)) := by
  rw [quarticNormalized]
  have ha : 0 < 8+p-3*p^2 := by nlinarith
  have hb : 0 < p*E p := by
    rw [E, ← mul_assoc, ← sq]
    exact mul_pos (sq_pos_of_ne_zero hn) (by linarith)
  convert (show 0 < 64*(p*E p)^2*(8+p-3*p^2) by positivity) using 1
  ring

theorem Hstrict (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) : H a < H b := by
  have hb : 0 < b := by linarith
  have hh : 0 < (b-a)*(9*(b+a)*(b^2+a^2)+27*(a+b)+8) := by
    have : 0 < b-a := by linarith
    positivity
  unfold H
  linarith

theorem Hinterval : H (1/2)<0 ∧ 0<H (3/5) := by norm_num [H]

theorem Linterval : 0<L (1/2) ∧ L (3/5)<0 := by norm_num [L]

theorem Hroot : ∃! p : ℝ, p ∈ Set.Icc (0:ℝ) 1 ∧ H p=0 := by
  obtain ⟨p,hp,he⟩ := intermediate_value_Icc (show (0:ℝ) ≤ 1 by norm_num)
    (show ContinuousOn H (Set.Icc (0:ℝ) 1) by unfold H; fun_prop)
    (show (0:ℝ) ∈ Set.Icc (H 0) (H 1) by norm_num [H, Set.mem_Icc])
  refine ⟨p, ⟨hp,he⟩, ?_⟩
  rintro q ⟨hq,hqe⟩
  rcases lt_trichotomy q p with h|h|h
  · linarith [Hstrict q p hq.1 h]
  · exact h
  · linarith [Hstrict p q hp.1 h]

def proj (u a b c : ℝ) := ((u^2-1)*a-u*(u+2)*b+(2*u+1)*c)/2

theorem angularCubic (u : ℝ) :
    proj u (h3 (p₁ u)) (h3 (p₂ u)) (h3 (p₃ u)) = 24*B u := by
  have hd := (denom u).ne'
  simp only [proj,cubicDirection,H,E,p₁,p₂,p₃,B]
  field_simp
  unfold D
  ring

theorem angularQuartic (u : ℝ) :
    proj u (h4 (p₁ u)) (h4 (p₂ u)) (h4 (p₃ u)) = -256*B u := by
  have hd := (denom u).ne'
  simp only [proj,quarticDirection,E,p₁,p₂,p₃,B]
  field_simp
  unfold D
  ring

def W (t : ℝ) := 1280*t^5-3424*t^4+2560*t^3+528*t^2-1420*t+465
def WX (t : ℝ) :=
  -36864*(3072*t^8-10240*t^7+8128*t^6+6240*t^5-10692*t^4+2120*t^3+2032*t^2-540*t-109)
def WY (t : ℝ) :=
  147456*(t-1)^3*(t+1)*(768*t^4-1024*t^3-16*t^2+312*t-89)

theorem taubShell (a u : ℝ) :
    a*(1-a)+a*(u^2-a)+(1-a)*(u^2-a) = u^2-a^2 := by ring

theorem wallCancellation (t : ℝ) : WX t + WY t = 36864*W t := by
  unfold WX WY W
  ring

theorem turnValues : WX 0=4018176 ∧ WY 0=13123584 := by norm_num [WX,WY]

theorem turnSign (c d : ℝ) (hc : 0 < c) (hd : 0 < d) :
    0 < c*WX 0+d*WY 0 := by
  rw [turnValues.1, turnValues.2]
  positivity

theorem incomingSign (c d : ℝ) (hc : 0 < c) : c*WX (-1)+d*WY (-1)<0 := by
  norm_num [WX,WY]
  linarith

theorem outgoingSign (c d : ℝ) (hc : 0 < c) : c*WX 1+d*WY 1<0 := by
  norm_num [WX,WY]
  linarith

theorem twoCrossings (c d : ℝ) (hc : 0 < c) (hd : 0 < d) :
    (∃ t ∈ Set.Ioo (-1:ℝ) 0, c*WX t+d*WY t=0) ∧
    (∃ t ∈ Set.Ioo (0:ℝ) 1, c*WX t+d*WY t=0) := by
  let f : ℝ → ℝ := fun t => c*WX t+d*WY t
  have h : Continuous f := by unfold f WX WY; fun_prop
  have h1 : f (-1)<0 := incomingSign c d hc
  have h2 : 0<f 0 := turnSign c d hc hd
  have h3 : f 1<0 := outgoingSign c d hc
  obtain ⟨a,ha,ea⟩ := intermediate_value_Icc (show (-1:ℝ) ≤ 0 by norm_num)
    h.continuousOn (show (0:ℝ) ∈ Set.Icc (f (-1)) (f 0) from ⟨h1.le,h2.le⟩)
  obtain ⟨b,hb,eb⟩ := intermediate_value_Icc (show (0:ℝ) ≤ 1 by norm_num)
    (show ContinuousOn (fun t => -f t) _ from h.neg.continuousOn)
    (show (0:ℝ) ∈ Set.Icc (-(f 0)) (-(f 1)) from ⟨by linarith, by linarith⟩)
  change -f b=0 at eb
  refine ⟨⟨a, ⟨lt_of_le_of_ne ha.1 ?_,lt_of_le_of_ne ha.2 ?_⟩,ea⟩,
          ⟨b, ⟨lt_of_le_of_ne hb.1 ?_,lt_of_le_of_ne hb.2 ?_⟩,neg_eq_zero.mp eb⟩⟩
  all_goals intro he; subst_vars; linarith

theorem negativeTransform (x : ℝ) (hx : 0 < x) :
    (1+x)^5*W (-x/(1+x)) =
    -4851*x^5+1045*x^4+12194*x^3+10858*x^2+3745*x+465 := by
  unfold W
  field_simp
  ring

theorem middleTransform (x : ℝ) (hx : 0 < x) :
    (1+x)^5*W (x/(2*(1+x))) =
    33*x^5+307*x^4+1106*x^3+1942*x^2+1615*x+465 := by
  unfold W
  field_simp
  ring

theorem lastTransform (x : ℝ) (hx : 0 < x) :
    (1+x)^5*W ((1/2+x)/(1+x)) =
    -11*x^5-65*x^4-34*x^3-30*x^2+23*x+33 := by
  unfold W
  field_simp
  ring

theorem nextOrder (z : ℝ) :
    lapse 8 (48*z^2*16*z) (32*z*16*z+48*z^2*48*z) = -1024*z^2-1152*z^3 := by
  unfold lapse
  ring

end Weyl24
