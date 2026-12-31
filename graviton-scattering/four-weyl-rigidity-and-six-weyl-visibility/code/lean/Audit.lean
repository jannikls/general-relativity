import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace WeylAudit
open Polynomial Matrix

-- Arithmetic and filtered algebra behind the energy argument.
theorem orders (a b c d : ℕ) (u : a ≤ b) (v : b ≤ c) (w : c ≤ d)
    (s : 2*a + 2*b + 2*c + 2*d = 4) :
    a = 0 ∧ b = 0 ∧ ((c = 0 ∧ d = 2) ∨ (c = 1 ∧ d = 1)) := by omega

theorem badBlock (i j k : ℤ) (hi : i = 0) (hj : j = 0)
    (hk : k ≤ i + j - 1) : k < 0 := by omega

theorem goodBlock (i j k : ℤ) (hi : 0 ≤ i ∧ i ≤ 1) (hj : 0 ≤ j ∧ j ≤ 1)
    (hk : k ≤ i+j-1) : k ≤ 1 ∧ (i = 0 → k ≤ 0) := by omega

theorem overOrder (r s : ℤ) (hr : 0 < r) (hs : -1 < s) : 4 < 4 + r*(1+s) := by
  have := mul_pos hr (show 0 < 1+s by omega)
  omega

theorem positiveSquare (x y : ℚ) (hx : 0 < x) (h : x*y^2 = 0) : y = 0 := by
  by_contra hn; exact (mul_ne_zero hx.ne' (pow_ne_zero 2 hn)) h

theorem lastPower {R : Type} [Ring R] (p h q : R)
    (faithful : q * h * p = 0 → p = 0) (adj : q*h = -(h*p)) (nil : p*p = 0) : p = 0 := by
  apply faithful
  rw [adj, neg_mul, mul_assoc, nil, mul_zero, neg_zero]

theorem unipotentPencil {R : Type} [Ring R] (a b : R) (h : (1-a)*b = 1) :
    b = 1+a*b := by rw [sub_mul, one_mul] at h; exact sub_eq_iff_eq_add.mp h

theorem torsionStep {R : Type} [Ring R] (t x y d : R) (ht : ∀ a b, t*a = t*b → a=b)
    (h : t*x = (t*y)*d) : x = y*d := by apply ht; rwa [← mul_assoc]

theorem shearInverse {R : Type} [Ring R] (a : R) (ha : a*a=0) :
    (1-a)*(1+a)=1 ∧ (1+a)*(1-a)=1 := by
  constructor <;> simp [sub_mul, add_mul, ha, mul_sub, mul_add]

theorem basisCount (z q : ℕ) (hz : z = 2) (hq : q = 2) :
    z + 2*q = 6 ∧ 2*z + q = 6 := by omega

theorem growth (D : ℕ → ℕ) (h0 : D 0 = 0)
    (rec : ∀ j, 0 < j → ∃ t, t < j ∧ D j ≤ D t + 1) (j : ℕ) : D j ≤ j := by
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    by_cases hj : 0 < j
    · obtain ⟨t, ht, h⟩ := rec j hj
      have := ih t ht
      omega
    · have : j = 0 := by omega
      simp [this,h0]

theorem growthCut (n d : ℤ) (h : d - 1 ≤ n - 2) : d ≤ n - 1 := by omega

-- Hard-line shifts and the oscillator calculation.
theorem spinorShift (x y s t k : ℚ) : x*(s-k*t)+(y+k*x)*t = x*s+y*t := by ring

theorem pairingInvariant (a b c d k : ℚ) : a*(d+k*b)-b*(c+k*a) = a*d-b*c := by ring

theorem mixedShift (r : ℕ) : 4 ≤ r+2*(1+1) := by omega

theorem fourFloor (a b : ℕ) (h : 4 ≤ 2*a+3*b) : 4 ≤ 2*(a+b) := by omega

theorem fourImpossible (d : ℕ) (lo : 4 ≤ d) (hi : d ≤ 4-1) : False := by omega

theorem allSameCasimir (n r : ℚ) :
    (n-2)*(4*n+4*r)+((4*n+2*r)^2+(2*r)^2)/2-16*n =
      12*n*(n-2)+(12*n-8)*r+4*r^2 := by ring

theorem pairGap (n r : ℚ) (hn : 4 ≤ n) (hr : 0 ≤ r) :
    6*n*(n-1) < 12*n*(n-2)+(12*n-8)*r+4*r^2 := by
  nlinarith [mul_nonneg (show 0 ≤ 12*n-8 by linarith) hr,
    mul_pos (show 0 < n by linarith) (show 0 < n-3 by linarith)]

theorem pairSpin (s : ℕ) (h : s ≤ 3) (even : 2 ∣ s) : s*(s+1) ≤ 6 := by
  have : s = 0 ∨ s = 2 := by omega
  rcases this with h|h <;> simp [h]

theorem antisymCancel (a : ℚ) (h : a = -a) : a = 0 := by linarith

theorem fifthFloor (r : ℕ) (h : 3*(r+1) ≤ 4+r) : r = 0 := by omega

theorem stationaryKernel {K : Type} [Field K] (Q : Matrix (Fin 4) (Fin 4) K)
    (v : Fin 4 → K) (hv : v ≠ 0) (h : Q *ᵥ v = 0) : Q.det = 0 :=
  Matrix.exists_mulVec_eq_zero_iff.mp ⟨v,hv,h⟩

theorem noPole {K : Type} [Field K] [CharZero K] (p q : K[X])
    (cop : IsCoprime p q) (ne : q ≠ 0) (eq : derivative p*q = p*derivative q) :
    q.natDegree = 0 ∧ p.natDegree = 0 := by
  have dv : q ∣ derivative q :=
    cop.symm.dvd_of_dvd_mul_left ⟨derivative p, by rw [← eq, mul_comm]⟩
  have z : derivative q = 0 := by
    by_contra nz
    have pos : q.natDegree ≠ 0 := fun h => nz (derivative_of_natDegree_zero h)
    exact (not_le.mpr (natDegree_derivative_lt pos)) (natDegree_le_of_dvd dv nz)
  rw [z,mul_zero] at eq
  exact ⟨Polynomial.derivative_eq_zero.mp z,
         Polynomial.derivative_eq_zero.mp ((mul_eq_zero.mp eq).resolve_right ne)⟩

-- Operator area, reality, positivity, BCH.
theorem skewPair {K : Type} [CommRing K] (A B : Matrix (Fin 2) (Fin 2) K)
    (a : Aᵀ=A) (b : Bᵀ=B) : (A*B-B*A)ᵀ = -(A*B-B*A) := by
  rw [transpose_sub,transpose_mul,transpose_mul,a,b,neg_sub]

theorem evenFrequency {R : Type} [Ring R] (A B w : R) :
    (A-w^2*B)*(A-(-w)^2*B) - (A-(-w)^2*B)*(A-w^2*B) = 0 := by rw [neg_sq,sub_self]

theorem conjugateCancel {R : Type} [Ring R] (u v a b : R) (h : v*u=1) :
    (u*a*v)*(u*b*v) = u*(a*b)*v := by simp only [← mul_assoc]; rw [mul_assoc (u*a) v u,h,mul_one]

theorem nested {R : Type} [Ring R] (x y : R) :
    x*(x*y-y*x)-(x*y-y*x)*x=x*x*y-2*(x*y*x)+y*x*x := by noncomm_ring

theorem silent (g h dg dh dm : ℚ) (e : h*dg=dm) :
    g*dh-h*dg = dg*h+g*dh-2*dm := by rw [← e]; ring

theorem cubicFirst (g h dg dh m dm : ℚ) (e : h*dg=dm) :
    g*(g*dh-h*dg)/2-3*dg*m/2=(2*g*dg*h+g^2*dh-3*(dg*m+g*dm))/2 := by rw [← e]; ring

theorem cubicSecond (g h dg dh : ℚ) :
    h*(g*dh-h*dg)/2+3*h^2*dg/4=(dg*h^2+2*g*h*dh)/4 := by ring

theorem bchFactor : (1:ℚ)/6 - 1/2 = -1/3 := by norm_num

theorem toyDet (r : ℚ) : (1+r)*(1-r+r^2)-r^3 = 1 := by ring

theorem toyPositive (r : ℚ) : 0 < 1-r+r^2 := by nlinarith [sq_nonneg (2*r-1)]

theorem toyDirection (e u : ℚ) (he : e ≠ 0) (hu : u ≠ 0) :
    (e*u)^2/(e/u) = e*u^3 := by
  apply (div_eq_iff (div_ne_zero he hu)).mpr
  rw [← mul_div_assoc]
  apply (eq_div_iff hu).mpr
  ring

theorem affineJet (c s : ℚ) (h : ∀ t : ℚ, 0 ≤ c+s*t) : s=0 := by
  by_contra hs
  have H := h (-(c+1)/s)
  rw [mul_div_cancel₀ _ hs] at H
  linarith

theorem doubleCross (p q r a b c : ℚ)
    (h₁ : q*(p*b-q*a)-r*(r*a-p*c)=0)
    (h₂ : r*(q*c-r*b)-p*(p*b-q*a)=0)
    (h₃ : p*(r*a-p*c)-q*(q*c-r*b)=0) :
    q*c-r*b = 0 ∧ r*a-p*c = 0 ∧ p*b-q*a = 0 := by
  have z : (q*c-r*b)^2+(r*a-p*c)^2+(p*b-q*a)^2=0 := by
    linear_combination -a*h₁ - b*h₂ - c*h₃
  refine ⟨?_,?_,?_⟩ <;> nlinarith [sq_nonneg (q*c-r*b),sq_nonneg (r*a-p*c),sq_nonneg (p*b-q*a)]

theorem angular (J F : ℚ) (h : ∀ c s : ℚ, c^2+s^2=1 → J*c+F*s=J) : J=0 ∧ F=0 := by
  have a := h (-1) 0 (by norm_num)
  have b := h 0 1 (by norm_num)
  constructor <;> linarith

-- Dimension bookkeeping, including the negative degree tests.
theorem triple (a b c : ℕ) (ha : 1 ≤ a) (ab : a ≤ b) (bc : b ≤ c)
    (e : 2*a+2*b+2*c=8) : a=1 ∧ b=1 ∧ c=2 := by omega

theorem noLow (a b c : ℕ) (ha : 4 ≤ a) (hb : 4 ≤ b) (hc : 4 ≤ c) :
    8 < a+b+c := by omega

theorem linearMin (a δ : ℤ) (h : 2*a=3+δ) (hd : 0 ≤ δ) : 4 ≤ 2*a := by omega

theorem denominator (n δ J : ℤ) (hn : 1 ≤ n) (hd : 0 ≤ δ) (e : 1+J+2*n+δ=2) :
    J ≤ -1 := by omega

theorem sixTwelve (a b J δ : ℤ) (ha : 4 ≤ a) (hb : 4 ≤ b) (hd : 0 ≤ δ)
    (e : a+b+5+J+δ=10) : J ≤ -3 := by omega

theorem sixFourteen (a b J δ : ℤ) (ha : 4 ≤ a) (hb : 4 ≤ b) (hd : 0 ≤ δ)
    (e : a+b+5+J+δ=12) : J ≤ -1 := by omega

theorem quartic (a b c d : ℤ) (ha : 4 ≤ a) (hb : 4 ≤ b) (hc : 4 ≤ c) (hd : 4 ≤ d) :
    12 < a+b+c+d := by omega

theorem seven113 (a b J δ : ℤ) (ha : 4 ≤ a) (hb : 4 ≤ b) (hd : 0 ≤ δ)
    (e : a+b+7+J+δ=12) : J ≤ -3 := by omega

theorem seven122 (a J K δ : ℤ) (ha : 4 ≤ a) (hd : 0 ≤ δ)
    (e : a+10+J+K+δ=12) : J+K ≤ -2 := by omega

theorem pureWeight (n t J δ : ℤ) (ht : 3 ≤ t) (hd : 0 ≤ δ)
    (e : t+2*(n-2)+J+δ=2*n-2) : J ≤ -1 := by omega

theorem backgroundSplit (a b c : ℕ) (ha : 1 ≤ a) (ab : a ≤ b) (bc : b ≤ c)
    (e : a+b+c=5) : (a=1 ∧ b=1 ∧ c=3) ∨ (a=1 ∧ b=2 ∧ c=2) := by omega

theorem thresholds : 3+3+8+4 + (2+20) = 40 ∧ 40+4+2+2=48 ∧ 48+7+11+6=72 := by decide

theorem factorCount : Nat.choose 6 4 = 15 ∧ Nat.choose 4 2 = 6 := by decide

theorem hardDegree : Nat.choose 4 3 * 2 + Nat.choose 4 2 = 14 ∧ 14+4=18 := by decide

theorem totalWeight : 2*6+4*Nat.choose 6 4=72 := by decide

-- A closed rational crossing checked in the kernel.
abbrev V := ℤ × ℤ × ℤ × ℤ
def vol (a b c d : V) : ℤ :=
  let (x,y,z,t) := a
  let (e,f,g,h) := b
  let (p,q,r,s) := c
  let (u,v,w,l) := d
  x*(f*(r*l-s*w)-g*(q*l-s*v)+h*(q*w-r*v))-
  y*(e*(r*l-s*w)-g*(p*l-s*u)+h*(p*w-r*u))+
  z*(e*(q*l-s*v)-f*(p*l-s*u)+h*(p*v-q*u))-
  t*(e*(q*w-r*v)-f*(p*w-r*u)+g*(p*v-q*u))
def nullQ (v : V) : Prop := v.1*v.2.2.2=v.2.1*v.2.2.1
def H : V := (-8,23,0,0)
def K : V := (4,-26,2,-13)
def A : V := (1,1,1,1)
def B : V := (4,-2,-2,1)
def C : V := (1,3,3,9)
def D : V := (-2,1,-4,2)
def six (a b c d e f : V) : ℤ :=
  vol a b c d * vol a b c e * vol a b c f * vol a b d e * vol a b d f *
  vol a b e f * vol a c d e * vol a c d f * vol a c e f * vol a d e f *
  vol b c d e * vol b c d f * vol b c e f * vol b d e f * vol c d e f

theorem nullWitness : nullQ H ∧ nullQ K ∧ nullQ A ∧ nullQ B ∧ nullQ C ∧ nullQ D := by
  unfold nullQ
  decide

theorem conservedWitness : H+K+A+B+C+D = (0,0,0,0) := by decide

theorem softWitness : vol A B C D = -210 := by decide

theorem stationarySoft (a b c d e f g h i j k l : ℤ) :
    vol (a,b,b,c) (d,e,e,f) (g,h,h,i) (j,k,k,l) = 0 := by
  simp only [vol]
  ring

theorem fullWitness : six H K A B C D = 14947574057792078298461958843283506462720000000 := by
  set_option maxRecDepth 8000 in decide

theorem crossingVisible : six H K A B C D * 2116520 ≠ 0 := by rw [fullWitness]; norm_num

-- Determinant of the two chiral 2x2 blocks and three scalar blocks for a fixed soft quadruple.
theorem fixedSeven :
    (388710*182016 - 11376*14705760 : ℤ) * 4802 * 91699776 * 1593188352 *
      (178841641844736*46203015398400 - 47537163878400*554512644581376) =
      1225675962215011642398453951732685233046189624916547993600000 := by decide

theorem fixedLeading :
    (1170001969063431475073478952111570944000000:ℤ)^5 *
      (-84964704249647093815904718065384665645056000000)^2 *
      1225675962215011642398453951732685233046189624916547993600000 ≠ 0 := by decide

end WeylAudit
