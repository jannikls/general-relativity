import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.Polynomial.Basic
import Mathlib.Algebra.Polynomial.Eval.Degree
import Mathlib.Algebra.GCDMonoid.Basic
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace Ray
open Polynomial
-- The null frame has l,n,screen indices of weights 1,-1,0.
inductive Atom
| H | Psi1 | liJK | Psi2 | lnIJ | Psi3 | Psi4 | Dl | Di | Dn | transMom | optical
deriving DecidableEq
open Atom
def dim : Atom → ℤ
| Dl | Di | Dn | transMom | optical => 1
| _ => 2
def boost : Atom → ℤ
| H => 2
| Psi1 | liJK | Dl | optical => 1
| Psi3 | Dn => -1
| Psi4 => -2
| _ => 0
def gap (x : Atom) := dim x - boost x
def dims (l : List Atom) := (l.map dim).sum
def boosts (l : List Atom) := (l.map boost).sum
def cost (l : List Atom) := (l.map gap).sum

theorem atomWeight (x : Atom) : 0 ≤ gap x := by cases x <;> decide

theorem atomEquality (x : Atom) : gap x = 0 ↔ x = H ∨ x = Dl ∨ x = optical := by
  cases x <;> decide

theorem costFormula (l : List Atom) : cost l = dims l - boosts l := by
  induction l with
  | nil => simp [cost, dims, boosts]
  | cons x l ih =>
    unfold cost dims boosts at *
    simp only [List.map_cons, List.sum_cons, gap] at *
    omega

theorem costBound (l : List Atom) : 0 ≤ cost l := by
  induction l with
  | nil => simp [cost]
  | cons x l ih =>
    change 0 ≤ gap x + cost l
    exact add_nonneg (atomWeight x) ih

theorem costZero (l : List Atom) : cost l = 0 ↔ ∀ x ∈ l, x = H ∨ x = Dl ∨ x = optical := by
  induction l with
  | nil => simp [cost]
  | cons x l ih =>
    have h : cost (x :: l) = gap x + cost l := rfl
    rw [h, List.forall_mem_cons, ← ih, ← atomEquality]
    have := costBound l
    have := atomWeight x
    omega

theorem boostBound (l : List Atom) : boosts l ≤ dims l := by
  have := costBound l
  rw [costFormula] at this
  omega

theorem frameBudget (l : List Atom) (b c : ℤ)
    (hc : c = b + dims l) (hb : b = boosts l) : 2*b ≤ c := by
  have := boostBound l
  omega

theorem topAlphabet (l : List Atom) (b c : ℤ) (hc : c = b + dims l)
    (hb : b = boosts l) (he : c = 2*b) : ∀ x ∈ l, x = H ∨ x = Dl ∨ x = optical := by
  apply (costZero l).mp
  rw [costFormula]
  omega

theorem etaLoss (l : List Atom) (he : transMom ∈ l) : boosts l < dims l := by
  have h := boostBound l
  by_contra hn
  have z : cost l = 0 := by rw [costFormula]; omega
  have := (costZero l).mp z transMom he
  simp at this

theorem rationalEscape : dim Psi1 + dim Psi1 - (dim Psi2 + dim Dl) = 1 ∧
    boost Psi1 + boost Psi1 - (boost Psi2 + boost Dl) = 1 ∧ gap Psi1 > 0 := by decide

theorem missingInitialData (h u v : ℝ) (hne : u ≠ v) :
    (u^2+h-u^2 = v^2+h-v^2) ∧ u ≠ v := by exact ⟨by ring,hne⟩

-- Slopes for normal products and commutations, with any cost per hard power.
def cone (a c b : ℤ) := a*b ≤ c

theorem coneAdd (a c b e d : ℤ) (h : cone a c b) (g : cone a e d) :
    cone a (c+e) (b+d) := by unfold cone at *; rw [mul_add]; omega

theorem coneLoss (a c b j : ℤ) (ha : 0 ≤ a) (hj : 0 ≤ j) (h : cone a c b) :
    cone a c (b-j) := by
  unfold cone at *
  rw [mul_sub]
  have := mul_nonneg ha hj
  omega

theorem starLower (c b e d j : ℤ) (h : 2*b ≤ c) (g : 2*d ≤ e) (l : 0 < j) :
    2*(b+d-j) < c+e := by omega

theorem starTop (c b e d j : ℤ) (h : 2*b ≤ c) (g : 2*d ≤ e) (l : 0 ≤ j)
    (t : 2*(b+d-j) = c+e) : j = 0 ∧ c = 2*b ∧ e = 2*d := by omega

theorem starTopFour (c b e d j : ℤ) (h : 4*b ≤ c) (g : 4*d ≤ e) (l : 0 ≤ j)
    (t : 4*(b+d-j) = c+e) : j = 0 ∧ c = 4*b ∧ e = 4*d := by omega

theorem adjointLoss (c b j : ℤ) (h : 2*b ≤ c) (l : j ≥ 1) :
    2*(b-j) < c := by omega

theorem grLoss (c b r : ℤ) (h : 2*b ≤ c) (g : r ≤ -1) :
    2*(b+r) < c := by omega

theorem commutedTransport (c b : ℤ) (h : 2*b ≤ c) : 2*((b+1)-1) ≤ c := by omega

theorem evenCost (a : ℤ) (hp : 0 < 2*a) : 2 ≤ 2*a := by omega

theorem improvedCost (a : ℤ) (hp : 0 < 2*a) (h : 2*a ≠ 2) : 4 ≤ 2*a := by omega

theorem sourceCone (b c : ℤ) (h : b ≤ 1) (g : 2 ≤ c) : 2*b ≤ c := by omega

theorem improvedSource (b c : ℤ) (h : b ≤ 1) (g : 0 ≤ c) (l : b = 1 → 4 ≤ c) :
    4*b ≤ c := by omega

theorem recursion (b d c e : ℤ) (h : 2*b ≤ c) (g : d ≤ 1) (l : 2 ≤ e) :
    2*(b+d) ≤ c+e := by omega

theorem equalitySource (b d c e : ℤ) (h : 2*b ≤ c) (g : d ≤ 1) (l : 2 ≤ e)
    (t : 2*(b+d) = c+e) : e = 2 ∧ d = 1 ∧ 2*b = c := by omega

theorem generatorShift (b c : ℤ) (h : 2*b ≤ c+2) :
    2*(b-1) ≤ c := by omega

theorem scalingIdentity (b r : ℕ) (u k : ℝ) :
    u^(2*b+r)*k^b = (u^2*k)^b*u^r := by rw [pow_add, pow_mul, mul_pow]; ring

theorem scalingFixed (b r : ℕ) (u k s : ℝ) (h : u^2*k = s) :
    u^(2*b+r)*k^b = s^b*u^r := by rw [scalingIdentity,h]

theorem extraWeight (b r : ℕ) (s : ℝ) (h : 0 < r) : s^b*(0:ℝ)^r = 0 := by
  rw [zero_pow (by omega : r ≠ 0), mul_zero]

theorem truncation (c b B : ℤ) (h : b ≤ B) (g : c = 2*b) : c ≤ 2*B := by omega

theorem diagonalSupport {V : Type} [Zero V] (f : ℕ → ℕ → V) (B : ℕ)
    (h : ∀ c b, B < b → f c b = 0) : ∀ i > B, f (2*i) i = 0 := by
  intro i hi
  exact h _ _ hi

theorem noUniformBound : ¬ ∃ B : ℕ, ∀ n : ℕ, n ≤ B := by
  rintro ⟨B,h⟩
  have := h (B+1)
  omega

theorem tiltSurvives (a b : ℤ) (hb : b = 1) (ha : a = 2) :
    a - 2*b = 0 := by omega

-- Commutativity in the longitudinal associated graded does not force transverse commutativity.
theorem productCommutator {R : Type} [Ring R] (p a b : R) :
    p*(a*b)-(a*b)*p = (p*a-a*p)*b+a*(p*b-b*p) := by noncomm_ring

theorem inverseCommutator {R : Type} [Ring R] (p a b : R) (u : a*b = 1) (v : b*a = 1) :
    p*b-b*p = -(b*(p*a-a*p)*b) := by
  rw [mul_sub, sub_mul, ← mul_assoc b a p, v, one_mul, ← mul_assoc b p a, mul_assoc (b*p), u, mul_one]
  abel

theorem skewResidual {R : Type} [Ring R] (p a : R) (h : p*a-a*p = 1) :
    (p*p)*a-a*(p*p) = p+p := by
  calc
    _ = p*(p*a-a*p)+(p*a-a*p)*p := by noncomm_ring
    _ = _ := by rw [h,mul_one,one_mul]

theorem conjugatedScalar {R : Type} [Ring R] (a b z : R)
    (h : a*b = 1) (c : a*z = z*a) : a*z*b = z := by rw [c,mul_assoc,h,mul_one]

-- Parity and rotation on the two-dimensional screen.
theorem quarterScreen (x y : ℝ) :
    (!![0,-1;1,0] : Matrix (Fin 2) (Fin 2) ℝ) * !![x,y;y,-x] * !![0,1;-1,0] =
    -!![x,y;y,-x] := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two]

theorem quarterConjugation {R : Type} [Ring R] (a : R) :
    (-1:R)*a*(-1) = a := by simp

theorem quarterOdd {V : Type} [AddCommGroup V] [Module ℝ V] (b : V → ℝ)
    (h : ∀ x, b (-x) = b x) (g : ∀ c : ℝ, ∀ x, b (c • x) = c*b x) (x : V) :
    b x = 0 := by
  have t := g (-1) x
  rw [neg_one_smul,h] at t
  linarith

theorem chargeParity (i j m : ℤ) (h : 2*(i-j) = 4*m) : ∃ n, i+j = 2*n := by
  exact ⟨m+j,by omega⟩

theorem oddImpossible (i j m n : ℤ) (h : 2*(i-j) = 4*m) (g : i+j = 2*n+1) :
    False := by omega

theorem mixedCharges (i j : ℤ) (h : i+j = 1) : 2*(i-j) ≠ 0 ∧
    2*(i-j) ≠ 4 ∧ 2*(i-j) ≠ -4 := by omega

theorem rationalParity (p q : ℤ) (h : p-q = 1) : p%2 ≠ q%2 := by omega

theorem evenLoophole : ∃ b : ℝ → ℝ, (∀ x, b (-x) = b x) ∧ b 1 ≠ 0 :=
  ⟨fun x => x^2,fun x => by ring,by norm_num⟩

theorem positiveScaleLoophole (x : ℝ) : |(-x)| = |x| ∧ |(1:ℝ)| ≠ 0 :=
  ⟨abs_neg _,by norm_num⟩

theorem nonadditive : (1+2:ℚ)^2/(1+1) ≠ 1^2/1+2^2/1 := by norm_num

theorem traceWeight (p q d : ℕ) (h : 2*(p+q)+d = 2) (g : 0 < p+q) :
    p ≠ q ∧ d = 0 := by omega

theorem neutralCharge (p q : ℤ) (h : 2*(p-q) = 0) : p=q := by omega

theorem traceDiagonal (a b : ℝ) (h : a=b) (g : a+b=0) : a=0 ∧ b=0 := by
  constructor <;> linarith

theorem affinePositive (a b : ℝ) (h : ∀ x : ℝ, 0 ≤ a*x+b) : a = 0 := by
  by_contra hn
  have q := h ((-1-b)/a)
  rw [mul_div_cancel₀ _ hn] at q
  linarith

-- Polynomial uniqueness and its hypotheses.
theorem positivePair (a b : ℝ) (h : a^2+b^2=0) : a=0 ∧ b=0 := by
  constructor <;> nlinarith [sq_nonneg a,sq_nonneg b]

theorem positiveRow (a b c d : ℝ) (h : a^2+b^2+c^2+d^2=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 := by
  obtain ⟨ha,hb⟩ := positivePair a b (by nlinarith [sq_nonneg c,sq_nonneg d])
  obtain ⟨hc,hd⟩ := positivePair c d (by nlinarith [sq_nonneg a,sq_nonneg b])
  exact ⟨ha,hb,hc,hd⟩

theorem boundedPolynomial (p : ℝ[X]) (h : ∀ x, (eval x p)^2 ≤ 1) : p.degree ≤ 0 := by
  by_contra hn
  have ht := Polynomial.abs_tendsto_atTop (lt_of_not_ge hn)
  obtain ⟨x,hx⟩ := (ht.eventually (Filter.eventually_gt_atTop (1:ℝ))).exists
  have g := h x
  rw [← sq_abs] at g
  nlinarith

theorem polynomialRow (p q r t : ℝ[X]) (h : p^2+q^2+r^2+t^2=1) :
    p.degree ≤ 0 ∧ q.degree ≤ 0 ∧ r.degree ≤ 0 ∧ t.degree ≤ 0 := by
  refine ⟨boundedPolynomial p ?_,boundedPolynomial q ?_,boundedPolynomial r ?_,boundedPolynomial t ?_⟩
  all_goals
    intro x
    have e := congrArg (Polynomial.eval x) h
    simp only [eval_add,eval_pow,eval_one] at e
    nlinarith [sq_nonneg (eval x p),sq_nonneg (eval x q),sq_nonneg (eval x r),sq_nonneg (eval x t)]

theorem positiveDegreeDrop (a b c d : ℕ) (hab : a ≤ b) (hc : c < a) (hd : d < a) :
    c+d < a+b := by omega

theorem constantDiagonal (a b : ℕ) (h : a+b=0) : a=0 ∧ b=0 := by omega

theorem compareFactors {R : Type} [Ring R] (p q r s a b : R)
    (h : p*q = r*s) (u : a*p=1) (v : q*b=1) : (a*r)*(s*b) = 1 := by
  rw [mul_assoc, ← mul_assoc r, ← h, ← mul_assoc, ← mul_assoc, u, one_mul, v]

theorem recoverFactor {R : Type} [Ring R] (p a r : R) (u : p*a=1) (h : a*r=1) :
    r=p := by calc
  r = (p*a)*r := by rw [u,one_mul]
  _ = p := by rw [mul_assoc,h,mul_one]

theorem detSlope {R : Type} [CommRing R] (a b c d s : R) :
    (1+s*a)*(1+s*d)-(s*b)*(s*c) = 1+s*(a+d)+s^2*(a*d-b*c) := by ring

theorem skewFirst (a b : ℝ) (t : a+b=0) (r : a=b) : a-b=0 ∧ a+b=0 :=
  ⟨by linarith,t⟩

theorem reflection {R : Type} [Ring R] (x : R) :
    (1+x)*(1-x)=1-x*x := by noncomm_ring

theorem variableNorm (a : ℝ) (h : a ≠ 0) : 1+a^2 ≠ 1 := by nlinarith [sq_pos_of_ne_zero h]

theorem rationalUnitary (s : ℝ) :
    (1-s^2)^2+(2*s)^2=(1+s^2)^2 := by ring

theorem cayleyDen (s : ℝ) : 0 < 1+s^2 := by positivity

theorem hiddenUnipotent (s : ℝ) : (1+s^2)*1-s*s=1 := by ring

theorem indefiniteCancellation (s : ℝ) : (1+s^2)^2-(s^2)^2-(2*s^2)=1 := by ring

-- Locality and operator algebra.
theorem reducedFraction {R : Type} [CommRing R] [IsDomain R] [DecompositionMonoid R]
    (p q u v w : R) (h : IsRelPrime q p) (e : u*q-p*v=w*q^2) : q ∣ v := by
  apply h.dvd_of_dvd_mul_left
  exact ⟨u-w*q,by linear_combination -e⟩

theorem derivativeTooSmall (a b : ℕ) (h : a ≤ b) (g : b < a) : False := by omega

theorem eulerArea (g u v w : ℝ) : g*w-u*v = (u*v+g*w)-2*u*v := by ring

theorem mixedPrimitive (g u y v m : ℝ) (h : u*y=m) :
    g*v = u*y+g*v-m := by linarith

theorem cubicPrimitive (g u y v m z : ℝ) (h : u*y=m) :
    g^2*v-2*u*z = (2*g*u*y+g^2*v)-2*(u*z+g*m) := by linear_combination -2*g*h

theorem areaReduction (g u v w : ℝ) :
    4*(g*(g*w-u*v)/2)-3*u^3 = 2*(2*g*u*v+g^2*w)-3*(u^3+2*g*u*v) := by ring

theorem areaSecond (g u v w : ℝ) :
    4*(v*(g*w-u*v)/2)+3*u*v^2 = u*v^2+2*g*v*w := by ring

theorem commutatorExact {R : Type} [Ring R] (a b c : R) (h : a*b=b*a) :
    (a*b-b*a)*c=0 := by rw [h, sub_self, zero_mul]

theorem nilEscape {R : Type} [Ring R] (p h q : R)
    (faith : q*h*p=0 → p=0) (adj : q*h=h*p) (nil : p*p=0) : p=0 := by
  apply faith
  rw [adj,mul_assoc,nil,mul_zero]

theorem antiNil {R : Type} [Ring R] (p h q : R)
    (faith : q*h*p=0 → p=0) (adj : q*h=-(h*p)) (nil : p*p=0) : p=0 := by
  apply faith
  rw [adj,neg_mul,mul_assoc,nil,mul_zero,neg_zero]

theorem conservedLeading {R : Type} [Ring R] (p h q t : R)
    (law : t+q*h+h*p=0) (lower : t=0) : q*h=-(h*p) := by
  rw [lower,zero_add] at law
  exact eq_neg_of_add_eq_zero_left law

theorem fluxContradiction (r C : ℕ) (h : ∀ m : ℕ, m*r ≤ m+C) : r ≤ 1 := by
  by_contra hn
  have t := Nat.mul_le_mul_left (C+1) (show 2 ≤ r by omega)
  have := h (C+1)
  omega

theorem oddValuation (j : ℤ) (h : j%2=1) : ∃ n, j+2*n = -1 := by
  exact ⟨-(j+1)/2,by omega⟩

theorem latticeShift (j i : ℤ) (h : j+2*i = -1) (k : ℤ) :
    (j+2*k ≤ -1 ↔ k ≤ i) := by omega

theorem splitGap (x : ℝ) (h : x+x=0) : x=0 := by linarith

-- Total cost, strict cuts and the limited weight range.
theorem wordBudget (a : ℕ) (l : List ℕ) (h : ∀ x ∈ l, a ≤ x) :
    a*l.length ≤ l.sum := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    have head := h x (by simp)
    have tail := ih (fun y hy => h y (by simp [hy]))
    simp only [List.length_cons,List.sum_cons,Nat.mul_add,Nat.mul_one]
    omega

theorem tripleMinimum (a b c : ℕ) (h : 4 ≤ a) (g : 4 ≤ b) (u : 4 ≤ c) :
    12 ≤ a+b+c := by omega

theorem exactTriple (a b c : ℕ) (h : 4 ≤ a) (g : 4 ≤ b) (u : 4 ≤ c)
    (t : a+b+c ≤ 12) : a=4 ∧ b=4 ∧ c=4 := by omega

theorem orderEight (d : ℤ) (h : 4*(d-1) ≤ 8-2) : d ≤ 2 := by omega

theorem orderTen (d : ℤ) (h : 4*(d-1) ≤ 10-2) : d ≤ 3 := by omega

theorem orderTwelve (d : ℤ) (h : 4*(d-1) ≤ 12-2) : d ≤ 3 := by omega

theorem orderFourteen (d : ℤ) (h : 4*(d-1) ≤ 14-2) : d ≤ 4 := by omega

theorem orderSixteen (d : ℤ) (h : 4*(d-1) ≤ 16-2) : d ≤ 4 := by omega

theorem strictCut (d w : ℤ) : 4*(d-1) > w-2 ↔ d ≥ (w-2)/4+2 := by omega

theorem gapContact (d n : ℤ) (h : d-1 ≤ n-2) : d ≤ n-1 := by omega

theorem degreeVolume (a b : ℕ) (h : a ≤ 14) (g : b ≤ 4) : a+b ≤ 18 := by omega

theorem sixBlind (d : ℤ) (h : d-1 ≤ 6-2) (g : 18 ≤ d) : False := by omega

theorem weightSeventyTwo : 2*6+4*15=72 := by decide

theorem baseCount : 3+3+10+24=40 := by decide

theorem throughFourteen : (3+7+19+31=60) ∧ (3+7+19+43=72) := by decide

theorem fiveCount : (4+4+20+36=64) ∧ (4+4+22+36=66) := by decide

theorem remainder : 22-20+(11-7)+6=12 := by decide

-- Differential row module. The right connection cancels without commuting coefficients.
theorem prolongRow {R : Type} [Ring R] (T T' U C B : R) :
    (T'*U+T*(C*U+U*B))-(T*U)*B = (T'+T*C)*U := by noncomm_ring

theorem formalGram {R : Type} [Ring R] (a b u v : R) (h : u*v=1) :
    (a*u)*(v*b)=a*b := by rw [mul_assoc, ← mul_assoc u,h,one_mul]

theorem gramEvolution {R : Type} [Ring R] (a c b x y : R) :
    (a*x+x*b)*y+x*(y*c-b*y) = a*(x*y)+(x*y)*c := by noncomm_ring

theorem differentialModule {R : Type} [Ring R] (a a' x x' b : R) :
    (a'*x+a*x')-(a*x)*b = a'*x+a*(x'-x*b) := by noncomm_ring

theorem traceDerivative {R : Type} [CommRing R] (a b c d e f g h p q r t : R) :
    (e*a+f*c+a*p+b*r)*d+a*(g*b+h*d+c*q+d*t)
    -(e*b+f*d+a*q+b*t)*c-b*(g*a+h*c+c*p+d*r)
    = (e+h+p+t)*(a*d-b*c) := by ring

theorem constantLogDerivative {R : Type} [CommRing R] [IsDomain R]
    (q a : R) (h : 0=q*a) (hn : q≠0) : a=0 :=
  (mul_eq_zero.mp h.symm).resolve_left hn

theorem primitivePair (v w : ℤ) (hv : v ≤ 0) (hw : w ≤ 0) (h : 0 ≤ v+w) :
    v=0 ∧ w=0 := by omega

theorem fullMinor {R : Type} [CommRing R] (a b c d e f g h : R) :
    (a*e+b*g)*(c*f+d*h)-(a*f+b*h)*(c*e+d*g) =
      (a*d-b*c)*(e*h-f*g) := by ring

theorem screenRecovery {R : Type} [Ring R] (w a x y : R) (h : w=1+a*x)
    (d : a*x=y) : w-y=1 := by rw [h,d]; abel

theorem orderTwoTransport {R : Type} [Ring R] (a b : R) :
    2*(a*b)-(a*b+b*a)=a*b-b*a := by noncomm_ring

theorem stationaryPole (m j : ℤ) (hm : j ≤ 2*m) : j < 2*m+1 := by omega

theorem noPositivePrimitive (x y t : ℝ) (hne : x ≠ 0 ∨ y ≠ 0) (ht : t ≠ 0) :
    t*(x^2+y^2) ≠ 0 := by
  apply mul_ne_zero ht
  intro h
  obtain ⟨hx,hy⟩ := positivePair _ _ h
  rcases hne with g|g
  · exact g hx
  · exact g hy

theorem fluxAdjoint {R : Type} [Ring R] (a b x y j k : R)
    (h : a-b= -k) :
    (x*a*y-x*j)-(x*b*y+j*y) = -(x*k*y+x*j+j*y) := by
  have hc : a=b-k := by rw [sub_eq_iff_eq_add] at h; rw [h]; abel
  rw [hc]; noncomm_ring

theorem timeDependentDefect {R : Type} [Ring R] (a k : R)
    (h : a-a = -k) : k=0 := by simpa using h.symm

theorem grLatticeTest (j : ℤ) (h : 2*j ≤ 0) : j ≤ 0 := by omega

theorem fixedOffset (c m : ℤ) (hm : c < m) : m+c < 2*m := by omega

-- Limits of actual individual monomials. No exchange of a limit and an infinite sum.
open Filter Topology
theorem scaledPath (b r : ℕ) (u k : ℕ → ℝ) (s : ℝ)
    (hu : Tendsto u atTop (𝓝 0)) (hs : ∀ i, u i ^ 2 * k i = s) :
    Tendsto (fun i => (u i)^(2*b+r) * (k i)^b) atTop (𝓝 (s^b * (0:ℝ)^r)) := by
  have he : (fun i => (u i)^(2*b+r) * (k i)^b) = fun i => s^b * u i^r := by
    funext i
    exact scalingFixed b r (u i) (k i) s (hs i)
  rw [he]
  exact tendsto_const_nhds.mul (hu.pow r)

theorem pathLoss (b r : ℕ) (u k : ℕ → ℝ) (s : ℝ)
    (hu : Tendsto u atTop (𝓝 0)) (hs : ∀ i, u i ^ 2 * k i = s) (hr : 0 < r) :
    Tendsto (fun i => (u i)^(2*b+r) * (k i)^b) atTop (𝓝 0) := by
  simpa only [extraWeight b r s hr] using scaledPath b r u k s hu hs

theorem pathTop (b : ℕ) (u k : ℕ → ℝ) (s : ℝ)
    (hu : Tendsto u atTop (𝓝 0)) (hs : ∀ i, u i ^ 2 * k i = s) :
    Tendsto (fun i => (u i)^(2*b) * (k i)^b) atTop (𝓝 (s^b)) := by
  simpa using scaledPath b 0 u k s hu hs

theorem normalizedUnitRow (p q r t : ℝ[X]) (h : p^2+q^2+r^2+t^2=1)
    (hp : eval 0 p = 1) (hq : eval 0 q = 0) (hr : eval 0 r = 0) (ht : eval 0 t = 0) :
    p=1 ∧ q=0 ∧ r=0 ∧ t=0 := by
  obtain ⟨a,b,c,d⟩ := polynomialRow p q r t h
  refine ⟨?_,?_,?_,?_⟩
  · simpa only [coeff_zero_eq_eval_zero,hp,map_one] using eq_C_of_degree_le_zero a
  · simpa only [coeff_zero_eq_eval_zero,hq,map_zero] using eq_C_of_degree_le_zero b
  · simpa only [coeff_zero_eq_eval_zero,hr,map_zero] using eq_C_of_degree_le_zero c
  · simpa only [coeff_zero_eq_eval_zero,ht,map_zero] using eq_C_of_degree_le_zero d

-- Every positive increase in generator order can be charged to an earlier scale index.
theorem inductiveCost (a : ℕ) (v : ℕ → ℕ) (base : v 0 = 0)
    (step : ∀ n, 0 < n → v n = 0 ∨ ∃ i < n, i+a ≤ n ∧ v n ≤ v i + 1) :
    ∀ n, a*v n ≤ n := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    by_cases hn : n=0
    · simp [hn,base]
    rcases step n (by omega) with hz|⟨j,hj,hc,hv⟩
    · simp [hz]
    have lower := ih j hj
    have mul := Nat.mul_le_mul_left a hv
    rw [Nat.mul_add,Nat.mul_one] at mul
    omega

theorem noCostTwo (v : ℕ → ℕ) (base : v 0 = 0)
    (step : ∀ n, 0 < n → v n = 0 ∨ ∃ i < n, i+4 ≤ n ∧ v n ≤ v i + 1) :
    v 2 = 0 ∧ v 8 ≤ 2 ∧ v 10 ≤ 2 ∧ v 12 ≤ 3 := by
  have h := inductiveCost 4 v base step
  have h2 := h 2
  have h8 := h 8
  have h10 := h 10
  have h12 := h 12
  omega

theorem inverseSupport (a : ℤ) (c b : List ℤ) (h : c.length=b.length)
    (g : ∀ i : Fin c.length, a*c[i] ≤ b[i.val]'(by rw [← h]; exact i.isLt)) :
    a*c.sum ≤ b.sum := by
  induction c generalizing b with
  | nil =>
    cases b with
    | nil => simp
    | cons => simp at h
  | cons x xs ih =>
    cases b with
    | nil => simp at h
    | cons y ys =>
      have he : xs.length=ys.length := by simpa using h
      have hh : a*x ≤ y := g ⟨0,by simp⟩
      have ht := ih ys he (fun i => g ⟨i.val+1,by simp⟩)
      simp only [List.sum_cons,mul_add]
      exact add_le_add hh ht
end Ray
