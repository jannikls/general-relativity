import Mathlib.Tactic
import Mathlib.Analysis.Calculus.MeanValue

namespace Gyro
noncomputable section
set_option maxHeartbeats 3000000

-- On u+v+w=0 take the differences R1-R3 and R2-R3. This is the induced map.
def torque (a b c d : ℝ) : Prop :=
  ∀ u v : ℝ, u * (a*u + b*v) + v * (c*u + d*v) = 0

-- MUT b = -c => b = c
theorem skew (a b c d : ℝ) (h : torque a b c d) :
    a = 0 ∧ d = 0 ∧ b = -c := by
  have x := h 1 0
  have y := h 0 1
  have z := h 1 1
  refine ⟨?_, ?_, ?_⟩ <;> linarith

def cyclic (a b c d t : ℝ) : Prop :=
  ∀ u v w : ℝ, u + v + w = 0 →
    c*u + d*v = 3*t*u ∧ -(a*u+b*v) = 3*t*v ∧
    a*u+b*v-(c*u+d*v) = 3*t*w

-- MUT ∃! t, cyclic a b c d t => ∃! t, cyclic a b c d (t^2)
theorem universal (a b c d : ℝ) (h : torque a b c d) :
    ∃! t, cyclic a b c d t := by
  obtain ⟨ha, hd, hb⟩ := skew a b c d h
  subst a
  subst d
  subst b
  refine ⟨c/3, ?_, ?_⟩
  · intro u v w hw
    rw [show w = -u-v by linarith]
    refine ⟨?_, ?_, ?_⟩ <;> ring
  · intro t ht
    have e := (ht 1 0 (-1) (by norm_num)).1
    linarith

-- MUT 3*t => 4*t
theorem common (t k u v w : ℝ) (h : u+v+w=0) :
    (k+t*(u-w))-(k+t*(v-u)) = 3*t*u := by
  linear_combination -t*h

-- MUT + v * => - v *
theorem work (A B C u v w : ℝ) :
    u * (C*v-B*w) + v * (A*w-C*u) + w * (B*u-A*v) = 0 := by
  ring

-- MUT (A+B+C) => (A-B+C)
theorem twoForm (A B C u v w : ℝ) (h : u+v+w=0) :
    (B*u-A*v)-(A*w-C*u) = (A+B+C)*u := by
  linear_combination -A*h

-- Exterior derivative in a coordinate 3-plane. P,Q,R denote the cyclic
-- second derivatives of a vector potential with commuting mixed partials.
-- MUT (R-P) => (R-P)+1
theorem noOneForm (t P Q R : ℝ) (h : t ≠ 0) :
    3*t ≠ (P-Q)+(Q-R)+(R-P) := by
  intro hx
  apply h
  linarith

-- MUT f 1 - => f 1 +
theorem lineIntegral (f : ℝ → ℝ) (a : ℝ) (h : ∀ x, HasDerivAt f a x) :
    f 1 - f 0 = a := by
  have g : ∀ x, HasDerivAt (fun y => f y - y*a) 0 x := by
    intro x
    simpa [Pi.sub_def] using (h x).sub ((hasDerivAt_id' x).mul_const a)
  have e := is_const_of_deriv_eq_zero
    (f := fun y => f y - y*a) (fun x => (g x).differentiableAt)
    (fun x => (g x).deriv) 1 0
  linarith

def potential (a b : ℝ) : Prop :=
  ∃ V : ℝ → ℝ → ℝ, (∀ x y, HasDerivAt (fun u => V u y) (a*y) x) ∧
    (∀ x y, HasDerivAt (V x) (b*x) y)

-- MUT (k+t*(v-u)) => (k+t*(u-w))
theorem obstruction (t k u v w : ℝ) (h : u+v+w=0) (nz : t*u ≠ 0) :
    ¬ potential (k+t*(u-w)) (k+t*(v-u)) := by
  rintro ⟨V,hx,hy⟩
  have e := lineIntegral (fun x => V x 0) _ (fun x => hx x 0)
  have f := lineIntegral (fun x => V x 1) _ (fun x => hx x 1)
  have g := lineIntegral (V 0) _ (hy 0)
  have j := lineIntegral (V 1) _ (hy 1)
  apply nz
  linarith [common t k u v w h]

def oddProd : ℕ → ℕ
  | 0 => 1
  | n+1 => (2*n+1)*oddProd n

def lam (a : ℕ) : ℚ := a * ((a:ℚ)+1)
def L (a : ℕ) : ℚ := lam a * (lam a-2)
def p (a : ℕ) : ℚ := (a.factorial:ℚ) / (oddProd a * (a:ℚ) * ((a:ℚ)-1))
def k (a b c : ℕ) := (a+b-c-1)/2
def valid (a b c : ℕ) : Prop :=
  2 ≤ a ∧ 2 ≤ b ∧ 2 ≤ c ∧ c < a+b ∧ b < a+c ∧ a < b+c ∧ (a+b+c)%2 = 1

def denom (a b c : ℕ) : ℚ :=
  ((k a b c).factorial : ℚ) * (k b c a).factorial * (k c a b).factorial *
    oddProd ((a+b+c+1)/2)
def mass (a b c : ℕ) : ℚ := p a*p b*p c / denom a b c
def signedL (bbb : Bool) (a b c : ℕ) : ℚ :=
  L a + L b + if bbb then L c else -L c
def tau (bbb : Bool) (a b c : ℕ) : ℚ := (2/3) * mass a b c * signedL bbb a b c

-- MUT = a ∧ => = a+1 ∧
theorem indices (a b c : ℕ) (h : valid a b c) :
    k a b c + k c a b + 1 = a ∧ k a b c + k b c a + 1 = b ∧
    k b c a + k c a b + 1 = c ∧ 2*((a+b+c+1)/2) = a+b+c+1 := by
  unfold valid at h
  unfold k
  omega

-- MUT 0 < oddProd n => 1 < oddProd n
theorem oddPos (n : ℕ) : 0 < oddProd n := by
  induction n with
  | zero => simp [oddProd]
  | succ n ih => rw [oddProd]; exact Nat.mul_pos (by omega) ih

-- MUT +2) := => +3) :=
theorem eigen (a : ℕ) :
    L a = ((a:ℚ)-1)*a*((a:ℚ)+1)*((a:ℚ)+2) := by
  unfold L lam
  ring

-- MUT 0 < L a => L a < 0
theorem signs (a : ℕ) (h : 2 ≤ a) : 0 < L a ∧ 0 < p a := by
  have ha : (2:ℚ) ≤ a := by exact_mod_cast h
  have h1 : (0:ℚ) < (a:ℚ)-1 := by linarith
  have h2 := oddPos a
  have h3 := Nat.factorial_pos a
  rw [eigen]
  unfold p
  constructor <;> positivity

-- MUT 0 < denom => denom a b c < 0 * denom
theorem denomPos (a b c : ℕ) : 0 < denom a b c := by
  unfold denom
  have h := oddPos ((a+b+c+1)/2)
  have ha := Nat.factorial_pos (k a b c)
  have hb := Nat.factorial_pos (k b c a)
  have hc := Nat.factorial_pos (k c a b)
  positivity

-- MUT 0 < mass a b c => mass a b c < 0
theorem positive (a b c : ℕ) (h : valid a b c) : 0 < mass a b c := by
  have pos := div_pos (mul_pos (mul_pos (signs a h.1).2 (signs b h.2.1).2)
    (signs c h.2.2.1).2) (denomPos a b c)
  unfold mass
  linarith

-- MUT 0 < tau true a b c => tau true a b c < 0
theorem magnetic (a b c : ℕ) (h : valid a b c) : 0 < tau true a b c := by
  have ha := (signs a h.1).1
  have hb := (signs b h.2.1).1
  have hc := (signs c h.2.2.1).1
  have hm := positive a b c h
  simp only [tau, signedL, ite_true]
  positivity

-- MUT L c < L a => L c > L a
theorem electric (a b c : ℕ) (h : valid a b c) :
    (0 < tau false a b c ↔ L c < L a + L b) ∧
    (tau false a b c = 0 ↔ L c = L a + L b) ∧
    (tau false a b c < 0 ↔ L a + L b < L c) := by
  have hp := mul_pos (show (0:ℚ) < 2/3 by norm_num) (positive a b c h)
  simp only [tau, signedL, Bool.false_eq_true, ite_false, mul_pos_iff_of_pos_left hp,
    mul_eq_zero, ne_of_gt hp, false_or]
  constructor
  · constructor <;> intro H <;> linarith
  · constructor
    · constructor <;> intro H <;> linarith
    · have hneg : (2/3)*mass a b c*(L a + L b + -L c) < (2/3)*mass a b c*0 ↔ L a + L b + -L c < 0 := mul_lt_mul_iff_right₀ hp
      rw [mul_zero] at hneg
      rw [hneg]
      constructor <;> intro H <;> linarith

-- MUT 2*p => 3*p
theorem cleared (a b c : ℕ) (typ : Bool) :
    3 * denom a b c * tau typ a b c =
    2*p a*p b*p c*signedL typ a b c := by
  have H := (denomPos a b c).ne'
  unfold tau mass
  field_simp

-- MUT (z-y) => (z+y)
theorem hessian (x y z P I J K : ℚ) (a : I+J = -y*P)
    (b : J+K = -z*P) (c : K+I = -x*P) :
    I+x*P/2 = (z-y)*P/2 := by
  linarith

-- MUT y-2 => y+2
theorem projection (y z : ℚ) (hz : z ≠ 0) (ht : z ≠ 2) :
    -(z-y)/(z*(z-2)) + 1/z = (y-2)/(z*(z-2)) := by
  have hn := sub_ne_zero.mpr ht
  field_simp
  ring

-- MUT -48 => -47
theorem eeb (a b c : ℕ) (u v w T : ℚ) (h : u+v+w=0) :
    32*mass a b c*T*((L a*v-L b*u) + (L c*u+L a*w)) =
    -48*tau false a b c*T*u := by
  simp only [tau, signedL, Bool.false_eq_true, ite_false]
  linear_combination (32*mass a b c*T*L a)*h

-- MUT -48 => -47
theorem bbb (a b c : ℕ) (u v w T : ℚ) (h : u+v+w=0) :
    -32*mass a b c*T*((L b*u-L a*v) - (L a*w-L c*u)) =
    -48*tau true a b c*T*u := by
  simp only [tau, signedL, ite_true]
  linear_combination (32*mass a b c*T*L a)*h

-- MUT = -16/4725 => = -16/4725+1
theorem valueE223 : tau false 2 2 3 = -16/4725 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 16/2835 => = 16/2835+1
theorem valueE232 : tau false 2 3 2 = 16/2835 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 16/2025 => = 16/2025+1
theorem valueB223 : tau true 2 2 3 = 16/2025 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = -16/496125 => = -16/496125+1
theorem valueE234 : tau false 2 3 4 = -16/496125 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 176/4465125 => = 176/4465125+1
theorem valueE243 : tau false 2 4 3 = 176/4465125 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 16/637875 => = 16/637875+1
theorem valueE333 : tau false 3 3 3 = 16/637875 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 16/212625 => = 16/212625+1
theorem valueB234 : tau true 2 3 4 = 16/212625 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = -608/3094331625 => = -608/3094331625+1
theorem valueE245 : tau false 2 4 5 = -608/3094331625 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 304/4465125 => = 304/4465125+1
theorem valueE342 : tau false 3 4 2 = 304/4465125 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 32/147349125 => = 32/147349125+1
theorem valueE254 : tau false 2 5 4 = 32/147349125 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 16/212625 => = 16/212625+1
theorem valueB333 : tau true 3 3 3 = 16/212625 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 2^n => = 3^n
theorem factorialSplit (n : ℕ) :
    (2*n).factorial = 2^n * n.factorial * oddProd n := by
  induction n with
  | zero => simp [oddProd]
  | succ n ih =>
    rw [show 2*(n+1) = (2*n+1)+1 by omega, Nat.factorial_succ,
      Nat.factorial_succ, ih, Nat.factorial_succ, oddProd, pow_succ]
    ring

-- MUT = (n+1) => = (n+2)
theorem amplitudeStep (n : ℕ) (h : 2 ≤ n) :
    p (n+1) * (2*(n:ℚ)+1)*((n:ℚ)+1) = (n+1)*((n:ℚ)-1)*p n := by
  have hn : (2:ℚ) ≤ n := by exact_mod_cast h
  have h₁ : (0:ℚ) < n := by linarith
  have h₂ : (0:ℚ) < (n:ℚ)-1 := by linarith
  have h₃ : (0:ℚ) < oddProd n := by exact_mod_cast oddPos n
  unfold p
  rw [Nat.factorial_succ, oddProd]
  push_cast
  rw [add_sub_cancel_right]
  field_simp

-- MUT = 2 * source => = 3 * source
theorem inverseMode (n : ℕ) (h : 2 ≤ n) (source : ℚ) :
    ∃! ψ : ℚ, L n * ψ = 2 * source := by
  have nz := (signs n h).1.ne'
  refine ⟨2*source/L n, ?_, ?_⟩
  · field_simp
  · intro y hy
    rw [eq_div_iff nz, mul_comm, hy]

-- MUT + (lam (n+1) => - (lam (n+1)
theorem dipoleIdentity (n : ℕ) :
    (lam n + 2 - lam (n+1)) * lam (n+1) + (lam (n+1) + 2 - lam n) * lam n = 0 := by
  unfold lam
  push_cast
  ring

-- MUT 16/9 => 16/8
theorem chargeSlope (q : ℚ) :
    4096/1575 + (q - 512/105)*(8/45 + (48/5)/6) = (16/9)*(q-256/75) := by
  ring

-- MUT 32/105 => 31/105
theorem komar : ((-1024/105 : ℚ) - 512/105)/48 = -32/105 := by
  norm_num

-- MUT = 0 := => = 1 :=
theorem ambiguity (a b c u v w : ℚ) (h : a+b+c=0) (g : u+v+w=0) :
    (b*u-a*v)-(a*w-c*u) = 0 := by
  linear_combination u*h-a*g

-- MUT = -1088/1327468267125 => = -1088/1327468267125+1
theorem valueE256 : tau false 2 5 6 = -1088/1327468267125 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = -128/51771262417875 => = -128/51771262417875+1
theorem valueE267 : tau false 2 6 7 = -128/51771262417875 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = -10624/1887839084067811875 => = -10624/1887839084067811875+1
theorem valueE278 : tau false 2 7 8 = -10624/1887839084067811875 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT = 43136/1887839084067811875 => = 43136/1887839084067811875+1
theorem valueB278 : tau true 2 7 8 = 43136/1887839084067811875 := by
  norm_num [tau,mass,p,denom,k,signedL,L,lam,oddProd,Nat.factorial]

-- MUT 0 < lam => 1 > lam
theorem lambdaPos (n : ℕ) (h : 2 ≤ n) : 0 < lam n := by
  have hn : (2:ℚ) ≤ n := by exact_mod_cast h
  unfold lam
  positivity

-- MUT = 4 * mass => = 5 * mass
theorem linearTransfer (a b c : ℕ) (h : valid a b c) :
    (-2 * lam a * p a) * (-2 * lam b * p b) * (L c * p c) /
    (lam a * lam b * L c * denom a b c) = 4 * mass a b c := by
  have ha := (lambdaPos a h.1).ne'
  have hb := (lambdaPos b h.2.1).ne'
  have hc := (signs c h.2.2.1).1.ne'
  have hd := (denomPos a b c).ne'
  unfold mass
  field_simp
  ring

-- The isotropic moment weight after assigning one of the c indices to epsilon.
-- MUT = 1 / denom => = 2 / denom
theorem moment (a b c : ℕ) (h : valid a b c) :
    ((c:ℚ) * (a-1).factorial * (b-1).factorial * (c-1).factorial) /
    ((a-1).factorial * ((b-1).factorial:ℚ) * c.factorial * denom a b c)
    = 1 / denom a b c := by
  have cp := h.2.2.1
  have hc : (0:ℚ) < c := by exact_mod_cast (show 0 < c by omega)
  have hc' : (c.factorial:ℚ) = c * ((c-1).factorial:ℚ) := by
    obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show c ≠ 0 by omega)
    simp [Nat.factorial_succ]
  have ha := Nat.factorial_pos (a-1)
  have hb := Nat.factorial_pos (b-1)
  have hf := Nat.factorial_pos (c-1)
  have hd := (denomPos a b c).ne'
  rw [hc']
  field_simp

-- MUT = -12 => = -13
theorem spinReduction (a b c : ℕ) (typ : Bool) (m T : ℚ) :
    -48*tau typ a b c*T*(m/4) = -12*tau typ a b c*m*T := by
  ring

-- MUT A+B+C => A+B-C
theorem contraction (A B C u v w : ℚ) (h : u+v+w=0) :
    (B*u-A*v)-(A*w-C*u) = (A+B+C)*u ∧
    (C*v-B*w)-(B*u-A*v) = (A+B+C)*v ∧
    (A*w-C*u)-(C*v-B*w) = (A+B+C)*w := by
  refine ⟨?_, ?_, ?_⟩
  · linear_combination -A*h
  · linear_combination -B*h
  · linear_combination -C*h

end
end Gyro
