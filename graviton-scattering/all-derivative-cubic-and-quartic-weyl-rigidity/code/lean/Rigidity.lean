import Mathlib

/- Algebraic certificates for the degree and helicity identities. Operators are modeled by
   arbitrary rings where indicated. No assumptions on the field equations. -/
namespace Rigidity
set_option autoImplicit false
set_option maxHeartbeats 800000

section Index

-- change|q + n*(p-1) + c < n*p|q + n*(p-1) + c + 1 < n*p|0 0 1 1 (by norm_num)
theorem oreThreshold : ∀ q c n p : ℤ, q+c < n → q + n*(p-1) + c < n*p := by
  intros
  nlinarith

theorem leadingPower (p q n : ℕ) (h : q < n) :
    (q:ℤ)+n*((p:ℤ)-1) < (n:ℤ)*p := by
  nlinarith

theorem indexTelescopes (m n p c : ℤ) :
    ((m-c)-(n-c))+((n-c)-(p-c)) = m-p := by ring

-- change|s ≤ g|s < g|4 4 12 12 (by norm_num) (by norm_num)
theorem semicontinuity : ∀ s g u v : ℕ, s+u=g+v → v ≤ u → s ≤ g := by
  intros
  omega

theorem equalLength (s k q : ℕ) (h : s=k+q) : s=k ↔ q=0 := by omega

theorem sameShift (n m s g : ℤ) : (n*m-s)-(n*m-g)=g-s := by ring

theorem truncatedIndex (c t q k : ℕ) (h : c=t+q) (h' : k=t) : c=k+q := by omega

theorem eulerTorsion (f tors ker : ℕ) (h : ker=tors) : f+tors-ker=f := by omega

-- change|e-2*k|e-k|1 1 3 1 (by norm_num) (by norm_num)
theorem gaugeChange : ∀ e k a b : ℤ, a=e+2*b → 0 ≤ b → a-2*(k+b)=e-2*k := by
  intros
  omega

theorem chartDegree (e k : ℤ) (hk : k=4) : e-2*k=4 ↔ e=12 := by omega

-- change|p=4|p=5|4 4 4 (by norm_num) (by norm_num) rfl rfl
theorem ppSqueeze : ∀ s p g : ℕ, s ≤ p → p ≤ g → s=4 → g=4 → p=4 := by
  intros
  omega

theorem primitiveNotEveryPlane : (∃ x y : ℚ, x*y ≠ 0) ∧ (∀ y : ℚ, 0*y=0) := by
  exact ⟨⟨1,1,by norm_num⟩,fun _ => zero_mul _⟩

theorem intersectionLift {A : Type*} [AddCommGroup A] (T E : A →+ A)
    (comm : ∀ x, T (E x) = E (T x)) (inj : Function.Injective T)
    (x y z : A) (hy : T z = y) (h : T x = E y) : x = E z := by
  apply inj
  rw [h,comm,hy]

theorem prolongation {A : Type*} [Ring A] (T P Q K D I : A)
    (h : T*P=Q*K) (hi : I*T=1) (hd : D*P=1) : D*I*Q*K=1 := by
  calc D*I*Q*K = D*I*(Q*K) := mul_assoc _ _ _
       _ = D*(I*T)*P := by rw [← h]; noncomm_ring
       _ = 1 := by rw [hi,mul_one,hd]

theorem splittingProjector {A : Type*} [Ring A] (L K : A) (h : L*K=1) :
    (1-K*L)*(1-K*L)=1-K*L := by
  have t : K*L*(K*L) = K*L := by rw [← mul_assoc, mul_assoc K L K,h,mul_one]
  rw [sub_mul,one_mul,mul_sub,mul_one,t]; abel

theorem killsGauge {A : Type*} [Ring A] (K L : A) (h : L*K=1) :
    (1-K*L)*K=0 := by rw [sub_mul,one_mul,mul_assoc,h,mul_one,sub_self]

theorem dualSplit {A : Type*} [Ring A] (L K E : A) (h : E*K=0) : E*(1-K*L)=E := by
  rw [mul_sub,mul_one,← mul_assoc,h,zero_mul,sub_zero]

theorem krylovStep (p i j r : ℤ) (hi : i+j ≤ p) (hr : r ≤ 0) :
    r - p + i + j ≤ 0 := by omega

theorem radicalElimination {A : Type*} [Ring A] (a b x y : A)
    (u : b*(1-a)=1) (h : x=y+a*x) : x=b*y := by
  have e : (1-a)*x=y := by rw [sub_mul,one_mul]; exact sub_eq_of_eq_add h
  rw [← e,← mul_assoc,u,one_mul]

theorem connectionBalanced {A : Type*} [Ring A] (w a x y : A) :
    w*(a*x)-((w*a-a*w)*x+a*y)=a*(w*x-y) := by noncomm_ring

theorem telescopeStep {A : Type*} [Ring A] (u v p : A) (n : ℕ) :
    u^(n+1)*p-p*v^(n+1)=u*(u^n*p-p*v^n)+(u*p-p*v)*v^n := by
  rw [pow_succ' u,pow_succ' v]; noncomm_ring

theorem commutatorDerivative {A : Type*} [Ring A] (w x y : A) :
    w*(x*y)-(x*y)*w=(w*x-x*w)*y+x*(w*y-y*w) := by noncomm_ring

theorem inverseDerivative {A : Type*} [Ring A] (w x y : A) (a : x*y=1) (b : y*x=1) :
    w*y-y*w= -y*(w*x-x*w)*y := by
  calc w*y-y*w = -(y*w)*(x*y)+(y*x)*(w*y) := by rw [a,b,mul_one,one_mul]; abel
       _ = _ := by noncomm_ring

end Index

section Energy

-- change|≤ -1|≤ -2|2 (by norm_num)
theorem enlargement : ∀ r : ℤ, 2 ≤ r → r-1-2*(r-1) ≤ -1 := by
  intros
  omega

theorem dualCross (r : ℤ) (h : 2 ≤ r) : -1-(r-1) < -1 := by omega

-- change|b ≤ -1|b < -1|0 (-1) (by norm_num)
theorem energyIntegral : ∀ a b : ℤ, max (2*a) (2*b+2) ≤ 1 → a ≤ 0 ∧ b ≤ -1 := by
  intro a b h
  rw [max_le_iff] at h
  omega

theorem mixedLower (a b : ℤ) : a+b < max (2*a) (2*b+2) := by
  rw [lt_max_iff]
  omega

theorem realDefinite (x y k : ℝ) (hk : k≠0) (h : x^2+k^2*y^2=0) :
    x=0 ∧ y=0 := by
  have hxy : x^2+(k*y)^2=0 := by rw [mul_pow]; exact h
  have hy : k*y=0 := by nlinarith [sq_nonneg x]
  rw [hy] at hxy
  exact ⟨by nlinarith, (mul_eq_zero.mp hy).resolve_left hk⟩

theorem indefiniteCancellation : ∃ a b : ℝ, a≠0 ∧ b≠0 ∧ a^2-b^2=0 := by
  exact ⟨1,1,by norm_num⟩

theorem latticeSandwich {α : Type*} (F G H : Set α) (h : F ⊆ G) (h' : G ⊆ H)
    (i : H ⊆ G) (j : G ⊆ F) : F=G ∧ H=G :=
  ⟨Set.Subset.antisymm h j,Set.Subset.antisymm i h'⟩

theorem valuationCharacterization (d : ℤ) : 2*d ≤ 0 ↔ d ≤ 0 := by omega

theorem canonicalByNorm {α : Type*} (f g : Set α) (d : α → ℤ)
    (hf : ∀ x, x ∈ f ↔ d x ≤ 0) (hg : ∀ x, x ∈ g ↔ d x ≤ 0) : f=g := by
  ext x
  exact (hf x).trans (hg x).symm

theorem basisFreedom : ∃ a b : ℚ, a≠b ∧ a^2=1 ∧ b^2=1 := by
  exact ⟨1,-1,by norm_num⟩

theorem scalingKills (j : ℕ) (hj : 0 < j) (c : ℝ) (h : (2:ℝ)^j*c=c) : c=0 := by
  have e : ((2:ℝ)^j-1)*c=0 := by linarith
  exact (mul_eq_zero.mp e).resolve_left (sub_ne_zero.mpr (ne_of_gt (one_lt_pow₀ (by norm_num) hj.ne')))

theorem splitGap (x k : ℝ) (hk : k≠0) (h : k*x-x*(-k)=0) : x=0 := by
  have p : k*x=0 := by linarith
  exact (mul_eq_zero.mp p).resolve_left hk


theorem boundedDifference (a b d : ℤ) (h : a ≤ max b d) (hb : b ≤ 0) (hd : d ≤ 0) : a ≤ 0 :=
  h.trans (max_le hb hd)

end Energy

section Ray

theorem frameInduction (d : ℕ → ℤ) (h0 : d 0 ≤ 0)
    (step : ∀ j, 0 < j → d j ≤ 0 ∨ ∃ i, 0 < i ∧ i ≤ j ∧ d j ≤ 1 + d (j-i)) :
    ∀ j, d j ≤ (j:ℤ) := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    rcases Nat.eq_zero_or_pos j with h|h
    · subst j; simpa using h0
    rcases step j h with h'|⟨i,hi,hij,b⟩
    · omega
    have := ih (j-i) (by omega)
    omega

-- change|≤ n+1|< n+1|2 1 1 (by norm_num) (by norm_num) (by norm_num)
theorem waveCeiling : ∀ n i d : ℕ, 0 < i → i ≤ n → d ≤ n-i → d+2 ≤ n+1 := by
  intros
  omega

theorem lowerProduct (n i j a b : ℕ) (h : i+j=n) (hi : 1 ≤ i) (ha : a ≤ 1)
    (hb : b ≤ j) : a+b ≤ n := by omega

theorem secondFrame {A : Type*} [Ring A] (G U W J K L M : A)
    (h : L+G*U=J+U*G) (h' : M+G*W+L*U=K+W*G+U*J) :
    M=K-(G*W-W*G)+U*J-(J+U*G-G*U)*U := by
  have e : J+U*G-G*U=L := sub_eq_of_eq_add h.symm
  rw [e]; rw [← sub_eq_zero]; rw [← sub_eq_zero] at h'
  convert h' using 1
  abel

theorem ricciChange {A : Type*} [Ring A] (G X : A) :
    (1+G*X)*G*(1+X*G)=G+2*(G*X*G)+G*X*G*X*G := by noncomm_ring

theorem doubleInsertion {A : Type*} [Ring A] (K V G X : A) :
    K+X*V-X*(G*V)=K+X*((1-G)*V) := by noncomm_ring

open Polynomial in
theorem noDarboux {F : Type*} [Field F] [CharZero F] (p : F[X])
    (h : p ∣ derivative p) : derivative p=0 := by
  by_cases z : p=0
  · simp [z]
  exact eq_zero_of_dvd_of_degree_lt h (degree_derivative_lt z)

open Polynomial in
theorem rayNonzero (a b : ℚ) (ha : a≠0) : C a*X+C b ≠ (0:ℚ[X]) := by
  intro h
  have t := congrArg (fun p : ℚ[X] => p.coeff 1) h
  simp at t
  exact ha t

open Polynomial in
theorem rayInjective (a b : ℚ) (ha : a≠0) (p q : ℚ[X])
    (h : (C a*X+C b)*p=(C a*X+C b)*q) : p=q :=
  mul_left_cancel₀ (rayNonzero a b ha) h

theorem transportDenominator {A : Type*} [CommRing A] (a b x y p : A)
    (h : b*x-a*y=b^2*p) : b ∣ a*y := by
  use x-b*p
  linear_combination -h

theorem subtractRay {A : Type*} [Ring A] (G X P : A) :
    ((P-(G*X-X*G))+(G*X-X*G))=P := sub_add_cancel _ _

-- change|= 4*(x*l+k*y+k*l)|= 4*(x*l+k*y-k*l)|0 0 1 1
theorem staticRay : ∀ x y k l : ℚ, 4*(x+k)*(y+l)-4*x*y = 4*(x*l+k*y+k*l) := by
  intros
  ring

theorem staticShell (y k l : ℚ) (h : l≠0) :
    (-k-k*y/l)*l+k*y+k*l=0 := by field_simp; ring

theorem notRayMultiple : ¬ ∃ f : ℚ → ℚ → ℚ → ℚ → ℚ,
    ∀ x y k l, k^3*l^3=(x*l+k*y+k*l)*f x y k l := by
  rintro ⟨f,h⟩
  have a := h (-1) 0 1 1
  norm_num at a

-- change|a ≥ 2*n|a > 2*n|4 0 2 0 (by norm_num)
theorem boostWeight : ∀ a b n m : ℕ, a=b+2*n+m → a ≥ 2*n := by
  intros
  omega

-- change|= 2*n+m|= 2*n+m+1|5 1 2 0 (by norm_num)
theorem onShellPower : ∀ a b n m : ℕ, a=b+2*n+m → a-b = 2*n+m := by
  intros
  omega

-- change|2*n > n+1|2*n > n+2|2 (by norm_num)
theorem strictClash : ∀ n : ℕ, 2 ≤ n → 2*n > n+1 := by
  intros
  omega

theorem simultaneousBounds (n d : ℕ) (ha : 2*n ≤ d) (hb : d ≤ n+1) : n ≤ 1 := by omega

theorem boostExclusion (a b n m c : ℕ) (hn : 2 ≤ n) (h : a=b+2*n+m)
    (u : a-b+c ≤ n+1) : False := by omega

theorem firstOrderBoundary (a b c m : ℕ) (h : a=b+2+m) (u : a+b+c ≤ 2) :
    a=2 ∧ b=0 ∧ m=0 ∧ c=0 := by omega

theorem staticNoninjective : ∃ f : ℚ → ℚ, f 0=0 ∧ f 1≠0 := by
  exact ⟨id,rfl,by norm_num⟩

end Ray


section Symbols

open Polynomial

theorem finiteFlat (p : ℝ[X]) (h : (1+X*p).natDegree=0) : p=0 := by
  by_contra hp
  have t := natDegree_X_mul hp
  rw [natDegree_add_eq_right_of_natDegree_lt (by rw [natDegree_one,t]; omega),t] at h
  omega

theorem bothFlat (p q : ℝ[X]) (h : 5*(1+X*p).natDegree+(1+X*q).natDegree=0) :
    p=0 ∧ q=0 := by
  exact ⟨finiteFlat _ (by omega),finiteFlat _ (by omega)⟩

theorem waveDegree (r : ℕ) (u v : ℚ) (hv : v ≠ 0) :
    (C u * X^4+C v * X^(6+2*r) : ℚ[X]).natDegree=6+2*r := by
  have h := natDegree_C_mul_X_pow_le u 4
  rw [natDegree_add_eq_right_of_natDegree_lt, natDegree_C_mul_X_pow _ _ hv]
  rw [natDegree_C_mul_X_pow _ _ hv]
  omega

theorem frozenCount (p : ℚ[X]) (r : ℕ) :
    (X^4*(expand ℚ (2+2*r) p) : ℚ[X]).natDegree ≤ 4+p.natDegree*(2+2*r) := by
  apply natDegree_mul_le.trans
  rw [natDegree_X_pow,natDegree_expand]

-- change|14+10*r|14+8*r|1
theorem genericCubic : ∀ r : ℕ, 4+(2+2*r)*5=14+10*r := by
  intros
  ring

-- change|12+8*r|12+6*r|1
theorem nullCubic : ∀ r : ℕ, 4+(2+2*r)*4=12+8*r := by
  intros
  ring

-- change|6+2*r|4+2*r|0
theorem rankOne : ∀ r : ℕ, 4+(2+2*r)*1=6+2*r := by
  intros
  ring

-- change|16+12*r|16+10*r|1
theorem ricciFull : ∀ r : ℕ, 4+(2+2*r)*6=16+12*r := by
  intros
  ring

-- change|8+4*r|8+2*r|1
theorem ricciNull : ∀ r : ℕ, 4+(2+2*r)*2=8+4*r := by
  intros
  ring

theorem tunedAll (r : ℕ) : 4+(2+2*r)*0=4 := by simp

-- change|8+8*r|8+6*r|2
theorem gradientDegree : ∀ r : ℕ, 4+4*(1+2*r)=8+8*r := by
  intros
  ring

-- change|= -2|= -1|2
theorem zoomBalance : ∀ r : ℤ, 4+2*r-(6+2*r)= -2 := by
  intros
  ring

theorem zoomRemainder (m r : ℕ) (h : 2 ≤ m) : 6+2*r < m*(4+2*r) := by
  nlinarith

theorem arithmeticJumps (r : ℕ) : 4<8+8*r ∧ 4<6+2*r ∧ 4<12+8*r ∧ 4<14+10*r := by omega

-- change|= -x/3|= x/3|6 1 0 (by norm_num)
theorem placementDefect : ∀ x y z : ℚ, x-6*y+z/2=0 → 2*x/3-6*y+z/2 = -x/3 := by
  intros
  linarith

-- change|3/2*(2*x/3)|2*(2*x/3)|6 1 0 (by norm_num)
theorem placementRepair : ∀ x y z : ℚ, x-6*y+z/2=0 → 3/2*(2*x/3)-6*y+z/2=0 := by
  intros
  linarith

-- change|y/4|y/3|2 1
theorem boxSymmetry : ∀ x y : ℚ, (x+y)/2*(1/2)=x/4+y/4 := by
  intros
  ring

theorem tunedDerivative (a b c d : ℚ) (h : a=0) : b*a+c*d=c*d := by simp [h]

-- change|x^2+y^2|x^2-y^2|1 1 0 1
theorem rankOneSchur : ∀ g d x y : ℚ, (g+d*x*x)*(g+d*y*y)-d*x*y*(d*y*x)=g*(g+d*(x^2+y^2)) := by
  intros
  ring

theorem noncommSchur {A : Type*} [Ring A] (a b c d t : A) (h : t*a=1) :
    d-c*t*b+c*t*a*b=d-c*t*b+c*b := by rw [mul_assoc c t a,h,mul_one]

theorem determinantBlock (a b c : ℚ) (h : a+b+c=0) :
    (1+6*a)*(1+6*b)*(1+6*c)=1+36*(a*b+b*c+a*c)+216*a*b*c := by
  linear_combination 6*h

theorem tracefreeE2 (a b c : ℝ) (h : a+b+c=0) : a*b+b*c+c*a= -(a^2+b^2+c^2)/2 := by
  linear_combination (a+b+c)/2*h

theorem determinantE3 (a b c : ℝ) (h : a+b+c=0) : a^3+b^3+c^3=3*a*b*c := by
  linear_combination (a^2+b^2+c^2-a*b-b*c-a*c)*h

end Symbols

section Spin

theorem pairDot (x y z : ℚ) (a : x+y=0) (b : y+z=0) (c : z+x=0) :
    x=0 ∧ y=0 ∧ z=0 := by constructor <;> [linarith; constructor <;> linarith]

-- change|x=2|x=3|2 2 2 rfl rfl rfl
theorem cubicEdges : ∀ x y z : ℕ, x+y=4 → y+z=4 → z+x=4 → x=2 ∧ y=2 ∧ z=2 := by
  intros
  omega

theorem positiveBrackets (n m r : ℕ) (hr : 0 < r) : 0 < 2*n+r ∧ 0 < 2*m+r := by omega

theorem threeVanishing (a b : ℚ) (i j : ℕ) (hi : 0 < i) (hj : 0 < j) (h : a*b=0) :
    a^i*b^j=0 := by
  rcases mul_eq_zero.mp h with ha|hb
  · rw [ha,zero_pow hi.ne',zero_mul]
  · rw [hb,zero_pow hj.ne',mul_zero]

theorem graphOpposites (a b c d e f : ℤ) (h1 : a+b+c=a+d+e) (h2 : a+b+c=b+d+f)
    (h3 : a+b+c=c+e+f) : a=f ∧ b=e ∧ c=d := by omega

theorem graphMixed (a b c d e f r : ℤ) (h1 : a+b+c=r+8) (h2 : a+d+e=r+8)
    (h3 : b+d+f=r) (h4 : c+e+f=r) : a=f+8 ∧ b=e ∧ c=d := by omega

theorem graphSingle (a b c d e f r : ℤ) (h1 : a+b+c=r+6) (h2 : a+d+e=r+6)
    (h3 : b+d+f=r+6) (h4 : c+e+f=r-2) : a=f+4 ∧ b=e+4 ∧ d=c+4 := by omega

theorem symmetricLinear (a b c : ℝ)
    (h : ∀ s t u : ℝ, s+t+u=0 → a*s+b*t+c*u=a*s+b*u+c*t) :
    ∀ s t u : ℝ, s+t+u=0 → a*s+b*t+c*u=(a-b)*s := by
  have q := h 0 1 (-1) (by norm_num)
  have e : c=b := by linarith
  intro s t u r
  subst c
  linear_combination b*r

-- change|4*a*b|2*a*b|1 1
theorem ppProduct : ∀ a b : ℚ, (a+b)^2-(a-b)^2=4*a*b := by
  intros
  ring

-- change|= -576|= -288|1 1 1
theorem ppCoefficient : ∀ p k l : ℚ, (2*p)*(-72*p^3)*(4*k^3*l^3) = -576*p^4*k^3*l^3 := by
  intros
  ring

-- change|= -48|= -24|1 1
theorem flipCoefficient : ∀ p k : ℚ, 2*p*(-12*p)*(2*k^4) = -48*p^2*k^4 := by
  intros
  ring

-- change|= -96*x|= 96*x|(-2) 1 1 1 (by norm_num)
theorem plainContact : ∀ x y k l : ℚ, x*l+k*y+k*l=0 → 96*(k*l+k*y) = -96*x*l := by
  intros
  linarith

theorem twoRestrictions (a b : ℝ) (h : ∀ x y k l : ℝ, x*l+k*y+k*l=0 →
    k^2*l^2*(a*k*y+b*k*l)=0) : a=0 ∧ b=0 := by
  have p := h (-2) 1 1 1 (by norm_num)
  have q := h (-3) 2 1 1 (by norm_num)
  constructor <;> linarith

theorem realCubicObstruction (a c d : ℝ) (h : ∀ x y k l : ℝ, x*l+k*y+k*l=0 →
    k^2*l^2*(a*k*y+(-576*(c^2+d^2))*k*l)=0) : a=0 ∧ c=0 ∧ d=0 := by
  obtain ⟨b,e⟩ := twoRestrictions _ _ h
  exact ⟨b,by nlinarith [sq_nonneg d],by nlinarith [sq_nonneg c]⟩

theorem poleConsistency (x y k l : ℚ) (h : x*l+k*y+k*l=0) (hk : k≠0) (hy : y≠0) :
    -576*k^3*l^3-(-48*k^4)*(-48*l^4)/(4*k*y)=576*k^2*l^2*(k*l)*(x*l)/(k*y) := by
  have hx : x*l= -k*y-k*l := by linarith
  rw [hx]; field_simp; ring

-- change|= 2*t^2|= t^2|1
theorem blindSigma : ∀ t : ℚ, 0^2+t^2+(-t)^2 = 2*t^2 := by
  intros
  ring

theorem singleBlind (s t u : ℚ) (j : ℕ) (hs : s=0) (hj : 0 < j) : (s*t*u)^j=0 := by
  rw [hs,zero_mul,zero_mul,zero_pow hj.ne']

-- change|4 ≤ 2*(i+j)|5 ≤ 2*(i+j)|1 1 (by norm_num)
theorem chiralCross : ∀ i j : ℕ, 4 ≤ 2*i+3*j → 4 ≤ 2*(i+j) := by
  intros
  omega

theorem chiralDistinct (i j k l : ℕ) (w : 2*i+3*j=2*k+3*l) (g : 2*(i+j)=2*(k+l)) :
    i=k ∧ j=l := by omega

-- change|w-2*d|w-d|2 1 7 3 rfl rfl
theorem softPower : ∀ i j w d : ℕ, 2*i+3*j=w → i+j=d → j=w-2*d := by
  intros
  omega

theorem singleSpectrum (i j r : ℕ) (h : 2*i+3*j+2=r) (hr : r ≤ 4) :
    r=2 ∨ r=4 := by omega

theorem chiralLow (i j : ℕ) (h : 2*i+3*j=6) : (i=3 ∧ j=0) ∨ (i=0 ∧ j=2) := by omega

-- change|4*n > 8|4*n > 12|3 (by norm_num)
theorem pureBlind : ∀ n : ℕ, 3 ≤ n → 4*n > 8 := by
  intros
  omega

-- change|m ≤ r+4|m ≤ r+3|4 0 (by norm_num)
theorem necessarySlots : ∀ m r : ℕ, 2*(m-2) ≤ 4+2*r → m ≤ r+4 := by
  intros
  omega

theorem fiveBoundary (m : ℕ) (hm : 5 ≤ m) : 4 ≤ (m-2)+1 := by omega

end Spin


section Box

-- change|s^2-6*t*u|s^2-5*t*u|(-2) 1 1 (by norm_num)
theorem pairMultiplicities : ∀ s t u : ℚ, s+t+u=0 → t^2-4*t*u+u^2=s^2-6*t*u := by
  intro s t u h
  linear_combination (-s+t+u)*h

-- change|= -3*a|= -2*a|1
theorem vacuumNormalization : ∀ a : ℚ, -24*a/8 = -3*a := by
  intros
  ring

theorem boxCubic (a : ℝ) (h : -3*a=0) : a=0 := by linarith

-- change|^2/2|^2/3|0 1 (-1) (by norm_num)
theorem boxTwo : ∀ s t u : ℚ, s+t+u=0 → s^2*(s^2-6*t*u)+t^2*(t^2-6*s*u)+u^2*(u^2-6*s*t)=(s^2+t^2+u^2)^2/2 := by
  intro s t u h
  have x : u= -s-t := by linarith
  subst u
  ring

-- change|-7/2|-5/2|1 1 (-2) (by norm_num)
theorem boxThree : ∀ s t u : ℚ, s+t+u=0 → s^3*(s^2-6*t*u)+t^3*(t^2-6*s*u)+u^3*(u^2-6*s*t)= -7/2*(s^2+t^2+u^2)*s*t*u := by
  intro s t u h
  have x : u= -s-t := by linarith
  subst u
  ring

theorem boxEven (t : ℚ) (j : ℕ) (hj : 0 < j) :
    (0:ℚ)^(2*j)*(0^2-6*t*(-t))+t^(2*j)*t^2+(-t)^(2*j)*(-t)^2=2*t^(2*j+2) := by
  have z : (0:ℚ)^(2*j)=0 := zero_pow (by omega)
  have e : (-t)^(2*j)=t^(2*j) := by rw [pow_mul,pow_mul,neg_sq]
  rw [z,e,pow_add]; ring

-- change|≠ 10|≠ 11|5
theorem oddMismatch : ∀ j : ℤ, 2*j+1 ≠ 10 := by
  intros
  omega

theorem oddSlope (t : ℚ) (j : ℕ) :
    -((2*j+1:ℚ)+2)*(-t)^(2*j+2)+6*t^2*(t^(2*j)+(-t)^(2*j)) =
    (10-(2*j+1:ℚ))*t^(2*j+2) := by
  have e : (-t)^(2*j)=t^(2*j) := by rw [pow_mul,pow_mul,neg_sq]
  rw [pow_add,pow_add,e]; ring

theorem oddNonzero (t : ℚ) (ht : t≠0) (j : ℕ) :
    (10-(2*j+1:ℚ))*t^(2*j+2)≠0 := by
  apply mul_ne_zero _ (pow_ne_zero _ ht)
  apply sub_ne_zero.mpr
  have g : (10:ℕ)≠2*j+1 := by omega
  exact_mod_cast g

theorem channelScaling (s t u : ℚ) (r : ℕ) :
    s^r*(s^2-6*t*u)=s^(r+2)-6*s^r*t*u := by rw [pow_add]; ring

end Box

section Conformal

-- change|+6*n|+5*n|1 1 0 1 (by norm_num)
theorem actionDensity : ∀ w r b n : ℚ, w≠0 → w^4*((r-6*b/w)/w^2)=w^2*r+6*n-6*(w*b+n) := by
  intro w r b n h
  field_simp
  ring

-- change|9/8*(q|5/4*(q|1 0 0 1 0 0 0
theorem weightTen : ∀ y r l n m b q : ℚ, y^2*(r-6*l-6*n)-3/2*y*(b-6*m+8*n*y-4*l*y)+9/8*(q-8*y*m+16*y^2*n)=y^2*r-3/2*y*b+9/8*q := by
  intros
  ring

theorem weightTenUnique (a b : ℚ) (h : ∀ l n m : ℚ,
    (-6*l-6*n)+a*(-6*m+8*n-4*l)+b*(-8*m+16*n)=0) : a= -3/2 ∧ b=9/8 := by
  have p := h 1 0 0
  have q := h 0 0 1
  constructor <;> linarith

-- change|=1+(1-w)*c*i|=1+(1+w)*c*i|1 1 4
theorem inverseNumerator : ∀ c i w : ℚ, 1+c*i-w*c*i=1+(1-w)*c*i := by
  intros
  ring

theorem conformalEigen (c i w : ℝ) (h : 1+c*i≠0) :
    1-w*c*i/(1+c*i)=(1+(1-w)*c*i)/(1+c*i) := by field_simp; ring

theorem regularCriterion (c i w : ℝ) (h : 1+c*i≠0) :
    1-w*c*i/(1+c*i)≠0 ↔ 1+(1-w)*c*i≠0 := by
  rw [conformalEigen _ _ _ h,ne_eq,div_eq_zero_iff,or_iff_left h]

theorem singularExample : 1+(1:ℚ)/3 ≠ 0 ∧ 1+(1-4:ℚ)/3=0 := by norm_num

theorem nonUnitExample : 1-4*(1:ℚ)/(1+1)≠1 := by norm_num

theorem traceDerivative (w i s : ℝ) : -w*i*(s/2)=(-w*i/2)*s := by ring

theorem woodburyLeft {A : Type*} [Ring A] (g l b : A) (h : b*(1+l*g)=1) :
    (1-g*b*l)*(1+g*l)=1 := by
  calc (1-g*b*l)*(1+g*l) = 1+g*l-g*(b*(1+l*g))*l := by noncomm_ring
       _ = 1 := by rw [h,mul_one]; abel

theorem woodburyRight {A : Type*} [Ring A] (g l b : A) (h : (1+l*g)*b=1) :
    (1+g*l)*(1-g*b*l)=1 := by
  calc (1+g*l)*(1-g*b*l) = 1+g*l-g*((1+l*g)*b)*l := by noncomm_ring
       _ = 1 := by rw [h,mul_one]; abel

theorem topShear {A : Type*} [Ring A] (g l : A) (h : l*g=0) : (g*l)^2=0 := by
  rw [sq,← mul_assoc,mul_assoc g l g,h,mul_zero,zero_mul]

open Matrix in
theorem shearDet {ι : Type*} [Fintype ι] [DecidableEq ι] (g l : ι → ℚ) :
    (1+replicateCol Unit g * replicateRow Unit l).det=1+l ⬝ᵥ g :=
  det_one_add_replicateCol_mul_replicateRow _ _

open Matrix in
theorem congruenceDet {ι : Type*} [Fintype ι] [DecidableEq ι] (A U : Matrix ι ι ℚ) :
    (Uᵀ*A*U).det=U.det^2*A.det := by rw [det_mul,det_mul,det_transpose]; ring

-- change|2*(6*k-2)+2|2*(6*k-2)+1|1
theorem weightLadder : ∀ k : ℤ, 6*(2*k)-2=2*(6*k-2)+2 := by
  intros
  omega

theorem regularInverseSolutions {A : Type*} [Ring A] (D B e : A) (h : B*D=1) :
    D*e=0 ↔ e=0 := by
  constructor
  · intro p
    have q := congrArg (B*·) p
    simpa [← mul_assoc,h] using q
  · intro p; rw [p,mul_zero]

end Conformal


section Transport
open Polynomial

theorem frozenDegreeExact (p : ℚ[X]) (hp : p ≠ 0) (r : ℕ) :
    (X^4 * expand ℚ (2+2*r) p).natDegree=4+p.natDegree*(2+2*r) := by
  have hn : (0:ℕ)<2+2*r := by omega
  have h : expand ℚ (2+2*r) p ≠ 0 := by
    intro he
    apply hp
    apply expand_injective (R:=ℚ) hn
    rw [he,map_zero]
  rw [natDegree_mul (pow_ne_zero _ X_ne_zero) h, natDegree_X_pow,natDegree_expand]

theorem symbolSaturation {R M N P : Type*} [CommRing R] [AddCommGroup M] [Module R M]
    [AddCommGroup N] [Module R N] [AddCommGroup P] [Module R P]
    (K : P →ₗ[R] N) (E : N →ₗ[R] M) (d : R) (inj : Function.Injective (fun m : M => d • m))
    (comp : ∀ a, E (K a)=0)
    (lift : ∀ q x, E q = d • x → ∃ v y, q=K v + d • y)
    (q : N) (x : M) (eq : E q=d • x) : ∃ y, x=E y := by
  obtain ⟨v,y,e⟩ := lift q x eq
  refine ⟨y,inj ?_⟩
  rw [e,map_add,comp,zero_add,map_smul] at eq
  exact eq.symm

theorem ratioDescent {A : Type*} [CommRing A] (a b x y p u v : A)
    (h : b*x-a*y=b^2*p) (bez : u*a+v*b=1) : b ∣ y := by
  obtain ⟨r,hr⟩ := transportDenominator a b x y p h
  use u*r+v*y
  calc y = (u*a+v*b)*y := by rw [bez,one_mul]
       _ = u*(a*y)+v*b*y := by ring
       _ = b*(u*r+v*y) := by rw [hr]; ring

theorem boundedTransition {A : Type*} [Ring A] (U W K : A)
    (h : U=W+K) : U-W=K := by rw [h]; abel

theorem rayEliminatesConstant (r : ℤ) (c : ℚ) (hc : c≠0)
    (action : 1 < r → c=2*c) : r ≤ 1 := by
  by_contra! h
  apply hc
  linarith [action h]

theorem branchTransfer (h l z u v : ℤ) (eqn : h=l+z) (speed : z=1)
    (bound : l ≤ max u v) (low : u ≤ 2) (frame : v ≤ 2) : h ≤ 3 := by
  have := bound.trans (max_le low frame)
  omega

theorem transverseFloor (n j a : ℕ) (h : 2*n ≤ a) : 2*n ≤ a+j := by omega

theorem resonantShift (x y k l a b t : ℚ) (h : x*l+k*y+k*l=0) (dir : a*l+k*b=0) :
    (x+a*t)*l+k*(y+b*t)+k*l=0 := by linear_combination h+t*dir

theorem crossingLeading (s t u v : ℚ) (h : s+t+u=0) :
    s^2+(t+v)^2+(u-v)^2=s^2+t^2+u^2+2*(t-u)*v+2*v^2 ∧
    s*(t+v)*(u-v)=s*t*u+s*(u-t)*v-s*v^2 ∧ s+(t+v)+(u-v)=0 := by
  exact ⟨by ring,by ring,by linarith⟩

theorem nonzeroLeading (s t : ℝ) (i j : ℕ) (hs : s≠0) (ht : t≠0) :
    (2*t^2)^i*(-s*t^2)^j ≠ 0 := by
  exact mul_ne_zero (pow_ne_zero _ (mul_ne_zero (by norm_num) (pow_ne_zero _ ht)))
    (pow_ne_zero _ (mul_ne_zero (neg_ne_zero.mpr hs) (pow_ne_zero _ ht)))

end Transport


/-- Weighted conformal recurrence with denominators cleared, including at a zero of y. -/
theorem arbitraryWeight (w y r l n m b q : ℝ) :
    w^2*y^2*(r-6*l-6*n)-6*w*y*(b+(2-2*w)*m-w*y*l+w*(w-2)*y*n)+
      6*(w-1)*(q-2*w*y*m+w^2*y^2*n)
    = w^2*y^2*r-6*w*y*b+6*(w-1)*q := by ring

theorem ladderGrowth (j : ℕ) : 6*2^(j+1)-2=2*(6*2^j-2)+2 := by
  have hp : 0 < (2:ℕ)^j := by positivity
  rw [pow_succ]
  omega

theorem leadingMultiplier (w y c : ℝ) (hw : w≠0) (hy : y≠0) (hc : c≠0) :
    -6*w*y*c ≠ 0 := by exact mul_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) hw) hy) hc


section Gradient
open Matrix
/-- The normalized active block for a real cubic pp profile, in two pairs of fields. -/
def mixing (a b z : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![12*z*a, -12*z*b; -12*z*b, -12*z*a]

theorem mixingSquare (a b z : ℝ) :
    mixing a b z * mixing a b z =
    !![144*(a^2+b^2)*z^2, 0; 0, 144*(a^2+b^2)*z^2] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [mixing,Matrix.mul_apply,Fin.sum_univ_two] <;> ring

theorem gradientDeterminant (a b z : ℝ) :
    (Matrix.fromBlocks 1 (-(mixing a b z)) (mixing a b z) 1).det =
    (1+144*(a^2+b^2)*z^2)^2 := by
  rw [det_fromBlocks_one₁₁, mul_neg, sub_neg_eq_add, mixingSquare, Matrix.det_fin_two]
  simp
  ring

-- change|20736*(a^2+b^2)^2|20735*(a^2+b^2)^2|1 0 1
theorem gradientTop : ∀ a b z : ℚ, (1+144*(a^2+b^2)*z^2)^2=1+288*(a^2+b^2)*z^2+20736*(a^2+b^2)^2*z^4 := by
  intros
  ring

open Polynomial in
theorem gradientOrder (a b : ℝ) (r : ℕ) (h : a≠0 ∨ b≠0) :
    (X^4*(1+C (144*(a^2+b^2))*X^(2+4*r))^2 : ℝ[X]).natDegree=8+8*r := by
  have hc : 144*(a^2+b^2)≠0 := by rcases h with ha|hb <;> positivity
  have he : (1+C (144*(a^2+b^2))*X^(2+4*r) : ℝ[X]).natDegree=2+4*r := by
    rw [natDegree_add_eq_right_of_natDegree_lt, natDegree_C_mul_X_pow _ _ hc]
    rw [natDegree_one,natDegree_C_mul_X_pow _ _ hc]
    omega
  have hn := ne_zero_of_natDegree_gt (n:=0) (by rw [he]; omega)
  rw [natDegree_mul (pow_ne_zero _ X_ne_zero) (pow_ne_zero _ hn),natDegree_X_pow,natDegree_pow,he]
  omega

end Gradient
end Rigidity
