import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

/- Finite algebra downstream from the differential identities in PROOF.md.
   A root allocation gives the number of copies of each linear factor in
   each quadratic. The scalar is absorbed in either factor. -/
namespace ExactCopy
variable {K : Type*} [Field K]

theorem allocationIII (a b : ℕ) (h : a+b=3) (ha : a≤2) (hb : b≤2) :
    (a=1 ∧ b=2) ∨ (a=2 ∧ b=1) := by omega

theorem allocationII (a b : ℕ) (h : a+b=2) :
    (a=0 ∧ b=2) ∨ (a=1 ∧ b=1) ∨ (a=2 ∧ b=0) := by omega

theorem allocationN (a b : ℕ) (h : a+b=4) (ha : a≤2) (hb : b≤2) :
    a=2 ∧ b=2 := by omega

theorem allocationI (b c d : ℕ) (h : 1+b+c+d=2) :
    (b=1 ∧ c=0 ∧ d=0) ∨ (b=0 ∧ c=1 ∧ d=0) ∨ (b=0 ∧ c=0 ∧ d=1) := by omega

theorem noSquareIII (a : ℕ) : a+a ≠ 3 := by omega

theorem tripleProduct (x y b t : K) :
    x^2 * (x*(b*y+t*x)) = b*x^3*y+t*x^4 := by ring

theorem normalRotation (p q a : K) (hp : p ≠ 0) :
    q + p*a = 0 ↔ a = -q/p := by
  rw [eq_div_iff hp]
  constructor <;> intro H <;> linear_combination H

theorem rotationUnique (p q a b : K) (hp : p ≠ 0)
    (h : q+p*a=0) (g : q+p*b=0) : a=b :=
  ((normalRotation p q a hp).mp h).trans ((normalRotation p q b hp).mp g).symm

theorem tripleCoeffs (a b c d e f : K)
    (h0 : a*d=0) (h1 : a*e+b*d=0) (h2 : a*f+b*e+c*d=0)
    (h3 : b*f+c*e ≠ 0) (h4 : c*f=0) :
    (a=0 ∧ b=0 ∧ d=0 ∧ f=0 ∧ c*e ≠ 0) ∨
    (a=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ b*f ≠ 0) := by
  rcases mul_eq_zero.mp h4 with hc|hf
  · subst c
    simp only [zero_mul, add_zero] at h2 h3
    have hb : b ≠ 0 := left_ne_zero_of_mul h3
    have hF : f ≠ 0 := right_ne_zero_of_mul h3
    have ha : a = 0 := by
      by_contra hn
      have hd := (mul_eq_zero.mp h0).resolve_left hn
      rw [hd, mul_zero, add_zero] at h1
      have he := (mul_eq_zero.mp h1).resolve_left hn
      simp [he, hn, hF] at h2
    subst a
    simp [hb] at h1 h2
    exact Or.inr ⟨rfl,rfl,h1,h2,h3⟩
  · subst f
    simp only [mul_zero, zero_add] at h2 h3
    have he : e ≠ 0 := right_ne_zero_of_mul h3
    have hc : c ≠ 0 := left_ne_zero_of_mul h3
    have hd : d = 0 := by
      by_contra hn
      have ha := (mul_eq_zero.mp h0).resolve_right hn
      rw [ha, zero_mul, zero_add] at h1
      have hb := (mul_eq_zero.mp h1).resolve_right hn
      simp [hb,hc,hn] at h2
    subst d
    simp [he] at h1 h2
    exact Or.inl ⟨h1,h2,rfl,rfl,h3⟩

theorem spinBoost (b p : K) (hb : b ≠ 0) (hp : p ≠ 0) : p/b^2 ≠ 0 :=
  div_ne_zero hp (pow_ne_zero _ hb)

theorem bianchiX (a b w v : K) (hw : w = -2*b) (hv : v+2*a = -2*b) :
    v - 2*w + 2*a = 2*b := by linear_combination hv - 2*hw

theorem bianchiY (a c w v : K) (hw : w = -2*c) (hv : v+2*a = -4*c) :
    v - 2*w + 2*a = 0 := by linear_combination hv - 2*hw

theorem bracket (b d c e : K) : -(c*(2*d)-e*(2*b)) = -2*(c*d-e*b) := by ring

theorem curvatureDefect [CharZero K] (W A b d c e P : K)
    (curl : -2*W+2*A = -2*(c*d-e*b))
    (curv : A+c*d-e*b=P) : W=P := by
  apply mul_left_cancel₀ (show (2:K) ≠ 0 by norm_num)
  linear_combination -curl + 2*curv

theorem noIII [CharZero K] (W A b d c e P : K)
    (curl : -2*W+2*A = -2*(c*d-e*b))
    (curv : A+c*d-e*b=P) (closed : W=0) (hp : P ≠ 0) : False :=
  hp ((curvatureDefect W A b d c e P curl curv).symm.trans closed)

theorem rescaleInvariant (d u v : K) (h : u=v) : d-u+v=d := by rw [h]; ring

theorem rtMatch (a b : K) (s : a+b=0) (p : a*b=0) : a=0 ∧ b=0 := by
  rcases mul_eq_zero.mp p with u|u
  · exact ⟨u,by linear_combination s-u⟩
  · exact ⟨by linear_combination s-u,u⟩

theorem rtLinear (a b g h m C : K) (hm : m ≠ 0)
    (ha : a=0) (hb : b=0) (hC : m*C=a*h+b*g) : C=0 := by
  rw [ha,hb,zero_mul,zero_mul,zero_add] at hC
  exact (mul_eq_zero.mp hC).resolve_left hm

theorem rtRadial [CharZero K] (m x a j k : K) (hm : m ≠ 0) (hx : x ≠ 0)
    (h : 24*m^2*x*a=0) (g : 9*m*x*(2*m*j-k*a)=0) : a=0 ∧ j=0 := by
  have ha := (mul_eq_zero.mp h).resolve_left (by simp [hm,hx])
  subst a
  simp [hm,hx] at g
  exact ⟨rfl,g⟩

theorem rtDisc (m r a b : K) (h : a^2+6*m*b=0) :
    (2*a*r)^2-4*(-6*m)*(r^2*b)=0 := by linear_combination 4*r^2*h

theorem rtTypeD [CharZero K] (a b c : K) (ha : a ≠ 0) (h : b^2-4*a*c=0) :
    c=b^2/(4*a) := by
  rw [eq_div_iff (by simp [ha])]
  linear_combination -h

theorem nkAligned [CharZero K] (h b : K) (h1 : h^2=0) (h2 : 2*b^2=0) :
    h=0 ∧ b=0 := by simp_all

theorem nkIndicial [CharZero K] (q : K) (h : 4*(3*q/2)-3*q-q=0) : q=0 := by
  linear_combination h/2

theorem gap (a b c : K) (s : a+b+c=1) :
    b*(1-b)-a*(1-a)=(b-a)*c := by linear_combination (a-b)*s

theorem nonNull (A B x : K) (h : A*x = -B) (g : A ≠ B) : 1+x ≠ 0 := by
  intro q
  apply g
  linear_combination A*q-h

theorem kasnerTime (a b c q x : K) (h : (1+x)*q=x*(a+b)+a+c) :
    (1+x)*(a+b-q)=b-c := by linear_combination -h

theorem kasnerFlat [CharZero K] (a b c : K) (s : a+b+c=1)
    (ss : a^2+b^2+c^2=1) (ha : a=1) : b=0 ∧ c=0 := by
  subst a
  have h : b+c=0 := by linear_combination s
  have j : b^2=0 := by linear_combination ss/2+(b-c)*h/2
  have hb : b=0 := by simpa using j
  exact ⟨hb,by linear_combination h-hb⟩

theorem noKasner (a b c q x : K) (h : (1+x)*q=x*(a+b)+a+c)
    (ha : a ≠ 1) (hbc : b ≠ c) (closed : (a-1)*(a+b-q)=0) : False := by
  have he := (mul_eq_zero.mp closed).resolve_left (sub_ne_zero.mpr ha)
  have f := kasnerTime a b c q x h
  rw [he,mul_zero] at f
  exact hbc (sub_eq_zero.mp f.symm)

theorem bianchiG (p v w z : K) :
    (w-p-z^2*(v-p)) + (-p*z^2+p+v*z^2-2*v*z+2*w*z-w) = 2*z*(w-v) := by ring

theorem bianchiJ (s z A : K) :
    (2*z*A+z^2*s*(s-z^2*s))-z^2*(2*A+s*(z^2*s-s))-2*z*(2*z*(z-1)*(z+1)*s)*s
    = -2*z*(z-1)*(A+3*z*(z+1)*s^2) := by ring

theorem bianchiConstant [CharZero K] (z : K) (h0 : z ≠ 0) (h1 : z ≠ 1) (h2 : z ≠ -1) :
    576*z^6*(z-1)^4*(z+1)^4 ≠ 0 := by
  have hm : z+1 ≠ 0 := by intro h; apply h2; linear_combination h
  simp [h0,sub_ne_zero.mpr h1,hm]

theorem typeDProduct (x y f : K) : (f*x*y)^2 = f^2*x^2*y^2 := by ring

theorem typeNProduct (x f : K) : (f*x^2)^2 = f^2*x^4 := by ring

theorem typeDTransport (x w v : K) (h : v=3*x) (g : w=2*x) : 3*w=2*v := by
  linear_combination 3*g-2*h

theorem typeNTransport (x y z : K) (h : x=y+z) : 2*x-2*y=2*z := by
  linear_combination 2*h

theorem waveSquare (x y : K) (h : x+y=0) : x*y= -x^2 := by linear_combination x*h

theorem waveTransport (a c u v b : K)
    (h : u-4*a+c=3*b) (g : u+3*c+v-2*a+c=6*b) :
    u-v=6*a+2*c := by linear_combination 2*h-g

theorem waveIndicial [CharZero K] (n : K) (h : n*(n+2)=0) :
    ((n-1)/2)*((n-1)/2+1) ≠ 0 := by
  rcases mul_eq_zero.mp h with u|u
  · rw [u]; norm_num
  · have v : n = -2 := by linear_combination u
    rw [v]; norm_num

theorem waveNull [CharZero K] (n : K) (h : n*(n+2)=0) : n ≠ 4 := by
  intro hn
  rw [hn] at h
  norm_num at h

theorem staticDefect [CharZero K] (M r : K) (h0 : r ≠ 0) (h1 : r ≠ M)
    (h2 : r ≠ 2*M) : 6*(r-M)/(r*(r-2*M)) ≠ 0 :=
  div_ne_zero (mul_ne_zero (by norm_num) (sub_ne_zero.mpr h1)) (mul_ne_zero h0 (sub_ne_zero.mpr h2))
theorem constantRatioBezout [CharZero K] (t z : K) (ht : t ≠ 0) (hn : z ≠ -1) (hp : z ≠ 1)
    (h : (z^2-z+1)*(t^2+1)+(z^2-4*z+1)*t=0)
    (k : ((z-2)*t+2*z-1)*((2*z-1)*t+z-2)=0) : False := by
  have E : -3*(z-1)^2*(z+1)^2*t=0 := by
    linear_combination (z-2)*(2*z-1)*h - (z^2-z+1)*k
  have hm : z+1 ≠ 0 := by intro f; apply hn; linear_combination f
  simp [sub_ne_zero.mpr hp,hm,ht] at E

theorem bianchiMoving [CharZero K] (z s : K) (hg : z ≠ 0) (hp : z ≠ 1)
    (hn : z ≠ -1) (hs : s ≠ 0) : 2*z*(z-1)*(z+1)*s ≠ 0 := by
  have hm : z+1 ≠ 0 := by intro f; apply hn; linear_combination f
  simp [hg,sub_ne_zero.mpr hp,hm,hs]

theorem waveProduct (d p q L u v : K)
    (one : d+p*q+L*p=u) (two : 2*d+4*p*q+4*L*p=v) :
    2*p*(q+L)=v-2*u := by linear_combination two-2*one

theorem waveRatio [CharZero K] (d p q L u v : K)
    (one : d+p*q+L*p=u) (two : 2*d+4*p*q+4*L*p=v) :
    d=2*u-v/2 := by linear_combination 2*one-two/2

theorem waveCommute (p b c e db dc de : K)
    (comm : db=dc*p+c*b-de*p^2-2*e*p*b) :
    -de*p^2+(dc-2*e*b)*p+(c*b-db)=0 := by linear_combination -comm

theorem waveLeading [CharZero K] (m : K) (hm : m ≠ 0) :
    (3*m/2)*(3*m/2-6*m) ≠ -6*m^2 := by
  intro h
  have a : m^2=0 := by linear_combination -4*h/3
  exact pow_ne_zero 2 hm a

theorem waveBranchB [CharZero K] (m : K) (hm : m ≠ 0) :
    -24*m^2 + (-6*m)*(-18*m) +12*m^2 ≠ 0 := by
  intro h
  have a : 96*m^2=0 := by linear_combination h
  simp [hm] at a

theorem strictNull [CharZero K] (m : K) (hm : m ≠ 0) :
    -16*m^2+(-4*m)^2+2*(-2*m)*(-4*m) ≠ 0 := by
  intro h
  have a : 16*m^2=0 := by linear_combination h
  simp [hm] at a

theorem parityDet (x y v j c u : K) :
    u*(v*x+j*y)-j*(c*x+u*y)=(v*u-j*c)*x := by ring

theorem noIndicialMatch [CharZero K] (a b : K) (h : a*(a+2)=0)
    (g : b*(b+1)=0) (copy : a=2*b+1) : False := by
  apply waveIndicial a h
  rw [copy]
  linear_combination g
end ExactCopy
