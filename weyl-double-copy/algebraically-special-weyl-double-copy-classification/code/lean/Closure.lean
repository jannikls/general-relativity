import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/- The hypotheses are scalar identities on a regular open patch.
   See PROOF.md for their geometric origins and the scope of the final iff. -/
namespace Curved
set_option linter.unusedSectionVars false
variable {F : Type*} [Field F] [CharZero F]

-- Symmetric multiplication, with binomial conventions
theorem alignedProduct (x y T : F) :
    (2*T+x*T^2)*(2*T+y*T^2)=4*T^2+2*(x+y)*T^3+x*y*T^4 := by ring

theorem distinctPair (x y : F) (h : x ≠ y) : (x+y)^2-4*x*y ≠ 0 := by
  rw [show (x+y)^2-4*x*y = (x-y)^2 by ring]
  exact pow_ne_zero _ (sub_ne_zero.mpr h)

theorem splitRoots (c k t : F) :
    (t+c+k)*(t+c-k)=t^2+2*c*t+c^2-k^2 := by ring

theorem squareD (m t : F) : (2*m*t)^2=4*m^2*t^2 := by ring
theorem squareN (n t : F) : (n*t^2)^2=n^2*t^4 := by ring

theorem scaleD (m P : F) (hm : m ≠ 0) (hp : P ≠ 0) :
    4*m^2 / (2*m^2/(3*P)) = 6*P := by field_simp; ring

theorem scaleN (m P : F) (hm : m ≠ 0) (hp : P ≠ 0) :
    m^2 / (m^2/P) = P := by field_simp

-- Type III component argument
theorem triplePair (a b c d t : F) (ht : t ≠ 0) (h : a*d+b*c=t)
    (h0 : a*c=0) (h2 : b*d=0) :
    (a=0 ∧ d=0) ∨ (c=0 ∧ b=0) := by
  rcases mul_eq_zero.mp h0 with ha|hc <;> rcases mul_eq_zero.mp h2 with hb|hd
  · simp [ha,hb,Ne.symm ht] at h
  · exact Or.inl ⟨ha,hd⟩
  · exact Or.inr ⟨hc,hb⟩
  · simp [hc,hd,Ne.symm ht] at h

theorem etaComponent (u v B C : F) (hu : u= -2*B-2*C) (hv : v= -2*B) :
    u - 2*v + 2*C = 2*B := by linear_combination hu-2*hv

theorem curvatureDefect (da wedge dw P : F)
    (h : -2*dw+2*da= -2*wedge) (R : da+wedge=P) :
    dw=P := by linear_combination R-h/2

structure Triple (F : Type*) [Field F] where
  da : F
  wedge : F
  dw : F
  P : F
  ricci : da+wedge=P
  bracket : -2*dw+2*da= -2*wedge
  closed : dw=0
  proper : P ≠ 0

theorem noIII (b : Triple F) : False :=
  b.proper ((curvatureDefect _ _ _ _ b.bracket b.ricci).symm.trans b.closed)

-- Held reduction
theorem eliminateDerivative (O h W R P B s l X : F)
    (u : 6*X=3*W*l+4*h*R-3*P*s-6*B*s)
    (v : 6*O*X+3*O*P*s=2*(-B+2*O*R)*h+3*W*O*l) :
    2*B*(h-3*O*s)=0 := by linear_combination v-O*u

theorem alignHeld (O h W R P B s l X : F) (hb : B ≠ 0)
    (u : 6*X=3*W*l+4*h*R-3*P*s-6*B*s)
    (v : 6*O*X+3*O*P*s=2*(-B+2*O*R)*h+3*W*O*l) :
    h=3*O*s := by
  exact sub_eq_zero.mp ((mul_eq_zero.mp (eliminateDerivative O h W R P B s l X u v)).resolve_left
    (mul_ne_zero (by norm_num) hb))

theorem splitVelocity (v e s O W : F)
    (h : (3*O*s)^2+9*W*s-9*v^2=9*W*s+3*O*((3*O*s)*s-6*v*e)) :
    v=0 ∨ v=2*O*e := by
  have E : v*(v-2*O*e)=0 := by linear_combination -h/9
  exact (mul_eq_zero.mp E).imp_right sub_eq_zero.mp

theorem kappaBase (k R s l O e v : F) (h : k=R*s+l*(2*O*e-v))
    (h1 : v=0 → O*l=0) (h2 : v=0 ∨ v=2*O*e) : k=R*s := by
  rcases h2 with f|f
  · linear_combination h+2*e*(h1 f)-l*f
  · linear_combination h-l*f

theorem ricciDifference (P R O s e v : F)
    (h : (-2*O*R*s-3*P*s)*s+2*R*(O*s^2-2*v*e)= -3*P*(s^2-e^2)) :
    3*P*e^2+4*R*v*e=0 := by linear_combination -h

theorem staticEnd (P R v e : F) (p : P ≠ 0) (hv : v=0)
    (h : 3*P*e^2+4*R*v*e=0) : e=0 := by
  have u : 3*P*e^2=0 := by linear_combination h-4*R*e*hv
  exact (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp
    ((mul_eq_zero.mp u).resolve_left (mul_ne_zero (by norm_num) p))

theorem movingEnd (P R O v e : F) (he : e ≠ 0) (hv : v=2*O*e)
    (h : 3*P*e^2+4*R*v*e=0) : 3*P= -8*O*R := by
  have u : (3*P+8*O*R)*e^2=0 := by linear_combination h-4*R*e*hv
  have q := (mul_eq_zero.mp u).resolve_right (pow_ne_zero 2 he)
  linear_combination q

theorem Wproduct (P R O s W : F) (h : 3*P= -8*O*R)
    (d : 9*O*s*P= -8*(W*R+O*(-O*R*s-3*P*s/2))) : W*R=0 := by
  linear_combination (d+O*s*h)/8

theorem Wzero (P R O W : F) (p : P ≠ 0) (h : 3*P= -8*O*R)
    (d : W*R=0) : W=0 := by
  apply (mul_eq_zero.mp d).resolve_right
  intro g
  apply p
  linear_combination (h-8*O*g)/3

theorem realR (P R T O : F) (p : P ≠ 0) (h : 3*P= -8*O*R)
    (d : O*(T-R)=0) : T=R := by
  apply sub_eq_zero.mp
  apply (mul_eq_zero.mp d).resolve_left
  intro g
  apply p
  linear_combination (h-8*R*g)/3

theorem twistEnd (P B R O : F) (h : 3*P= -8*O*R) (hb : 3*B=8*O*R)
    (d : P-B+2*O*R=0) : P=0 := by
  linear_combination (h+4*hb+12*d)/15

structure ExpA (F : Type*) [Field F] where
  O : F
  h : F
  W : F
  R : F
  T : F
  P : F
  B : F
  s : F
  l : F
  X : F
  v : F
  e : F
  k : F
  j : F
  hp : P ≠ 0
  hb : B ≠ 0
  proper : e ≠ 0 ∨ v ≠ 0
  c2 : 6*X=3*W*l+4*h*T-3*P*s-6*B*s
  c1 : 6*O*X+3*O*P*s=2*(-B+2*O*T)*h+3*W*O*l
  deriv : h^2+9*W*s-9*v^2=9*W*s+3*O*(h*s-6*v*e)
  time : k=R*s+j*(2*O*e-v)
  horizontal : v=0 → O*j=0
  ricci : k=R*s → (-2*O*R*s-3*P*s)*s+2*R*(O*s^2-2*v*e)= -3*P*(s^2-e^2)
  diff : 3*P= -8*O*R → 9*O*s*P= -8*(W*R+O*(-O*R*s-3*P*s/2))
  conj : 3*P= -8*O*R → 3*B=8*O*T
  bracket : W=0 → O*(T-R)=0
  twist : W=0 → P-B+2*O*T=0

theorem noExpA (b : ExpA F) : False := by
  have h := alignHeld _ _ _ _ _ _ _ _ _ b.hb b.c2 b.c1
  have d := b.deriv
  rw [h] at d
  have c := splitVelocity _ _ _ _ _ d
  have k := kappaBase _ _ _ _ _ _ _ b.time b.horizontal c
  have g := ricciDifference _ _ _ _ _ _ (b.ricci k)
  by_cases hv : b.v=0
  · exact (b.proper.resolve_right (not_not.mpr hv)) (staticEnd _ _ _ _ b.hp hv g)
  have f := c.resolve_left hv
  have he : b.e ≠ 0 := by intro e; apply hv; rw [f,e]; ring
  have p := movingEnd _ _ _ _ _ he f g
  have w := Wzero _ _ _ _ b.hp p (Wproduct _ _ _ _ _ p (b.diff p))
  have r := realR _ _ _ _ b.hp p (b.bracket w)
  have j := b.conj p
  have t := b.twist w
  rw [r] at j t
  exact b.hp (twistEnd _ _ _ _ p j t)

theorem topCoefficient (n : ℕ) (g w : F) (hg : g ≠ 0) (hw : w ≠ 0) :
    ((n:F)+4)*g*w ≠ 0 := by
  have hn : (n:F)+4 ≠ 0 := by exact_mod_cast (by omega : n+4 ≠ 0)
  exact mul_ne_zero (mul_ne_zero hn hg) hw

theorem twistCoefficient (n : ℕ) (g O P : F) (hg : g ≠ 0) (ho : O ≠ 0) (hp : P ≠ 0) :
    ((n:F)+4)*g*(O*P) ≠ 0 := topCoefficient _ _ _ hg (mul_ne_zero ho hp)

theorem realCoefficient (n : ℕ) (g P : F) (hg : g ≠ 0) (hp : P ≠ 0) :
    ((n:F)+3)*g*P ≠ 0 := by
  have hn : (n:F)+3 ≠ 0 := by exact_mod_cast (by omega : n+3 ≠ 0)
  exact mul_ne_zero (mul_ne_zero hn hg) hp

structure ExpB (F : Type*) [Field F] where
  W : F
  P : F
  O : F
  g : F
  n : ℕ
  hg : g ≠ 0
  hp : P ≠ 0
  angular : ((n:F)+4)*g*W=0
  twisting : W=0 → ((n:F)+4)*g*(O*P)=0
  radial : W=0 → O=0 → ((n:F)+3)*g*P=0

theorem noExpB (b : ExpB F) : False := by
  by_cases hw : b.W=0
  · by_cases ho : b.O=0
    · exact realCoefficient _ _ _ b.hg b.hp (b.radial hw ho)
    exact twistCoefficient _ _ _ _ b.hg ho b.hp (b.twisting hw)
  exact topCoefficient _ _ _ b.hg hw b.angular

-- Kundt reductions
def poly (x y : F) : F := 4*x^3*y+24*x^2*y-x*y^3-6*x*y^2+36*x*y-8*x+32*y

theorem polyDiff (x y : F) :
    poly x y-poly y x=5*(x-y)*(x*y*(x+y+6)-8) := by unfold poly; ring

theorem conjugateSum (x y : F) (e : x*y*(x+y+6)=8)
    (u : poly x y=0) (v : poly y x=0) :
    x*y=(x+y)^2+6*(x+y)+12 := by
  have hn : x*y ≠ 0 := by intro h; rw [h] at e; norm_num at e
  apply sub_eq_zero.mp
  have e0 : x*y*(x*y-((x+y)^2+6*(x+y)+12))=0 := by
    unfold poly at u v
    linear_combination -(u+v)/6-(x+y)*e/2
  exact (mul_eq_zero.mp e0).resolve_left hn

theorem conjugateCube (x y : F) (e : x*y*(x+y+6)=8)
    (f : x*y=(x+y)^2+6*(x+y)+12) : x+y+4=0 := by
  have g : (x+y+4)^3=0 := by linear_combination e-(x+y+6)*f
  exact (pow_eq_zero_iff (by decide : 3 ≠ 0)).mp g

theorem conjugateCollapse (x y : F) (u : poly x y=0) (v : poly y x=0) : x=y := by
  by_contra n
  have g := polyDiff x y
  rw [u,v,sub_zero] at g
  have e := sub_eq_zero.mp ((mul_eq_zero.mp g.symm).resolve_left
    (mul_ne_zero (by norm_num) (sub_ne_zero.mpr n)))
  have f := conjugateSum x y e u v
  have j := conjugateCube x y e f
  have r : (x-y)^2=0 := by linear_combination -4*f-3*(x+y+4)*j
  exact pow_ne_zero 2 (sub_ne_zero.mpr n) r

theorem constantRatio (x y : F) (hx : x ≠ 0) (g : x*(1-y)=0) : y=1 :=
  (sub_eq_zero.mp ((mul_eq_zero.mp g).resolve_left hx)).symm

theorem Jreal (a x : F) (hx : x+2 ≠ 0) (g : 2+x=a*(2+x)) : a=1 := by
  have d : (a-1)*(x+2)=0 := by linear_combination -g
  exact sub_eq_zero.mp ((mul_eq_zero.mp d).resolve_right hx)

theorem shearZero (s y : F) (hy : y+2 ≠ 0) (g : s^2*(2+y)=0) : s=0 := by
  rw [add_comm 2 y] at g
  exact (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp ((mul_eq_zero.mp g).resolve_right hy)

theorem kundtRealA (x u : F) (hu : u ≠ 0) (hx : x+2 ≠ 0)
    (g : u*((2+2*x-x)*u-2*x+2*x)=0) : False := by
  have k := (mul_eq_zero.mp g).resolve_left hu
  apply mul_ne_zero hx hu
  linear_combination k

structure KA (F : Type*) [Field F] where
  x : F
  y : F
  u : F
  hu : u ≠ 0
  hx : x+2 ≠ 0
  differentiated : u*((2+2*x-y)*u-2*x+2*y)=0
  resultant : (x-y)*poly x y=0
  conjugate : (y-x)*poly y x=0

theorem noKA (b : KA F) : False := by
  have f : b.x=b.y := by
    by_contra n
    exact n (conjugateCollapse _ _
      ((mul_eq_zero.mp b.resultant).resolve_left (sub_ne_zero.mpr n))
      ((mul_eq_zero.mp b.conjugate).resolve_left (sub_ne_zero.mpr (Ne.symm n))))
  have d := b.differentiated
  rw [← f] at d
  exact kundtRealA _ _ b.hu b.hx d

theorem radialC (x y a J h : F) (n : 3*x+y-4 ≠ 0)
    (e : (a-1)*J+(3*x+y-4)*h=0) :
    h=(1-a)*J/(3*x+y-4) := by
  apply (eq_div_iff n).mpr
  linear_combination e

theorem horizontalC (x y a J h z : F) (n : J ≠ 0)
    (e : (2*a-3-z)*J=3*(2*x-y)*h) :
    z=2*a-3-3*(2*x-y)*h/J := by
  field_simp
  linear_combination -e

theorem cZero (x y h : F) (hn : 2*x-y ≠ 0)
    (e : 0=3*(2*x-y)*h) : h=0 :=
  (mul_eq_zero.mp e.symm).resolve_left (mul_ne_zero (by norm_num) hn)

theorem Jconstant (x y a : F) (hx : x ≠ 0)
    (dx : x*(1-y)=0) (bar : y=1 → x=1)
    (dy : y*(3*a-2-x)=0) : 2+x-a*(2+y)=0 := by
  have h := constantRatio x y hx dx
  have k := bar h
  subst x y
  linear_combination -dy

theorem realShear (x : F) (h : 6*(x-1)=0) : x=1 := by linear_combination h/6
theorem realNoShear (x u : F) (h : (1-1)*u=x-1) : x=1 := by linear_combination -h

theorem realComm (z : F)
    (e : (-4*z-1)*(16-2*z)+4*(-2*z*(z+1)+z)-48+2*z=0) :
    z= -1 := by linear_combination -e/64

theorem noRealS (z m : F) (hz : z= -1) (g : m*z+m+z+4=0) : False := by
  rw [hz] at g
  have : (3:F)=0 := by linear_combination g
  norm_num at this

theorem noRealZero (z u : F) (hz : z= -1) (g : 2*(1+z)*u=3) : False := by
  rw [hz] at g
  have : (3:F)=0 := by linear_combination -g
  norm_num at this

structure KB (F : Type*) [Field F] where
  x : F
  y : F
  a : F
  z : F
  m : F
  u : F
  hx : x ≠ 0
  bar : y=1 → x=1
  -- elimination plus local constancy on a connected subpatch
  generic : 2+x-a*(2+y) ≠ 0 → x*(1-y)=0 ∧ y*(3*a-2-x)=0
  nonreal : 2+x-a*(2+y)=0 → x ≠ y → x*(1-y)=0
  realCase : 2+x-a*(2+y)=0 → x=y →
    (6*(x-1)=0 ∧ m*z+m+9*x+z-5=0) ∨ ((1-1)*u=x-1 ∧ 2*(1+z)*u=2+x)
  integrability : x=1 → y=1 → (-4*z-1)*(16-2*z)+4*(-2*z*(z+1)+z)-48+2*z=0

theorem noKB (b : KB F) : False := by
  have j : 2+b.x-b.a*(2+b.y)=0 := by
    by_contra n
    obtain ⟨d,f⟩ := b.generic n
    exact n (Jconstant _ _ _ b.hx d b.bar f)
  have k : b.x=b.y := by
    by_contra n
    have g := constantRatio _ _ b.hx (b.nonreal j n)
    exact n ((b.bar g).trans g.symm)
  rcases b.realCase j k with ⟨r,s⟩|⟨r,s⟩
  · have x := realShear _ r
    apply noRealS _ b.m (realComm _ (b.integrability x (k.symm.trans x)))
    linear_combination s-9*x
  · have x := realNoShear _ _ r
    apply noRealZero _ b.u (realComm _ (b.integrability x (k.symm.trans x)))
    linear_combination s+x

-- Additional differential-algebra checks
theorem waveDetLeft (u v w z A B H : F)
    (e : v*A-u*B=H) (d : z*A-w*B=0) :
    (u*z-v*w)*A= -w*H := by linear_combination u*d-w*e

theorem waveDetRight (u v w z A B H : F)
    (e : v*A-u*B=H) (d : z*A-w*B=0) :
    (u*z-v*w)*B= -z*H := by linear_combination v*d-z*e

theorem waveInvertible (u v w z A B H : F)
    (e : v*A-u*B=H) (d : z*A-w*B=0) (hn : H ≠ 0) (g : w ≠ 0 ∨ z ≠ 0) :
    u*z-v*w ≠ 0 := by
  intro h
  have j := waveDetLeft _ _ _ _ _ _ _ e d
  have k := waveDetRight _ _ _ _ _ _ _ e d
  rw [h,zero_mul] at j k
  rcases g with r|r
  · exact mul_ne_zero (neg_ne_zero.mpr r) hn j.symm
  · exact mul_ne_zero (neg_ne_zero.mpr r) hn k.symm

theorem oneSided (r t X u : F) (h : 2*r*t-X ≠ 0)
    (e : 2*(r*t+X)*u^2=3*X*u^2) : u=0 := by
  have g : (2*r*t-X)*u^2=0 := by linear_combination e
  exact (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp ((mul_eq_zero.mp g).resolve_left h)

theorem pureEnd (K X t v a : F) (n : X*t*v ≠ 0)
    (e : 2*K*v= -3*X*t*a)
    (d : 2*((2*t*K-3*X*t)*v+K*t*v)= -3*X*t*(3*t*a+v)) : False := by
  apply n
  linear_combination t*e-d/3

theorem nullLimit (M : F) (h : M ≠ 0) : 24*M ≠ 0 := mul_ne_zero (by norm_num) h

theorem eigenFactor (A B X Y : F) :
    (A*X+B*Y)*(A*X-B*Y)=A^2*X^2-B^2*Y^2 := by ring

theorem lineNorm (l m n : F) (h : l ≠ m) : (l-n)-(m-n) ≠ 0 := by
  rw [show (l-n)-(m-n)=l-m by ring]
  exact sub_ne_zero.mpr h

theorem productDefect (a b c : F) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    a*b*c ≠ 0 := mul_ne_zero (mul_ne_zero ha hb) hc

inductive Special where
  | II | III | D | N

def Two (F : Type*) [Field F] : Prop :=
  Nonempty (ExpA F) ∨ Nonempty (ExpB F) ∨ Nonempty (KA F) ∨ Nonempty (KB F)

theorem noII (g : Two F) : False := by
  unfold Two at g
  rcases g with b|b|b|b <;> obtain ⟨b⟩ := b
  · exact noExpA b
  · exact noExpB b
  · exact noKA b
  · exact noKB b

-- C is a geometric existence predicate. The four bridges are external inputs.
structure Bridge (F : Type*) [Field F] (C : Special → Prop) : Prop where
  ii : C .II → Two F
  iii : C .III → Nonempty (Triple F)
  d : C .D
  n : C .N

theorem specialIff {C : Special → Prop} (b : Bridge F C) (k : Special) :
    C k ↔ k = .D ∨ k = .N := by
  constructor
  · intro h
    cases k with
    | II => exact False.elim (noII (b.ii h))
    | III => obtain ⟨g⟩ := b.iii h; exact False.elim (noIII g)
    | D => exact Or.inl rfl
    | N => exact Or.inr rfl
  · rintro (rfl|rfl)
    · exact b.d
    · exact b.n

end Curved
#print axioms Curved.alignedProduct
#print axioms Curved.distinctPair
#print axioms Curved.splitRoots
#print axioms Curved.squareD
#print axioms Curved.squareN
#print axioms Curved.scaleD
#print axioms Curved.scaleN
#print axioms Curved.triplePair
#print axioms Curved.etaComponent
#print axioms Curved.curvatureDefect
#print axioms Curved.noIII
#print axioms Curved.eliminateDerivative
#print axioms Curved.alignHeld
#print axioms Curved.splitVelocity
#print axioms Curved.kappaBase
#print axioms Curved.ricciDifference
#print axioms Curved.staticEnd
#print axioms Curved.movingEnd
#print axioms Curved.Wproduct
#print axioms Curved.Wzero
#print axioms Curved.realR
#print axioms Curved.twistEnd
#print axioms Curved.noExpA
#print axioms Curved.topCoefficient
#print axioms Curved.twistCoefficient
#print axioms Curved.realCoefficient
#print axioms Curved.noExpB
#print axioms Curved.polyDiff
#print axioms Curved.conjugateSum
#print axioms Curved.conjugateCube
#print axioms Curved.conjugateCollapse
#print axioms Curved.constantRatio
#print axioms Curved.Jreal
#print axioms Curved.shearZero
#print axioms Curved.kundtRealA
#print axioms Curved.noKA
#print axioms Curved.radialC
#print axioms Curved.horizontalC
#print axioms Curved.cZero
#print axioms Curved.Jconstant
#print axioms Curved.realShear
#print axioms Curved.realNoShear
#print axioms Curved.realComm
#print axioms Curved.noRealS
#print axioms Curved.noRealZero
#print axioms Curved.noKB
#print axioms Curved.waveDetLeft
#print axioms Curved.waveDetRight
#print axioms Curved.waveInvertible
#print axioms Curved.oneSided
#print axioms Curved.pureEnd
#print axioms Curved.nullLimit
#print axioms Curved.eigenFactor
#print axioms Curved.lineNorm
#print axioms Curved.productDefect
#print axioms Curved.noII
#print axioms Curved.specialIff
