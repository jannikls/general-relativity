import Mathlib

/-! Cold axial matter-shell matching. All equations below are identities on the
complex first jet, at an arbitrary interior radius. The equalities in Transport,
Currents and Fields refer to the unscaled physical components. -/
namespace Cold
noncomputable section
set_option maxHeartbeats 2600000
set_option maxRecDepth 8000

structure Background where
  r : ℂ
  α : ℂ
  e : ℂ
  k : ℂ
  u : ℂ
  d : ℂ
  v : ℂ
  τ : ℂ
  hr : r ≠ 0
  ha : α ≠ 0
  he : e ≠ 0
  hv : v ≠ 0
  ht : τ ≠ 0

namespace Background
variable (b : Background)

def w := b.v^2
def p := b.τ^2
def g := b.p + b.w
def Ω := b.α*b.v/b.r
def Λ := b.α*b.τ/b.r
def A := b.α/b.e
def L := b.r*b.e*b.v
def N8 := 2*b.d/b.e
def K := b.d*(1+2*b.w)+b.w*(1-6*b.u)
def Hxx := b.α^2*b.K/(b.r^2*b.A)
def HxL := -2*b.k*(1-b.w)*b.Ω/b.r
def HLL := (1-b.w)*b.Ω/b.L

def B := b.d*(1+4*b.w)-6*b.w*b.u
def C₀ := b.d*(1+2*b.w-b.w^2/2)-6*b.w*b.u
def Δ := (b.p+b.B)*(b.p+b.C₀)+4*b.p*b.w
def t := 2*b.k*(1-b.w)*b.w/b.g
def R := 2*b.d*b.w*(3/b.g+(1-b.w)*(b.p-b.w)/b.g^2)
def T₁ := 1+b.p/4-2*b.d*b.w/b.Δ*(b.C₀+b.p*(1-b.w)-b.p*b.w*(b.p+b.B)/16)
def V₁ := 4+b.R+2*b.d*b.t^2/b.Δ*(b.w*b.C₀+5*b.p*b.w-b.p*(b.p+b.B))
def U := -2*b.d*b.w*b.t/b.Δ*(3*b.p+b.C₀+b.p*(b.p+b.B-2*b.w)/4)
end Background

structure Raw where
  gD : ℂ
  gE : ℂ
  ζD : ℂ
  ζE : ℂ
  XD : ℂ
  XE : ℂ
  PD : ℂ
  PE : ℂ
  qt : ℂ
  qx : ℂ
  qt' : ℂ
  C : ℂ
  C' : ℂ
  W : ℂ
  W' : ℂ
  shift' : ℂ
  j16 : ℂ
  Q16 : ℂ

/-- (2), with J(D,E) = (E,-D) on basis columns. -/
structure Transport (b : Background) (x : Raw) : Prop where
  gD : b.Λ*x.gD - b.Ω*x.gE = -b.L*x.qt
  gE : b.Λ*x.gE + b.Ω*x.gD = 0
  ζD : b.Λ*x.ζD - b.Ω*x.ζE = -x.qt + b.HLL*x.gE + b.HxL*x.XD
  ζE : b.Λ*x.ζE + b.Ω*x.ζD = -b.HLL*x.gD + b.HxL*x.XE
  XD : b.Λ*x.XD - b.Ω*x.XE = b.A*(x.PD-b.L*x.qx)
  XE : b.Λ*x.XE + b.Ω*x.XD = b.A*x.PE
  PD : b.Λ*x.PD - b.Ω*x.PE = -b.Hxx*x.XD - b.HxL*x.gE + b.L*x.qt'
  PE : b.Λ*x.PE + b.Ω*x.PD = -b.Hxx*x.XE + b.HxL*x.gD

/-- (3), both currents multiplied by 16πr². -/
structure Currents (b : Background) (x : Raw) : Prop where
  first : x.j16 = -x.shift' + b.N8*(2*x.gE+b.L*x.ζE)
  second : x.Q16 = 2*b.d*b.L/(b.e^2*b.A)*(b.Λ*x.XD-b.Ω*x.XE)

/-- (1) and the definitions of C and W, including W' = C' + (8πNL X_D)'. -/
structure Fields (b : Background) (x : Raw) : Prop where
  first : x.C' = 4*b.r^2/b.α*x.qt+x.j16
  second : 4*b.α*b.r^2*x.qx = b.Λ*x.C+b.α*x.Q16
  curl : x.C = b.r^4/b.α*(x.qt'-b.Λ*x.qx)
  shift : x.W = x.C+b.N8*b.L*x.XD
  derivative : x.W' = x.C'+x.shift'

structure Four (b : Background) (x : Raw) : Prop where
  first : x.W' = 4*b.r^2/b.α*x.qt+b.N8*(2*x.gE+b.L*x.ζE)
  second : x.qx = (b.Λ*x.W-b.N8*b.L*b.Ω*x.XE)/(4*b.α*b.r^2)
  curl : x.C = b.r^4/b.α*(x.qt'-b.Λ*x.qx)
  shift : x.W = x.C+b.N8*b.L*x.XD

theorem four (b : Background) (x : Raw) (m : Currents b x) (f : Fields b x) :
    Four b x := by
  refine ⟨?_,?_,f.curl,f.shift⟩
  · rw [f.derivative, f.first, m.first]
    ring
  · have nz : 4*b.α*b.r^2 ≠ 0 :=
      mul_ne_zero (mul_ne_zero (by norm_num) b.ha) (pow_ne_zero _ b.hr)
    apply (eq_div_iff nz).mpr
    have q := f.second
    rw [m.second] at q
    rw [f.shift]
    simp only [Background.N8, Background.A] at q ⊢
    have ar := b.ha
    have er := b.he
    linear_combination (norm := (field_simp; ring)) q

/-- Normalized jet. hd,jd are k times the log-radius derivatives. -/
structure Jet where
  G : ℂ
  F : ℂ
  ζ : ℂ
  ξ : ℂ
  Y : ℂ
  Z : ℂ
  P : ℂ
  S : ℂ
  h : ℂ
  j : ℂ
  hd : ℂ
  jd : ℂ
  q : ℂ
  c : ℂ
  C' : ℂ
  shift' : ℂ
  j16 : ℂ
  Q16 : ℂ

def physical (b : Background) (a : Jet) : Raw :=
  ⟨b.L*a.G,b.L*a.F,a.ζ,a.ξ,b.r*b.v*a.Y,b.r*b.τ*a.Z,b.e*a.P,b.e*a.S,
   b.α/b.r*a.h,a.q/b.r,b.α/b.r^2*(a.hd-b.k*(1-b.w)*a.h),b.r^2*a.c,
   a.C',b.r^2*a.j,b.r*(a.jd+2*b.k*a.j),a.shift',a.j16,a.Q16⟩

def scale (b : Background) (x : Raw) : Jet :=
  ⟨x.gD/b.L,x.gE/b.L,x.ζD,x.ζE,x.XD/(b.r*b.v),x.XE/(b.r*b.τ),x.PD/b.e,x.PE/b.e,
   b.r*x.qt/b.α,x.W/b.r^2,b.r^2*x.qt'/b.α+b.k*(1-b.w)*(b.r*x.qt/b.α),
   x.W'/b.r-2*b.k*(x.W/b.r^2),b.r*x.qx,x.C/b.r^2,x.C',x.shift',x.j16,x.Q16⟩

theorem unscale (b : Background) (x : Raw) : physical b (scale b x) = x := by
  have hr := b.hr
  have ha := b.ha
  have he := b.he
  have hv := b.hv
  have ht := b.ht
  cases x
  simp only [physical, scale, Background.L, Raw.mk.injEq]
  repeat' apply And.intro
  all_goals first | trivial | (field_simp; done) | (field_simp; ring)

structure Scaled (b : Background) (a : Jet) : Prop where
  gD : b.τ*a.G-b.v*a.F = -a.h
  gE : b.τ*a.F+b.v*a.G = 0
  ζD : b.τ*a.ζ-b.v*a.ξ = -a.h+(1-b.w)*b.v*a.F-2*b.k*(1-b.w)*b.w*a.Y
  ζE : b.τ*a.ξ+b.v*a.ζ = -(1-b.w)*b.v*a.G-2*b.k*(1-b.w)*b.v*b.τ*a.Z
  XD : b.τ*b.v*a.Y-b.v*b.τ*a.Z = a.P-b.v*a.q
  XE : b.p*a.Z+b.w*a.Y = a.S
  PD : b.τ*a.P-b.v*a.S = -b.K*b.v*a.Y+2*b.k*(1-b.w)*b.w*a.F+
      b.v*(a.hd-b.k*(1-b.w)*a.h)
  PE : b.τ*a.S+b.v*a.P = -b.K*b.τ*a.Z-2*b.k*(1-b.w)*b.w*a.G
  W' : a.jd+2*b.k*a.j = 4*a.h+2*b.d*b.v*(2*a.F+a.ξ)
  q : 4*a.q = b.τ*a.j-2*b.d*b.w*b.τ*a.Z
  c : a.c = a.hd-b.k*(1-b.w)*a.h-b.τ*a.q
  j : a.j = a.c+2*b.d*b.w*a.Y

theorem scaled (b : Background) (a : Jet)
    (m : Transport b (physical b a)) (f : Four b (physical b a)) :
    Scaled b a := by
  have hr := b.hr
  have ha := b.ha
  have he := b.he
  have hv := b.hv
  obtain ⟨gD,gE,zD,zE,xD,xE,pD,pE⟩ := m
  obtain ⟨w',q,c,j⟩ := f
  simp only [physical, Background.Hxx, Background.HxL, Background.HLL, Background.N8,
    Background.L, Background.A, Background.Λ, Background.Ω] at *
  constructor
  · linear_combination (norm := (field_simp; ring)) (1/(b.α*b.e*b.v))*gD
  · linear_combination (norm := (field_simp; ring)) (1/(b.α*b.e*b.v))*gE
  · unfold Background.w at *
    linear_combination (norm := (field_simp; ring)) (b.r/b.α)*zD
  · linear_combination (norm := (field_simp; ring)) (b.r/b.α)*zE
  · linear_combination (norm := (field_simp; ring)) (1/b.α)*xD
  · unfold Background.w Background.p
    linear_combination (norm := (field_simp; ring)) (1/b.α)*xE
  · unfold Background.w at *
    linear_combination (norm := (field_simp; ring)) (b.r/(b.α*b.e))*pD
  · unfold Background.w at *
    linear_combination (norm := (field_simp; ring)) (b.r/(b.α*b.e))*pE
  · linear_combination (norm := (field_simp; ring)) (1/b.r)*w'
  · unfold Background.w
    linear_combination (norm := (field_simp; ring)) (4*b.r)*q
  · linear_combination (norm := (field_simp; ring)) (1/b.r^2)*c
  · unfold Background.w
    linear_combination (norm := (field_simp; ring)) (1/b.r^2)*j

structure Five (b : Background) (a : Jet) : Prop where
  D : (b.p+b.B)*a.Y-2*b.p*a.Z = a.j+b.t*a.h
  E : 2*b.w*a.Y+(b.p+b.C₀)*a.Z = -b.w*a.j/4+b.t*a.h

structure Six (b : Background) (a : Jet) : Prop where
  h : a.hd = b.k*(1-b.w)*a.h+(1+b.p/4)*a.j-2*b.d*b.w*(a.Y+b.p*a.Z/4)
  j : a.jd = -2*b.k*a.j+(4+b.R)*a.h+2*b.d*b.t*(b.w*a.Y-b.p*a.Z)

structure Seven (b : Background) (a : Jet) : Prop where
  h : a.hd = (b.k*(1-b.w)+b.U)*a.h+b.T₁*a.j
  j : a.jd = b.V₁*a.h+(-2*b.k-b.U)*a.j

theorem phase (b : Background) (a : Jet) (m : Scaled b a) :
    b.g*a.G = -b.τ*a.h ∧ b.g*a.F = b.v*a.h := by
  unfold Background.g Background.p Background.w
  constructor
  · linear_combination b.τ*m.gD+b.v*m.gE
  · linear_combination b.τ*m.gE-b.v*m.gD

theorem phaseJet (b : Background) (a : Jet) (m : Scaled b a) :
    b.g^2*a.ξ = b.v*b.g*a.h+b.v*(1-b.w)*(b.p-b.w)*a.h+
      2*b.k*(1-b.w)*b.v*b.g*(b.w*a.Y-b.p*a.Z) := by
  obtain ⟨G,F⟩ := phase b a m
  have g : b.g*a.ξ = b.v*a.h-(1-b.w)*b.v*(b.τ*a.G+b.v*a.F)+
      2*b.k*(1-b.w)*b.v*(b.w*a.Y-b.p*a.Z) := by
    unfold Background.g Background.p
    rw [show b.τ^2+b.w = b.τ^2+b.v^2 from rfl]
    linear_combination b.τ*m.ζE-b.v*m.ζD
  unfold Background.p Background.w at *
  linear_combination b.g*g-(1-b.v^2)*b.v*(b.τ*G+b.v*F)

theorem t_identity (b : Background) (hg : b.g ≠ 0) : b.t*b.g = 2*b.k*(1-b.w)*b.w := by
  exact div_mul_cancel₀ _ hg

theorem five (b : Background) (a : Jet) (m : Scaled b a) (hg : b.g ≠ 0) :
    Five b a := by
  obtain ⟨G,F⟩ := phase b a m
  have t := t_identity b hg
  obtain ⟨_,_,_,_,xD,xE,pD,pE,_,q,c,j⟩ := m
  constructor
  · apply mul_left_cancel₀ (mul_ne_zero b.hv hg)
    unfold Background.B
    simp only [Background.K,Background.w,Background.p] at *
    linear_combination b.g*(pD+b.τ*xD-b.v*xE-b.v*c-b.v*j) +
      2*b.k*(1-b.v^2)*b.v^2*F - b.v*a.h*t
  · apply mul_left_cancel₀ (mul_ne_zero b.ht hg)
    unfold Background.C₀
    simp only [Background.K,Background.w,Background.p] at *
    linear_combination b.g*(pE+b.τ*xE+b.v*xD-b.v^2/4*q) -
      2*b.k*(1-b.v^2)*b.v^2*G - b.τ*a.h*t

theorem six (b : Background) (a : Jet) (m : Scaled b a) (hg : b.g ≠ 0) :
    Six b a := by
  obtain ⟨_,F⟩ := phase b a m
  have z := phaseJet b a m
  have t := t_identity b hg
  have r : b.R*b.g^2 = 2*b.d*b.w*(3*b.g+(1-b.w)*(b.p-b.w)) := by
    unfold Background.R
    field_simp
  obtain ⟨_,_,_,_,_,_,_,_,w,q,c,j⟩ := m
  constructor
  · unfold Background.p
    linear_combination -c-j+b.τ/4*q
  · apply mul_left_cancel₀ (pow_ne_zero 2 hg)
    simp only [Background.w] at *
    linear_combination b.g^2*w+2*b.d*b.v*(2*b.g*F+z) - a.h*r -
      2*b.d*b.g*(b.v^2*a.Y-b.p*a.Z)*t

theorem cramer (b : Background) (a : Jet) (m : Five b a) :
    b.Δ*a.Y = (b.p+b.C₀)*(a.j+b.t*a.h)+2*b.p*(-b.w*a.j/4+b.t*a.h) ∧
    b.Δ*a.Z = (b.p+b.B)*(-b.w*a.j/4+b.t*a.h)-2*b.w*(a.j+b.t*a.h) := by
  unfold Background.Δ
  constructor
  · linear_combination (b.p+b.C₀)*m.D+2*b.p*m.E
  · linear_combination (b.p+b.B)*m.E-2*b.w*m.D

theorem seven (b : Background) (a : Jet) (m : Five b a) (f : Six b a) (hd : b.Δ ≠ 0) :
    Seven b a := by
  obtain ⟨y,z⟩ := cramer b a m
  constructor
  · apply mul_left_cancel₀ hd
    unfold Background.U Background.T₁
    linear_combination (norm := (field_simp; ring)) b.Δ*f.h-2*b.d*b.w*(y+b.p/4*z)
  · apply mul_left_cancel₀ hd
    unfold Background.V₁ Background.U
    linear_combination (norm := (field_simp; ring)) b.Δ*f.j+2*b.d*b.t*(b.w*y-b.p*z)

theorem matching_of_four (b : Background) (x : Raw)
    (m : Transport b x) (A : Four b x) (hg : b.g ≠ 0) (hd : b.Δ ≠ 0) :
    Five b (scale b x) ∧ Six b (scale b x) ∧ Seven b (scale b x) := by
  have s := scaled b (scale b x) (by rwa [unscale]) (by rwa [unscale])
  have B := five b _ s hg
  have C := six b _ s hg
  exact ⟨B,C,seven b _ B C hd⟩

theorem matching (b : Background) (x : Raw)
    (m : Transport b x) (q : Currents b x) (f : Fields b x)
    (hg : b.g ≠ 0) (hd : b.Δ ≠ 0) :
    Four b x ∧ Five b (scale b x) ∧ Six b (scale b x) ∧ Seven b (scale b x) := by
  have A := four b x q f
  exact ⟨A, matching_of_four b x m A hg hd⟩

/-- Derivatives along proper radius. This identifies the last two rows as
the differential equations for h and j, including the lapse derivative. -/
theorem radial_derivatives (b : Background) (x : Raw) (R α T W : ℝ → ℂ) (s : ℝ)
    (r₀ : R s = b.r) (a₀ : α s = b.α) (t₀ : T s = x.qt) (w₀ : W s = x.W)
    (r₁ : HasDerivAt R b.k s) (a₁ : HasDerivAt α (b.α*b.k*b.w/b.r) s)
    (t₁ : HasDerivAt T x.qt' s) (w₁ : HasDerivAt W x.W' s) :
    HasDerivAt (fun z => R z*T z/α z) ((scale b x).hd/b.r) s ∧
    HasDerivAt (fun z => W z/R z^2) ((scale b x).jd/b.r) s := by
  have ar := b.hr
  have aa := b.ha
  constructor
  · convert (r₁.mul t₁).div a₁ (by rwa [a₀]) using 1
    simp only [scale, Pi.mul_apply, t₀, a₀, r₀]
    field_simp
    ring
  · convert w₁.div (r₁.pow 2) (by simp [r₀, ar]) using 1
    simp [scale, w₀, r₀]
    field_simp

end
end Cold
