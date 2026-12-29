import Mathlib

noncomputable section
namespace Warped
set_option autoImplicit false
set_option maxHeartbeats 3200000

/- At an event, use the actual areal radius for radial derivatives and
   normalized time x = B_event * (s - s_event) for time derivatives.
   v = (dot φ)/φ and t = U'/4. -/
structure Event where
  r : ℝ
  m : ℝ
  c : ℝ
  J : ℝ
  B : ℝ
  b : ℝ
  t : ℝ
  φ : ℝ
  v : ℝ
  Y : ℝ
  dt : ℝ
  radius : 0 < r
  lapse : B ≠ 0
  scalar : φ ≠ 0
  root : J ≠ 0
  rootSq : J^2 = c^2 + 2*r*(m+c)

def br (e : Event) := -e.r*e.c*e.Y/e.J^3
def yr (e : Event) := e.r^2*(e.dt+2*e.t*e.v) - e.Y*br e
def jr (e : Event) := (e.m+e.c-e.r^3*e.b+(e.r+e.c)*e.r^2*(e.t+e.b))/e.J
def jd (e : Event) := (e.r+e.c)*e.Y/e.J - e.J*e.v
def f (e : Event) := 1+e.c/e.r
def j (e : Event) := e.J/e.r
def a (e : Event) := e.c/e.J
def X (e : Event) := e.m/e.r^2 + e.r*e.b
def H (e : Event) := (e.r^2*e.t-(e.m+e.c)/e.r)/e.J
def fr (e : Event) := e.r*(e.t+e.b)-e.c/e.r^2
def gr (e : Event) := jr e/e.r-e.J/e.r^2
def fd (e : Event) := (e.Y-e.c*e.v)/e.r
def gd (e : Event) := jd e/e.r
def ad (e : Event) := ((e.Y-e.c*e.v)*e.J-e.c*jd e)/e.J^2
def xr (e : Event) := -2*e.m/e.r^3 - yr e/e.J + e.Y*jr e/e.J^2
def hd (e : Event) :=
  (e.r^2*e.dt-(-(2*e.m+e.c)*e.v+(e.Y-e.c*e.v))/e.r)/e.J-H e*jd e/e.J

/- First jets along the two coordinate curves. No metric second derivatives
   are supplied. The mixed jet yr is the radial derivative of Y. -/
structure Chart (e : Event) where
  M : ℝ → ℝ
  C : ℝ → ℝ
  L : ℝ → ℝ
  Y : ℝ → ℝ
  N : ℝ → ℝ
  Q : ℝ → ℝ
  T : ℝ → ℝ
  m0 : M e.r = e.m
  c0 : C e.r = e.c
  l0 : L e.r = e.B
  y0 : Y e.r = e.Y
  n0 : N 0 = e.m
  q0 : Q 0 = e.c
  t0 : T 0 = e.t
  rm : HasDerivAt M (-e.r^2*e.b) e.r
  rc : HasDerivAt C (e.r^2*(e.t+e.b)) e.r
  rl : HasDerivAt L (e.B*br e) e.r
  ry : HasDerivAt Y (yr e) e.r
  dn : HasDerivAt N (-(2*e.m+e.c)*e.v) 0
  dq : HasDerivAt Q (e.Y-e.c*e.v) 0
  dt : HasDerivAt T e.dt 0

def branch (J u : ℝ) := J * Real.sqrt (u / J^2)
theorem signed_root (J x u : ℝ) (F : ℝ → ℝ) (h : J ≠ 0)
    (atx : F x = J^2) (D : HasDerivAt F u x) :
    branch J (F x) = J ∧ HasDerivAt (fun y => branch J (F y)) (u/(2*J)) x := by
  have E : F x / J^2 = 1 := by rw [atx, div_self (pow_ne_zero 2 h)]
  constructor
  · rw [branch,E,Real.sqrt_one,mul_one]
  · convert ((D.div_const (J^2)).sqrt (by rw [E]; exact one_ne_zero)).const_mul J using 1
    · rfl
    rw [E, Real.sqrt_one]
    field_simp

def Jrad {e : Event} (d : Chart e) (x : ℝ) :=
  branch e.J (d.C x ^ 2 + 2*x*(d.M x+d.C x))
def Jtime {e : Event} (d : Chart e) (x : ℝ) :=
  branch e.J (d.Q x ^ 2 + 2*e.r*(d.N x+d.Q x))

theorem roots (e : Event) (d : Chart e) :
    Jrad d e.r = e.J ∧ Jtime d 0 = e.J ∧
    HasDerivAt (Jrad d) (jr e) e.r ∧ HasDerivAt (Jtime d) (jd e) 0 := by
  have P := e.root
  have D := (d.rc.pow 2).add (((hasDerivAt_id' e.r).const_mul 2).mul (d.rm.add d.rc))
  have L := (d.dq.pow 2).add ((d.dn.add d.dq).const_mul (2*e.r))
  have r := signed_root _ _ _ _ P (by
    simp only [Pi.pow_apply,Pi.add_apply,Pi.mul_apply,d.c0,d.m0,← e.rootSq]) D
  have t := signed_root _ _ _ _ P (by
    simp only [Pi.pow_apply,Pi.add_apply,d.q0,d.n0,← e.rootSq]) L
  refine ⟨r.1,t.1,?_,?_⟩
  · convert r.2 using 1
    · rfl
    unfold jr
    simp only [Pi.add_apply,d.c0,d.m0]
    ring
  · convert t.2 using 1
    · rfl
    unfold jd
    simp only [d.q0]
    field_simp
    linear_combination -2 * e.v * e.rootSq

def Frad {e : Event} (d : Chart e) (x : ℝ) := 1+d.C x/x
def Grad {e : Event} (d : Chart e) (x : ℝ) := Jrad d x/x
def Ftime {e : Event} (d : Chart e) (x : ℝ) := 1+d.Q x/e.r
def Gtime {e : Event} (d : Chart e) (x : ℝ) := Jtime d x/e.r
def Atime {e : Event} (d : Chart e) (x : ℝ) := d.Q x/Jtime d x
def omegaS {e : Event} (d : Chart e) (x : ℝ) :=
  (d.M x/x^2+x*e.b-d.Y x/Jrad d x)*d.L x
def minusOmegaR {e : Event} (d : Chart e) (x : ℝ) :=
  (e.r^2*d.T x-(d.N x+d.Q x)/e.r)/Jtime d x

theorem frame_derivatives (e : Event) (d : Chart e) :
    HasDerivAt (Frad d) (fr e) e.r ∧ HasDerivAt (Grad d) (gr e) e.r ∧
    HasDerivAt (Ftime d) (fd e) 0 ∧ HasDerivAt (Gtime d) (gd e) 0 ∧
    HasDerivAt (Atime d) (ad e) 0 := by
  obtain ⟨R,T,DR,DT⟩ := roots e d
  have ri := e.radius
  have t : Jtime d 0 ≠ 0 := T.symm ▸ e.root
  refine ⟨?_,?_,(d.dq.div_const e.r).const_add 1,DT.div_const e.r,?_⟩
  · convert (d.rc.div (hasDerivAt_id' e.r) ri.ne').const_add 1 using 1
    · rfl
    rw [d.c0]
    unfold fr
    field_simp
  · convert DR.div (hasDerivAt_id' e.r) ri.ne' using 1
    · rfl
    rw [R]
    unfold gr
    field_simp
  · convert d.dq.div DT t using 1
    · rfl
    rw [T,d.q0]
    rfl

theorem connection_derivatives (e : Event) (d : Chart e) :
    HasDerivAt (omegaS d) ((xr e + (X e-e.Y/e.J)*br e)*e.B) e.r ∧
    HasDerivAt (minusOmegaR d) (hd e) 0 := by
  obtain ⟨R,T,DR,DT⟩ := roots e d
  have ri := e.radius
  have ji := e.root
  have t : Jtime d 0 ≠ 0 := by rw [T]; exact ji
  have r : Jrad d e.r ≠ 0 := by rw [R]; exact ji
  constructor
  · have D := (d.rm.div ((hasDerivAt_id' e.r).pow 2) (by exact pow_ne_zero 2 ri.ne')).add
      ((hasDerivAt_id' e.r).mul_const e.b)
    convert (D.sub (d.ry.div DR r)).mul d.rl using 1
    · rfl
    simp only [Pi.pow_apply,Pi.add_apply,Pi.sub_apply,Pi.div_apply,d.m0,d.y0,d.l0,R]
    unfold xr X
    field_simp
    ring
  · have D := (d.dt.const_mul (e.r^2)).sub ((d.dn.add d.dq).div_const e.r)
    convert D.div DT t using 1
    · rfl
    simp only [Pi.add_apply,Pi.sub_apply,d.t0,d.n0,d.q0,T]
    unfold hd H
    field_simp

def p {e : Event} (d : Chart e) :=
  deriv (Frad d) e.r + f e*(deriv d.L e.r/e.B) - deriv (Atime d) 0
def h {e : Event} (d : Chart e) := deriv (Grad d) e.r + j e*(deriv d.L e.r/e.B)
def Rhalf {e : Event} (d : Chart e) :=
  -(deriv (omegaS d) e.r / e.B) - deriv (minusOmegaR d) 0
def h00 {e : Event} (d : Chart e) :=
  -(deriv (Gtime d) 0-j e*deriv (Grad d) e.r) - p d*f e
def h01 {e : Event} (d : Chart e) :=
  deriv (Ftime d) 0-j e*deriv (Frad d) e.r + p d*j e
def h10 {e : Event} (d : Chart e) :=
  -(-a e*deriv (Gtime d) 0+f e*deriv (Grad d) e.r) + h d*f e
def h11 {e : Event} (d : Chart e) :=
  -a e*deriv (Ftime d) 0+f e*deriv (Frad d) e.r - h d*j e

theorem torsions (e : Event) (d : Chart e) :
    p d = fr e-e.Y/e.J ∧ h d = gr e-e.c*e.Y/e.J^2 := by
  obtain ⟨F,G,_,_,A⟩ := frame_derivatives e d
  have P := e.root
  have R := e.radius
  simp only [p,h,F.deriv,G.deriv,A.deriv,d.rl.deriv,mul_div_cancel_left₀ _ e.lapse]
  unfold br f j ad jd
  constructor
  · field_simp
    ring
  · field_simp
    ring

theorem connection (e : Event) (d : Chart e) :
    p d*f e-h d*j e = X e-e.Y/e.J ∧ h d-p d*a e = H e := by
  obtain ⟨P,Q⟩ := torsions e d
  have J := e.root
  have R := e.radius
  rw [P,Q]
  unfold X H f j a fr gr jr
  constructor
  · field_simp
    linear_combination e.J * e.rootSq
  · field_simp
    linear_combination -e.J * e.rootSq

theorem base_curvature (e : Event) (d : Chart e) :
    Rhalf d = 2*e.m/e.r^3+H e*e.v := by
  obtain ⟨A,B⟩ := connection_derivatives e d
  have J := e.root
  have R := e.radius
  rw [Rhalf,A.deriv,B.deriv,mul_div_cancel_right₀ _ e.lapse]
  unfold xr yr hd H X br jr jd
  field_simp
  linear_combination e.J*e.r^2*e.Y*e.rootSq

theorem radial_hessian (e : Event) (d : Chart e) :
    h00 d = -X e+e.J*e.v/e.r ∧
    h01 d = -e.c*e.v/e.r ∧ h10 d = -e.c*e.v/e.r ∧
    h11 d = X e+e.c^2*e.v/(e.r*e.J) := by
  obtain ⟨F,G,A,B,_⟩ := frame_derivatives e d
  obtain ⟨P,Q⟩ := torsions e d
  have L := (connection e d).1
  have J := e.root
  have R := e.radius
  have L' : h d * j e = p d*f e-(X e-e.Y/e.J) := by linear_combination -L
  have L'' : p d*f e = X e-e.Y/e.J+h d*j e := by linear_combination L
  refine ⟨?_,?_,?_,?_⟩
  · rw [h00,B.deriv,G.deriv,L'',Q]
    unfold j gd jd
    field_simp
    ring
  · rw [h01,A.deriv,F.deriv,P]
    unfold j fd
    field_simp
    ring
  · rw [h10,B.deriv,G.deriv,Q]
    unfold f a gd jd
    field_simp
    ring
  · rw [h11,A.deriv,F.deriv,L',P]
    unfold f a fd
    field_simp
    ring

def q (e : Event) := e.c/e.r^2
def g (e : Event) := -e.J/e.r^2
def torsion {e : Event} (d : Chart e) :=
  -4*p d*q e-2*q e^2+2*g e^2-4*h d*g e
def angular {e : Event} (d : Chart e) :=
  2*e.c*(p d+q e)+2*e.J*(g e-h d)
def z (e : Event) := -2*(e.m+e.c)/e.r-2*e.r^2*e.t

theorem scalar_boost_angular (e : Event) (d : Chart e) :
    torsion d = 4*e.t ∧
    q e*(e.φ*e.v) - g e*(-a e*e.φ*e.v) = 0 ∧ angular d = z e := by
  obtain ⟨P,Q⟩ := torsions e d
  have J := e.root
  have R := e.radius
  simp only [torsion,angular,P,Q,g,q,z,a,fr,gr,jr]
  refine ⟨?_,?_,?_⟩
  · field_simp
    linear_combination -2 * e.J * e.rootSq
  · field_simp
    ring
  · field_simp
    ring

/- Base normal axes and sphere normal axes, angular coordinates rescaled
   by the event radius. u is its reciprocal, A,B are radius derivatives.
   The Hessian slots are x,y,w. Curvature intrinsic to the two factors
   is added after contracting the cross connections. -/
abbrev I := Fin 4

structure Rows where
  tt : ℝ
  tr : ℝ
  rr : ℝ
  θ : ℝ
  ψ : ℝ

def entry (S : Rows) (i k : I) : ℝ :=
  if i = k then ![S.tt,S.rr,S.θ,S.ψ] i
  else if (i = 0 ∧ k = 1) ∨ (i = 1 ∧ k = 0) then S.tr else 0

def base (i : I) : Bool := i == 0 || i == 1
def sign (i : I) : ℝ := if i = 0 then -1 else 1
def dr (A B : ℝ) (i : I) : ℝ := if i = 0 then A else if i = 1 then B else 0
def gamma (u A B : ℝ) (i k l : I) : ℝ :=
  if base i then
    if !base k && k == l then -sign i*dr A B i*u else 0
  else if i = k then u*dr A B l
  else if i = l then u*dr A B k else 0

def dgamma (u A B x y w : ℝ) (s i k l : I) : ℝ :=
  let Z := entry ⟨x,y,w,0,0⟩
  let L := fun b => Z s b*u - dr A B s*dr A B b*u^2
  if base i then
    if !base k && k == l then -sign i*(Z s i*u + dr A B s*dr A B i*u^2) else 0
  else if i = k then L l
  else if i = l then L k else 0

def contraction (R u A B x y w : ℝ) (k l : I) : ℝ :=
  let G := gamma u A B
  let D := dgamma u A B x y w
  (if k = l then if base k then sign k*R else u^2 else 0)
  + ∑ i : I, (D i i k l - D l i i k
    + ∑ s : I, (G i i s*G s k l-G i l s*G s i k))

def ricci (R u D x y w : ℝ) : Rows :=
  let V := (1-D)*u^2-(w-x)*u
  ⟨-R-2*x*u,-2*y*u,R-2*w*u,V,V⟩

theorem warped_ricci (R u A B x y w : ℝ) (k l : I) :
    contraction R u A B x y w k l =
    entry (ricci R u (B^2-A^2) x y w) k l := by
  fin_cases k <;> fin_cases l <;>
    simp [contraction,Fin.sum_univ_four,gamma,dgamma,dr,sign,base,entry,ricci] <;> ring

def trace (S : Rows) := -S.tt+S.rr+S.θ+S.ψ
def einstein (S : Rows) : Rows :=
  ⟨S.tt + trace S/2, -S.tr, S.rr - trace S/2, S.θ - trace S/2, S.ψ - trace S/2⟩

theorem raised_rows (R u D x y w : ℝ) :
    einstein (ricci R u D x y w) =
    ⟨-2*w*u-(D-1)*u^2, 2*y*u, -2*x*u+(D-1)*u^2,
     (w-x)*u-R, (w-x)*u-R⟩ := by
  simp only [einstein,trace,ricci,Rows.mk.injEq]
  exact ⟨by ring, by ring, by ring, by ring, by ring⟩

def Rframe {e : Event} (d : Chart e) :=
  ricci (Rhalf d) (1/e.r) (f e^2-(-j e)^2) (h00 d) (h01 d) (h11 d)
def actualRicci {e : Event} (d : Chart e) :=
  contraction (Rhalf d) (1/e.r) (-j e) (f e) (h00 d) (h01 d) (h11 d)
def U (e : Event) := 4*e.φ*e.b
def weight (e : Event) := 4*e.φ*e.v/(e.J*e.r^2)
def side {e : Event} (d : Chart e) := e.φ*e.v*angular d/e.J

def response {e : Event} (d : Chart e) : Rows :=
  ⟨-U e-weight e*e.c^2,-weight e*e.c*e.J,U e-weight e*e.J^2,
    U e+side d,U e+side d⟩

def scale (k : ℝ) (S : Rows) : Rows := ⟨k*S.tt,k*S.tr,k*S.rr,k*S.θ,k*S.ψ⟩

theorem areal (e : Event) : f e^2-(-j e)^2 = 1-2*e.m/e.r := by
  have P := e.radius
  unfold f j
  field_simp
  linear_combination -e.rootSq

theorem angular_row (e : Event) :
    2*e.φ*((X e+e.c^2*e.v/(e.r*e.J)-(-X e+e.J*e.v/e.r))*(1/e.r)-
      (2*e.m/e.r^3+H e*e.v)) = U e+e.φ*e.v*z e/e.J := by
  have P := e.radius
  have J := e.root
  unfold X H U z
  field_simp
  linear_combination -2 * e.φ * e.r * e.v * e.rootSq

theorem vacuum (e : Event) (d : Chart e) :
    scale (2*e.φ) (einstein (Rframe d)) = response d := by
  have P := e.radius
  have J := e.root
  obtain ⟨A,B,_,D⟩ := radial_hessian e d
  rw [Rframe,raised_rows,A,B,D,base_curvature,areal]
  simp only [scale,response,side,(scalar_boost_angular e d).2.2,Rows.mk.injEq]
  refine ⟨?_,?_,?_,angular_row e,angular_row e⟩
  · unfold weight X U
    field_simp
    ring
  · unfold weight
    field_simp
    ring
  · unfold weight X U
    field_simp
    ring

def norm (S : Rows) := S.tt^2-2*S.tr^2+S.rr^2+S.θ^2+S.ψ^2
def ricciSquare {e : Event} (d : Chart e) :=
  ∑ i : I, ∑ k : I, sign i*sign k*actualRicci d i k^2

theorem contraction_norm (S : Rows) :
    (∑ i : I, ∑ k : I, sign i*sign k*entry S i k^2) = norm S := by
  simp [Fin.sum_univ_four,sign,entry,norm]
  ring

theorem trace_reverse (S : Rows) (k : ℝ) :
    norm (scale k (einstein S)) = k^2*norm S := by
  simp only [norm,scale,einstein,trace]
  ring

def jump (e : Event) := weight e*(e.J^2-e.c^2)

theorem lorentz_square (e : Event) (d : Chart e) :
    norm (response d) = U e^2+(U e-jump e)^2+2*(U e+side d)^2 := by
  simp only [norm,response,jump]
  ring

theorem ricci_identity (e : Event) (d : Chart e) :
    (2*e.φ)^2*ricciSquare d = U e^2+(U e-jump e)^2+2*(U e+side d)^2 := by
  have E : actualRicci d = entry (Rframe d) := by
    funext i k
    exact warped_ricci _ _ _ _ _ _ _ i k
  rw [ricciSquare,E,contraction_norm,← trace_reverse,vacuum,lorentz_square]

theorem strict (e : Event) (d : Chart e)
    (test : e.b ≠ 0 ∨ (e.v ≠ 0 ∧ e.m+e.c ≠ 0)) : 0 < ricciSquare d := by
  have φ := e.scalar
  have J := e.root
  have r := e.radius
  have cert : 0 < (2*e.φ)^2*ricciSquare d := by
    rw [ricci_identity]
    rcases test with B|⟨V,K⟩
    · have uu : U e ≠ 0 := by unfold U; positivity
      positivity
    · have n : jump e ≠ 0 := by
        unfold jump weight
        rw [e.rootSq,add_sub_cancel_left]
        positivity
      nlinarith [sq_pos_of_ne_zero n,sq_nonneg (2*U e-jump e),sq_nonneg (U e+side d)]
  exact pos_of_mul_pos_right cert (sq_nonneg _)

/- Unrestricted frame variations. S i k l = Sⁱₖₗ. No symmetry on X. -/
abbrev Three := I → I → I → ℝ
abbrev Two := I → I → ℝ
def pair (S Y : Three) :=
  ∑ i : I, ∑ k : I, ∑ l : I,
    (sign i*sign k*sign l*S i k l*Y i k l/4 +
      sign k*S i k l*Y l k i/2-sign l*S i i l*Y k k l)

def vary (S Y : Three) (x : ℝ) : Three := fun i k l => S i k l+x*Y i k l

theorem polarized (S Y : Three) (x : ℝ) :
    pair (vary S Y x) (vary S Y x) =
    pair S S + x*(pair S Y+pair Y S) + x^2*pair Y Y := by
  simp only [pair,vary,Finset.mul_sum,← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro k _
  apply Finset.sum_congr rfl
  intro l _
  ring

theorem torsion_derivative (S Y : Three) :
    HasDerivAt (fun x => pair (vary S Y x) (vary S Y x)) (pair S Y+pair Y S) 0 := by
  simp_rw [polarized]
  have A := ((hasDerivAt_id' (0:ℝ)).mul_const (pair S Y+pair Y S)).const_add (pair S S)
  have B := ((hasDerivAt_id' (0:ℝ)).pow 2).mul_const (pair Y Y)
  convert A.add B using 1
  norm_num

def sph (P H Q G : ℝ) (i k l : I) :=
  let Z := fun (α β : I) =>
    if k = α ∧ l = β then (1:ℝ) else if k = β ∧ l = α then -1 else 0
  if i = 0 then P*Z 1 0 else if i = 1 then H*Z 1 0 else Q*Z 1 i+G*Z 0 i

def direction (J c : ℝ) (F : Two) (i k l : I) :=
  let K := ![J,-c,0,0]
  sign i*(K k*F i l-K l*F i k)

theorem scalar_raw (P H Q G : ℝ) :
    pair (sph P H Q G) (sph P H Q G) = -4*P*Q-2*Q^2+2*G^2-4*H*G := by
  simp [pair,sph,sign,Fin.sum_univ_four]
  ring

theorem unrestricted (P H Q G J c : ℝ) (F : Two) :
    pair (sph P H Q G) (direction J c F) + pair (direction J c F) (sph P H Q G) =
    -4*Q*(c*F 0 0+J*F 0 1)+4*G*(c*F 1 0+J*F 1 1)
      +(2*c*(P+Q)+2*J*(G-H))*(F 2 2+F 3 3) := by
  simp [pair,sph,sign,direction,Fin.sum_univ_four]
  ring

def raw {e : Event} (d : Chart e) := sph (p d) (h d) (q e) (g e)
def probe {e : Event} (d : Chart e) (F : Two) (x : ℝ) :=
  let S := vary (raw d) (direction e.J e.c F) x
  pair S S
def eval (S : Rows) (F : Two) := ∑ i : I, ∑ k : I, entry S i k*F i k
def flat : Rows := ⟨-1,0,1,1,1⟩

theorem response_deriv (e : Event) (d : Chart e) (F : Two) :
    eval (response d) F-U e*eval flat F = (e.φ*e.v/e.J)*deriv (probe d F) 0 := by
  have P := e.radius
  have J := e.root
  have D := torsion_derivative (raw d) (direction e.J e.c F)
  have D' : deriv (probe d F) 0 = pair (raw d) (direction e.J e.c F) +
      pair (direction e.J e.c F) (raw d) := D.deriv
  rw [D']
  unfold raw
  rw [unrestricted]
  simp [eval,response,flat,entry,Fin.sum_univ_four,weight,side,angular,q,g]
  field_simp
  ring

theorem scale_eval (k : ℝ) (S : Rows) (F : Two) :
    eval (scale k S) F = k*eval S F := by
  simp [eval,scale,entry,Fin.sum_univ_four]
  ring

def Solved {e : Event} (d : Chart e) : Prop :=
  pair (raw d) (raw d) = 4*e.t ∧
  q e*(e.φ*e.v) - g e*(-a e*e.φ*e.v) = 0 ∧
  h01 d = h10 d ∧
  actualRicci d = entry (Rframe d) ∧
  scale (2*e.φ) (einstein (Rframe d)) = response d ∧
  (∀ F : Two, 2*e.φ*eval (einstein (Rframe d)) F-U e*eval flat F =
    (e.φ*e.v/e.J)*deriv (probe d F) 0) ∧
  (2*e.φ)^2*ricciSquare d = U e^2+(U e-jump e)^2+2*(U e+side d)^2 ∧
  ((e.b ≠ 0 ∨ (e.v ≠ 0 ∧ e.m+e.c ≠ 0)) → 0 < ricciSquare d)

theorem metric_witness (e : Event) (d : Chart e) : Solved d := by
  obtain ⟨A,B,_⟩ := scalar_boost_angular e d
  obtain ⟨_,L,R,_⟩ := radial_hessian e d
  refine ⟨?_,B,L.trans R.symm,?_,vacuum e d,?_,ricci_identity e d,strict e d⟩
  · rw [raw,scalar_raw]
    exact A
  · funext i k
    exact warped_ricci _ _ _ _ _ _ _ i k
  · intro F
    rw [← scale_eval,vacuum,response_deriv]


/- Mixed connection coefficients in a base normal direction. r is the
   fixed rescaling radius of the angular coordinates at this event.
   R(x) and V(x) denote the moving radius and a base gradient component. -/
theorem normal_derivatives (R V : ℝ → ℝ) (r g w h σ : ℝ)
    (rr : r ≠ 0) (R0 : R 0 = r) (V0 : V 0 = g)
    (dR : HasDerivAt R w 0) (dV : HasDerivAt V h 0) :
    HasDerivAt (fun x => -σ * (R x * V x) / r^2)
      (-σ * (h*(1/r)+w*g*(1/r)^2)) 0 ∧
    HasDerivAt (fun x => V x/R x) (h*(1/r)-w*g*(1/r)^2) 0 := by
  constructor
  · convert ((dR.mul dV).const_mul (-σ)).div_const (r^2) using 1
    rw [R0,V0]
    field_simp
    ring
  · convert dV.div dR (by rw [R0]; exact rr) using 1
    rw [R0,V0]
    field_simp

theorem lower_bound (e : Event) (d : Chart e) :
    4*e.b^2 ≤ ricciSquare d := by
  have P := e.scalar
  apply le_of_mul_le_mul_left _ (show 0 < (2*e.φ)^2 by positivity)
  rw [ricci_identity]
  have E : (2*e.φ)^2*(4*e.b^2) = U e^2 := by unfold U; ring
  rw [E]
  linarith [sq_nonneg (U e-jump e),sq_nonneg (U e+side d)]

def residual {e : Event} (d : Chart e) (F : Two) :=
  2*e.φ*eval (einstein (Rframe d)) F-U e*eval flat F -
    (e.φ*e.v/e.J)*deriv (probe d F) 0

open Filter
theorem limiting_rows {ι : Type*} {l : Filter ι} [l.NeBot]
    (e : ι → Event) (d : ∀ i, Chart (e i))
    (V : Two → ℝ) (b R S : ℝ)
    (ce : ∀ F, Tendsto (fun i => residual (d i) F) l (nhds (V F)))
    (cs : Tendsto (fun i => pair (raw (d i)) (raw (d i))-4*(e i).t) l (nhds S))
    (cb : Tendsto (fun i => (e i).b) l (nhds b))
    (cr : Tendsto (fun i => ricciSquare (d i)) l (nhds R)) :
    (∀ F, V F = 0) ∧ S = 0 ∧ 4*b^2 ≤ R ∧ (b ≠ 0 → 0 < R) := by
  have low : 4*b^2 ≤ R := le_of_tendsto_of_tendsto
    (tendsto_const_nhds.mul (cb.pow 2)) cr (Eventually.of_forall (fun i => lower_bound _ (d i)))
  refine ⟨?_,?_,low,fun h => lt_of_lt_of_le (by positivity) low⟩
  · intro F
    apply tendsto_nhds_unique (ce F)
    apply tendsto_const_nhds.congr
    intro i
    rw [residual,← scale_eval,vacuum,response_deriv,sub_self]
  · apply tendsto_nhds_unique cs
    apply tendsto_const_nhds.congr
    intro i
    rw [(metric_witness _ (d i)).1,sub_self]

end Warped
