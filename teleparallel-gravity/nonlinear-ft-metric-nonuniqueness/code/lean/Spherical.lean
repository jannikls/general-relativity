import Warped

noncomputable section
namespace Spherical
set_option autoImplicit false
set_option maxHeartbeats 2200000
open Warped Filter Topology

def spherical (P H q g w z L : ℝ) (i k l : I) :=
  let Z := fun (α β : I) =>
    if k = α ∧ l = β then (1:ℝ) else if k = β ∧ l = α then -1 else 0
  sph P H q g i k l +
    if i = 0 then 0 else if i = 1 then 2*L*Z 2 3
    else if i = 2 then -w*Z 0 3-z*Z 1 3 else w*Z 0 2+z*Z 1 2

def scalar (P H q g z L : ℝ) :=
  -4*H*g+2*L^2-4*L*z-4*P*q+2*g^2-2*q^2

def response (P H q g L k0 k1 : ℝ) (X : Two) :=
  4*k1*q*X 0 0 - 4*k0*q*X 0 1 - 4*g*k1*X 1 0 + 4*g*k0*X 1 1 +
    2*((g-H)*k0-(P+q)*k1)*(X 2 2+X 3 3)+2*L*k1*(X 2 3-X 3 2)

theorem rotated_scalar (P H q g w z L : ℝ) :
    pair (spherical P H q g w z L) (spherical P H q g w z L) =
      scalar P H q g z L := by
  simp [pair,spherical,scalar,sph,sign,Fin.sum_univ_four]
  ring

theorem rotated_frame (P H q g w z L k0 k1 : ℝ) (X : Two) :
    pair (spherical P H q g w z L) (direction k0 (-k1) X) +
    pair (direction k0 (-k1) X) (spherical P H q g w z L) =
      response P H q g L k0 k1 X := by
  simp [pair,spherical,response,sph,sign,direction,Fin.sum_univ_four]
  ring

def skew (X : Two) := ∀ i j, X i j = -X j i
def test (a b : I) : Two := fun i j =>
  (if i = a ∧ j = b then (1:ℝ) else 0)-(if i = b ∧ j = a then 1 else 0)

theorem test_skew (a b : I) : skew (test a b) := by
  intro i j
  simp [test,and_comm]

theorem lorentz (P H q g L k0 k1 : ℝ) :
    (∀ X : Two, skew X → response P H q g L k0 k1 X = 0) ↔
      q*k0 = g*k1 ∧ L*k1 = 0 := by
  constructor
  · intro h
    have d := h _ (test_skew 0 1)
    have e := h _ (test_skew 2 3)
    norm_num [response,test] at d e
    exact ⟨by linarith,mul_eq_zero.mpr e⟩
  · rintro ⟨d,e⟩ X h
    have s (i : I) : X i i = 0 := by linarith [h i i]
    unfold response
    rw [s 0,s 1,s 2,s 3,h 1 0,h 3 2]
    linear_combination -4*X 0 1*d+4*X 2 3*e

def delta (S : Three) (k0 k1 : ℝ) (X : Two) (v : ℝ) :=
  pair (vary S (direction k0 (-k1) X) v) (vary S (direction k0 (-k1) X) v)

theorem switch (G : ℝ) (X : Two) (h : skew X) :
    HasDerivAt (delta (sph 0 (G/2) 0 G) 1 0 X) 0 0 ∧
    HasDerivAt (delta (sph 0 (G/2) 0 G) 0 1 X) (-4*G*X 1 0) 0 := by
  have s (i : I) : X i i = 0 := by linarith [h i i]
  constructor
  · have D := torsion_derivative (sph 0 (G/2) 0 G) (direction 1 (-0) X)
    rw [unrestricted,s 1,s 2,s 3] at D
    convert D using 1
    · rfl
    ring
  · have D := torsion_derivative (sph 0 (G/2) 0 G) (direction 0 (-1) X)
    rw [unrestricted,s 1,s 2,s 3] at D
    convert D using 1
    · rfl
    ring

theorem rotation_constraint (r u v X Y P H k0 k1 : ℝ)
    (hr : 0 < r) (hy : Y ≠ 0) (active : k0 ≠ 0 ∨ k1 ≠ 0)
    (anti : ∀ F : Two, skew F →
      response P H ((v-X)/r) (u/r) (Y/r) k0 k1 F = 0) :
    k1 = 0 ∧ v = X := by
  obtain ⟨w,z⟩ := (lorentz _ _ _ _ _ _ _).mp anti
  have b := (mul_eq_zero.mp z).resolve_left (div_ne_zero hy hr.ne')
  have a := active.resolve_right (not_not.mpr b)
  rw [b,mul_zero] at w
  exact ⟨b,sub_eq_zero.mp ((div_eq_zero_iff.mp
    ((mul_eq_zero.mp w).resolve_right a)).resolve_right hr.ne')⟩

theorem rotation_energy (r u v X Y P H ψ k0 k1 φ f : ℝ)
    (hr : 0 < r) (hy : Y ≠ 0) (active : k0 ≠ 0 ∨ k1 ≠ 0)
    (circle : X^2+Y^2=1)
    (anti : ∀ F : Two, skew F →
      response P H ((v-X)/r) (u/r) (Y/r) k0 k1 F = 0)
    (field : 2*φ*(-2*(-Y*ψ+H*u)/r+(1-v^2+u^2)/r^2)+
       φ*scalar P H ((v-X)/r) (u/r) (ψ+Y/r) (Y/r)-f = 4*k1*((v-X)/r)) :
    f = 4*φ*u*(u-2*r*H)/r^2 := by
  obtain ⟨k,e⟩ := rotation_constraint r u v X Y P H k0 k1 hr hy active anti
  rw [k,e,scalar] at field
  have nr := hr.ne'
  field_simp at field
  rw [eq_div_iff (pow_ne_zero 2 nr)]
  linear_combination -field-2*φ*circle


theorem rotation_integral (r u v H φ f : ℝ)
    (hr : 0 < r) (hp : φ ≠ 0) (e : f = 4*φ*u*(u-2*r*H)/r^2) :
    v*u^2+r*(2*u*(-H*v))-(f/(12*φ))*(3*r^2*v) = 0 := by
  rw [e]
  field_simp
  ring

theorem moving_scalar (r m c J P H t : ℝ) (hr : 0 < r)
    (F : J^2 = 2*r*(m+c)+c^2)
    (S : scalar P H (c/r^2) (-J/r^2) 0 0 = 4*t) :
    J*H-c*P = r^2*t-(m+c)/r := by
  unfold scalar at S
  field_simp at S
  field_simp
  apply (mul_left_cancel₀ hr.ne')
  linear_combination S/4-F/2

theorem moving_leaf (r m c J t b : ℝ) (hr : 0 < r)
    (F : J^2 = 2*r*(m+c)+c^2) :
    let u := -J/r
    let v := 1+c/r
    let X := m/r^2+r*b
    let A := r^2*t-(m+c)/r
    c*u+J*v = J ∧ J*(v-1)+r*(J*X-u*A)=r^2*(t+b)*J ∧
    -J*u+r*c*X+r*v*A = (m+c)-r^3*b+(r+c)*r^2*(t+b) := by
  dsimp only
  constructor
  · field_simp
    ring
  constructor
  · field_simp
    ring
  · field_simp
    linear_combination F

theorem equilibrium (r v P U φ T : ℝ) (hr : 0 < r) (hp : φ ≠ 0)
    (S : T = -4*P*(v-1)/r-2*(v-1)^2/r^2)
    (H : v*P = (1-v^2)/(2*r)+r*U/(4*φ)) :
    v*T = 2*(v-1)^2/r^2-(v-1)*U/φ := by
  rw [S]
  field_simp at H ⊢
  linear_combination -(v-1)*H/2

end Spherical
