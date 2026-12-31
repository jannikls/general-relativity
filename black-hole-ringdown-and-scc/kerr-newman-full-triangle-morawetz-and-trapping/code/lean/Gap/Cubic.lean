import Mathlib
namespace Gap.Orbit
noncomputable section
set_option maxHeartbeats 1500000
def quartic (r A S K M : ℝ) := (r^2+A)^2-K*(r^2-2*M*r+S)
def cubic (x A S K M : ℝ) := M^2*(x+2)^3-S*x*(x+2)^2+2*A*x*(x+2)-K*x
def turn (x A S M : ℝ) := M^2*(x+2)^3/x-S*(x+2)^2+2*A*(x+2)
def detQ (p q r : ℝ) :=
  256*r^3-128*p^2*r^2+144*p*q^2*r-27*q^4+16*p^4*r-4*p^3*q^2
def detC (a b c d : ℝ) :=
  18*a*b*c*d-4*b^3*d+b^2*c^2-4*a*c^3-27*a^2*d^2

theorem quartic_expand (r A S K M : ℝ) :
    quartic r A S K M = r^4+(2*A-K)*r^2+2*M*K*r+A^2-K*S := by
  unfold quartic; ring
theorem cubic_expand (x A S K M : ℝ) :
    cubic x A S K M = (M^2-S)*x^3+(6*M^2-4*S+2*A)*x^2+
      (12*M^2-4*S+4*A-K)*x+8*M^2 := by
  unfold cubic; ring
theorem shift_square (r A S K M y : ℝ) :
    quartic r A S K M = (r^2+A+y)^2-((2*y+K)*r^2-2*K*M*r+(y^2+2*A*y+K*S)) := by
  unfold quartic; ring
theorem resolvent (x A S K M : ℝ) (hx : x+2 ≠ 0) :
    let y := -K/(x+2)
    (x+2)^3*((K*M)^2-(2*y+K)*(y^2+2*A*y+K*S)) = K^2*cubic x A S K M := by
  unfold cubic
  dsimp only
  field_simp
  ring
theorem perfect_iff (x A S K M : ℝ) (hx : x+2 ≠ 0) (hk : K ≠ 0) :
    let y := -K/(x+2)
    (K*M)^2=(2*y+K)*(y^2+2*A*y+K*S) ↔ cubic x A S K M=0 := by
  have H := resolvent x A S K M hx
  dsimp only at *
  rw [← sub_eq_zero, ← mul_eq_zero_iff_left (pow_ne_zero 3 hx), H,
    mul_eq_zero_iff_left (pow_ne_zero 2 hk)]
theorem square_factor (r a b c : ℝ) (ha : a ≠ 0) (h : b^2=a*c) :
    a*r^2-2*b*r+c = (a*r-b)^2/a := by
  field_simp
  nlinarith
theorem leading_positive (x K : ℝ) (hx : 0 < x) (hk : 0 < K) :
    0 < 2*(-K/(x+2))+K := by
  have h : 2*(-K/(x+2))+K=K*x/(x+2) := by field_simp; ring
  rw [h]; positivity
theorem all_m (x a Q M mu t : ℝ) :
    M^2*(x+2)^3/x-Q^2*(x+2)^2-a^2*(x+t+2)*(x-t)-a^2*t*(t+2)-2*a*mu*(x+2)
    = turn x (a^2-a*mu) (a^2+Q^2) M := by
  unfold turn; ring
theorem turning (x A S K M : ℝ) (hx : x ≠ 0) :
    cubic x A S K M=x*(turn x A S M-K) := by
  unfold turn cubic; field_simp
theorem turn_iff (x A S K M : ℝ) (hx : x ≠ 0) :
    cubic x A S K M=0 ↔ turn x A S M=K := by
  rw [turning _ _ _ _ _ hx, mul_eq_zero_iff_left hx, sub_eq_zero]
theorem discriminants (A S K M : ℝ) :
    detQ (2*A-K) (2*M*K) (A^2-K*S) =
    4*K^2*detC (M^2-S) (6*M^2-4*S+2*A) (12*M^2-4*S+4*A-K) (8*M^2) := by
  unfold detQ detC; ring
theorem orbit_square (x A S M : ℝ) (hx : x ≠ 0) :
    let r := M*(x+2)/x
    let D := r^2-2*M*r+S
    (r^2+A)^2-D*turn x A S M=(r^2+A-(x+2)*D)^2 := by
  unfold turn; dsimp only; field_simp; ring
theorem stationary (x A S M : ℝ) (hx : x ≠ 0) :
    let r := M*(x+2)/x
    2*(M^2-S)*x+(6*M^2-4*S+2*A)-8*M^2/x^2 =
      2*(r^2+A-(x+2)*(r^2-2*M*r+S)) := by
  dsimp only; field_simp; ring
theorem radial_bound (x A S M : ℝ) (hx : x ≠ 0) :
    let r := M*(x+2)/x
    let D := r^2-2*M*r+S
    0 < D → turn x A S M ≤ (r^2+A)^2/D := by
  intro r D hd
  rw [le_div_iff₀ hd]
  have h : (r^2+A)^2-D*turn x A S M=(r^2+A-(x+2)*D)^2 := orbit_square _ _ _ _ hx
  nlinarith [sq_nonneg (r^2+A-(x+2)*D)]
theorem dual_inverse (r M : ℝ) (hr : M < r) (hm : 0 < M) :
    let x := 2*M/(r-M)
    M*(x+2)/x=r := by
  have h : 0 < r-M := by linarith
  dsimp only
  field_simp
  ring
theorem contact (x A S M : ℝ) (hx : x ≠ 0)
    (h : 2*(M^2-S)*x+(6*M^2-4*S+2*A)-8*M^2/x^2=0) :
    let r := M*(x+2)/x
    let D := r^2-2*M*r+S
    r^2+A=(x+2)*D ∧ turn x A S M=(x+2)^2*D := by
  intro r D
  have he : 2*(r^2+A-(x+2)*D)=0 := (stationary x A S M hx).symm.trans h
  constructor
  · linarith
  · have hh : turn x A S M-(x+2)^2*D=2*(x+2)*(r^2+A-(x+2)*D) := by
      unfold turn; dsimp [D,r]; field_simp; ring
    linear_combination hh + (x+2)*he
theorem quartic_contact (r A S K M y : ℝ) (h : r^2+A=y*(r^2-2*M*r+S))
    (hk : K=y^2*(r^2-2*M*r+S)) (hy : y*(r-M)=2*r) :
    quartic r A S K M=0 ∧ 4*r*(r^2+A)-2*K*(r-M)=0 := by
  unfold quartic
  rw [h,hk]
  constructor
  · ring
  · linear_combination -2*y*(r^2-2*M*r+S)*hy
theorem turn_slope (x A S M : ℝ) (hx : x ≠ 0) :
    HasDerivAt (fun z => turn z A S M)
      (2*(M^2-S)*x+(6*M^2-4*S+2*A)-8*M^2/x^2) x := by
  have H := hasDerivAt_id' x
  have G := H.add_const 2
  have T := ((((G.pow 3).const_mul (M^2)).div H hx).sub ((G.pow 2).const_mul S)).add (G.const_mul (2*A))
  convert T using 1
  · rfl
  · norm_num; field_simp; ring
theorem strict_slope (x y k c M : ℝ) (hk : 0 ≤ k) (hm : 0 < M) (hx : 0 < x) (hy : x < y) :
    2*k*x+c-8*M^2/x^2 < 2*k*y+c-8*M^2/y^2 := by
  have h : 8*M^2/y^2 < 8*M^2/x^2 := by
    apply div_lt_div_of_pos_left (by positivity) (by positivity)
    nlinarith
  nlinarith [mul_le_mul_of_nonneg_left hy.le hk]
theorem extremal_cutoff (M a mu : ℝ) :
    0 < 6*M^2-4*M^2+2*(a^2-a*mu) ↔ a*mu < M^2+a^2 := by constructor <;> intro h <;> linarith
theorem schwarzschild (M : ℝ) : turn 1 0 0 M = 27*M^2 := by unfold turn; ring
end
end Gap.Orbit
