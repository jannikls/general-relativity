import Cls
open Cls
namespace Elliptic

def b11 (t s : ℚ) := (6*t^3*s^3-9*t^3*s^2+9*t^3*s-7*t^3+21*t^2*s^2-5*t^2*s+6*t^2-6*t*s^3+13*t*s^2-21*t*s+9*t-s^3-15*s^2)/9
def b22 (t s : ℚ) := (6*t^3*s^3-6*t^3*s-t^3+9*t^2*s^3-21*t^2*s^2-11*t^2*s+11*t^2-21*t*s^3+7*t*s^2+41*t*s+5*s^3-10*s^2-9*s)/9
def bf (t s : ℚ) := (11*t^4+12*t^3*s^3-18*t^3*s^2-26*t^3*s-14*t^3+18*t^2*s^3+26*t^2*s+12*t^2+2*t*s^3-22*t*s^2+20*t*s+6*t-11*s^4+10*s^3-20*s^2-6*s)/18
def b1 (t s : ℚ) := (t-s)^2*(3*t*s+t+s-11)/18
def b2 (t s : ℚ) := -(12*t^3*s^3-9*t^3*s-t^3-6*t^2*s^2+t^2*s-15*t^2-9*t*s^3+t*s^2+42*t*s-s^3-15*s^2)/18
def bc (t s : ℚ) := -t*s*(t+1)^2*(s-1)^2*(t-s)*(t*s-2*t-2*s+1)
def n (t s : ℚ) := t^3*s^3-(t^3*s+t*s^3)/2-t^2*s^2+(t^2+s^2+4*t*s)/6
def P (t : ℚ) := t^3-t
def nt (t s : ℚ) := 3*t^2*s^3-(3*t^2*s+s^3)/2-2*t*s^2+(2*t+4*s)/6
def ntt (t s : ℚ) := 6*t*s^3-3*t*s-2*s^2+1/3
def clearedH (t s : ℚ) := P t*((t-s)^2*ntt t s-10*(t-s)*nt t s+30*n t s)
    +(3*t^2-1)*((t-s)^2*nt t s-5*(t-s)*n t s)

theorem rods_B_left (t : ℚ) : b22 t (-1) = b1 t (-1) := by unfold b22 b1; ring
theorem rods_B_right (s : ℚ) : b11 1 s = b2 1 s := by unfold b11 b2; ring
theorem circle_B_one (t s : ℚ) : b1 t s = b1 s t := by unfold b1; ring
theorem circle_B_two (t s : ℚ) : b2 t s = b2 s t := by unfold b2; ring
theorem reduced_B_radial (t s : ℚ) :
    b11 t s + b1 t s + b2 t s = -(b22 s t + b1 s t + b2 s t) := by unfold b11 b22 b1 b2; ring
theorem reduced_B_phi (t s : ℚ) :
    bf t s + b1 t s + b2 t s = -(bf s t + b1 s t + b2 s t) := by unfold bf b1 b2; ring
theorem reduced_B_cross (t s : ℚ) :
    (s+1)^2*(t-1)^2*bc t s = -(t+1)^2*(s-1)^2*bc s t := by unfold bc; ring
theorem lapse_even (t s : ℚ) : n t s = n s t := by unfold n; ring
theorem separation_identity (t s : ℚ) : clearedH t s = clearedH s t := by
  unfold clearedH P ntt nt n; ring
theorem laplace_factor (t s : ℚ) : P t-P s = (t-s)*(t^2+t*s+s^2-1) := by unfold P; ring
theorem lapse_on_diagonal (t : ℚ) : n t t = (P t)^2 := by unfold n P; ring
theorem diagonal_A1 (t : ℚ) : py1 t t = (P t)^2 := by unfold py1 P; ring
theorem diagonal_A2 (t : ℚ) : py2 t t = -(P t)^2 := by unfold py2 P; ring
theorem diagonal_B1 (t : ℚ) : b1 t t = 0 := by unfold b1; ring
theorem diagonal_B2 (t : ℚ) : b2 t t = -(2/3)*(P t)^2 := by unfold b2 P; ring
theorem full_det : (1:ℚ)*(-2/3)-0*(-1) = -2/3 := by norm_num
theorem independent (a b : ℚ) (h1 : a=0) (h2 : -a-2/3*b=0) : a=0 ∧ b=0 := by constructor <;> linarith
theorem electric_y1 (t : ℚ) : -2/3*n t t+2/3*py1 t t-2*b1 t t = 0 := by
  rw [lapse_on_diagonal,diagonal_A1,diagonal_B1]; ring
theorem electric_y2 (t : ℚ) : -2/3*n t t+2/3*py2 t t-2*b2 t t = 0 := by
  rw [lapse_on_diagonal,diagonal_A2,diagonal_B2]; ring
theorem lapse_base (u : ℚ) : -2*u/3 + (-2*u/3-2*u/3+2*u) = 0 := by ring
theorem flip_y2 (t s : ℚ) (h1 : t ≠ 0) (h2 : s ≠ 0) (h3 : t-1 ≠ 0) (h4 : s-1 ≠ 0) :
    ((t-1)*s/(t*(s-1)))*((s-1)*t/(s*(t-1))) = 1 := by field_simp
theorem reduced_gtt (t s : ℚ) :
    (t+1)*(1-s)^2*(-s)*(s+1)*(t-1) = s*(1-s)*(s+1)*(t-1)*(t+1)*(s-1) := by ring
theorem reduced_gss (t s : ℚ) :
    (1-s)*(t+1)^2*t*(s+1)*(t-1) = t*(t-1)*(t+1)*(-1-s)*(t+1)*(s-1) := by ring
theorem angular_gauge (t s C : ℚ) : -C*(t+s)/(t-s) = -(-C*(s+t)/(s-t)) := by
  rw [show s-t=-(t-s) by ring, add_comm s t, div_neg]; ring
theorem axis_A_t (s : ℚ) : (-1-3*s)/3 = (-2-2*s)/6 +4*s*(-1/6) := by ring
theorem axis_A_s (t : ℚ) : (-1+3*t)/3 = (-2+2*t)/6 +4*t*(1/6) := by ring
theorem axis_B_t (s : ℚ) : (6*s^3-9*s^2+9*s-7)/9 = (12*s^3-18*s^2-26*s-14)/18+4*s*(11/18) := by ring
theorem axis_B_s (t : ℚ) : (6*t^3+9*t^2-21*t+5)/9 = (12*t^3+18*t^2+2*t+10)/18+4*t*(-11/18) := by ring
theorem electric_gauge : (2:ℚ)/3*(-1/6)-2*(11/18) = -4/3 := by norm_num
theorem spin_cancel (u v C w : ℚ) (h : u = v+4*w*C) : u-(v+4*w*C+w)+w = 0 := by rw [h]; ring
theorem angular_fourier (m : ℚ) (hm : m=2 ∨ m= -2) : m^2=4 := by rcases hm with rfl|rfl <;> norm_num
theorem einstein_trace (r : ℚ) (h : r-6*r/2=0) : r=0 := by linarith
end Elliptic
#print axioms Elliptic.rods_B_left
#print axioms Elliptic.rods_B_right
#print axioms Elliptic.circle_B_one
#print axioms Elliptic.circle_B_two
#print axioms Elliptic.reduced_B_radial
#print axioms Elliptic.reduced_B_phi
#print axioms Elliptic.reduced_B_cross
#print axioms Elliptic.lapse_even
#print axioms Elliptic.separation_identity
#print axioms Elliptic.laplace_factor
#print axioms Elliptic.lapse_on_diagonal
#print axioms Elliptic.diagonal_A1
#print axioms Elliptic.diagonal_A2
#print axioms Elliptic.diagonal_B1
#print axioms Elliptic.diagonal_B2
#print axioms Elliptic.full_det
#print axioms Elliptic.independent
#print axioms Elliptic.electric_y1
#print axioms Elliptic.electric_y2
#print axioms Elliptic.lapse_base
#print axioms Elliptic.flip_y2
#print axioms Elliptic.reduced_gtt
#print axioms Elliptic.reduced_gss
#print axioms Elliptic.angular_gauge
#print axioms Elliptic.axis_A_t
#print axioms Elliptic.axis_A_s
#print axioms Elliptic.axis_B_t
#print axioms Elliptic.axis_B_s
#print axioms Elliptic.electric_gauge
#print axioms Elliptic.spin_cancel
#print axioms Elliptic.angular_fourier
#print axioms Elliptic.einstein_trace
