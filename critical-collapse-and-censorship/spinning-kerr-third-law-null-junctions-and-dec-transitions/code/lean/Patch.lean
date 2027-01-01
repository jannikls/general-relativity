import Mathlib
noncomputable section
namespace Patch
set_option maxHeartbeats 1500000

def offset (c p : ℝ) := (c^2-1)*p^2
def lapse (r m A : ℝ) := r^2-2*m*r+A
def polar (y A : ℝ) := A-y^2

theorem radial_conversion (r m A c p : ℝ) :
    lapse (c*r) (c*m) (c^2*(A+offset c p)) =
      c^2*(lapse r m A+offset c p) := by unfold lapse; ring

theorem angular_conversion (y A c p : ℝ) :
    polar (c*y) (c^2*(A+offset c p)) = c^2*(polar y A+offset c p) := by
  unfold polar; ring

theorem radial_velocity {u R p : ℝ} (h : u^2=p^2-R) (c : ℝ) :
    (c^3*u)^2=(c^4*p)^2-c^4*(c^2*(R+offset c p)) := by
  unfold offset
  rw [mul_pow _ u,h]
  ring

theorem polar_velocity {v D p : ℝ} (h : v^2=D-p^2) (c : ℝ) :
    (c^3*v)^2=c^4*(c^2*(D+offset c p))-(c^4*p)^2 := by
  unfold offset
  rw [mul_pow _ v,h]
  ring

theorem null_graph {u v R D p K : ℝ} (hr : R ≠ 0) (hd : D ≠ 0)
    (hu : u^2=p^2-K*R) (hv : v^2=K*D-p^2) :
    (u^2-p^2)/R + (v^2+p^2)/D=0 := by
  rw [hu,hv];field_simp;ring

theorem graph_annihilator {p : ℝ} (hp : p ≠ 0) (U V x y : ℝ) :
    U*x+V*y-p*((U*x+V*y)/p)=0 := by field_simp;ring

theorem stationary_norm {c S : ℝ} (hc : 0<c) (hS : 0<S) (D R t : ℝ) :
    (c^2*(D+t)-c^2*(R+t))/(c^2*S)=(D-R)/S := by
  field_simp;ring

theorem square_pullback {R D S F p K u v : ℝ} (hr : 0<R) (hd : 0<D)
    (hf : 0<F) (hp : 0<p) (hs : F*S=D-R)
    (hu : u^2=p^2-K*R) (hv : v^2=K*D-p^2) (x y : ℝ) :
    S*(x^2/R+y^2/D)-R*D/F*((u*x/R+v*y/D)/p)^2=(v*x-u*y)^2/(F*p^2) := by
  field_simp
  ring_nf
  simp only [hu,hv]
  ring_nf
  linear_combination (D*p^2*x^2+R*p^2*y^2)*hs

theorem radial_shift {F R t : ℝ} (hf : 0<F) (hr : 0<R) (ht : 0<R+t)
    (y r D : ℝ) (h : F*(r+y)=D-R) :
    (y-(D+t)/F)/(R+t) - (y-D/F)/R = t*r/(R*(R+t)) := by
  field_simp
  linear_combination -t*h

theorem polar_shift {F D t : ℝ} (hf : 0<F) (hd : 0<D) (ht : 0<D+t) (y : ℝ) :
    (y-(D+t)/F)/(D+t) - (y-D/F)/D = -t*y/(D*(D+t)) := by
  field_simp;ring

def induced (F p u v x y a H : ℝ) := F*(a+H)^2+(v*x-u*y)^2/(F*p^2)

theorem identical_metric {c F p : ℝ} (hc : 0<c) (hf : 0<F) (hp : 0<p)
    (u v x y a H L : ℝ) :
    induced F (c^4*p) (c^3*u) (c^3*v) (c*x) (c*y) (a-L) (H+L) =
    induced F p u v x y a H := by
  unfold induced
  field_simp;ring

theorem gradient_jump {c S : ℝ} (hc : 0<c) (hs : 0<S) (p R D x y : ℝ) :
    ((R+offset c p)*x^2+(D+offset c p)*y^2)/(c^2*S)-(R*x^2+D*y^2)/S =
    (1-c^2)*((R-p^2)*x^2+(D-p^2)*y^2)/(c^2*S) := by
  unfold offset;field_simp;ring

theorem nonzero_jump {k a b t : ℝ} (h : t-2*k*a ≠ t-2*k*b) : a ≠ b := by
  intro he;exact h (by rw [he])

theorem sub_to_extremal :
    (13:ℝ)/16 < 1^2 ∧ 2^2*((13:ℝ)/16+offset 2 (1/4))=(2*1)^2 ∧
    (1:ℝ) ≠ 2*1 := by norm_num [offset]

theorem patch_point :
    let R := lapse (47/32) 1 (13/16)
    let D := polar (1/2) (13/16)
    0 < R ∧ R < (1/4)^2 ∧ (1/4)^2 < D ∧ 0 < R+offset 2 (1/4) := by
  norm_num [lapse,polar,offset]

theorem jump_point :
    let r : ℝ := 47/32
    let y : ℝ := 1/2
    let S := r^2+y^2
    let x := 2*(y^2-r^2)/S^2
    let z := -4*r*y/S^2
    let R := lapse r 1 (13/16)
    let D := polar y (13/16)
    (1-2^2)*((R-(1/4)^2)*x^2+(D-(1/4)^2)*z^2)/(2^2*S) ≠ 0 := by
  norm_num [lapse,polar]
end Patch
