import Spectrum
import Boundary
noncomputable section
set_option maxHeartbeats 6000000
namespace Coupled
section
variable (x l k u : ℝ)
theorem Controls_second_p :
    x*(-2-2*u*k+k*(-2*u+k*s u))+A x l k u*B x l k u = P x l k u := by
  unfold A B P s
  ring

theorem Controls_second_v :
    (-2*u+k*s u)*A x l k u+(-2*u)*A x l k u+s u*x*k+
    (4*u-x*k*s u)*A x l k u = s u*V x l k u := by
  unfold A V s A
  ring

theorem Controls_third_p :
    x*(-x*k+2*(x^2-x)*k^2*u+k*P x l k u+V x l k u*B x l k u) = j x l k u := by
  unfold P V B j A s
  ring

theorem Controls_third_v :
    P x l k u*A x l k u+x*((2*u-x*k*s u)*V x l k u+s u*(1-x)*k^2*x) =
    a x l (-k) u := by
  unfold P V a F G Y A s
  ring

theorem Controls_map_pp :
    x*da x l k u+x*(1+x)*k*a x l k u+x*h x l k u*B x l k u-j x l k u*A x l (-k) u = 0 := by
  unfold da a h B j A F G Y s
  ring

theorem Controls_map_pv :
    x*(2*u*h x l k u+s u*dh x k u)+a x l k u*A x l k u-a x l (-k) u*A x l (-k) u = 0 := by
  unfold dh h a A F G Y s
  ring

theorem Controls_map_vp :
    s u*dh x k u+a x l (-k) u*B x l k u-B x l (-k) u*a x l k u-4*u*j x l k u = 0 := by
  unfold dh a B j F G Y s
  ring

theorem Controls_map_vv :
    x*da x l (-k) u-x*(1+x)*k*a x l (-k) u+j x l k u*A x l k u-x*h x l k u*B x l (-k) u = 0 := by
  unfold da a j A h B F G Y s
  ring

theorem Controls_pole_factorization : N x l k = (F x l k+G x l k)*(F x l k-G x l k) := by
  unfold N F G Y
  ring

theorem Controls_determinant :
    a x l k u*a x l (-k) u-s u*h x l k u*j x l k u = N x l k := by
  rw [pole_factorization]
  unfold a h j F G Y s
  ring

theorem Controls_composition (p v : ℝ) :
    act x l (-k) u (act x l k u p v).1 (act x l k u p v).2 = (N x l k*p,N x l k*v) := by
  obtain ⟨hb,hc⟩ := conjugate_offdiag x l k u
  simp only [act, hb, hc, neg_neg, ← determinant x l k u]
  apply Prod.ext <;> dsimp <;> ring

theorem Controls_north (p v : ℝ) : (act x l k 1 p v).1 = (F x l k+G x l k)*p := by
  simp [act,a,s]

theorem Controls_south (p v : ℝ) : (act x l k (-1) p v).1 = (F x l k-G x l k)*p := by
  simp [act,a,s, sub_eq_add_neg]

theorem Controls_pole_elimination :
    F x l k+(5/2-2*x-l)*(Y x l k+(1-2*x)*l+3*x-15/4) = 2*(2*l-3)*(x-1)^2 := by
  unfold F Y
  ring

theorem Controls_static_form : N x l 0 = (l-3/2)^2*(l^2-9/4+2*x)^2 := by
  simp [N,Y]

theorem Controls_off_spectrum : N (1/2) (3/2) 1 < 0 := by norm_num [N,Y]

end
end Coupled
namespace Coupled
section
variable (x d k E z w : ℝ)
theorem Controls_scaling (Q lam k : ℝ) (hq : Q ≠ 0) :
    Q^6*raw Q lam (Q*k) = N (Q^2) (Q*lam) k := by
  unfold raw N Y
  dsimp
  field_simp
  ring

theorem Controls_fixed_E : (3/2+x*d)^2-9/4 = x*(3*d+x*d^2) := by ring

theorem Controls_grav_factor : F x (3/2+x*d) k+G x (3/2+x*d) k = x^2*grav x d k := by
  unfold F G Y grav
  ring

theorem Controls_em_factor : F x (-3/2+x*d) k+G x (-3/2+x*d) k = x*em x d k := by
  unfold F G Y em
  ring

theorem Controls_opposite (l : ℝ) : F x l k-G x l k = F x l (-k)+G x l (-k) := by
  unfold F G Y
  ring

theorem Controls_grav_product (hx : x ≠ 0) :
    72*radial x (3/2+x*d) k w/x = 144*w^2+9*grav x d k*grav x d (-k) := by
  unfold radial
  rw [pole_factorization, opposite, grav_factor, grav_factor]
  field_simp
  ring

theorem Controls_em_product (hx : x ≠ 0) :
    N x (-3/2+x*d) k/(9*x^2) = em x d k*em x d (-k)/9 := by
  rw [pole_factorization, opposite, em_factor, em_factor]
  field_simp

theorem Controls_spin_two :
    144*w^2+9*grav 0 (E/3) (2*z)*grav 0 (E/3) (-(2*z)) = ch2 E z w := by
  unfold grav ch2
  ring

theorem Controls_spin_one : em 0 (-E/3) (2*z)*em 0 (-E/3) (-(2*z))/9 = ch1 E z := by
  unfold em ch1
  ring

theorem Controls_root_zero : Real.sqrt (9/4 : ℝ) = 3/2 := by
  rw [Real.sqrt_eq_iff_eq_sq] <;> norm_num

theorem Controls_shift_zero : shift E 0 = E/3 := by
  unfold shift
  rw [zero_mul,add_zero,root_zero]
  ring

end
end Coupled
namespace Boundary
section
variable (w s B D x k R d r b : ℝ)
theorem Controls_gamma_h (p t : ℝ) (hw : w ≠ 0) (ht : t ≠ 0) :
    w*s*(2*s/w^2)^2*((1+x^2)*2*p*x/t) =
    p/w^3*(8*s^3*x*(1+x^2))/t := by field_simp; ring

theorem Controls_gamma_i (p t : ℝ) (hw : w ≠ 0) (ht : t ≠ 0) :
    16*D*w*(p/(2*w*t)) = p/w^3*(8*D*w^3)/t := by field_simp; ring

theorem Controls_endpoint_law (JH JI FH FI m t h : ℝ)
    (hi : FI ≠ 0) (hm : m ≠ 0) (ht : t ≠ 0) (hh : h ≠ 0)
    (a : JH = m*FH/h) (c : JI = m*FI/t) : JH/JI = FH/FI*(t/h) := by
  rw [a,c]; field_simp

theorem Controls_weight_det (Q : ℝ) (hn : Q ≠ 0) :
    1/Q-Q = (1-Q^2)/Q := by field_simp

theorem Controls_wr_gap (I O c : ℝ) (hw : w ≠ 0) (hx : x ≠ 0)
    (flux : 8*D*w^3*I = 8*w*B*(k+w^2*B^2) + D*c*O/(x*w^3)) :
    D^2*I/x = D*B*(k+w^2*B^2)/(x*w^2) + D^2*c*O/(8*x^2*w^6) := by
  field_simp at flux ⊢
  linear_combination D*flux

theorem Controls_current_cancel (p u v : ℝ) :
    p*(u+v)*(u-v) = p*u^2-p*v^2 := by ring

theorem Controls_cubic (A : ℝ) :
    2*r*(r^2-2*r+A+x)-(r-1)*(r^2+A) = r^3-3*r^2+(A+2*x)*r+A := by ring

theorem Controls_trap_location (hr : 1 < r) (hd : d ≠ 0) (ht : R*(r-1)=2*r*d) :
    R/d-2 = 2/(r-1) := by
  have hh : r-1 ≠ 0 := by linarith
  field_simp
  linarith

theorem Controls_trap_cancellation (hD : D ≠ 0) (hd : D = 1-x) (hb : b = 2*x/D)
    (ht : R*(r-1) = 2*r*d) (h1 : d ≠ 0) (h2 : R+b*d ≠ 0) :
    -3*(b+2)*(r-x)/d + (2*(r-1)*(R+b*d)+(2*r+2*b*(r-1))*d)/d^2 -
      b*(b+2)*(r-x)/(R+b*d) = 0 := by
  have h := Separation.skew_subprincipal_zero r R d x D b hD hd hb ht
  field_simp
  linear_combination h

theorem Controls_phase_denominator (z c : ℝ) (h : z*d=c^2) (hc : c ≠ 0) :
    c*b/(d*z) = b/c := by rw [mul_comm d, h]; field_simp

theorem Controls_ring_area (A : ℝ) (h : s^2=1-A-x) :
    (1+s)^2+A = 2+2*s-x := by linarith

theorem Controls_trapped_double (y K : ℝ) (hd : d ≠ 0) (hy : y=R/d) (hk : K*d=R^2) :
    d*y^2-2*R*y+K=0 := by
  rw [hy]
  field_simp
  linarith

theorem Controls_static_roots (l : ℝ) :
    (l-1)*(l-1+3) = (-l-2)*(-l-2+3) := by ring

end
end Boundary
end
