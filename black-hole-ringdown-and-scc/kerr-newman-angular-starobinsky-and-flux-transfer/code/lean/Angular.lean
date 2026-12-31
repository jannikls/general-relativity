import Mathlib
/- Polynomial certificate in x = Q², l = Q λ, k = 2 ε z/(1-x).
   Column is (p,Qq), and the operator here is Q³ S. -/
namespace Coupled
noncomputable section
set_option maxHeartbeats 6000000
def s (u : ℝ) := 1-u^2
def A (x l k u : ℝ) := 3/2-l+x*k*u
def B (x l k u : ℝ) := 3/2+l+x*k*u
def Y (x l k : ℝ) := l^2-x^2*k^2
def N (x l k : ℝ) :=
  (l-3/2)^2*(Y x l k-9/4+2*x)^2-x^2*k^2*
  ((Y x l k)^2-(9/2-(1-2*x)^2)*Y x l k-(1-2*x)*(3-2*x)*l+117/16-3*x-3*x^2)
def F (x l k : ℝ) := (l-3/2)*(l^2-9/4+2*x)+k^2*x^2*(5/2-2*x-l)
def G (x l k : ℝ) := x*k*(Y x l k+(1-2*x)*l+3*x-15/4)
def a (x l k u : ℝ) := F x l k+u*G x l k-s u*k^2*x*(1-x)^2*(l-3/2+u*k*x)
def h (x l k u : ℝ) :=
  k*((1-2*x)*l^2+(4*x-3)*l-3*x/2+9/4)+k^3*(x^4-u^2*x^2*(1-x)^2)
def j (x l k u : ℝ) :=
  k*((x^2-2*x)*l^2+l*x^2-15*x^2/4+9*x/2)+k^3*x^2*(1-u^2*(1-x)^2)
def da (x l k u : ℝ) :=
  G x l k+2*u*k^2*x*(1-x)^2*(l-3/2+u*k*x)-s u*k^3*x^2*(1-x)^2
def dh (x k u : ℝ) := -2*u*k^3*x^2*(1-x)^2
def P (x l k u : ℝ) := x*(-2-k*u+k^2*s u)+9/4-l^2+x^2*k^2*u^2
def V (x l k u : ℝ) := (1-x)*k*A x l k u+x*k
variable (x l k u : ℝ)

theorem second_p :
    x*(-2-2*u*k+k*(-2*u+k*s u))+A x l k u*B x l k u = P x l k u := by
  unfold A B P s
  ring

theorem second_v :
    (-2*u+k*s u)*A x l k u+(-2*u)*A x l k u+s u*x*k+
    (4*u-x*k*s u)*A x l k u = s u*V x l k u := by
  unfold A V s A
  ring

theorem third_p :
    x*(-x*k+2*(x^2-x)*k^2*u+k*P x l k u+V x l k u*B x l k u) = j x l k u := by
  unfold P V B j A s
  ring

theorem third_v :
    P x l k u*A x l k u+x*((2*u-x*k*s u)*V x l k u+s u*(1-x)*k^2*x) =
    a x l (-k) u := by
  unfold P V a F G Y A s
  ring

theorem map_pp :
    x*da x l k u+x*(1+x)*k*a x l k u+x*h x l k u*B x l k u-j x l k u*A x l (-k) u = 0 := by
  unfold da a h B j A F G Y s
  ring

theorem map_pv :
    x*(2*u*h x l k u+s u*dh x k u)+a x l k u*A x l k u-a x l (-k) u*A x l (-k) u = 0 := by
  unfold dh h a A F G Y s
  ring

theorem map_vp :
    s u*dh x k u+a x l (-k) u*B x l k u-B x l (-k) u*a x l k u-4*u*j x l k u = 0 := by
  unfold dh a B j F G Y s
  ring

theorem map_vv :
    x*da x l (-k) u-x*(1+x)*k*a x l (-k) u+j x l k u*A x l k u-x*h x l k u*B x l (-k) u = 0 := by
  unfold da a j A h B F G Y s
  ring

theorem pole_factorization : N x l k = (F x l k+G x l k)*(F x l k-G x l k) := by
  unfold N F G Y
  ring

theorem determinant :
    a x l k u*a x l (-k) u-s u*h x l k u*j x l k u = N x l k := by
  rw [pole_factorization]
  unfold a h j F G Y s
  ring

theorem conjugate_offdiag : h x l (-k) u = -h x l k u ∧ j x l (-k) u = -j x l k u := by
  unfold h j
  constructor <;> ring

def act (x l k u p v : ℝ) :=
  (a x l k u*p+s u*h x l k u*v, j x l k u*p+a x l (-k) u*v)

theorem composition (p v : ℝ) :
    act x l (-k) u (act x l k u p v).1 (act x l k u p v).2 = (N x l k*p,N x l k*v) := by
  obtain ⟨hb,hc⟩ := conjugate_offdiag x l k u
  simp only [act, hb, hc, neg_neg, ← determinant x l k u]
  apply Prod.ext <;> dsimp <;> ring

theorem north (p v : ℝ) : (act x l k 1 p v).1 = (F x l k+G x l k)*p := by
  simp [act,a,s]

theorem south (p v : ℝ) : (act x l k (-1) p v).1 = (F x l k-G x l k)*p := by
  simp [act,a,s, sub_eq_add_neg]

theorem reflection (p v : ℝ) :
    (act x l (-k) (-u) p (-v)) = ((act x l k u p v).1,-(act x l k u p v).2) := by
  simp only [act, a, h, j, s, F, G, Y]
  apply Prod.ext <;> dsimp <;> ring

theorem pole_elimination :
    F x l k+(5/2-2*x-l)*(Y x l k+(1-2*x)*l+3*x-15/4) = 2*(2*l-3)*(x-1)^2 := by
  unfold F Y
  ring

theorem no_common_zero (hx : 0 < x) (hd : x < 1) (hk : k ≠ 0)
    (hf : F x l k = 0) (hg : G x l k = 0) : False := by
  unfold G at hg
  have he := (mul_eq_zero.mp hg).resolve_left (mul_ne_zero hx.ne' hk)
  have ht := pole_elimination x l k
  rw [hf, he, mul_zero, add_zero] at ht
  have hl := (mul_eq_zero.mp ht.symm).resolve_right (pow_ne_zero 2 (sub_ne_zero.mpr hd.ne))
  have hl' : l = 3/2 := by linarith
  rw [hl'] at he
  unfold Y at he
  nlinarith [sq_pos_of_ne_zero (mul_ne_zero hx.ne' hk)]

theorem pole_square (p m c : ℝ) (hp : p ≠ 0)
    (hn : (F x l k+G x l k)*p = c*m) (hs : (F x l k-G x l k)*m = c*p) :
    N x l k = c^2 := by
  apply mul_right_cancel₀ hp
  rw [pole_factorization]
  linear_combination (F x l k-G x l k)*hn + c*hs

theorem strict_spectral (p m c : ℝ) (hx : 0 < x) (hd : x < 1) (hk : k ≠ 0)
    (hp : p ≠ 0) (hm : m ≠ 0)
    (hn : (F x l k+G x l k)*p = c*m) (hs : (F x l k-G x l k)*m = c*p) :
    0 < N x l k := by
  rw [pole_square x l k p m c hp hn hs]
  apply sq_pos_of_ne_zero
  intro hc
  rw [hc, zero_mul] at hn hs
  have h1 := (mul_eq_zero.mp hn).resolve_right hp
  have h2 := (mul_eq_zero.mp hs).resolve_right hm
  exact no_common_zero x l k hx hd hk (by linarith) (by linarith)

theorem static_form : N x l 0 = (l-3/2)^2*(l^2-9/4+2*x)^2 := by
  simp [N,Y]

theorem static_strict (hx : 0 < x) (he : 9/4 ≤ l^2) (hl : l ≠ 3/2) : 0 < N x l 0 := by
  rw [static_form]
  exact mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr hl)) (sq_pos_of_pos (by linarith))

theorem radial_strict (w : ℝ) (hx : 0 < x) (hn : 0 < N x l k) :
    0 < 2*x*w^2+N x l k/(8*x^3) := by positivity

theorem off_spectrum : N (1/2) (3/2) 1 < 0 := by norm_num [N,Y]

end
end Coupled
