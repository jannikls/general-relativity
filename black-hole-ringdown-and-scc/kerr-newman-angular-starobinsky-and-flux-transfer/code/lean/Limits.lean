import Angular

namespace Coupled
noncomputable section
open Filter Topology
set_option maxHeartbeats 4000000
def raw (Q lam t : ℝ) :=
  let C := 3/(2*Q)
  let g := 1/Q-2*Q
  let X := lam^2-t^2
  (lam-C)^2*(X-C^2+2)^2-t^2*(X^2-(2*C^2-g^2)*X-g*(3/Q^2-2)*lam+
    117/(16*Q^4)-3/Q^2-3)

theorem scaling (Q lam k : ℝ) (hq : Q ≠ 0) :
    Q^6*raw Q lam (Q*k) = N (Q^2) (Q*lam) k := by
  unfold raw N Y
  dsimp
  field_simp
  ring

theorem raw_spectral (Q lam k p m c : ℝ) (hq : Q ≠ 0) (hd : Q^2 < 1) (hk : k ≠ 0)
    (hp : p ≠ 0) (hm : m ≠ 0)
    (hn : (F (Q^2) (Q*lam) k+G (Q^2) (Q*lam) k)*p = c*m)
    (hs : (F (Q^2) (Q*lam) k-G (Q^2) (Q*lam) k)*m = c*p) :
    0 < raw Q lam (Q*k) := by
  have H := strict_spectral _ _ _ p m c (sq_pos_of_ne_zero hq) hd hk hp hm hn hs
  rw [← scaling Q lam k hq] at H
  exact pos_of_mul_pos_right H (by positivity)

def grav (x d k : ℝ) :=
  d^3*x+3*d^2+2*d-k^3*x+k^2*(-d*x-2*x+1)+k*(d^2*x-2*d*x+4*d)
def em (x d k : ℝ) :=
  d^3*x^2-6*d^2*x+2*d*x+9*d-k^3*x^2+k^2*(-d*x^2-2*x^2+4*x)+
  k*(d^2*x^2-2*d*x^2-2*d*x+6*x-3)-6
def ch2 (E z w : ℝ) := E^2*(E+2)^2-8*z^2*E*(5*E-6)+144*z^4+144*w^2
def ch1 (E z : ℝ) := (E+2)^2-4*z^2
def shift (E x : ℝ) := E/(Real.sqrt (9/4+x*E)+3/2)
def freq (z x : ℝ) := 2*z/(1-x)
def radial (x l k w : ℝ) := 2*x*w^2+N x l k/(8*x^3)
variable (x d k E z w : ℝ)

theorem rationalized (he : 0 ≤ 9/4+x*E) :
    3/2+x*shift E x = Real.sqrt (9/4+x*E) := by
  unfold shift
  have hh : Real.sqrt (9/4+x*E)+3/2 ≠ 0 := by positivity
  rw [← mul_div_assoc, ← eq_sub_iff_add_eq', div_eq_iff hh]
  nlinarith [Real.sq_sqrt he]

theorem fixed_E : (3/2+x*d)^2-9/4 = x*(3*d+x*d^2) := by ring

theorem grav_factor : F x (3/2+x*d) k+G x (3/2+x*d) k = x^2*grav x d k := by
  unfold F G Y grav
  ring

theorem em_factor : F x (-3/2+x*d) k+G x (-3/2+x*d) k = x*em x d k := by
  unfold F G Y em
  ring

theorem opposite (l : ℝ) : F x l k-G x l k = F x l (-k)+G x l (-k) := by
  unfold F G Y
  ring

theorem grav_product (hx : x ≠ 0) :
    72*radial x (3/2+x*d) k w/x = 144*w^2+9*grav x d k*grav x d (-k) := by
  unfold radial
  rw [pole_factorization, opposite, grav_factor, grav_factor]
  field_simp
  ring

theorem em_product (hx : x ≠ 0) :
    N x (-3/2+x*d) k/(9*x^2) = em x d k*em x d (-k)/9 := by
  rw [pole_factorization, opposite, em_factor, em_factor]
  field_simp

theorem spin_two :
    144*w^2+9*grav 0 (E/3) (2*z)*grav 0 (E/3) (-(2*z)) = ch2 E z w := by
  unfold grav ch2
  ring

theorem spin_one : em 0 (-E/3) (2*z)*em 0 (-E/3) (-(2*z))/9 = ch1 E z := by
  unfold em ch1
  ring

theorem root_zero : Real.sqrt (9/4 : ℝ) = 3/2 := by
  rw [Real.sqrt_eq_iff_eq_sq] <;> norm_num

theorem shift_zero : shift E 0 = E/3 := by
  unfold shift
  rw [zero_mul,add_zero,root_zero]
  ring

theorem shift_cont : ContinuousAt (shift E) 0 := by
  unfold shift
  fun_prop (disch := norm_num [root_zero])

theorem freq_cont : ContinuousAt (freq z) 0 := by
  unfold freq
  fun_prop (disch := norm_num)

theorem grav_limit :
    Tendsto (fun y => 72*radial y (3/2+y*shift E y) (freq z y) w/y)
      (𝓝[≠] (0:ℝ)) (𝓝 (ch2 E z w)) := by
  let f := fun y => 144*w^2+9*grav y (shift E y) (freq z y)*grav y (shift E y) (-(freq z y))
  have h1 := shift_cont E
  have h2 := freq_cont z
  have hf : ContinuousAt f 0 := by unfold f grav; fun_prop
  have he : f 0 = ch2 E z w := by
    unfold f
    rw [shift_zero]
    simpa [freq] using spin_two E z w
  rw [← he]
  apply (hf.tendsto.mono_left nhdsWithin_le_nhds).congr'
  filter_upwards [self_mem_nhdsWithin] with y hy
  exact (grav_product y _ _ w hy).symm

theorem em_limit :
    Tendsto (fun y => N y (-3/2+y*(-shift E y)) (freq z y)/(9*y^2))
      (𝓝[≠] (0:ℝ)) (𝓝 (ch1 E z)) := by
  let f := fun y => em y (-shift E y) (freq z y)*em y (-shift E y) (-(freq z y))/9
  have h1 := shift_cont E
  have h2 := freq_cont z
  have hf : ContinuousAt f 0 := by unfold f em; fun_prop
  have he : f 0 = ch1 E z := by
    unfold f
    rw [shift_zero]
    simpa [freq,neg_div] using spin_one E z
  rw [← he]
  apply (hf.tendsto.mono_left nhdsWithin_le_nhds).congr'
  filter_upwards [self_mem_nhdsWithin] with y hy
  exact (em_product y _ _ hy).symm

end
end Coupled
