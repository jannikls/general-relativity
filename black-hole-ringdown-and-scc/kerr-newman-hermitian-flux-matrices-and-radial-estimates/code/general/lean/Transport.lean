import MatrixFlux
namespace KN
noncomputable section
set_option maxHeartbeats 3000000
-- Directional derivatives with x'=1, d'=2x, u'=2pt, v'=2pu-tx.
def dxX (p l x v d t u : ℝ) :=
  let h := 2*p*u-t*x
  let g := 2*p*t
  (-8)*h*(v^2+x^2)-8*v*(2*v*h+2*x)
  +8*x*((l^2+u^2-9*p^2+2)*v+2*p*u*x-3*t*v^2-t*x^2)
  +4*d*(2*u*g*v+(l^2+u^2-9*p^2+2)*h+2*p*(g*x+u)-6*t*v*h-2*t*x)
  +4*x*d*t*(l^2+u^2-19*p^2-2*p*l-6*t*v+4)
  +d^2*t*(2*u*g-6*t*h)-6*x*d^2*t^3
def dxY (p l x v d t u : ℝ) :=
  let h := 2*p*u-t*x
  let g := 2*p*t
  4*(2*x*v+d*h)*((3*p-l)*v-u*x)+4*d*v*((3*p-l)*h-g*x-u)
  +4*x*d*((3*p-l)*(9*p^2-l^2-2)+(10*p-2*l)*t*v+(l-p)*u^2)
  +d^2*((10*p-2*l)*t*h+2*(l-p)*u*g)+6*x*d^2*(p-l)*t^2
def dxZ (p l x v d t u : ℝ) :=
  let h := 2*p*u-t*x
  let g := 2*p*t
  4*(2*x*v+d*h)*((3*p-l)*x+u*v)+4*d*v*((3*p-l)+g*v+u*h)
  +4*x*d*((3*p^2+2*p*l-l^2+2*t*v-u^2-2)*u+4*p*t*x)
  +d^2*((2*t*h-2*u*g)*u+(3*p^2+2*p*l-l^2+2*t*v-u^2-2)*g+4*p*t)
  +6*x*d^2*t^2*u+d^3*t^2*g
def dxT (p l x v d t u : ℝ) :=
  let h := 2*p*u-t*x
  let g := 2*p*t
  4*x*d*(-2*v*((3*p-l)^2+u^2)+d*t*(l^2+u^2-3*p^2-2*p*l)-d^2*t^3)
  +d^2*(-2*h*((3*p-l)^2+u^2)-4*v*u*g+2*x*t*(l^2+u^2-3*p^2-2*p*l)
    +2*d*t*u*g-4*x*d*t^3)

variable (p l x v d t u : ℝ)

theorem transport11 : d*dxX p l x v d t u +
    2*(u*Y p l x v d t u+(3*p+l)*Z p l x v d t u) = 0 := by
  unfold dxX Y Z
  ring

theorem transport21_real :
    d*dxY p l x v d t u + d*u*X p l x v d t u - 4*x*Y p l x v d t u +
      2*(v+t*d)*Z p l x v d t u + u*T p l v d t u = 0 := by
  unfold dxY X Y Z T
  ring

theorem transport21_imag :
    d*dxZ p l x v d t u - d*(3*p-l)*X p l x v d t u - 4*x*Z p l x v d t u -
      2*(v+t*d)*Y p l x v d t u + (3*p+l)*T p l v d t u = 0 := by
  unfold dxZ X Y Z T
  ring

theorem transport22 : d*dxT p l x v d t u +
    2*d*(u*Y p l x v d t u-(3*p-l)*Z p l x v d t u)-8*x*T p l v d t u = 0 := by
  unfold dxT T Y Z
  ring

theorem car_derivative :
    2*u*(2*p*t) - 2*t*(2*p*u-t*x) - t^2*(2*x) = 0 := by ring

theorem radial_dispersion :
    (v+t*d)^2-(u^2+l^2)*d = v^2-car l v d t u*d := by unfold car; ring

theorem reduced_hermitian_det (a b c e : ℝ) :
    (a:ℂ)*e-((b:ℂ)-Complex.I*c)*(b+Complex.I*c) = ↑(detH a b c e) := by
  unfold detH
  push_cast
  linear_combination (c:ℂ)^2 * Complex.I_sq

theorem horizon_X : X p l x v 0 t u = -8*v*(v^2+x^2) := by simp [X]
theorem horizon_Y : Y p l x v 0 t u = 0 := by simp [Y]
theorem horizon_Z : Z p l x v 0 t u = 0 := by simp [Z]
theorem horizon_T : T p l v 0 t u = 0 := by simp [T]

theorem cubic_norm (k : ℝ) :
    (v*(4*v^2-3*k*d))^2 - (4*v^2-k*d)^2*(v^2-k*d) = (k*d)^3 := by ring

theorem cubic_nonzero (k : ℝ) (hk : 0 < k) (hd : 0 < d) :
    v*(4*v^2-3*k*d) ≠ 0 ∨ 4*v^2-k*d ≠ 0 := by
  by_contra! h
  have aux := cubic_norm v d k
  rw [h.1,h.2] at aux
  have pos : 0 < (k*d)^3 := by positivity
  linarith

theorem m_zero_K (Q z : ℝ) :
    K Q l z 0 = l^2 - (2*Q*z/(1-Q^2))^2 := by
  unfold K
  rw [div_pow]
  ring

theorem zero_rotation_N (Q m : ℝ) :
    N Q l 0 m = (l-3*(1/(2*Q)))^2*(l^2-9*(1/(2*Q))^2+2)^2 := by
  simp [N, angN, K]

theorem joint_reversal_K (Q z m : ℝ) : K Q l (-z) (-m) = K Q l z m := by
  unfold K
  ring

theorem joint_reversal_N (Q z m : ℝ) : N Q l (-z) (-m) = N Q l z m := by
  unfold N
  rw [joint_reversal_K, neg_sq]

theorem joint_reversal_c (Q a w m : ℝ) :
    fluxC Q l a (-w) (-m) = fluxC Q l a w m := by
  unfold fluxC
  rw [neg_sq,mul_neg,joint_reversal_N]

theorem charge_reversal_K (Q z m : ℝ) : K (-Q) (-l) z m = K Q l z m := by
  simp [K]

theorem charge_reversal_N (Q z m : ℝ) : N (-Q) (-l) z m = N Q l z m := by
  unfold N
  rw [charge_reversal_K,neg_sq,mul_neg,div_neg]
  unfold angN
  ring

theorem physical_det_reversal {Q : ℝ} (hq : Q ≠ 0) (hd : 1-Q^2 ≠ 0) (a w m r : ℝ) :
    physicalDet Q l a (-w) (-m) r = physicalDet Q l a w m r := by
  apply neg_injective
  rw [all_m_determinant hq hd, all_m_determinant hq hd, joint_reversal_c]

end
end KN
