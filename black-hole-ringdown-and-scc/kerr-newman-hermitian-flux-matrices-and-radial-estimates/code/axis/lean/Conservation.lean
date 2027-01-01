import Flux
namespace KN
noncomputable section
set_option maxHeartbeats 32000000
set_option maxRecDepth 8192

-- h=r-1 is the differentiation variable. Along a radial line d-h² is constant.
def rad (h d : ℝ) (F : ℝ → ℝ → ℝ) := deriv (fun t => F t (t^2+(d-h^2))) h
def ar (D u y h d : ℝ) := b11 D h d u y
def br (D u y h d : ℝ) := bb D h d u+bc D h d u*y^2
def ci (D u y h d : ℝ) := ii D h d u*y+ic D h d*y^3
def er (D u y h d : ℝ) := ee D h d u*y+ec D h d*y^3
def phase (D y h d : ℝ) := y*(mid D h d+(1-D)*d)

theorem slope_mul (k h : ℝ) : deriv (HMul.hMul k : ℝ → ℝ) h = k := by
  simp
theorem slope_add (k h : ℝ) : deriv (HAdd.hAdd k : ℝ → ℝ) h = 1 := by
  simp

theorem radial_path (A q h t : ℝ) :
    t^2+((h^2+A+q-1)-h^2) = (t+1)^2-2*(t+1)+A+q := by ring

theorem flat_first (D u y h d : ℝ) :
    rad h d (ar D u y)+2*(2*(1-D)*y*(h+D)*br D u y h d+
      ((1-D)*u+3)*ci D u y h d) = 0 := by
  unfold rad ar br ci b11 aa ac bb bc ii ic ff st mid rot
  simp (disch := fun_prop) only [deriv_fun_add,deriv_fun_sub,deriv_fun_mul,deriv_fun_pow,deriv_const',deriv_id'',slope_mul]
  ring

theorem flat_second (D u y h d : ℝ) :
    d*rad h d (er D u y)-4*h*er D u y h d+
      2*(2*y*(h+D)*br D u y h d+u*ci D u y h d) = 0 := by
  unfold rad er br ci ee ec bb bc ii ic ff st mid rot
  simp (disch := fun_prop) only [deriv_fun_add,deriv_fun_sub,deriv_fun_mul,deriv_fun_pow,deriv_const',deriv_id'',slope_mul]
  ring

theorem flat_real (D u y h d : ℝ) :
    d*rad h d (br D u y)-2*h*br D u y h d+
      2*y*(h+D)*ar D u y h d+2*(1-D)*d*y*(h+D)*er D u y h d+
      2*phase D y h d*ci D u y h d = 0 := by
  unfold rad er ar br ci phase b11 aa ac ee ec bb bc ii ic ff st mid rot
  simp (disch := fun_prop) only [deriv_fun_add,deriv_fun_sub,deriv_fun_mul,deriv_fun_pow,deriv_const',deriv_id'',slope_mul]
  ring

theorem flat_imag (D u y h d : ℝ) :
    d*rad h d (ci D u y)-2*h*ci D u y h d+u*ar D u y h d+
      d*((1-D)*u+3)*er D u y h d-2*phase D y h d*br D u y h d = 0 := by
  unfold rad er ar br ci phase b11 aa ac ee ec bb bc ii ic ff st mid rot
  simp (disch := fun_prop) only [deriv_fun_add,deriv_fun_sub,deriv_fun_mul,deriv_fun_pow,deriv_const',deriv_id'',slope_add,slope_mul]
  ring

-- w=x+iy and Q Δ w♯=z+it. X=2 (omega/D)(r-q), k=q*u+3, f=omega*P.
theorem flat_current (a b c e x y z t : ℝ → ℝ)
    (r h d X q u k f a1 b1 c1 e1 x1 y1 z1 t1 : ℝ) (hd : d ≠ 0)
    (ha : HasDerivAt a a1 r) (hb : HasDerivAt b b1 r) (hc : HasDerivAt c c1 r)
    (he : HasDerivAt e e1 r) (hx : HasDerivAt x x1 r) (hy : HasDerivAt y y1 r)
    (hz : HasDerivAt z z1 r) (ht : HasDerivAt t t1 r)
    (fa : a1+2*(q*X*b r+k*c r) = 0)
    (fe : d*e1-4*h*e r+2*(X*b r+u*c r) = 0)
    (fb : d*b1-2*h*b r+X*a r+d*q*X*e r+2*f*c r = 0)
    (fc : d*c1-2*h*c r+u*a r+d*k*e r-2*f*b r = 0)
    (rx : d*x1=X*z r+u*t r) (ry : d*y1=X*t r-u*z r)
    (rz : d*z1=d*(q*X*x r-k*y r)-2*h*z r-2*f*t r)
    (rt : d*t1=d*(q*X*y r+k*x r)-2*h*t r+2*f*z r) :
    HasDerivAt (fun s => a s*(x s*x s+y s*y s)+e s*(z s*z s+t s*t s)
      +2*b s*(x s*z s+y s*t s)+2*c s*(x s*t s-y s*z s)) 0 r := by
  have H := (((ha.mul ((hx.mul hx).add (hy.mul hy))).add (he.mul ((hz.mul hz).add (ht.mul ht)))).add
    ((hb.const_mul 2).mul ((hx.mul hz).add (hy.mul ht)))).add
    ((hc.const_mul 2).mul ((hx.mul ht).sub (hy.mul hz)))
  apply H.congr_deriv
  simp only [Pi.mul_apply, Pi.add_apply, Pi.sub_apply]
  apply mul_left_cancel₀ hd
  linear_combination d*((x r)^2+(y r)^2)*fa + ((z r)^2+(t r)^2)*fe +
    2*(x r*z r+y r*t r)*fb + 2*(x r*t r-y r*z r)*fc +
    2*(a r*x r+b r*z r+c r*t r)*rx + 2*(a r*y r+b r*t r-c r*z r)*ry +
    2*(e r*z r+b r*x r-c r*y r)*rz + 2*(e r*t r+b r*y r+c r*x r)*rt

theorem physical_current (Q D h d u y x v z t : ℝ) :
    b11 D h d u y*(x^2+v^2)+b22 Q D h d u y*(z^2+t^2)
      +2*b21r Q D h d u y*(x*z+v*t)+2*b21i Q D h d u y*(x*t-v*z) =
    ar D u y h d*(x^2+v^2)+er D u y h d*((Q*d*z)^2+(Q*d*t)^2)
      +2*br D u y h d*(x*(Q*d*z)+v*(Q*d*t))+2*ci D u y h d*(x*(Q*d*t)-v*(Q*d*z)) := by
  unfold ar br ci er b22 b21r b21i
  ring

end
end KN
