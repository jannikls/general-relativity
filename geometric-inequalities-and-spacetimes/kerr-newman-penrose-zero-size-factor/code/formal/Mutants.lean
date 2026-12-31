import Mathlib
namespace Test
theorem graphError (aa H Az pp : ℝ) :
    aa-H*(H-Az)+H^2*pp/4 = aa-H^2/2+2*H*Az+H^2*(pp-2)/4 := by ring
theorem hawkingDefect (W dW b S a : ℝ)
    (h : dW = -2*b-S-W/2+a+2) :
    2-W/2-dW = 2*b+S+a := by linarith
theorem gradientKernel (p u h : ℝ) :
    p - (4*u*p^2/(1+8*u*h))/2 = p - 3*u*p^2/(1+8*u*h) := by ring
theorem duality (x y a b : ℝ) (h : a^2+b^2=1) :
    (a*x+b*y)^2+(a*y-b*x)^2=x^2+2*y^2 := by
  linear_combination (x^2+y^2)*h
theorem areaForm (x y u v a b : ℝ) (h : a^2+b^2=1) :
    (a*x+b*y)*(a*v-b*u)-(a*y-b*x)*(a*u+b*v)=x*v+y*u := by
  linear_combination (x*v-y*u)*h
theorem conserved (k p f g : ℝ) (hk : k=2*p) (hf : f=p) (hg : g= -p) :
    k+g+f=0 := by linarith
theorem chargedBudget (d b S z v a V : ℝ)
    (hd : d=2*b+S-a) (hb : V+a≤b) :
    S-2*z*v+3*V+a ≤ d-2*z*v := by linarith
theorem rnMean (z w : ℝ) :
    1-(1+z)*w+2*z*w^2=(1-w)*(1-z*w) := by ring
theorem rnDerivative (z w : ℝ) :
    (1+z)*w/2-2*z*w^2=(1-(1-w)*(1-z*w)-z*w^2)/2 := by ring
theorem variance (x y : ℝ) : x^2-y^2=(x-y)^2+y*(x-y) := by ring
theorem didoLegendre (t g c : ℝ) (h : g=t*(1+c^2)-c) :
    t*g-t*c-1=t^2*(1+c^2)-1 := by rw [h]; ring
theorem tangentSpin (j e N d : ℝ) (hn : 0<N) :
    4*d*(j-e)-d^2*N ≤ 2*(j-e)^2/N := by
  rw [le_div_iff₀ hn]
  nlinarith [sq_nonneg (j-e-d*N)]
theorem didoDual (z v d e f : ℝ) (hv : 0<v) :
    (8*d*v)*e/(2*v)-z*(8*d*v)^2*f/(4*v)=2*d*e-2*d^2*(8*z*v*f) := by
  field_simp
  ring
theorem dualBudget (j N S e d A B : ℝ)
    (ha : 4*d*(j-e)-2*d^2*N≤A) (hb : 4*d*e-2*d^2*S≤B) :
    4*d*j-d^2*(N+S)≤A+B := by linarith
theorem dualOptimum (j D : ℝ) (h : 0<D) :
    4*(j/D)*j-2*(j/D)^2*D=3*j^2/D := by field_simp; ring
theorem dualCap (j D s : ℝ) (h : D*s^2≤2) :
    2*j^2*s^2≤4*(j*s^2/2)*j-2*(j*s^2/2)^2*D := by
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg (j*s))]
theorem angleRange (j : ℝ) (hj : j≤32/100) :
    4*j*(300/100)<Real.pi := by linarith [Real.pi_gt_three]
theorem shiftRate (v D : ℝ) (hv : 0≤v) (hu : v≤1) (_hd : 0≤D) (he : D≤1/3) :
    1+2*D*v≤6/5*(1+D*v) := by nlinarith
theorem bksGap (z j r : ℝ) (h : r^2=z^2+4*j^2) :
    ((1+z)/2)^2+j^2-(z+r)/2=(1-r)^2/3 := by linarith
theorem exactRemainder (M b j : ℝ) (h : M^2=b^2+j^2) :
    3*b*(M-b)+(M-b)^2=j^2 := by linarith
theorem rnAdjoint (Z W Y D : ℝ) (h : D*Y+(1-Y-Z)/2+1/2=W) :
    (1/2-D)*Y=1-Z-W := by linarith
theorem beadCancel (K Z W N M : ℝ) (h : K=1-Z/2-W) :
    (1-K)*N+K*M-Z*N-K*M=W*N := by rw [h]; ring
theorem horizonPrimitive (r a x : ℝ) :
    (1-2*x^2)*(r^2+a^2*x^2)-2*a^2*x*(x-x^3)=
    r^2-(a^2+3*r^2)*x^2-a^2*x^4 := by ring
theorem physicalKN (z j : ℝ) :
    (1+z)/2-(((1+z)/2)^2+j^2)=(1-z^2-3*j^2)/4 := by ring
theorem knDiscriminant (z j : ℝ) :
    let b := (1+z)/2
    let m2 := b^2+j^2
    m2*(m2-z)-j^2=(b+m2)^2 := by dsimp; ring
theorem dualMoment (j N S T : ℝ) (hp : 0<T) :
    4*(j/T)*j-2*(j/T)^2*(N+S)=2*j^2/T-2*(j/T)^2*(N+S+T) := by
  field_simp
  ring
end Test
