import Bands
-- Independently check the cubic sign at threshold, the curvature remainder
-- for k=1, b=0, L=2 at x=2,y=1 and two other key reductions.
example : KN.cubic (1/4) (-3/4) (1/2) = 0 := by unfold KN.cubic; norm_num
example : (2-1)*(2*(1:ℝ)*2-2*2/4^2) - KN.P 1 0 2 2 + KN.P 1 0 2 1 = 13/12 := by
  unfold KN.P; norm_num
example (D q e : ℝ) (hd : D = 1-q) (h : q*e^2+3*e=4) :
    (e-1)*(4+e) = D*e^2 := by rw [hd]; linear_combination h
example (p t g : ℝ) : -g*t^2*p^2 + g*t^2*p = g*t^2*p*(1-p) := by ring
example (f p dp u v H : ℝ) :
    f*(2*v*(H-p*u)+dp*u^2+2*p*u*v) = 2*f*v*H + f*dp*u^2 := by ring
