import Angular
import Trapping
import Bulk
open Angular Trapping Bulk
set_option maxHeartbeats 2600000
set_option linter.unusedVariables false
theorem witness01 : ¬ (∀ (h : ℝ) (h0 : 0 ≤ h) (hu : h ≤ 2/5),
    17/25 ≤ 1-(2+h)^2/16) := by
  intro h
  have bad := h (2/5) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness02 : ¬ (∀ (h : ℝ) (h0 : 0 ≤ h) (hu : h ≤ 2/5),
    6/9 ≤ 1-(4-h)^2/36) := by
  intro h
  have bad := h 0 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness03 : ¬ (∀ (Q d : ℝ) (hq : 0 < Q) (h1 : Q < 1) (hd : 0 < d)
    (he : Q*d^2+3*d=4*Q),
    2*Q/(1-Q^2)*d-2*Q^2/(1-Q^2) = 7*d^2/(16-d^2)) := by
  intro h
  have bad := h (2/5) (1/2) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness04 : ¬ (∀ (C d b l h : ℝ) (hd : d^2+2*C*d=4)
    (hb : 2*C*b=3*(l+1)) (hh : b*d-(l-1)=h),
    5*b-d*(2+h+4*l)=0) := by
  intro h
  have bad := h (15/4) (1/2) (20/21) (29/21) (2/21) (by norm_num) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness05 : ¬ (∀ (h s z b Y R A B : ℝ),
    density h s z b Y R A B =
    (Y-z*(2+h)*s*A/4)^2+(R-z*(4-h)*s*B/6)^2+
    (1-(2+h)^2/16)*(z*s*A)^2+(1-(4-h)^2/36)*(z*s*B)^2+
    2*(z*b)^2*(A^2+B^2)) := by
  intro h
  have bad := h 0 0 1 1 0 0 1 0
  norm_num [Angular.density] at bad

theorem witness06 : ¬ (∀ (Q : ℝ) (hn : 1-Q^2 ≠ 0),
    (1+2*Q^2/(1-Q^2))^2 = 2+(2*Q/(1-Q^2))^2) := by
  intro h
  have bad := h (1/2) (by norm_num)
  norm_num at bad

theorem witness07 : ¬ (∀ (Q : ℝ) (hq : Q ≠ 0) (hn : 1-Q^2 ≠ 0),
    2*(3/(2*Q))*(2*Q/(1-Q^2)) = 4*((1+2*Q^2/(1-Q^2))+1)) := by
  intro h
  have bad := h (1/2) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness08 : ¬ (∀ (M k A x : ℝ) (hm : M ≠ 0) (hx : x ≠ 0),
    phi M k A x = (x+2*M)*(k*x^2/M^2+2*(M^2+A+k)*x/M+5*M^2)/x) := by
  intro h
  have bad := h 1 1 0 1 (by norm_num) (by norm_num)
  norm_num [Trapping.phi] at bad

theorem witness09 : ¬ (∀ (M k A u : ℝ) (hm : M ≠ 0) (hu : u ≠ 0),
    -(M*u/2)*slope M k A (3*M^2/u) = poly M k (M^2+A+2*k) u) := by
  intro h
  have bad := h 1 1 0 2 (by norm_num) (by norm_num)
  norm_num [Trapping.slope, Trapping.poly] at bad

theorem witness10 : ¬ (∀ (M k A u : ℝ),
    3*(M+u)*(u^2-k)-u*((M+u)^2+A) = poly M k (M^2+A+2*k) u) := by
  intro h
  have bad := h 1 1 0 2
  norm_num [Trapping.poly] at bad

theorem witness11 : ¬ (∀ (M k A x y : ℝ) (hm : M ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0),
    phi M k A x-phi M k A y-(x-y)*slope M k A y =
      (x-y)^2*(k/M^2+9*M^3/(x*y^2))) := by
  intro h
  have bad := h 1 1 0 2 1 (by norm_num) (by norm_num) (by norm_num)
  norm_num [Trapping.phi, Trapping.slope] at bad

theorem witness12 : ¬ (∀ (M k A x y : ℝ) (hm : M ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0),
    slope M k A x-slope M k A y =
    (x-y)*(2*k/M^2+4*M^3*(x+y)/(x^2*y^2))) := by
  intro h
  have bad := h 1 1 0 2 1 (by norm_num) (by norm_num) (by norm_num)
  norm_num [Trapping.slope] at bad

theorem witness13 : ¬ (∀ (M s A : ℝ),
    poly M (s^2) (M^2+A+2*s^2) s = s*((M+s)^2+A)) := by
  intro h
  have bad := h 1 1 0
  norm_num [Trapping.poly] at bad

theorem witness14 : ¬ (∀ (D w a m : ℝ) (hD : 0 < D) (hw : w ≠ 0),
    0 < D-a*m/w ↔ 0 < w*(w+m*(a/D))) := by
  intro h
  have bad := h 1 1 1 2 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness15 : ¬ (∀ (D w a m K : ℝ) (hD : 2*a^2 ≤ D) (hs : w*(w*D-m*a) ≤ 0)
    (hc : (m-a*w)^2 ≤ K), m^2/3 ≤ K) := by
  intro h
  have bad := h 2 1 1 2 1 (by norm_num) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness16 : ¬ (∀ (R w m K : ℝ) (hr : R ≤ 0) (hc : m^2/4 ≤ K),
    w^2*R-K ≤ -(m^2/3)) := by
  intro h
  have bad := h 0 1 2 1 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness17 : ¬ (∀ (M : ℝ), poly M (M^2) (3*M^2) (3*M)=0) := by
  intro h
  have bad := h 1
  norm_num [Trapping.poly] at bad

theorem witness18 : ¬ (∀ (C d l b : ℝ) (hd : d^2+2*C*d=4),
    l^2-C^2-b*l=(l-d/2)^2-(C+d/2)^2+3+(l-d/2)*(d-b)-d*b/2) := by
  intro h
  have bad := h (3/2) 1 2 1 (by norm_num)
  norm_num at bad

theorem witness19 : ¬ (∀ (k D u v : ℝ),
    (1+D+D*k*(1+u))*u^2-(1+D+D*k*(1+v))*v^2 =
    (u-v)*((1+D+D*k)*(u+v)+D*k*(u^2-u*v+v^2))) := by
  intro h
  have bad := h 1 1 2 1
  norm_num at bad

theorem witness20 : ¬ (∀ (x c k D : ℝ) (hc : (1+D+k*(1+c))*c^2=4) (hn : c ≠ 0),
    2*k*x^3+2*(1+D+k)*x^2-8=(x-c)*(2*k*x^2+9*(x+c)/c^2)) := by
  intro h
  have bad := h 3 2 0 0 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness21 : ¬ (∀ (Z : ℝ) (hz : -1 < Z), 2/5 < 1+4*Z/5) := by
  intro h
  have bad := h (-9/10) (by norm_num)
  norm_num at bad

theorem witness22 : ¬ (∀ (a p u g : ℝ),
    2*(a*(1+u)+p*g)-p*(1+u)*g=2*a*(1+u)+p*g*(1+u)) := by
  intro h
  have bad := h 1 1 1 1
  norm_num at bad

theorem witness23 : ¬ (∀ (A : ℝ) (ha : A ≤ 1/2), (7/5)*(1+A) ≤ 20/10) := by
  intro h
  have bad := h (1/2) (by norm_num)
  norm_num at bad

theorem witness24 : ¬ (∀ (w L R : ℝ) (hl : 0 ≤ L),
    2*w^2*((3/5)*L+(7/5)*R) ≤ (7/5)*w^2*(L+R)) := by
  intro h
  have bad := h 1 0 1 (by norm_num)
  norm_num at bad

theorem witness25 : ¬ (∀ (w a b L R : ℝ) (ha : a ≤ 9/10) (hb : b ≤ 21/10)
    (hl : 0 ≤ L) (hr : 0 ≤ R),
    2*w^2*(a*L+b*R) ≤ (14/5)*w^2*(L+R)) := by
  intro h
  have bad := h 1 0 (21/10) 0 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness26 : ¬ (∀ (f w u v : ℝ),
    f*((-w*v)^2+(w*u)^2)+f*w^2*(u^2+v^2)=f*w^2*(u^2+v^2)) := by
  intro h
  have bad := h 1 1 1 0
  norm_num at bad

theorem witness27 : ¬ (∀ (u v p r V W S T : ℝ),
    p*r+u*((V-W)*v+T)-r*p-v*((V-W)*u+S)=u*T+v*S) := by
  intro h
  have bad := h 0 1 0 0 0 0 1 0
  norm_num at bad

theorem witness28 : ¬ (∀ (f R G A D w : ℝ) (ha : A ≠ 0) (hd : D ≠ 0),
    (-f*G*R*D/(2*A))*(4*A/D*w^2) = -f*G*R*w^2) := by
  intro h
  have bad := h 1 1 1 1 1 1 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness29 : ¬ (∀ (Z l g A q : ℝ) (hz : Z ≠ 0) (ha : A ≠ 0),
    q*(Z*l*g)^2/(4*(Z^2*A))=2*q*l^2*g^2/(4*A)) := by
  intro h
  have bad := h 1 1 1 1 1 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness30 : ¬ (∀ (Z l g H q : ℝ) (hz : Z ≠ 0) (hl : l ≠ 0) (hh : H ≠ 0),
    q*(Z*l*g)^2/(4*((Z*l)^2*H))=2*q*g^2/(4*H)) := by
  intro h
  have bad := h 1 1 1 1 1 (by norm_num) (by norm_num) (by norm_num)
  norm_num at bad

theorem witness31 : ¬ (∀ (c d : ℝ) (hc : c ≠ 0) (hs : c+d ≠ 0),
    1/(c+d) = 1/c-d/c^2-d^2/(c^2*(c+d))) := by
  intro h
  have bad := h 1 1 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness32 : ¬ (∀ (a b : ℝ) (ha : a ≠ 0) (hs : a+b ≠ 0),
    b=a+(b^2-a^2)/(2*a)+(b^2-a^2)^2/(2*a*(a+b)^2)) := by
  intro h
  have bad := h 1 2 (by norm_num) (by norm_num)
  norm_num at bad

theorem witness33 : ¬ (∀ (Z k : ℝ) (hz : -1 < Z) (hk : 0 ≤ k) (hu : k ≤ 1),
    0 < 1+2*k*Z) := by
  intro h
  have bad := h (-3/4) 1 (by norm_num) (by norm_num) (by norm_num)
  norm_num at bad

