import Mathlib.Tactic
import Mathlib.Analysis.Calculus.Deriv.MeanValue

noncomputable section
namespace Tides

/- Shifted Legendre series at x=1. -/
def coeff (l : ℕ) : ℕ → ℝ
  | 0 => 1
  | n+1 => coeff l n * ((l:ℝ)-n) * ((l:ℝ)+n+1) / (2*((n:ℝ)+1)^2)

theorem coeff_start (l : ℕ) : coeff l 0 = 1 := by rw [coeff]
theorem coeff_eq (l n : ℕ) :
    2*((n:ℝ)+1)^2*coeff l (n+1) =
    ((l:ℝ)*(l+1)-(n:ℝ)*(n+1))*coeff l n := by
  rw [coeff]
  have h : (0:ℝ) < n+1 := by positivity
  field_simp
  ring

theorem coeff_pos (l n : ℕ) (h : n ≤ l) : 0 < coeff l n := by
  induction n with
  | zero => rw [coeff]; norm_num
  | succ n ih =>
    rw [coeff]
    have hn : n < l := h
    have hp := ih hn.le
    have hd : (0:ℝ) < (l:ℝ)-n := sub_pos.mpr (by exact_mod_cast hn)
    positivity

theorem coeff_stop (l : ℕ) : coeff l (l+1) = 0 := by
  rw [coeff]; ring
theorem coeff_tail (l k : ℕ) : coeff l (l+1+k) = 0 := by
  induction k with
  | zero => exact coeff_stop l
  | succ k ih => rw [← Nat.add_assoc, coeff, ih]; ring

theorem shifted_operator (n l : ℝ) :
    n*(n-1)+2*n-l*(l+1) = -(l-n)*(l+n+1) := by ring
theorem indicial_factor (m a : ℝ) :
    4*a^2-m^2 = (2*a-m)*(2*a+m) := by ring
theorem order_raising (m L x p q u : ℝ) :
    (x^2-1)*u+(2*x+2*(m+1)*x)*q+(2*(m+1)+m*(m+1)-L)*p =
    (x^2-1)*u+2*(m+2)*x*q+((m+1)*(m+2)-L)*p := by ring

def leg (x L p q u : ℝ) := (x^2-1)*u+2*x*q-L*p
theorem leg_two (x : ℝ) : leg x 6 ((3*x^2-1)/2) (3*x) 3 = 0 := by unfold leg; ring
theorem leg_three (x : ℝ) : leg x 12 ((5*x^3-3*x)/2) ((15*x^2-3)/2) (15*x) = 0 := by unfold leg; ring
theorem leg_four (x : ℝ) : leg x 20 ((35*x^4-30*x^2+3)/8) ((140*x^3-60*x)/8) ((420*x^2-60)/8) = 0 := by unfold leg; ring
theorem leg_five (x : ℝ) : leg x 30 ((63*x^5-70*x^3+15*x)/8) ((315*x^4-210*x^2+15)/8) ((1260*x^3-420*x)/8) = 0 := by unfold leg; ring

theorem speed (X x : ℝ) :
    (X*x+1)^2-(X^2-1)*(x^2-1) = (x+X)^2 := by ring
theorem metric_factor (X x : ℝ) :
    (x+X-(X-1))*(x+X-(X+1)) = x^2-1 := by ring
theorem cap_flat (X : ℝ) (h : 1 < X) :
    3*(-(X+1)/(1+X))-(-3) = 0 := by
  have : 0 < 1+X := by linarith
  field_simp
  ring
theorem cap_gravity (l : ℕ) :
    (l:ℝ)*(l+1)*coeff l 0 - 2*coeff l 1 = 0 := by
  have a := coeff_eq l 0
  norm_num at a
  linarith
theorem source_det (X : ℝ) :
    (-3)*((X^2-1)*(-1)-(-X)*X)+((-X)*X-(-1)*(X^2-1)) = -4 := by ring
theorem source_injective (X a b c : ℝ) (hd : -3*a+c=0)
    (hs : -X*a+(X^2-1)*b-X*c=0) (ha : -a+X*b-c=0) : a=0 ∧ b=0 ∧ c=0 := by
  have hb : b=0 := by linear_combination X*ha-hs
  rw [hb] at ha
  constructor
  · linarith
  exact ⟨hb,by linarith⟩
theorem leading_nonzero (l : ℝ) (h : 2 ≤ l) : 0 < l*(l-1) :=
  mul_pos (by linarith) (by linarith)
theorem flux_flat (x L p q u : ℝ) (h : leg x L p q u = 0) :
    -2*x*q-(x^2-1)*u = -L*p := by unfold leg at h; linarith
theorem flux_normal (x X L p q u : ℝ) (h : leg x L p q u = 0) :
    L*(X*p+(X*x+1)*q)-X*(2*x*q+(x^2-1)*u)=L*(X*x+1)*q := by
  unfold leg at h
  linear_combination -X*h
theorem flux_gravity (x L q u v : ℝ) (h : (x^2-1)*v+4*x*u+(2-L)*q=0) :
    (x^2-1)*((L-4)*u-2*x*v)+2*x*((L-2)*q-2*x*u)-4*u =
    L*(x^2-1)*u := by linear_combination -2*x*h
theorem constraint_K (x L q u v : ℝ)
    (h : (x^2-1)*v+4*x*u+(2-L)*q=0) :
    (L-2)*(2*q)-(x^2-1)*(2*v)-4*x*(2*u)=0 := by linarith
theorem ty_reduction (x L q u v : ℝ) :
    (x-1)*((x+1)*v+2*u)+2*((x+1)*u+q)-L*q =
    (x^2-1)*v+4*x*u+(2-L)*q := by ring
theorem wronskian (x L m p q u v a b : ℝ)
    (h : (x^2-1)*u+2*x*q=(L+m)*p) (k : (x^2-1)*b+2*x*a=(L+m)*v) :
    (x^2-1)*(p*b-v*u)+2*x*(p*a-v*q)=0 := by linear_combination p*k-v*h

/- Infinity flux system. -/
theorem resonance_factor (n l : ℝ) :
    (n-l-1)*(n-l)-l*(l+1)=n*(n-2*l-1) := by ring
theorem solve_flux (e L a b : ℝ) :
    e*((e+1)*a+b)-(L*a+e*b) = (e*(e+1)-L)*a ∧
    (e+1)*(L*a+e*b)-L*((e+1)*a+b) = (e*(e+1)-L)*b := by constructor <;> ring
theorem solve_charge (e L a b : ℝ) :
    (e+1)*(e*a+b)-(L*a+(e+1)*b) = (e*(e+1)-L)*a ∧
    e*(L*a+(e+1)*b)-L*(e*a+b) = (e*(e+1)-L)*b := by constructor <;> ring
theorem forced_w (l w p a b t : ℝ)
    (h : l*w-p=a+t) (k : (l+1)*p-l*(l+1)*w=b+l*t) :
    (2*l+1)*t = -((l+1)*a+b) := by linear_combination -(l+1)*h-k
theorem forced_u (l u q a b t : ℝ)
    (h : (l+1)*u-q=a+t) (k : l*q-l*(l+1)*u=b+(l+1)*t) :
    (2*l+1)*t = -(l*a+b) := by linear_combination -l*h-k

def A2 (s b : ℝ) := -3*b^3*s^2/20
def B2 (s b : ℝ) := -b^2*s*(2*b+3*s)/60
def C2 (s b : ℝ) := -3*b^3*s^2*(2*b+3*s)/10
def D2 (s b : ℝ) := -b^2*s*(4*b^2+24*b*s+9*s^2)/30
theorem beta2_obstruction (s b : ℝ) : -5*A2 s b - 3*b^3*s^2/4 = 0 := by unfold A2; ring
theorem beta2_sym (s b : ℝ) : 18*s*b*B2 s b=C2 s b := by unfold B2 C2; ring
theorem beta2_det (s b : ℝ) : A2 s b*D2 s b-B2 s b*C2 s b=3*b^6*s^4/50 := by
  unfold A2 B2 C2 D2; ring
theorem beta2_sign (s b : ℝ) (hs : 0<s) (hb : 0<b) : A2 s b < 0 := by
  unfold A2; exact div_neg_of_neg_of_pos (by have := mul_pos (show (0:ℝ)<3*b^3 by positivity) (show 0<s^2 by positivity); linarith) (by norm_num)
theorem beta2_square (s b p q : ℝ) :
    18*s*b*A2 s b*p^2 + 2*C2 s b*p*q+D2 s b*q^2 =
    -(b^2*s/30)*((9*b*s*p+(2*b+3*s)*q)^2+12*b*s*q^2) := by unfold A2 C2 D2; ring
theorem emd_specialize (s b : ℝ) :
    (2/5)*(1/3)*(1/3-3)*s^2*b^3/(1+1/3)^3 = A2 s b := by unfold A2; ring

def A3 (s b : ℝ) := -2*b^3*s^2*(18*b^2+63*b*s+32*s^2)/525
def B3 (s b : ℝ) := -b^2*s*(3*b+4*s)*(6*b^2+47*b*s+12*s^2)/3150
def C3 (s b : ℝ) := -2*b^3*s^2*(3*b+4*s)*(6*b^2+47*b*s+12*s^2)/175
def D3 (s b : ℝ) := -b^2*s*(18*b^4+327*b^3*s+944*b^2*s^2+624*b*s^3+72*s^4)/1050
theorem beta3_sym (s b : ℝ) : 36*s*b*B3 s b=C3 s b := by unfold B3 C3; ring
theorem beta3_det (s b : ℝ) :
    A3 s b*D3 s b-B3 s b*C3 s b = 8*b^6*s^4*(3*b^2+4*b*s+5*s^2)^2/18375 := by
  unfold A3 B3 C3 D3; ring
theorem beta3_sign (s b : ℝ) (hs : 0<s) (hb : 0<b) : A3 s b < 0 := by
  unfold A3
  rw [neg_mul, neg_mul, neg_mul, neg_div]
  exact neg_neg_of_pos (by positivity)
theorem cramer (a b c d x y u v : ℝ)
    (h : a*x+b*y=u) (k : c*x+d*y=v) :
    (a*d-b*c)*x=d*u-b*v := by linear_combination d*h-b*k
theorem scale_shift (K beta h logR : ℝ) :
    K+beta*logR=K+beta*h+beta*(logR-h) := by ring
theorem radial_tail (C q S : ℝ) (hq : q<1) (hs : S≤C+q*S) :
    S ≤ C/(1-q) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-q)]
  nlinarith


/- Relativistic fluid inequalities and the lower barrier. -/
def source (x D P i : ℝ) :=
  D*(5-8*x)+P*(11-28*x-4*P)+(1-2*x)*(D+P)*i

theorem buchdahl_algebra (u : ℝ) :
    u*(1+u)-(1-u^2)/2=(1+u)*(3*u-1)/2 := by ring
theorem pressure_gap (u P : ℝ) (hu : 1/3 < u)
    (hp : P < (1+u)*(3*u-1)/2) :
    0 < 16-36*((1-u^2)/2)-4*P := by
  nlinarith [mul_pos (show 0<u by linarith) (show 0<3*u-1 by linarith)]
theorem source_split (x D P i : ℝ) :
    source x D P i=(D-P)*(5-8*x)+P*(16-36*x-4*P)+(1-2*x)*(D+P)*i := by
  unfold source; ring
theorem source_strict (x D P i : ℝ) (h : x<4/9) (hp : 0≤P) (hd : P≤D)
    (hn : 0<D) (hi : 0 ≤ i) (hg : 0<16-36*x-4*P) : 0 < source x D P i := by
  rw [source_split]
  have h0 : 0 < 1-2*x := by linarith
  have ha : 0 < 5-8*x := by linarith
  have hb : 0 ≤ D-P := by linarith
  rcases hp.eq_or_lt with he|ht
  · rw [← he]; simp; positivity
  · positivity
theorem causal_source (x D P i : ℝ) (h : x<4/9) (hp : 0≤P) (hd : P≤D)
    (hi : 1 ≤ i) (hg : 0≤16-36*x-4*P) : 2*(1-2*x)*D ≤ source x D P i := by
  rw [source_split]
  have h1 := mul_nonneg (show 0 ≤ D-P by linarith) (show 0 ≤ 4-6*x by linarith)
  have h2 := mul_nonneg hp hg
  have h3 := mul_nonneg (mul_nonneg (show 0 ≤ 1-2*x by linarith)
    (show 0 ≤ D+P by linarith)) (show 0 ≤ i-1 by linarith)
  linarith
def superN (x D P : ℝ) := 3*D*(1-2*x)+5*P-3*P^2-16*P*x+5*x^2+4*x-4
theorem super_squares (x D P : ℝ) :
    -superN x D P = 3*(3*x-D)*(1-2*x)+16*P*(x-P/3)
      +13*(x-1/2)^2+(25/3)*(P-3/10)^2 := by unfold superN; ring
theorem strict_super (x D P : ℝ) (hp : 0≤P) (hd : P≤D) (ha : D≤3*x)
    (hx : x<1/2) : superN x D P < 0 := by
  apply neg_pos.mp
  rw [super_squares]
  have t : 0 < 1-2*x := by linarith
  have k : 0 ≤ x-P/3 := by linarith
  have j : 0 ≤ 3*x-D := by linarith
  have m : x-1/2 ≠ 0 := by linarith
  positivity
theorem jump_cancel (x P Di Do : ℝ) (h : x+P≠0) :
    (Di+P-2*x)/(x+P)+(Do-Di)/(x+P)=(Do+P-2*x)/(x+P) := by
  field_simp; ring
theorem riccati_diff (y Y a B dY : ℝ) :
    dY+y^2+a*y+B = (dY+Y^2+a*Y+B)-(2*Y+a)*(Y-y)+(Y-y)^2 := by ring
theorem barrier_balance (x : ℝ) :
    x*(5*x^4*(1-2*x)+6*x^5)=(5-4*x)*x^5 := by ring
theorem barrier_const :
    (81/3712:ℝ)*(4/9)^4*81*29 = 2 := by norm_num
theorem barrier_slope (x : ℝ) (hx : 0≤x) (hu : x≤4/9) :
    81/3712*x^4*(5-4*x) ≤ 2*(1-2*x)^3 := by
  have h : 0 ≤ 1-2*x := by linarith
  have a : x^4 ≤ (4/9:ℝ)^4 := by gcongr
  have b : 1 ≤ 81*(1-2*x)^2 := by nlinarith [sq_nonneg (x-4/9)]
  have c : 5-4*x ≤ 29*(1-2*x) := by linarith
  calc
    _ ≤ 81/3712*(4/9:ℝ)^4*(29*(1-2*x)) := by
      have hh : 0 ≤ 5-4*x := by linarith
      gcongr
    _ ≤ 2*(1-2*x)^3 := by nlinarith [mul_le_mul_of_nonneg_right b h]
theorem barrier_comparison (d F S a dF fp x D h : ℝ)
    (hs : 2*D≤h*S) (hfp : h*fp≤2) (hd : 0≤D) (hh : 0<h)
    (hf : dF=fp*(D-x)) (ha : a*F≤x*fp) :
    -a*(d-F) ≤ S-a*d+d^2-dF := by
  have h1 : fp*D≤S := by
    apply le_of_mul_le_mul_left _ hh
    nlinarith [mul_le_mul_of_nonneg_right hfp hd]
  rw [hf]
  nlinarith [sq_nonneg d]
theorem exterior_gap (x : ℝ) (h : x<1/2) :
    (-2+3*x)/(1-2*x)<2*(1-x)/(1-2*x) := by
  apply div_lt_div_of_pos_right <;> linarith
theorem response_positive (A B I g d : ℝ) (hg : 0<g)
    (hd : 0<d) (ht : 0<A+B*I) (he : B=d*g*(A+B*I)) : 0<B := by
  rw [he]; positivity
theorem response_bound (A B I g d : ℝ) (ha : 0<A) (hb : 0<B) (hi : 0<I)
    (hg : 0<g) (hd : 0<d) (he : B=d*g*(A+B*I)) : d*g ≤ B/A := by
  rw [le_div_iff₀ ha]
  nlinarith [mul_pos (mul_pos hd hg) (mul_pos hb hi)]
theorem k_lower (C h : ℝ) (hh : 0<h) :
    (81/3712*C^5/h^3)*h^3/10 = 81/37120*C^5 := by field_simp; ring
theorem lambda_lower (C : ℝ) (hc : 0<C) :
    (2/3)*(81/37120*C^5)/C^5 = 27/18560 := by field_simp; ring
theorem comparison (g : ℝ → ℝ) (a b : ℝ) (hab : a<b)
    (hc : ContinuousOn g (Set.Icc a b))
    (hd : ∀ x ∈ interior (Set.Icc a b), 0<deriv g x) (hi : 0 ≤ g a) : 0 < g b := by
  have inc := strictMonoOn_of_deriv_pos (convex_Icc a b) hc hd
  exact lt_of_le_of_lt hi (inc (Set.left_mem_Icc.mpr hab.le) (Set.right_mem_Icc.mpr hab.le) hab)

/- Odd parity and inverse anisotropic closure. -/
def mag (x D P t : ℝ) := P-D+2*(t+1)*(1-2*x)*(D+P)
theorem mag_irrot (x D P : ℝ) : mag x D P (-1) = P-D := by unfold mag; ring
theorem mag_static (x D P : ℝ) :
    mag x D P 1 = D*(3-8*x)+P*(5-8*x) := by unfold mag; ring
theorem mag_positive (x D P : ℝ) (hx : x<3/8) (hp : 0≤P) (hd : 0<D) :
    0 < mag x D P 1 := by
  rw [mag_static]
  have h : 0 < 3-8*x := by linarith
  have k : 0 < 5-8*x := by linarith
  positivity
theorem mag_convex (x D P t : ℝ) (hx : x<3/8) (hp : 0≤P) (hd : P≤D)
    (hb : D≤3*x) (ht : -1≤t) : 0 < 6-4*x+2*t*(D+P) := by
  nlinarith [mul_nonneg (show 0≤t+1 by linarith) (show 0≤D+P by linarith)]
theorem mag_tuned (x D P : ℝ) (h : 0<1-2*x) (k : 0<D+P) :
    mag x D P (-1+(D-P)/(2*(1-2*x)*(D+P)))=0 := by
  unfold mag
  field_simp
  ring
theorem mag_root (f : ℝ → ℝ) (hc : ContinuousOn f (Set.Icc (-1) 1))
    (hl : f (-1)<0) (hr : 0<f 1) : ∃ t ∈ Set.Icc (-1:ℝ) 1, f t=0 := by
  exact intermediate_value_Icc (by norm_num : (-1:ℝ)≤1) hc ⟨hl.le,hr.le⟩
theorem scalar_limit (l : ℝ) : 2*((1+3*l)/9-3*l/7)=(14-12*l)/63 := by ring
theorem cluster_dec (x : ℝ) (hx : 0≤x) (hb : x<2/5) :
    0 ≤ x/(2*(1-2*x)) ∧ x/(2*(1-2*x)) < 1 := by
  have h : 0 < 2*(1-2*x) := by linarith
  exact ⟨div_nonneg hx h.le, (div_lt_iff₀ h).mpr (by linarith)⟩
theorem cluster_slope (C b : ℝ) (hb : (1-2*C)*b = -3*C) :
    2-8*C-2*(1-2*C)*b=2-2*C := by linarith
theorem cluster_integral (C b : ℝ) :
    2*C*(1/4+b/12+(18-24*C-2*b)/24) = 2*C*(1-C) := by ring
theorem cluster_match (C : ℝ) : (1-2*C)+2*C*(1-C)=1-2*C^2 := by ring
theorem cluster_indicial (n : ℝ) : (n-1)*(n+2)-4=(n-2)*(n+3) := by ring
theorem cluster_modes (n : ℝ) (h : (n-1)*(n+2)=4) (hn : 0≤n) : n=2 := by
  have a := cluster_indicial n
  nlinarith [mul_eq_zero.mp (show (n-2)*(n+3)=0 by linarith) |>.resolve_right (by linarith)]
end Tides
end

