import Mathlib
open Filter MeasureTheory
open scoped Topology
namespace Gap.Axis
noncomputable section
set_option maxHeartbeats 1500000

def edge (C : ℝ) := Real.sqrt (C^2+4)
def shift (C : ℝ) := edge C - C
def mass (Q : ℝ) := 3/(2*Q)
def beta (Q : ℝ) := 2*Q^2/(1-Q^2)
def coupling (Q : ℝ) := 2*Q/(1-Q^2)

theorem edge_square (C : ℝ) : edge C ^ 2 = C^2 + 4 :=
  Real.sq_sqrt (by positivity)
theorem edge_gt (C : ℝ) : C < edge C := by
  have hn : 0 ≤ edge C := Real.sqrt_nonneg _
  nlinarith [edge_square C]
theorem shift_pos (C : ℝ) : 0 < shift C := sub_pos.mpr (edge_gt C)
theorem shift_eq (C : ℝ) : shift C^2 + 2*C*shift C = 4 := by
  unfold shift
  nlinarith [edge_square C]
theorem denom_pos {Q : ℝ} (h : 0 < Q) (h' : Q < 1) : 0 < 1-Q^2 := by nlinarith
theorem b_beta (Q : ℝ) : coupling Q * Q = beta Q := by
  unfold coupling beta
  ring
theorem b_square {Q : ℝ} (h : 0 < Q) (h' : Q < 1) :
    coupling Q^2 = beta Q * (beta Q+2) := by
  have hd := (denom_pos h h').ne'
  unfold coupling beta
  field_simp
  ring
theorem b_mass {Q : ℝ} (h : 0 < Q) (h' : Q < 1) :
    2*coupling Q*mass Q = 3*(beta Q+2) := by
  have hd := (denom_pos h h').ne'
  unfold coupling beta mass
  field_simp
  ring
theorem q_shift {Q : ℝ} (h : 0 < Q) :
    Q*shift (mass Q)^2 + 3*shift (mass Q) = 4*Q := by
  have e := shift_eq (mass Q)
  unfold mass at *
  field_simp at e
  linarith
theorem shift_factor {Q : ℝ} (h : 0 < Q) :
    (shift (mass Q)-Q)*(Q*(shift (mass Q)+Q)+3) = Q*(1-Q^2) := by
  linear_combination q_shift h
theorem shift_lower {Q : ℝ} (h : 0 < Q) (h' : Q < 1) :
    Q < shift (mass Q) := by
  have hd := denom_pos h h'
  have hs := shift_pos (mass Q)
  have he := shift_factor h
  have hp : 0 < Q*(shift (mass Q)+Q)+3 := by positivity
  exact sub_pos.mp (pos_of_mul_pos_left (he.symm ▸ (mul_pos h hd)) hp.le)
theorem shift_upper {Q : ℝ} (h : 0 < Q) (h' : Q < 1) :
    3*(shift (mass Q)-Q) ≤ Q*(1-Q^2) := by
  have hp := sub_pos.mpr (shift_lower h h')
  have hs := shift_pos (mass Q)
  rw [← shift_factor h]
  nlinarith [mul_nonneg hp.le (show 0 ≤ Q*(shift (mass Q)+Q) by positivity)]
theorem small_error {Q : ℝ} (h : 0 < Q) (h' : Q < 1) :
    0 ≤ shift (mass Q)*coupling Q-beta Q ∧ shift (mass Q)*coupling Q-beta Q ≤ 2/3 := by
  have hd := denom_pos h h'
  rw [← b_beta]
  have hb : 0 < coupling Q := by unfold coupling; positivity
  constructor
  · nlinarith [mul_pos (sub_pos.mpr (shift_lower h h')) hb]
  · have hh := mul_le_mul_of_nonneg_right (shift_upper h h') hb.le
    have ht : Q*(1-Q^2)*coupling Q = 2*Q^2 := by
      unfold coupling
      field_simp
    rw [ht] at hh
    nlinarith
theorem cross_cancel (C d b t : ℝ) (hc : 2*b*C = 3*(t+2)) (hd : d^2+2*C*d=4) :
    b - d*(1+t) - d/4*(2-t+d*b) = 0 := by
  linear_combination d/4*hc - b/4*hd
theorem physical_cancel {Q : ℝ} (h : 0 < Q) (h' : Q < 1) :
    let d := shift (mass Q)
    coupling Q-d*(1+beta Q)-d/4*(2-beta Q+d*coupling Q)=0 :=
  cross_cancel _ _ _ _ (b_mass h h') (shift_eq _)

-- H = Rprime + 4 cot(theta) R. These are derivatives of PR, 4 cot(theta) R²,
-- cos(theta) PR, sin(theta) P² and sin(theta) R².
def boundary (C d b t z s c P R P1 Rprime H : ℝ) :=
  (2*C+d)*(P*H+P1*R) + (H^2-Rprime^2-4*R^2) +
  z*(2*b*(c*(P*H+P1*R)-s*P*R)
   + (1+t)*((4*c*P^2+2*s*P*P1)-(6*c*R^2+2*s*R*Rprime))
   + (2-t+d*b)/4*(4*c*P^2+2*s*P*P1)
   + (4+t-d*b)/6*(6*c*R^2+2*s*R*Rprime))

def raw (C d b t z s c P R P1 H : ℝ) :=
  let U := -C*P-H+z*((1+t)*s*R-b*c*P)
  let V := C*R+P1+z*((1+t)*s*P+b*c*R)
  U^2+V^2-d*(P*U+R*V)-(C*(C+d)+z^2*b^2)*(P^2+R^2)

def density (e z s Y P Rprime R : ℝ) :=
  Y^2-(2+e)/2*z*s*Y*P+(z*s*P)^2+
  (Rprime^2-(4-e)/3*z*s*Rprime*R+(z*s*R)^2)

theorem angular_expansion (C d b t z s c P R P1 Rprime H : ℝ)
    (hc : 2*b*C = 3*(t+2)) (hd : d^2+2*C*d=4)
    (hb : b^2=t*(t+2)) (hs : s^2+c^2=1) (hh : s*H=s*Rprime+4*c*R) :
    raw C d b t z s c P R P1 H - boundary C d b t z s c P R P1 Rprime H =
    density (d*b-t) z s (P1-d*R) P Rprime R := by
  have hz := cross_cancel C d b t hc hd
  unfold raw boundary density
  dsimp only
  linear_combination z*c*(P^2+R^2)*hc - R^2*hd +
    z^2*b^2*(P^2+R^2)*hs - z^2*s^2*(P^2+R^2)*hb -
    2*z*(1+t)*R*hh + 2*z*s*P*R*hz

theorem square_lower (u v a : ℝ) :
    (1-a^2/4)*v^2 ≤ u^2-a*u*v+v^2 := by
  nlinarith [sq_nonneg (u-a*v/2)]
theorem square_strong (u v a : ℝ) (h : 0 ≤ a) (h' : a ≤ 4/3) :
    5/9*v^2 ≤ u^2-a*u*v+v^2 := by
  have h1 : a^2 ≤ 16/9 := by nlinarith
  nlinarith [square_lower u v a,
    mul_le_mul_of_nonneg_right h1 (sq_nonneg v)]
theorem density_strong (e z s Y P Rprime R : ℝ) (he : 0 ≤ e) (he' : e ≤ 2/3) :
    5/9*(z*s)^2*(P^2+R^2) ≤ density e z s Y P Rprime R := by
  unfold density
  linarith only [square_strong Y (z*s*P) ((2+e)/2) (by linarith) (by linarith),
    square_strong Rprime (z*s*R) ((4-e)/3) (by linarith) (by linarith)]
theorem pointwise {Q : ℝ} (h : 0 < Q) (h' : Q < 1) (z s c P R P1 Rprime H : ℝ)
    (hs : s^2+c^2=1) (hh : s*H=s*Rprime+4*c*R) :
    let C := mass Q
    let d := shift C
    0 ≤ raw C d (coupling Q) (beta Q) z s c P R P1 H -
      boundary C d (coupling Q) (beta Q) z s c P R P1 Rprime H := by
  dsimp only
  rw [angular_expansion _ _ _ _ _ _ _ _ _ _ _ _ (b_mass h h') (shift_eq _) (b_square h h') hs hh]
  exact le_trans (by positivity) (density_strong _ _ _ _ _ _ _ (small_error h h').1 (small_error h h').2)

structure Jet where
  s : ℝ
  c : ℝ
  p : ℝ
  r : ℝ
  dp : ℝ
  dr : ℝ
  H : ℝ
  circle : s^2+c^2=1
  reg : s*H=s*dr+4*c*r

def diffForm (Q z : ℝ) (j : Jet) :=
  let C := mass Q
  let d := shift C
  raw C d (coupling Q) (beta Q) z j.s j.c j.p j.r j.dp j.H -
    boundary C d (coupling Q) (beta Q) z j.s j.c j.p j.r j.dp j.dr j.H

theorem core_integral {Q : ℝ} (h : 0 < Q) (h' : Q < 1) (z : ℝ) (j k : ℝ → Jet) :
    0 ≤ ∫ t in (0:ℝ)..Real.pi, diffForm Q z (j t) + diffForm Q z (k t) := by
  apply intervalIntegral.integral_nonneg Real.pi_pos.le
  intro t _
  exact add_nonneg (pointwise h h' z _ _ _ _ _ _ _ (j t).circle (j t).reg)
    (pointwise h h' z _ _ _ _ _ _ _ (k t).circle (k t).reg)

-- Spectral passage via normalized approximate vectors in the core.
def CoreLimit (Q z l : ℝ) : Prop :=
  ∃ j k : ℕ → ℝ → Jet, Tendsto
    (fun n => ∫ t in (0:ℝ)..Real.pi, diffForm Q z (j n t) + diffForm Q z (k n t))
    atTop (𝓝 ((l+mass Q)*(l-edge (mass Q))-(z*coupling Q)^2))

theorem moving_gap {Q z l : ℝ} (h : 0 < Q) (h' : Q < 1) (hc : CoreLimit Q z l) :
    (z*coupling Q)^2 ≤ (l+mass Q)*(l-edge (mass Q)) := by
  obtain ⟨j,k,lim⟩ := hc
  exact sub_nonneg.mp (ge_of_tendsto lim (Eventually.of_forall fun n => core_integral h h' z (j n) (k n)))
theorem exclude (l C L : ℝ) (h : 0 ≤ (l+C)*(l-L)) : l ≤ -C ∨ L ≤ l := by
  by_contra! h'
  have := mul_neg_of_pos_of_neg (show 0 < l+C by linarith [h'.1]) (show l-L < 0 by linarith [h'.2])
  linarith
theorem angular_gap {Q z l : ℝ} (h : 0 < Q) (h' : Q < 1) (hc : CoreLimit Q z l) :
    l ≤ -mass Q ∨ Real.sqrt ((mass Q)^2+4) ≤ l :=
  exclude _ _ _ (le_trans (sq_nonneg _) (moving_gap h h' hc))
theorem edge_negative (C P : ℝ) : -C*P-0 = (-C)*P ∧ C*0+0 = (-C)*0 := by constructor <;> ring
theorem edge_positive (C P R : ℝ) :
    -C*P-(-4/(shift C))*P = edge C*P ∧ C*R+shift C*R=edge C*R := by
  have h := (shift_pos C).ne'
  constructor
  · field_simp
    have ht : edge C = C+shift C := by unfold shift; ring
    linear_combination -P*shift_eq C - P*shift C*ht
  · unfold shift; ring
-- Direct differential proof for the regular angular eigenproblem.
open Real Set
def ct (x : ℝ) := cos x / sin x
def flux (C d b t z : ℝ) (P R : ℝ → ℝ) (x : ℝ) :=
  (2*C+d)*(P x*R x)+4*(ct x*R x^2)+
   z*(2*b*(cos x*(P x*R x))+(1+t)*(sin x*P x^2-sin x*R x^2)
      +(2-t+d*b)/4*(sin x*P x^2)+(4+t-d*b)/6*(sin x*R x^2))
theorem ct_times (x : ℝ) (hx : sin x ≠ 0) : sin x*ct x=cos x := by
  unfold ct; field_simp
theorem ct_deriv (x : ℝ) (hx : sin x ≠ 0) : HasDerivAt ct (-(1+ct x^2)) x := by
  apply ((hasDerivAt_cos x).div (hasDerivAt_sin x) hx).congr_deriv
  unfold ct
  field_simp
  ring

theorem primitive (C d b t z x P1 Rprime : ℝ) (P R : ℝ → ℝ) (hx : sin x ≠ 0)
    (hp : HasDerivAt P (P1+3/2*ct x*P x) x)
    (hr : HasDerivAt R (Rprime+5/2*ct x*R x) x) :
    HasDerivAt (flux C d b t z P R)
      (boundary C d b t z (sin x) (cos x) (P x) (R x) P1 Rprime (Rprime+4*ct x*R x)) x := by
  have hpr : HasDerivAt (fun y => P y*R y) (P x*(Rprime+4*ct x*R x)+P1*R x) x := by
    apply (hp.fun_mul hr).congr_deriv; ring
  have hrr : HasDerivAt (fun y => 4*(ct y*R y^2)) ((Rprime+4*ct x*R x)^2-Rprime^2-4*R x^2) x := by
    apply (((ct_deriv x hx).fun_mul (hr.fun_pow 2)).const_mul 4).congr_deriv
    norm_num; ring
  have hs := hasDerivAt_sin x
  have hpp : HasDerivAt (fun y => sin y*P y^2) (4*cos x*P x^2+2*sin x*P x*P1) x := by
    apply (hs.fun_mul (hp.fun_pow 2)).congr_deriv
    norm_num
    linear_combination 3*P x^2*ct_times x hx
  have hss : HasDerivAt (fun y => sin y*R y^2) (6*cos x*R x^2+2*sin x*R x*Rprime) x := by
    apply (hs.fun_mul (hr.fun_pow 2)).congr_deriv
    norm_num
    linear_combination 5*R x^2*ct_times x hx
  have hcp := ((hasDerivAt_cos x).fun_mul hpr).const_mul (2*b)
  have he := ((hcp.fun_add ((hpp.fun_sub hss).const_mul (1+t))).fun_add
     (hpp.const_mul ((2-t+d*b)/4))).fun_add (hss.const_mul ((4+t-d*b)/6))
  apply (((hpr.const_mul (2*C+d)).fun_add hrr).fun_add (he.const_mul z)).congr_deriv
  unfold boundary; ring

def eigFlux (Q z : ℝ) (P R : ℝ → ℝ) :=
  flux (mass Q) (shift (mass Q)) (coupling Q) (beta Q) z P R

def RegularMode (Q z l : ℝ) (P R : ℝ → ℝ) : Prop :=
  ContinuousOn (eigFlux Q z P R) (Icc 0 π) ∧ eigFlux Q z P R 0 = eigFlux Q z P R π ∧
  (∃ x ∈ Ioo (0:ℝ) π, 0 < P x^2+R x^2) ∧
  ∀ x ∈ Ioo (0:ℝ) π, ∃ p r : ℝ,
    HasDerivAt P (p+3/2*ct x*P x) x ∧ HasDerivAt R (r+5/2*ct x*R x) x ∧
    -mass Q*P x-(r+4*ct x*R x)+z*((1+beta Q)*sin x*R x-coupling Q*cos x*P x)=l*P x ∧
    mass Q*R x+p+z*((1+beta Q)*sin x*P x+coupling Q*cos x*R x)=l*R x

theorem flux_decrease {Q z l : ℝ} {P R : ℝ → ℝ} (h : 0 < Q) (h' : Q < 1)
    (mode : RegularMode Q z l P R) (x : ℝ) (hx : x ∈ Ioo (0:ℝ) π) :
    DifferentiableAt ℝ (eigFlux Q z P R) x ∧ deriv (eigFlux Q z P R) x ≤
    ((l+mass Q)*(l-edge (mass Q))-(z*coupling Q)^2)*(P x^2+R x^2) := by
  obtain ⟨p,r,hp,hr,h1,h2⟩ := mode.2.2.2 x hx
  have hn := (sin_pos_of_pos_of_lt_pi hx.1 hx.2).ne'
  have H := primitive (mass Q) (shift (mass Q)) (coupling Q) (beta Q) z x p r P R hn hp hr
  refine ⟨H.differentiableAt, ?_⟩
  unfold eigFlux
  rw [H.deriv]
  have hw := pointwise h h' z (sin x) (cos x) (P x) (R x) p r (r+4*ct x*R x)
    (sin_sq_add_cos_sq x) (by linear_combination 4*R x*ct_times x hn)
  dsimp only [raw] at hw
  rw [h1,h2] at hw
  apply le_trans (sub_nonneg.mp hw)
  unfold shift
  exact le_of_eq (by ring)

theorem regular_moving_gap {Q z l : ℝ} {P R : ℝ → ℝ} (h : 0 < Q) (h' : Q < 1)
    (mode : RegularMode Q z l P R) :
    (z*coupling Q)^2 ≤ (l+mass Q)*(l-edge (mass Q)) := by
  by_contra! hbad
  have neg := sub_neg.mpr hbad
  have anti : AntitoneOn (eigFlux Q z P R) (Icc (0:ℝ) π) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 π) mode.1
    · rw [interior_Icc]
      exact fun x hx => (flux_decrease h h' mode x hx).1.differentiableWithinAt
    · rw [interior_Icc]
      exact fun x hx => le_trans (flux_decrease h h' mode x hx).2
        (mul_nonpos_of_nonpos_of_nonneg neg.le (by positivity))
  obtain ⟨x,hx,hx'⟩ := mode.2.2.1
  have hc : eigFlux Q z P R =ᶠ[𝓝 x] fun _ => eigFlux Q z P R 0 := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with y hy
    have H := Ioo_subset_Icc_self hy
    apply le_antisymm (anti (left_mem_Icc.mpr pi_pos.le) H hy.1.le)
    rw [mode.2.1]
    exact anti H (right_mem_Icc.mpr pi_pos.le) hy.2.le
  have hd := (hasDerivAt_const x (eigFlux Q z P R 0)).congr_of_eventuallyEq hc
  have hf := (flux_decrease h h' mode x hx).2
  rw [hd.deriv] at hf
  exact (not_lt.mpr hf) (mul_neg_of_neg_of_pos neg hx')
theorem regular_spectral_gap {Q z l : ℝ} {P R : ℝ → ℝ} (h : 0 < Q) (h' : Q < 1)
    (mode : RegularMode Q z l P R) :
    l ≤ -mass Q ∨ Real.sqrt ((mass Q)^2+4) ≤ l :=
  exclude _ _ _ (le_trans (sq_nonneg _) (regular_moving_gap h h' mode))
-- Endpoint attainment, without multiplying by a singular cotangent at either pole.
def ground (x : ℝ) := sin x * √(sin x)
def topP (Q x : ℝ) := shift (mass Q)* (ground x * cos x)
def topR (x : ℝ) := sin x * (-ground x)
theorem ground_deriv (x : ℝ) (hx : 0 < sin x) :
    HasDerivAt ground (3/2*ct x*ground x) x := by
  apply ((hasDerivAt_sin x).fun_mul ((hasDerivAt_sin x).sqrt hx.ne')).congr_deriv
  have hp := sqrt_pos_of_pos hx
  unfold ground ct
  field_simp
  rw [Real.sq_sqrt hx.le]
  ring
theorem topP_deriv (Q x : ℝ) (hx : 0 < sin x) :
    HasDerivAt (topP Q) (shift (mass Q)*topR x+3/2*ct x*topP Q x) x := by
  apply (((ground_deriv x hx).fun_mul (hasDerivAt_cos x)).const_mul (shift (mass Q))).congr_deriv
  unfold topR topP; ring
theorem topR_deriv (x : ℝ) (hx : 0 < sin x) :
    HasDerivAt topR (5/2*ct x*topR x) x := by
  apply ((hasDerivAt_sin x).fun_mul (ground_deriv x hx).neg).congr_deriv
  unfold topR
  simp only [Pi.neg_apply]
  linear_combination ground x*ct_times x hx.ne'

theorem pole_product (x : ℝ) :
    ct x*topR x^2=cos x*sin x*(ground x)^2 := by
  unfold topR ct
  by_cases h : sin x=0
  · rw [h]; ring
  field_simp

theorem attained_negative (Q : ℝ) : RegularMode Q 0 (-mass Q) ground (fun _ => 0) := by
  refine ⟨?_,?_,?_,?_⟩
  · have eq : eigFlux Q 0 ground (fun _ => 0) = fun _ => 0 := by funext x; simp [eigFlux,flux]
    rw [eq]; exact continuousOn_const
  · simp [eigFlux,flux]
  · refine ⟨π/2,⟨pi_div_two_pos,by linarith [pi_pos]⟩,?_⟩
    simp [ground]
  · intro x hx
    refine ⟨0,0,?_,?_,?_,?_⟩
    · simpa using ground_deriv x (sin_pos_of_pos_of_lt_pi hx.1 hx.2)
    · simpa using hasDerivAt_const x (0:ℝ)
    · ring
    · ring

theorem attained_positive (Q : ℝ) : RegularMode Q 0 (edge (mass Q)) (topP Q) topR := by
  refine ⟨?_,?_,?_,?_⟩
  · have eq : eigFlux Q 0 (topP Q) topR = fun x =>
        (2*mass Q+shift (mass Q))*(topP Q x*topR x)+4*(cos x*sin x*(ground x)^2) := by
      funext x
      simp only [eigFlux,flux,pole_product,zero_mul,add_zero]
    rw [eq]
    unfold topP topR ground
    exact Continuous.continuousOn (by fun_prop)
  · simp [eigFlux,flux,topR]
  · refine ⟨π/2,⟨pi_div_two_pos,by linarith [pi_pos]⟩,?_⟩
    simp [ground,topP,topR]
  · intro x hx
    have hs := sin_pos_of_pos_of_lt_pi hx.1 hx.2
    refine ⟨shift (mass Q)*topR x,0,topP_deriv _ _ hs,?_,?_,?_⟩
    · simpa using topR_deriv x hs
    · have eq : edge (mass Q)=mass Q+shift (mass Q) := by unfold shift; ring
      rw [eq]
      unfold topP topR
      linear_combination -ground x*cos x*shift_eq (mass Q) + 4*ground x*ct_times x hs.ne'
    · unfold shift; ring
end
end Gap.Axis
