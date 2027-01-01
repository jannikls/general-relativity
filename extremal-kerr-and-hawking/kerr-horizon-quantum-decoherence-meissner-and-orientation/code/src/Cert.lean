import Mathlib
open Real Filter Topology
noncomputable section
namespace Kerr
set_option maxHeartbeats 800000

def gap (c : ℝ) := √(1-c^2)
def therm (k c : ℝ) : ℝ :=
  if c = 0 then 1 else k*c*cosh (k*c/gap c) / sinh (k*c/gap c)
def parallel (c : ℝ) := gap c ^ 3
def perp := therm π
def zero (c : ℝ) := gap c ^ 5
def one (c : ℝ) := therm π c * (1-3*c^2/4)
def two (c : ℝ) := therm (2*π) c * (1+3*c^2)

theorem gap_sq {c : ℝ} (a : 0 ≤ c) (b : c ≤ 1) : gap c ^ 2 = 1-c^2 :=
  Real.sq_sqrt (by nlinarith)
theorem gap_pos {c : ℝ} (a : 0 ≤ c) (b : c < 1) : 0 < gap c :=
  Real.sqrt_pos.mpr (by nlinarith)
theorem gap_lt {c : ℝ} (a : 0 < c) (b : c ≤ 1) : gap c < 1 := by
  nlinarith [gap_sq a.le b]
theorem polar_order {c : ℝ} (a : 0 < c) (b : c < 1) :
    0 < zero c ∧ zero c < parallel c ∧ parallel c < 1 := by
  have hp := gap_pos a.le b
  have hu := gap_lt a b.le
  unfold parallel zero
  refine ⟨by positivity, ?_, pow_lt_one₀ hp.le hu (by decide)⟩
  nlinarith [mul_lt_mul_of_pos_left (pow_lt_one₀ hp.le hu (by decide : (2:ℕ) ≠ 0))
    (show 0 < gap c ^ 3 by positivity)]

theorem hyperbolic_aux {x : ℝ} (h : 0 < x) : sinh x < x * cosh x := by
  have inc : StrictMonoOn (fun t : ℝ => t * cosh t - sinh t) (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0) (by fun_prop)
    intro t ht
    rw [interior_Ici] at ht
    have hh : 0 < t := ht
    have dh : HasDerivAt (fun t : ℝ => t*cosh t - sinh t)
        (1*cosh t + t*sinh t - cosh t) t :=
      ((hasDerivAt_id t).mul (hasDerivAt_cosh t)).sub (hasDerivAt_sinh t)
    rw [dh.deriv]
    linarith [mul_pos hh (sinh_pos_iff.mpr hh)]
  have hi := inc Set.self_mem_Ici (Set.mem_Ici.mpr h.le) h
  simp at hi
  linarith

theorem half_bound {x : ℝ} (h : 0 < x) : sinh x < x*((cosh x+1)/2) := by
  have d : 2*(x/2) = x := by ring
  have l := mul_lt_mul_of_pos_right (hyperbolic_aux (half_pos h)) (cosh_pos (x/2))
  have hs := Real.sinh_two_mul (x/2)
  have hc := Real.cosh_two_mul (x/2)
  rw [d] at hs hc
  rw [hs,hc,Real.cosh_sq]
  nlinarith [Real.cosh_sq (x/2), congrArg (fun y : ℝ => x*y) (Real.cosh_sq (x/2))]

theorem sinh_square_bound {x : ℝ} (h : 0 < x) :
    sinh x ^ 2 < x^2 * (1 + sinh x ^ 2 / 2) := by
  have a : ((cosh x+1)/2)^2 ≤ 1 + sinh x ^ 2/2 := by
    nlinarith [Real.cosh_sq x,sq_nonneg (cosh x - 1)]
  calc
    _ < (x*((cosh x+1)/2))^2 := by
      exact pow_lt_pow_left₀ (half_bound h) (sinh_pos_iff.mpr h).le (by decide)
    _ ≤ _ := by rw [mul_pow]; exact mul_le_mul_of_nonneg_left a (sq_nonneg _)

theorem therm_bounds {c k : ℝ} (a : 0 < c) (b : c < 1) (hk : 1 ≤ k) :
    k*c < therm k c ∧ therm k c < k := by
  have kp : 0 < k := by linarith
  have gp := gap_pos a.le b
  unfold therm
  rw [ite_eq_right a.ne']
  set x := k*c/gap c with hx
  have xp : 0 < x := by positivity
  have sp := sinh_pos_iff.mpr xp
  have ex : x*gap c = k*c := div_mul_cancel₀ _ gp.ne'
  constructor
  · rw [lt_div_iff₀ sp]
    exact mul_lt_mul_of_pos_left (Real.sinh_lt_cosh x) (by positivity)
  have h1 : c < sinh x * gap c := calc
    c ≤ k*c := le_mul_of_one_le_left a.le hk
    _ = x*gap c := ex.symm
    _ < _ := mul_lt_mul_of_pos_right (Real.self_lt_sinh_iff.mpr xp) gp
  have h2 := pow_lt_pow_left₀ h1 a.le (by decide : (2:ℕ) ≠ 0)
  rw [mul_pow,gap_sq a.le b.le] at h2
  have h3 : c*cosh x < sinh x := by
    apply lt_of_pow_lt_pow_left₀ 2 sp.le
    rw [mul_pow,Real.cosh_sq]
    nlinarith
  rw [div_lt_iff₀ sp,mul_assoc]
  exact mul_lt_mul_of_pos_left h3 kp

theorem transverse_gt {c : ℝ} (a : 0 < c) (b : c < 1) : 1 < perp c := by
  have gp := gap_pos a.le b
  unfold perp therm
  rw [ite_eq_right a.ne']
  set x := π*c/gap c with hx
  have xp : 0 < x := by positivity
  have sp := sinh_pos_iff.mpr xp
  have ex : x*gap c = π*c := div_mul_cancel₀ _ gp.ne'
  have e : x^2 = c^2 * (π^2+x^2) := by
    have t := congrArg (fun y : ℝ => y^2) ex
    rw [mul_pow,gap_sq a.le b.le] at t
    nlinarith
  have pf : 1 < π^2/2 := by nlinarith [Real.pi_gt_three]
  have z : sinh x^2 * (π^2+x^2) < (π*c*cosh x)^2 * (π^2+x^2) := by
    rw [mul_pow,mul_pow,Real.cosh_sq]
    calc
      _ < π^2*x^2*(1+sinh x^2) := by
        nlinarith only [mul_lt_mul_of_pos_left (sinh_square_bound xp) (sq_pos_of_pos Real.pi_pos),
          mul_lt_mul_of_pos_right pf (show 0 < x^2*sinh x^2 by positivity)]
      _ = _ := by conv_lhs => arg 1; arg 2; rw [e]
                  ring
  rw [one_lt_div sp]
  exact lt_of_pow_lt_pow_left₀ 2 (by positivity)
    (lt_of_mul_lt_mul_right z (by positivity))

theorem dichotomy {c : ℝ} (a : 0 < c) (b : c < 1) :
    parallel c < 1 ∧ 1 < perp c ∧ perp c < π :=
  ⟨(polar_order a b).2.2, transverse_gt a b, (therm_bounds a b (by linarith [pi_gt_three])).2⟩

theorem schwarz (k : ℝ) : therm k 0 = 1 := by simp [therm]
theorem schwarz_modes : parallel 0 = 1 ∧ perp 0 = 1 ∧ zero 0 = 1 ∧ one 0 = 1 ∧ two 0 = 1 := by
  simp [parallel,perp,zero,one,two,schwarz,gap]
theorem therm_zero {k : ℝ} (hk : 0 < k) : Tendsto (therm k) (𝓝[>] 0) (𝓝 1) := by
  have hgap : Continuous gap := by unfold gap; fun_prop
  have t : Tendsto gap (𝓝[>] 0) (𝓝 1) := by
    simpa [gap] using (hgap.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Set.Ioi 0))
  have u : Tendsto (fun c : ℝ => gap c*cosh (k*c/gap c)) (𝓝[>] 0) (𝓝 1) := by
    have e : ContinuousAt (fun c : ℝ => gap c*cosh (k*c/gap c)) 0 := by
      fun_prop (disch := simp [gap])
    have h := e.tendsto.mono_left (nhdsWithin_le_nhds (s := Set.Ioi (0:ℝ)))
    simpa [gap] using h
  have v : ∀ᶠ c : ℝ in 𝓝[>] 0, gap c ≤ therm k c ∧ therm k c ≤ gap c*cosh (k*c/gap c) := by
    filter_upwards [Ioo_mem_nhdsGT (by norm_num : (0:ℝ) < 1)] with c hc
    have gp := gap_pos hc.1.le hc.2
    have cp := hc.1
    unfold therm
    rw [ite_eq_right cp.ne']
    set x := k*c/gap c
    have xp : 0 < x := by positivity
    have sp := sinh_pos_iff.mpr xp
    have ex : x*gap c = k*c := div_mul_cancel₀ _ gp.ne'
    rw [le_div_iff₀ sp,div_le_iff₀ sp,←ex]
    constructor
    · nlinarith [mul_lt_mul_of_pos_left (hyperbolic_aux xp) gp]
    · nlinarith [mul_lt_mul_of_pos_left (self_lt_sinh_iff.mpr xp) (mul_pos gp (cosh_pos x))]
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' t u (v.mono fun _ h => h.1) (v.mono fun _ h => h.2)

theorem near_one : ∀ᶠ c : ℝ in 𝓝[<] 1, c ∈ Set.Ioo (0:ℝ) 1 :=
  Ioo_mem_nhdsLT (by norm_num)
theorem therm_end {k : ℝ} (hk : 1 ≤ k) : Tendsto (therm k) (𝓝[<] 1) (𝓝 k) := by
  have low : Tendsto (fun c => k*c) (𝓝[<] (1:ℝ)) (𝓝 k) := by
    have h : Continuous (fun c : ℝ => k*c) := by fun_prop
    have t := h.tendsto 1
    rw [mul_one] at t
    exact t.mono_left nhdsWithin_le_nhds
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' low tendsto_const_nhds
    (near_one.mono fun _ h => (therm_bounds h.1 h.2 hk).1.le)
    (near_one.mono fun _ h => (therm_bounds h.1 h.2 hk).2.le)
theorem gap_end : Tendsto gap (𝓝[<] 1) (𝓝 0) := by
  have h : Continuous gap := by unfold gap; fun_prop
  simpa [gap] using (h.tendsto 1).mono_left (nhdsWithin_le_nhds (s := Set.Iio 1))
theorem pole_em : Tendsto parallel (𝓝[<] 1) (𝓝 0) := by
  have h := gap_end.pow 3
  norm_num at h
  exact h
theorem pole_gr : Tendsto zero (𝓝[<] 1) (𝓝 0) := by
  have h := gap_end.pow 5
  norm_num at h
  exact h
theorem perp_end : Tendsto perp (𝓝[<] 1) (𝓝 π) := therm_end (by linarith [pi_gt_three])
theorem one_end : Tendsto one (𝓝[<] 1) (𝓝 (π/4)) := by
  have t : Continuous (fun c : ℝ => 1-3*c^2/4) := by fun_prop
  have p := perp_end.mul ((t.tendsto 1).mono_left (nhdsWithin_le_nhds (s := Set.Iio 1)))
  norm_num at p
  rw [show π*(1/4) = π/4 by ring] at p
  exact p
theorem two_end : Tendsto two (𝓝[<] 1) (𝓝 (8*π)) := by
  have t : Continuous (fun c : ℝ => 1+3*c^2) := by fun_prop
  have p := (therm_end (k := 2*π) (by linarith [pi_gt_three])).mul
    ((t.tendsto 1).mono_left (nhdsWithin_le_nhds (s := Set.Iio 1)))
  norm_num at p
  rw [show 2*π*4 = 8*π by ring] at p
  exact p

def kap (c M : ℝ) := gap c / (2*M*(1+gap c))
theorem restore_gap (c M : ℝ) (p : 0 < M) : 2*M*(1+gap c)*kap c M = gap c := by
  have h : 0 ≤ gap c := Real.sqrt_nonneg _
  exact mul_div_cancel₀ _ (by positivity)
theorem kappa_cube (c M : ℝ) (p : 0 < M) : parallel c = (2*M*(1+gap c))^3*kap c M^3 := by
  rw [←mul_pow,restore_gap c M p]; rfl
theorem kappa_fifth (c M : ℝ) (p : 0 < M) : zero c = (2*M*(1+gap c))^5*kap c M^5 := by
  rw [←mul_pow,restore_gap c M p]; rfl
theorem leading_constant (M : ℝ) (n : ℕ) :
    Tendsto (fun c => (2*M*(1+gap c))^n) (𝓝[<] 1) (𝓝 ((2*M)^n)) := by
  simpa using ((tendsto_const_nhds (x := 2*M)).mul ((tendsto_const_nhds (x := (1:ℝ))).add gap_end)).pow n

-- Page, horizon transfer and torque
def poly (c m : ℝ) := (gap c^2+(m*c)^2) * (gap c^2+(m*c/2)^2)
theorem dipole_cancel {c : ℝ} (a : 0 ≤ c) (b : c ≤ 1) : gap c^2+c^2=1 := by
  rw [gap_sq a b]; ring
theorem page_product {c : ℝ} (m : ℝ) (a : 0 ≤ c) (b : c ≤ 1) :
    poly c m = (1+(m^2-1)*c^2)*(1+(m^2-4)*c^2/4) := by
  unfold poly; rw [gap_sq a b]; ring
theorem page_mzero (c : ℝ) : gap c * poly c 0 = zero c := by unfold poly zero; ring
theorem page_mone {c : ℝ} (a : 0 ≤ c) (b : c ≤ 1) :
    therm π c * poly c 1 = one c := by rw [page_product 1 a b]; unfold one; ring
theorem page_mtwo {c : ℝ} (a : 0 ≤ c) (b : c ≤ 1) :
    therm (2*π) c * poly c 2 = two c := by rw [page_product 2 a b]; unfold two; ring
theorem page_parity (c m : ℝ) : poly c (-m) = poly c m := by unfold poly; ring
theorem page_norm_em (B w k d : ℝ) :
    2*(2*B*k)*(1/3:ℝ)^2*w*(d*w)^2 = 4/9*B*k*w^3*d^2 := by ring
theorem page_norm_gr (B w k d : ℝ) :
    2*(2*B*k)*(24/(24*15):ℝ)^2*w*(d*w)^4 = 4/225*B*k*w^5*d^4 := by ring
theorem transfer_em (b t : ℝ) :
    (4*t^2)*(4*(b^2+t^2))/2^2 = 4*t^2*(b^2+t^2) := by ring
theorem transfer_gr (b t : ℝ) :
    (4*(b^2+t^2))*(4*t^2)*(4*(b^2+t^2))*(4*(4*b^2+t^2))/24^2 =
    16/9*t^2*(b^2+t^2)^2*(b^2+t^2/4) := by ring
theorem horizon_em (B b t : ℝ) (h : 0 < B) (p : 0 < t) :
    B/(2*π)*(4*π/3)*(4*t^2*(b^2+t^2))/(2*B)^2/(2*(t/B)) =
    t*(b^2+t^2)/3 := by field_simp; ring
theorem horizon_gr (B b t : ℝ) (h : 0 < B) (p : 0 < t) :
    B/(4*π)*(16*π/5)*(16/9*t^2*(b^2+t^2)^2*(b^2+t^2/4))/(2*B)^4 /
      ((b^2+t^2)/B^2)/(2*(t/B)) = 2/45*t*(b^2+t^2)*(b^2+t^2/4) := by
  have hh : 0 < b^2+t^2 := by positivity
  field_simp
  ring
theorem torque_to_loss (m k P C : ℝ) (a : m ≠ 0) :
    (m*P/k)/(2*m)*C = P/(2*k)*C := by
  by_cases h : k = 0
  · simp [h]
  field_simp

-- Quadratic forms for a real vector and a symmetric trace-free 3 by 3 tensor.
def vector (c z u v : ℝ) := parallel c*z^2 + perp c*(u^2+v^2)
def em (c α : ℝ) := parallel c*cos α^2+perp c*sin α^2
theorem em_orientation (c α φ E : ℝ) :
    vector c (E*cos α) (E*sin α*cos φ) (E*sin α*sin φ) = E^2*em c α := by
  unfold vector em
  rw [show (E*sin α*cos φ)^2+(E*sin α*sin φ)^2 = (E*sin α)^2 by
    rw [mul_pow (E*sin α) (cos φ),mul_pow (E*sin α) (sin φ),←mul_add,Real.cos_sq_add_sin_sq,mul_one]]
  ring
theorem em_normalized (α : ℝ) : em 0 α = 1 := by
  unfold em; rw [schwarz_modes.1,schwarz_modes.2.1,one_mul,one_mul,Real.cos_sq_add_sin_sq]
theorem em_limit (α : ℝ) : Tendsto (fun c => em c α) (𝓝[<] 1) (𝓝 (π*sin α^2)) := by
  have h := (pole_em.mul_const (cos α^2)).add (perp_end.mul_const (sin α^2))
  rw [zero_mul,zero_add] at h
  exact h

def w0 (a b : ℝ) := 3/2*(a+b)^2
def w1 (u v : ℝ) := 2*(u^2+v^2)
def w2 (a b d : ℝ) := (a-b)^2/2 + 2*d^2
def normT (a b d u v : ℝ) := a^2+b^2+(-a-b)^2+2*(d^2+u^2+v^2)
def tide (c a b d u v : ℝ) := zero c*w0 a b + one c*w1 u v + two c*w2 a b d
def limitT (a b d u v : ℝ) := π/4*w1 u v + 8*π*w2 a b d
theorem resolution (a b d u v : ℝ) : w0 a b+w1 u v+w2 a b d = normT a b d u v := by
  unfold w0 w1 w2 normT; ring
theorem normalization (a b d u v : ℝ) : tide 0 a b d u v = normT a b d u v := by
  obtain ⟨_,_,p,q,r⟩ := schwarz_modes
  simp only [tide,p,q,r,one_mul,resolution]
theorem torque_projection (c a b d u v : ℝ) :
    8*(1+3*c^2)*normT a b d u v - 3*(4+17*c^2)*(u^2+v^2+(-a-b)^2)+15*c^2*(-a-b)^2 =
    2*(1-3*c^2/4)*w1 u v + 8*(1+3*c^2)*w2 a b d := by
  unfold normT w1 w2; ring
theorem tensor_end (a b d u v : ℝ) :
    Tendsto (fun c => tide c a b d u v) (𝓝[<] 1) (𝓝 (limitT a b d u v)) := by
  have h := ((pole_gr.mul_const (w0 a b)).add (one_end.mul_const (w1 u v))).add
    (two_end.mul_const (w2 a b d))
  rw [zero_mul,zero_add] at h
  exact h
def ratio (c a b d u v : ℝ) := tide c a b d u v / normT a b d u v
theorem ratio_end (a b d u v : ℝ) : Tendsto (fun c => ratio c a b d u v) (𝓝[<] 1)
    (𝓝 (limitT a b d u v / normT a b d u v)) :=
  (tensor_end a b d u v).div_const _
theorem zero_criterion (a b d u v : ℝ) :
    limitT a b d u v = 0 ↔ a=b ∧ d=0 ∧ u=0 ∧ v=0 := by
  unfold limitT w1 w2
  rw [show π/4*(2*(u^2+v^2))+8*π*((a-b)^2/2+2*d^2) =
    π*((u^2+v^2)/2 + 4*(a-b)^2 +16*d^2) by ring, mul_eq_zero]
  constructor
  · intro h
    have e := h.resolve_left Real.pi_ne_zero
    have t : (a-b)^2=0 := by nlinarith [sq_nonneg d,sq_nonneg u,sq_nonneg v]
    have z := sub_eq_zero.mp (sq_eq_zero_iff.mp t)
    exact ⟨z,by nlinarith [sq_nonneg u,sq_nonneg v],by nlinarith [sq_nonneg d,sq_nonneg v],
      by nlinarith [sq_nonneg d,sq_nonneg u]⟩
  · rintro ⟨rfl,rfl,rfl,rfl⟩; right; ring

-- Equatorial Hessian for n = (1,0,0) and e = (x,y,z).
def xx (x : ℝ) := 18*x^2-6
def yy (x y : ℝ) := (3-15*x^2+6*y^2)/2
theorem equator_no_null (x y z : ℝ) (e : x^2+y^2+z^2=1) :
    limitT (xx x) (yy x y) (-12*x*y) (-12*x*z) (3*y*z) ≠ 0 := by
  intro h
  obtain ⟨h1,h2,h3,_⟩ := (zero_criterion ..).mp h
  unfold xx yy at h1
  by_cases hx : x = 0
  · subst x; nlinarith [sq_nonneg y]
  have p := mul_ne_zero (show (-12:ℝ) ≠ 0 by norm_num) hx
  have hy := (mul_eq_zero.mp h2).resolve_left p
  have hz := (mul_eq_zero.mp h3).resolve_left p
  subst y; subst z; nlinarith
theorem axial_norm : normT (-6) (-6) 0 0 0 = 216 := by norm_num [normT]
theorem polar_across_norm : normT (9/2) (3/2) 0 0 0 = 117/2 := by norm_num [normT]
theorem radial_norm : normT 12 (-6) 0 0 0 = 216 := by norm_num [normT]
theorem azimuth_norm : normT (-6) (9/2) 0 0 0 = 117/2 := by norm_num [normT]
theorem vertical_norm : normT (-6) (3/2) 0 0 0 = 117/2 := by norm_num [normT]
theorem axis_end : Tendsto (fun c => ratio c (-6) (-6) 0 0 0) (𝓝[<] 1) (𝓝 0) := by
  have h := ratio_end (-6) (-6) 0 0 0
  norm_num [limitT,w1,w2,normT] at h
  exact h
theorem across_end : Tendsto (fun c => ratio c (9/2) (3/2) 0 0 0) (𝓝[<] 1) (𝓝 (8*π/13)) := by
  rw [show 8*π/13 = limitT (9/2) (3/2) 0 0 0 / normT (9/2) (3/2) 0 0 0 by
    unfold limitT w1 w2 normT; ring]
  exact ratio_end ..
theorem radial_end : Tendsto (fun c => ratio c 12 (-6) 0 0 0) (𝓝[<] 1) (𝓝 (6*π)) := by
  rw [show 6*π = limitT 12 (-6) 0 0 0 / normT 12 (-6) 0 0 0 by unfold limitT w1 w2 normT; ring]
  exact ratio_end ..
theorem azimuth_end : Tendsto (fun c => ratio c (-6) (9/2) 0 0 0) (𝓝[<] 1) (𝓝 (98*π/13)) := by
  rw [show 98*π/13 = limitT (-6) (9/2) 0 0 0 / normT (-6) (9/2) 0 0 0 by
    unfold limitT w1 w2 normT; ring]
  exact ratio_end ..
theorem vertical_end : Tendsto (fun c => ratio c (-6) (3/2) 0 0 0) (𝓝[<] 1) (𝓝 (50*π/13)) := by
  rw [show 50*π/13 = limitT (-6) (3/2) 0 0 0 / normT (-6) (3/2) 0 0 0 by
    unfold limitT w1 w2 normT; ring]
  exact ratio_end ..

-- Next order in the far field, after minimizing the real transverse dipole.
theorem em_strength : (2:ℝ)*2/3^2*(1/2)^2*4=4/9 := by norm_num
theorem quadrupole_strength : (2:ℝ)*6/5^2*(1/24)^2*16=1/75 := by norm_num
theorem m_one_normalization : ((1:ℝ)/75)/(4/9)*5=3/20 := by norm_num
theorem m_two_normalization : ((1:ℝ)/75)/(4/9)*(5/4)=3/80 := by norm_num
theorem leakage (c g : ℝ) : ((3*c/2)^2+3/20*(4-3*c^2))*g = 3/5*(1+3*c^2)*g := by ring
def floorCoeff (x : ℝ) := 12/5*(1-x^2)*(1-x^2/2)^2+6/5*((1-x^2)*x/2)^2
theorem floor_eq : π*floorCoeff 0 = 12*π/5 := by unfold floorCoeff; ring
theorem floor_axis : floorCoeff 1 = 0 := by norm_num [floorCoeff]
theorem floor_poly (x : ℝ) :
    floorCoeff x = (1-x^2)*(24-21*x^2+3*x^4)/10 := by unfold floorCoeff; ring
theorem floor_pos {x : ℝ} (h : x^2 < 1) : 0 < floorCoeff x := by
  rw [floor_poly]; have p : 0 < 24-21*x^2+3*x^4 := by nlinarith [sq_nonneg (x^2)]
  have q : 0 < 1-x^2 := by linarith
  positivity
theorem nonuniversal : floorCoeff (3/5) < floorCoeff 0 := by norm_num [floorCoeff]
theorem strict_upper {x : ℝ} (h : x^2 ≤ 1) (p : x ≠ 0) : floorCoeff x < 12/5 := by
  have hp := sq_pos_of_ne_zero p
  have b : 0 ≤ 1-x^2 := by linarith
  have d : 24-21*x^2+3*x^4 ≤ 24 := by nlinarith [mul_nonneg hp.le b]
  rw [floor_poly]
  nlinarith [mul_le_mul_of_nonneg_left d b]

-- The squared response at order (M/r)^2, with a possible residual
-- shift p in the meridional direction and t in azimuth.
def loss2 (x p t : ℝ) :=
  (1-x^2)*(x/2-2*p)^2 + t^2 +
  ((3/2)^2+3/20)*(1-x^2)*(1-x^2/2)^2 + 2*(3/20*4)*((1-x^2)*x/2)^2
theorem loss2_min (x : ℝ) : loss2 x (x/4) 0 = floorCoeff x := by
  unfold loss2 floorCoeff; ring
theorem loss2_lower (x p t : ℝ) (h : x^2 ≤ 1) : floorCoeff x ≤ loss2 x p t := by
  unfold loss2 floorCoeff
  nlinarith only [sq_nonneg t,mul_nonneg (sub_nonneg.mpr h) (sq_nonneg (x/2-2*p))]
theorem loss2_unique (x p t : ℝ) (h : x^2 < 1) (e : loss2 x p t = floorCoeff x) :
    p=x/4 ∧ t=0 := by
  have aux : (1-x^2)*(x/2-2*p)^2+t^2=0 := by
    unfold loss2 floorCoeff at e
    linarith
  have ht : t^2=0 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h.le) (sq_nonneg (x/2-2*p))]
  rw [ht,add_zero] at aux
  have u := sq_eq_zero_iff.mp ((mul_eq_zero.mp aux).resolve_left (sub_pos.mpr h).ne')
  exact ⟨by linarith,sq_eq_zero_iff.mp ht⟩
theorem leakage_limit : Tendsto (fun c => ((3*c/2)^2+3/20*(4-3*c^2))*perp c)
    (𝓝[<] 1) (𝓝 (12*π/5)) := by
  have h : Continuous (fun c : ℝ => (3*c/2)^2+3/20*(4-3*c^2)) := by fun_prop
  have t := ((h.tendsto 1).mono_left (nhdsWithin_le_nhds (s := Set.Iio 1))).mul perp_end
  rw [show ((3*(1:ℝ)/2)^2+3/20*(4-3*1^2))*π = 12*π/5 by ring] at t
  exact t
theorem kappa_positive (c M : ℝ) (a : 0 ≤ c) (b : c < 1) (p : 0 < M) : 0 < kap c M := by
  have h := gap_pos a b
  unfold kap; positivity
theorem kappa_asymptotic (M : ℝ) (p : 0 < M) (n : ℕ) :
    Tendsto (fun c => gap c ^ n / kap c M ^ n) (𝓝[<] 1) (𝓝 ((2*M)^n)) := by
  apply (leading_constant M n).congr'
  filter_upwards [near_one] with c hc
  have hp := kappa_positive c M hc.1.le hc.2 p
  rw [eq_div_iff (pow_ne_zero n hp.ne'),←mul_pow,restore_gap c M p]
theorem m_one_positive (c : ℝ) (a : 0 < c) (b : c < 1) : 0 < one c := by
  have h : 0 < perp c := lt_trans zero_lt_one (transverse_gt a b)
  exact mul_pos h (by nlinarith)
theorem m_two_positive (c : ℝ) (a : 0 < c) (b : c < 1) : 0 < two c := by
  have h := (therm_bounds a b (show 1 ≤ 2*π by linarith [pi_gt_three])).1
  exact mul_pos (lt_trans (by positivity) h) (by positivity)
theorem tensor_positive (c a b d u v : ℝ) (p : 0 ≤ c) (q : c < 1)
    (h : 0 < normT a b d u v) : 0 < tide c a b d u v := by
  rcases p.eq_or_lt with rfl | hc
  · rw [normalization]; exact h
  have p0 := (polar_order hc q).1
  have p1 := m_one_positive c hc q
  have p2 := m_two_positive c hc q
  have h0 : 0 ≤ w0 a b := by unfold w0; positivity
  have h1 : 0 ≤ w1 u v := by unfold w1; positivity
  have h2 : 0 ≤ w2 a b d := by unfold w2; positivity
  rw [←resolution] at h
  unfold tide
  rcases h0.eq_or_lt with e0 | t0
  · rcases h1.eq_or_lt with e1 | t1
    · have h' : 0 < w2 a b d := by linarith
      nlinarith [mul_pos p2 h']
    · exact add_pos_of_pos_of_nonneg (add_pos_of_nonneg_of_pos (mul_nonneg p0.le h0)
        (mul_pos p1 t1)) (mul_nonneg p2.le h2)
  · exact add_pos_of_pos_of_nonneg (add_pos_of_pos_of_nonneg (mul_pos p0 t0)
      (mul_nonneg p1.le h1)) (mul_nonneg p2.le h2)

theorem heating_calibration (M : ℝ) (hp : 0 < M) :
    (16*M^6/45)/(8*π*M) = 2*M^5/(45*π) := by
  field_simp
  ring
theorem quadrupole_convention (M : ℝ) :
    9 * (1/2 * (1/6)^2 * (2*(8*M^5/(45*π)))) = 2*M^5/(45*π) := by ring
end Kerr
