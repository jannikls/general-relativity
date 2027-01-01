import Mathlib
open Filter Topology MeasureTheory
noncomputable section
namespace Kerr
set_option maxHeartbeats 800000

-- Extremality and the stationary normalization
theorem gap (M m j : ℝ) (h : 0 < M) :
    (M+m)^2-(M^2+j) = 2*M*(m-j/(2*M))+m^2 := by
  field_simp
  ring

theorem curve (M m j : ℝ) (h : 0 < M) (he : (M+m)^2=M^2+j) :
    m-j/(2*M) = -m^2/(2*M) := by
  field_simp
  nlinarith

theorem factor_gap (m J : ℝ) (hm : 0 < m) :
    m^2-(J/m)^2 = (m^2-J)*(m^2+J)/m^2 := by
  field_simp
  ring

theorem sheet (M η X u : ℝ) (h : 0 < M) (he : X^2-η-4*M^2*u=0) :
    -M*u = (η-X^2)/(4*M) := by
  field_simp
  nlinarith

theorem stationary (M D : ℝ) (h : 0 < M) :
    (4*M*D)/(4*M) = D := by field_simp

theorem polarisations (a b : ℝ) :
    a*a+b*b+b*b+(-a)*(-a)=2*(a^2+b^2) := by ring

theorem raychaudhuri (s : ℝ) :
    -(-2*s)/(8*Real.pi) = s/(4*Real.pi) := by ring

theorem second_variation (F : ℝ) :
    2*(F/(4*Real.pi))=F/(2*Real.pi) := by ring

theorem tune (flux target : ℝ) : ∃ c : ℝ, c + flux = target :=
  ⟨target-flux, by ring⟩

theorem translate_fixed_gap (F G T : ℝ) :
    (G+F-T)+T=G+F := by ring

-- The continuous tail and the abstract obstruction
theorem future_zero (f : ℝ → ℝ) (hi : IntegrableOn f (Set.Ioi 0)) :
    Tendsto (fun t : ℝ => ∫ v in Set.Ioi t, f v) atTop (𝓝 0) := by
  have ht := intervalIntegral_tendsto_integral_Ioi (0 : ℝ) hi tendsto_id
  have hl := (tendsto_const_nhds (x := ∫ v in Set.Ioi (0:ℝ), f v)).sub ht
  rw [sub_self] at hl
  refine hl.congr' ?_
  filter_upwards [eventually_ge_atTop (0 : ℝ)] with t h
  have b := intervalIntegral.integral_interval_add_Ioi hi (hi.mono_set (Set.Ioi_subset_Ioi h))
  change (∫ v in Set.Ioi (0:ℝ), f v) - (∫ v in (0:ℝ)..t, f v) = _
  linarith

theorem translate_bound {S : Type*} (orbit : ℝ → S) (H F : S → ℝ) (g : ℝ → ℝ) (q : ℝ)
    (inv : ∀ t, H (orbit t)=q) (dec : Tendsto (F ∘ orbit) atTop (𝓝 0))
    (bound : ∀ s, g |H s| ≤ F s) : g |q| ≤ 0 := by
  apply ge_of_tendsto' dec
  intro t
  simpa [inv] using bound (orbit t)

theorem no_positive {S : Type*} (orbit : ℝ → S) (H F : S → ℝ) (g f : ℝ → ℝ) (q : ℝ)
    (inv : ∀ t, H (orbit t)=q) (hi : IntegrableOn f (Set.Ioi 0))
    (bal : ∀ t, F (orbit t) = ∫ v in Set.Ioi t, f v) (hp : 0 < g |q|) :
    ¬ ∀ s, g |H s| ≤ F s := by
  intro hb
  have h : Tendsto (F ∘ orbit) atTop (𝓝 0) := (future_zero f hi).congr (fun t => (bal t).symm)
  exact (not_le_of_gt hp) (translate_bound orbit H F g q inv h hb)

theorem no_quadratic {S : Type*} (orbit : ℝ → S) (H F : S → ℝ) (q : ℝ)
    (inv : ∀ t, H (orbit t)=q) (hq : q ≠ 0) (dec : Tendsto (F ∘ orbit) atTop (𝓝 0)) :
    ¬ ∃ c > 0, ∀ s, c*|H s|^2 ≤ F s := by
  rintro ⟨c,hc,h⟩
  have h0 := translate_bound orbit H F (fun a => c*a^2) q inv dec h
  exact (not_le_of_gt (by positivity : 0 < c*|q|^2)) h0

-- Square flux in a real Hilbert space, with any complex polarizations realified
section
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
def Q (a : E) := ‖a‖^2/(4*Real.pi)
def C (a b : E) := 2*inner ℝ a b/(4*Real.pi)

omit [InnerProductSpace ℝ E] in
theorem flux_sign (a : E) : 0 ≤ Q a := by unfold Q; positivity

omit [InnerProductSpace ℝ E] in
theorem gap_sign (a : E) (corner : ℝ) (hc : 0 ≤ corner) :
    0 ≤ corner + Q a := add_nonneg hc (flux_sign a)

omit [InnerProductSpace ℝ E] in
theorem flux_kernel (a : E) : Q a = 0 ↔ a = 0 := by
  unfold Q
  rw [div_eq_zero_iff]
  have h : 4*Real.pi ≠ 0 := by positivity
  simp [h]

theorem norm_jet (a b : E) (t : ℝ) :
    ‖t • a + t^2 • b‖^2 =
    t^2*‖a‖^2 + t^3*(2*inner ℝ a b) + t^4*‖b‖^2 := by
  rw [norm_add_sq_real,real_inner_smul_left,real_inner_smul_right,
    norm_smul,norm_smul,Real.norm_eq_abs,Real.norm_eq_abs,mul_pow,mul_pow,sq_abs,sq_abs]
  ring

theorem cubic_zero (a b : E) (h : Q a = 0) : C a b = 0 := by
  rw [(flux_kernel a).mp h]
  simp [C]

theorem fourth_square (a b c : E) (h : Q a = 0) :
    Q b + C a c = Q b := by rw [cubic_zero a c h,add_zero]

theorem fourth_sign (a b c : E) (h : Q a = 0) : 0 ≤ Q b + C a c := by
  rw [fourth_square a b c h]; exact flux_sign b

theorem saturation (a b : E) (d₂ d₃ : ℝ)
    (h₂ : d₂ = 2*Q a) (h₃ : d₃ = 6*C a b) :
    0 ≤ d₂ ∧ (d₂ = 0 → d₃ = 0) := by
  constructor
  · linarith [flux_sign a]
  · intro h
    rw [h₃,cubic_zero a b (by linarith),mul_zero]

theorem cubic_corner (b : E) (c : ℝ) : c + C 0 b = c := by simp [C]
end

theorem ae_zero {X : Type*} [MeasurableSpace X] {μ : Measure X} (a : X → ℝ)
    (hi : Integrable (fun x => a x ^ 2) μ) (h : (∫ x, a x ^ 2 ∂μ)=0) :
    ∀ᵐ x ∂μ, a x = 0 := by
  have he := (integral_eq_zero_iff_of_nonneg_ae (Eventually.of_forall (fun x => sq_nonneg (a x))) hi).mp h
  filter_upwards [he] with x hx
  change a x ^ 2 = 0 at hx
  exact (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp hx

theorem cubic_integral {X : Type*} [MeasurableSpace X] {μ : Measure X} (a b w : X → ℝ)
    (hi : Integrable (fun x => a x ^ 2) μ) (h : (∫ x, a x ^ 2 ∂μ)=0) :
    (∫ x, (2*a x*b x + w x*a x^2) ∂μ)=0 := by
  rw [← integral_zero X ℝ (μ := μ)]
  apply integral_congr_ae
  filter_upwards [ae_zero a hi h] with x hx
  simp [hx]

-- Near horizon coefficients and exact change of time units
theorem indicial (k : ℝ) : k*(k-1)-2*k-4=(k-4)*(k+1) := by ring
theorem nh_pde (x t : ℝ) :
    let z := 1+x*t/2
    2*(2*z + x*t/2) + x^2*t^2/2 + x*t*z - 4*z^2 = 0 := by
  intro z; dsimp [z]; ring

theorem horizon_jet (A t : ℝ) (h : 0 < t) :
    A/t^5 * (-120) * (t/2)^5 = -15*A/4 := by field_simp; ring

theorem scalar_jet (A t : ℝ) (h : 0 < t) :
    A/t^3 * (-60) * (t/2)^3 = -15*A/2 := by field_simp; ring

theorem charge_relation (A : ℝ) : -15*A/2 = 2*(-15*A/4) := by ring
theorem shear_primitive (A M t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun v => -(A/(32*M^2))/v^4) (A/(8*M^2*t^5)) t := by
  convert (hasDerivAt_const t (-(A/(32*M^2)))).div ((hasDerivAt_id' t).fun_pow 4) (by positivity) using 1
  norm_num
  by_cases hm : M = 0
  · simp [hm]
  · field_simp; ring

theorem flux_primitive (A t : ℝ) (ht : 0 < t) :
    HasDerivAt (fun v => -(A^2/(7168*Real.pi))/v^7) (A^2/(1024*Real.pi*t^8)) t := by
  convert (hasDerivAt_const t (-(A^2/(7168*Real.pi)))).div ((hasDerivAt_id' t).fun_pow 7) (by positivity) using 1
  norm_num
  field_simp
  ring

theorem area_time (M A t : ℝ) (hm : 0 < M) (ht : 0 < t) :
    (2*M^2)*(2*M^2)*(A/(32*M^2*t^4))^2/(4*Real.pi) =
    A^2/(1024*Real.pi*t^8) := by field_simp; ring

theorem factors : (100800 : ℕ) = 2^6*3^2*5^2*7 := by norm_num
theorem amplitude_constant : (15/4 : ℚ)^2*64*16*7 = 100800 := by norm_num
theorem coefficient (A : ℝ) : A^2/7168 = (-15*A/4)^2/100800 := by ring

theorem clock (M v : ℝ) (hm : 0 < M) (hv : 0 < v) :
    1/(v/(2*M^2))^7 = (2*M^2)^7/v^7 := by field_simp

theorem scale_mass (M : ℝ) : (2*M^2)^7 = 128*M^14 := by ring

theorem exact_tail (M A v : ℝ) (hm : 0 < M) (hv : 0 < v) :
    A^2/(7168*Real.pi*(v/(2*M^2))^7) =
      (-15*A/4)^2*(2*M^2)^7/(100800*Real.pi*v^7) := by field_simp; ring

theorem ratio_shift (v u : ℝ) (hv : 0 < v) (hu : 0 < u) :
    (v/(v+u))^7 < 1 := by
  exact pow_lt_one₀ (by positivity) ((div_lt_one (by positivity)).2 (by linarith)) (by decide)

theorem tail_positive (q v : ℝ) (hq : q ≠ 0) (hv : 0 < v) :
    0 < q^2/(100800*Real.pi*v^7) := by positivity

theorem dilation (q v c : ℝ) (hv : 0 < v) (hc : 0 < c) :
    q^2/(100800*Real.pi*(c*v)^7) = (q^2/(100800*Real.pi*v^7))/c^7 := by
  field_simp

theorem family_test (A t : ℝ) (ha : 0 < A) (ht : 0 < t) :
    A^2/(7168*t^7)*(45*A*t/2)^7/(15*A/2)^9 = 243/44800 := by
  field_simp
  ring

theorem jet_growth (A t : ℝ) (ht : 0 < t) :
    A/t^5*720*(t/2)^6 = 45*A*t/4 := by field_simp; ring

-- Positive leading branch and a finite-parameter discrepancy
def lead (M D e : ℝ) := M * Real.sqrt M / (e * Real.sqrt D)
theorem surface_lead (M D e : ℝ) (h : 0 < M) (hd : 0 < D) (he : 0 < e) :
    Real.sqrt (4*M*e^2*D)/(2*M*M) = 1/lead M D e := by
  unfold lead
  rw [Real.sqrt_mul (by positivity),Real.sqrt_mul (by positivity),Real.sqrt_mul (by positivity),
    Real.sqrt_sq he.le,show Real.sqrt 4 = 2 by norm_num]
  field_simp
  nlinarith [Real.sq_sqrt h.le]

theorem cutoff_sq (M D e : ℝ) (h : 0 < M) (hd : 0 < D) :
    lead M D e ^ 2 = M^3/(e^2*D) := by
  unfold lead
  rw [div_pow,mul_pow,mul_pow,Real.sq_sqrt h.le,Real.sq_sqrt hd.le]
  ring

theorem cutoff_pos (M D e : ℝ) (h : 0 < M) (hd : 0 < D) (he : 0 < e) :
    0 < lead M D e := by unfold lead; positivity

theorem exact_inverse (m r : ℝ) (hm : 0 < m) (hr : 0 < r) :
    1/(r/(2*m*(m+r))) = 2*m^2/r + 2*m := by field_simp

theorem finite_gap (m r : ℝ) (hm : 0 < m) (hr : 0 < r) :
    2*m^2/r < 1/(r/(2*m*(m+r))) := by rw [exact_inverse m r hm hr]; linarith

theorem delayed (C : ℝ) (hc : 0 < C) :
    ∃ D : ℝ, 0 < D ∧ C < lead 1 D 1 := by
  refine ⟨(1/(2*C))^2,by positivity,?_⟩
  unfold lead
  rw [Real.sqrt_sq (by positivity), Real.sqrt_one]
  field_simp
  linarith

theorem higher_threshold (t : ℝ) (ht : 0 < t) : 0 < t^4 := by positivity

theorem scale_limit {ι : Type*} {l : Filter ι} {m R e : ι → ℝ} {M D : ℝ}
    (hM : 0 < M) (hD : 0 < D) (hm : Tendsto m l (𝓝 M))
    (hr : Tendsto R l (𝓝 (4*M*D))) (he : Tendsto e l (𝓝 0))
    (pos : ∀ᶠ i in l, 0 < e i) :
    Tendsto (fun i => e i * (2*m i^2/Real.sqrt (e i^2*R i)+2*m i)) l
      (𝓝 (M*Real.sqrt M / Real.sqrt D)) := by
  have hc : 2*M^2/Real.sqrt (4*M*D) + (0:ℝ)*(2*M) = M*Real.sqrt M/Real.sqrt D := by
    rw [zero_mul,add_zero, Real.sqrt_mul (by positivity), Real.sqrt_mul (by positivity),
      show Real.sqrt 4 = 2 by norm_num]
    field_simp
    nlinarith [Real.sq_sqrt hM.le]
  rw [← hc]
  have h2 := ((tendsto_const_nhds (x := (2:ℝ))).mul (hm.pow 2)).div hr.sqrt (by positivity)
  have h3 := he.mul ((tendsto_const_nhds (x := (2:ℝ))).mul hm)
  refine (h2.add h3).congr' ?_
  filter_upwards [pos,hr.eventually (Ioi_mem_nhds (by positivity : 0 < 4*M*D))] with i hi hri
  change 0 < R i at hri
  change 2*m i^2/Real.sqrt (R i)+e i*(2*m i) = _
  rw [Real.sqrt_mul (sq_nonneg _),Real.sqrt_sq hi.le]
  field_simp

theorem realised_tail (q : ℝ) :
    Tendsto (fun v : ℝ => q^2/(100800*Real.pi*v^7)) atTop (𝓝 0) := by
  have h : Tendsto (fun v : ℝ => v^7) atTop atTop := tendsto_pow_atTop (by decide)
  have ht := tendsto_const_nhds (x := q^2/(100800*Real.pi)) |>.div_atTop h
  refine ht.congr (fun t => ?_)
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem no_bound_family (q : ℝ) (G : ℝ → ℝ)
    (h : ∀ t : ℝ, 0 < t → G |q| ≤ q^2/(100800*Real.pi*t^7)) :
    G |q| ≤ 0 := by
  apply ge_of_tendsto (realised_tail q)
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with t ht using h t ht

end Kerr



