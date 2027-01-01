import EnvBarrier
/-! Scalar energy forms for an arbitrary summable tower. The equations
give the differentiated form as input. Indices need no ordering. -/
namespace KN
open EnvBarrier Real

theorem scalar_product (h k D u v A : ℝ) (hh : 0 ≤ h) (hk : 0 ≤ k)
    (hd : 0 < D) (hu : 0 ≤ u) (hv : 0 ≤ v) (ha : A ≤ 2*√(h*k/D)) :
    A*(u*v) ≤ h*v^2+k*u^2/D :=
  (mul_le_mul_of_nonneg_right ha (mul_nonneg hu hv)).trans (channel_amgm h k D u v hh hk hd)

theorem product_norm (u v : ℂ) : ‖u * star v‖ = ‖u‖*‖v‖ := by rw [norm_mul, norm_star]

theorem complex_channel (u v : ℂ) (h k D μ : ℝ) (hh : 0 ≤ h) (hk : 0 ≤ k)
    (hd : 0 < D) (hm : μ ≤ h*k) :
    2*√(μ/D)*‖u * star v‖ ≤ h*‖v‖^2+k*‖u‖^2/D := by
  rw [product_norm]
  exact scalar_product _ _ _ _ _ _ hh hk hd (norm_nonneg _) (norm_nonneg _)
    (mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (div_le_div_of_nonneg_right hm hd.le)) (by norm_num))

theorem tower_bound {ι : Type*} (z : ι → ℂ) (N : ι → ℝ) (A : ℝ)
    (ha : 0 ≤ A) (hz : Summable (fun i => ‖z i‖)) (hn : Summable N)
    (h : ∀ i, A*‖z i‖ ≤ N i) :
    A*‖∑' i, z i‖ ≤ ∑' i, N i := by
  calc A*‖∑' i, z i‖ ≤ A*∑' i, ‖z i‖ := mul_le_mul_of_nonneg_left (norm_tsum_le_tsum_norm hz) ha
    _ = ∑' i, A*‖z i‖ := (tsum_mul_left).symm
    _ ≤ _ := Summable.tsum_le_tsum h (hz.mul_left A) hn

theorem main_form {ι : Type*} (u v : ι → ℂ) (h k : ι → ℝ) (μ D : ℝ)
    (hd : 0 < D) (hh : ∀ i, 0 ≤ h i) (hk : ∀ i, 0 ≤ k i) (hm : ∀ i, μ ≤ h i*k i)
    (hz : Summable (fun i => ‖u i * star (v i)‖))
    (hn : Summable (fun i => h i*‖v i‖^2+k i*‖u i‖^2/D)) :
    2*√(μ/D)*‖∑' i, u i * star (v i)‖ ≤ ∑' i, (h i*‖v i‖^2+k i*‖u i‖^2/D) :=
  tower_bound (fun i => u i * star (v i)) _ _ (by positivity) hz hn
    (fun i => complex_channel _ _ _ _ _ _ (hh i) (hk i) hd (hm i))

theorem error_pair (e H K V U b c p : ℝ) (hv : 0 ≤ V) (hu : 0 ≤ U)
    (hb : b ≤ e*H) (hc : c ≤ e*K) (hp : |p| ≤ b*V+c*U) :
    |p| ≤ e*(H*V+K*U) := by
  nlinarith [mul_le_mul_of_nonneg_right hb hv, mul_le_mul_of_nonneg_right hc hu]

theorem split_diagonal (a R D U V : ℝ) (ha : 0 ≤ a) (hr : 0 < R)
    (hd : 0 < D) (hrd : D ≤ R^2) :
    6*a/R^2*U*V ≤ 3*a/R*(V^2+U^2/D) := by
  have h : 0 ≤ 3*a/R := by positivity
  have g : 2*U*V/R ≤ V^2+U^2/D := by
    have z := div_le_div_of_nonneg_left (sq_nonneg U) hd hrd
    have t : 2*U*V/R ≤ V^2+U^2/R^2 := by
      field_simp
      nlinarith [sq_nonneg (U-R*V)]
    linarith
  convert mul_le_mul_of_nonneg_left g h using 1
  ring

theorem phase_abs (c b t : ℝ) (h : |c| ≤ b) : -(b*|t|) ≤ c*t := by
  have hh := mul_le_mul_of_nonneg_right h (abs_nonneg t)
  rw [← abs_mul] at hh
  exact (abs_le.mp hh).1

theorem phase_coercivity (z : ℂ) (A κ e N p J : ℝ)
    (he : e ≤ 1) (hk : 0 ≤ κ) (hb : κ ≤ (1-e)*A)
    (hm : A*‖z‖ ≤ N) (hp : |p| ≤ e*N) (hj : -(κ*|z.im|) ≤ J) :
    √(((1-e)*A)^2-κ^2)*|z.re| ≤ N+p+J := by
  have r := rotation_min ((1-e)*A) κ z hk hb
  have d := mul_le_mul_of_nonneg_left hm (sub_nonneg.mpr he)
  linarith [absorb N p e hp]

theorem no_cutoff {ι : Type*} (z : ι → ℂ) (N : ι → ℝ) (A κ e p J : ℝ)
    (ha : 0 ≤ A) (hz : Summable (fun i => ‖z i‖)) (hn : Summable N)
    (h : ∀ i, A*‖z i‖ ≤ N i) (he : e ≤ 1) (hk : 0 ≤ κ) (hb : κ ≤ (1-e)*A)
    (hp : |p| ≤ e*∑' i, N i) (hj : -(κ*|(∑' i, z i).im|) ≤ J) :
    √(((1-e)*A)^2-κ^2)*|(∑' i, z i).re| ≤ (∑' i, N i)+p+J :=
  phase_coercivity _ _ _ _ _ _ _ he hk hb (tower_bound z N A ha hz hn h) hp hj

theorem quotient_energy (Y w : ℝ → ℝ) (x b c N p J : ℝ) (hw : 0 < w x)
    (hy : HasDerivAt Y (c*Y x + N+p+J) x) (ht : HasDerivAt w (c*w x) x)
    (he : b*|Y x| ≤ N+p+J) : b*|(Y/w) x| ≤ deriv (Y/w) x := by
  rw [(hy.div ht hw.ne').deriv, Pi.div_apply, abs_div, abs_of_pos hw]
  field_simp
  linarith

theorem rate_normalize (μ D e r : ℝ) (hm : 0 ≤ μ) (hd : 0 < D) :
    √(((1-e)*(2*√(μ/D)))^2-(2*r)^2) = 2*√((1-e)^2*μ/D-r^2) := by
  have t : ((1-e)*(2*√(μ/D)))^2-(2*r)^2 = 4*((1-e)^2*μ/D-r^2) := by
    rw [mul_pow, mul_pow, Real.sq_sqrt (div_nonneg hm hd.le)]
    ring
  rw [t,Real.sqrt_mul (by norm_num)]
  norm_num

theorem barrier_deriv {ι : Type*} (z : ι → ℂ) (N : ι → ℝ) (Y w : ℝ → ℝ)
    (x c μ D e p r J : ℝ) (hm : 0 ≤ μ) (hd : 0 < D) (hw : 0 < w x)
    (hz : Summable (fun i => ‖z i‖)) (hn : Summable N)
    (h : ∀ i, 2*√(μ/D)*‖z i‖ ≤ N i) (he : e ≤ 1) (hr : 0 ≤ r)
    (hb : r ≤ (1-e)*√(μ/D)) (hp : |p| ≤ e*∑' i, N i)
    (hj : -(2*r*|(∑' i, z i).im|) ≤ J) (hv : Y x = (∑' i, z i).re)
    (hy : HasDerivAt Y (c*Y x + (∑' i, N i)+p+J) x) (ht : HasDerivAt w (c*w x) x) :
    2*√((1-e)^2*μ/D-r^2)*|(Y/w) x| ≤ deriv (Y/w) x := by
  apply quotient_energy Y w x _ c _ p J hw hy ht
  rw [hv,← rate_normalize μ D e r hm hd]
  exact no_cutoff z N _ _ _ _ _ (by positivity) hz hn h he (by positivity) (by linarith) hp hj

theorem real_phase (K D : ℝ) (hd : 0 < D) : |2*K/D| = 2*(|K|/D) := by
  rw [abs_div,abs_of_pos hd,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<2)]
  ring

theorem vertical_phase (η w D : ℝ) (hη : 0 ≤ η) (hd : 0 < D) :
    |6/(1+η^2)+4*w*η/D| ≤ 2*(3/(1+η^2)+2*|w| *η/D) := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_of_pos (by positivity : 0 < 6/(1+η^2)),abs_div,abs_of_pos hd,
    abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<4),abs_of_nonneg hη]
  exact le_of_eq (by ring)

theorem strict_energy (z : ℂ) (A κ e N p J : ℝ)
    (he : e < 1) (hk : 0 ≤ κ) (hb : κ < (1-e)*A) (hn : 0 < N)
    (hm : A*‖z‖ ≤ N) (hp : |p| ≤ e*N) (hj : -(κ*|z.im|) ≤ J) : 0 < N+p+J := by
  have hs := absorb N p e hp
  rcases eq_or_lt_of_le (abs_nonneg z.im) with h|h
  · rw [← h] at hj
    nlinarith [mul_pos (sub_pos.mpr he) hn]
  have ha : 0 ≤ A := by
    by_contra! h'
    nlinarith [mul_neg_of_pos_of_neg (sub_pos.mpr he) h']
  have hi := (mul_le_mul_of_nonneg_left (Complex.abs_im_le_norm z) ha).trans hm
  have h1 := mul_le_mul_of_nonneg_left hi (sub_nonneg.mpr he.le)
  linarith [mul_lt_mul_of_pos_right hb h]

theorem outgoing_ray (f : ℝ → ℝ) (hf : StrictMonoOn f (Set.Ici 0))
    (ht : Filter.Tendsto f Filter.atTop (nhds 0)) (x : ℝ) (hx : 0 ≤ x) : f x < 0 := by
  have h1 : 0 ≤ x+1 := by linarith
  have hu : f (x+1) ≤ 0 := by
    apply ge_of_tendsto ht
    filter_upwards [Filter.eventually_ge_atTop (x+1)] with y hy
    exact hf.monotoneOn h1 (h1.trans hy) hy
  exact (hf hx h1 (lt_add_one x)).trans_le hu

theorem excludes_outgoing (f : ℝ → ℝ) (hf : StrictMonoOn f (Set.Ici 0))
    (x : ℝ) (hx : 0 ≤ x) (hs : 0 ≤ f x) : ¬Filter.Tendsto f Filter.atTop (nhds 0) :=
  fun ht => (outgoing_ray f hf ht x hx).not_ge hs
end KN
