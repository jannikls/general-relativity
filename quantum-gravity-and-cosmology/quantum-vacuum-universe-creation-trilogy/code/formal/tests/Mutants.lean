import Scale
import Reversal
noncomputable section
namespace Focusing
open Set Filter Topology MeasureTheory

theorem test_opticalIdentity {θ R S : ℝ → ℝ} (ht : Continuous θ)
    (hr : Continuous R) (hs : Continuous S)
    (hd : ∀ s ∈ Icc (0:ℝ) (8/3), HasDerivAt θ (-(θ s)^2/2-S s-R s) s) :
    (∫ s in (0:ℝ)..8/3, -(f s)^2 * R s) =
      -θ 0-1/2+(∫ s in (0:ℝ)..8/3, defect θ S s) := by
  let W := fun s => (f s)^2 * θ s
  let A := fun s => -(f s)^2 * R s
  have ha : Continuous A := by unfold A f; fun_prop
  have hb : Continuous (defect θ S) := by unfold defect f; fun_prop
  have hd' : ∀ s ∈ uIcc (0:ℝ) (8/3),
      HasDerivAt W (A s + 9/32 - defect θ S s) s := by
    rw [uIcc_of_le (by norm_num : (0:ℝ) ≤ 8/3)]
    intro s h
    have d := (hasDerivAt_const s (1:ℝ)).sub ((hasDerivAt_id' s).const_mul (3/8))
    convert (d.fun_pow 2).mul (hd s h) using 1
    · rfl
    unfold A defect f
    norm_num
    ring
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hd'
    (((ha.add (continuous_const (y := (9:ℝ)/32))).sub hb).intervalIntegrable _ _)
  rw [intervalIntegral.integral_sub (f := fun s => A s + 9/32)
    ((ha.add continuous_const).intervalIntegrable _ _) (hb.intervalIntegrable _ _),
    intervalIntegral.integral_add (ha.intervalIntegrable _ _) (intervalIntegrable_const),
    intervalIntegral.integral_const,smul_eq_mul] at h
  unfold W A f at h
  unfold f
  linarith

theorem test_rayBound {θ R S : ℝ → ℝ} (ht : Continuous θ)
    (hr : Continuous R) (hs : Continuous S) (h0 : θ 0 < -3/2)
    (hd : ∀ s ∈ Icc (0:ℝ) (8/3), 0 ≤ S s ∧ HasDerivAt θ (-(θ s)^2/2-S s-R s) s) :
    1 < ∫ s in (0:ℝ)..8/3, -(f s)^2 * R s := by
  rw [opticalIdentity ht hr hs (fun s h => (hd s h).2)]
  have he : 0 ≤ ∫ s in (0:ℝ)..8/3, defect θ S s := by
    apply intervalIntegral.integral_nonneg (by norm_num)
    intro s h
    exact add_nonneg (by positivity) (mul_nonneg (sq_nonneg _) (hd s h).1)
  linarith

theorem test_strictAverage {α : Type*} [MeasurableSpace α] {μ : Measure α}
    [IsProbabilityMeasure μ] {a : ℝ} {Y : α → ℝ}
    (hi : Integrable Y μ) (hl : ∀ u, a < Y u) :
    a + 1 < ∫ u, Y u ∂μ := by
  have hp : ∀ u, 0 < Y u - a := fun u => sub_pos.mpr (hl u)
  have he : 0 < ∫ u, Y u-a ∂μ := by
    rw [integral_pos_iff_support_of_nonneg (fun u => (hp u).le)
      (hi.sub (integrable_const a)),Function.support_eq_univ (fun u => (hp u).ne')]
    simp
  rw [integral_sub hi (integrable_const _),integral_const,probReal_univ,one_smul] at he
  exact sub_pos.mp he

theorem test_qeiToRicci {α : Type*} [MeasurableSpace α] {μ : Measure α}
    {C T R : α → ℝ} {N : ℕ} {g Q : ℝ} (hg : 0 ≤ g)
    (hi : Integrable C μ) (hj : Integrable T μ) (hc : ∀ u, 0 ≤ C u)
    (he : ∀ u, R u = 8*Real.pi*g*(C u+T u))
    (hq : -(N:ℝ)*Q ≤ ∫ u, T u ∂μ) :
    -(4*Real.pi*N*g)*Q ≤ ∫ u, R u ∂μ := by
  have h := integral_nonneg (μ := μ) hc
  rw [funext he,integral_const_mul,integral_add hi hj]
  linarith only [mul_le_mul_of_nonneg_left
    (show -(N:ℝ)*Q ≤ (∫ u, C u ∂μ) + ∫ u, T u ∂μ by linarith)
    (by positivity : 0 ≤ 8*Real.pi*g)]

theorem test_averagedNoGo {α : Type*} [MeasurableSpace α] {μ : Measure α}
    [IsProbabilityMeasure μ] {θ R S : α → ℝ → ℝ} {Q : ℝ → ℝ} {N : ℕ} {g : ℝ}
    (hc : ∀ u, Continuous (θ u) ∧ Continuous (R u) ∧ Continuous (S u))
    (h0 : ∀ u, θ u 0 < -3/2)
    (hd : ∀ u, ∀ s ∈ Icc (0:ℝ) (8/3), 0 ≤ S u s ∧
      HasDerivAt (θ u) (-(θ u s)^2/2-S u s-R u s) s)
    (hi : Integrable (fun z : ℝ × α => -(f z.1)^2 * R z.2 z.1)
      ((volume.restrict (Ioc 0 (8/3))).prod μ))
    (hj : IntervalIntegrable (fun s => (f s)^2 * Q s) volume 0 (8/3))
    (hl : ∀ s ∈ Icc (0:ℝ) (8/3), -(8*Real.pi*N*g)*Q s ≤ ∫ u, R u s ∂μ) :
    1 < 8*Real.pi*N*g*cost Q := by
  let m := (volume : Measure ℝ).restrict (Ioc 0 (8/3))
  let F := fun s u => -(f s)^2 * R u s
  have hF : Integrable (Function.uncurry F) (m.prod μ) := hi
  have hle : (0:ℝ) ≤ 8/3 := by norm_num
  have hr : ∀ u, 3/4 < ∫ s, F s u ∂m := by
    intro u
    have h := rayBound (hc u).1 (hc u).2.1 (hc u).2.2 (h0 u) (hd u)
    rw [intervalIntegral.integral_of_le hle] at h
    exact h
  have ha : 3/4 < ∫ s, ∫ u, F s u ∂μ ∂m := by
    rw [integral_integral_swap hF]
    exact strictAverage hF.integral_prod_right hr
  have hQ : Integrable (fun s => (f s)^2 * Q s) m :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le hle).mp hj
  apply ha.trans_le
  unfold cost
  rw [intervalIntegral.integral_of_le hle,← integral_const_mul]
  apply integral_mono_ae hF.integral_prod_left (hQ.const_mul _)
  filter_upwards [ae_restrict_mem measurableSet_Ioc] with s hs
  simp only [Function.uncurry,F]
  rw [integral_const_mul]
  linarith only [mul_le_mul_of_nonneg_left (hl s ⟨hs.1.le,hs.2⟩) (sq_nonneg (f s))]

theorem test_constantCost (q : ℝ) : cost (fun _ => q) = 7/9*q := by
  let V := fun s => -(8/9)*(f s)^3
  have hv : ∀ s, HasDerivAt V ((f s)^2) s := by
    intro s
    have d := (hasDerivAt_const s (1:ℝ)).sub ((hasDerivAt_id' s).const_mul (3/8))
    convert (d.fun_pow 3).const_mul (-(8/9)) using 1
    · rfl
    unfold f
    norm_num
    ring
  have hc : Continuous (fun s => (f s)^2) := by unfold f; fun_prop
  unfold cost
  rw [intervalIntegral.integral_mul_const,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => hv s)
      (hc.intervalIntegrable _ _)]
  unfold V f
  ring

theorem test_tubeThreshold {N : ℕ} {g q : ℝ}
    (h : 3/4 < 8*Real.pi*N*g*cost (fun _ => q)) :
    28/(256*Real.pi) < N*g*q := by
  rw [constantCost] at h
  rw [div_lt_iff₀ (by positivity)]
  linarith

theorem test_qStarBound {E : Set ℝ} {N : ℕ} {g : ℝ} (hg : 0 < N*g)
    (hne : E.Nonempty) (h : ∀ q ∈ E, 3/4 < 8*Real.pi*N*g*cost (fun _ => q)) :
    27/(256*Real.pi) < N*g*sInf E := by
  rw [mul_comm ((N:ℝ)*g),← div_le_iff₀ hg]
  apply le_csInf hne
  intro q hq
  rw [div_le_iff₀ hg,mul_comm q]
  exact (tubeThreshold (h q hq)).le

theorem test_scaleReduction {Q : ℝ → ℝ} {M d g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hm : 0 < M) (hd : 0 < d)
    (h : 3/4 < 8*Real.pi*N*g*cost Q) (hc : cost Q ≤ 8/9*M/d) :
    2*floorK*d/M < N*g := by
  have he := h.trans_le (mul_le_mul_of_nonneg_left hc (by positivity))
  rw [← mul_div_assoc,lt_div_iff₀ hd] at he
  unfold floorK
  rw [div_lt_iff₀ hm,div_mul_eq_mul_div,div_lt_iff₀ (by positivity)]
  linarith

theorem test_fourthScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hc : 0 < C) (hr : 0 < r)
    (h : 3/4 < 8*Real.pi*N*g*cost Q) (hu : cost Q ≤ 8/9*C/r^4) :
    floorK*r^3/C < N*g := by
  exact scaleReduction hg hc (by positivity) h hu

theorem test_logScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hc : 0 < C) (hr : 0 < r) (h1 : r ≤ 1)
    (h : 3/4 < 8*Real.pi*N*g*cost Q)
    (hu : cost Q ≤ 8/9*(C*(1+Real.log (1/r)))/r^2) :
    floorK*r/(C*(1+Real.log (1/r))) < N*g := by
  have hn := Real.log_nonneg ((one_le_div hr).mpr h1)
  exact scaleReduction hg (by positivity) (by positivity) h hu

theorem test_speciesScale {Q : ℝ → ℝ} {C r g : ℝ} {N : ℕ}
    (hg : 0 ≤ g) (hc : 0 < C) (hr : 0 < r)
    (h : 3/4 < 8*Real.pi*N*g*cost Q) (hu : cost Q ≤ 8/9*C/r^2) :
    floorK*r/C < N*g := by
  exact scaleReduction hg hc (by positivity) h hu

theorem test_quarterTest {r C x : ℝ} (hc : 0 < C) (hr : 0 < r)
    (h : floorK*r^2/C < x) (h4 : x ≤ r^4) :
    2*(floorK/C)^2 < x := by
  have hp : 0 < floorK/C := by unfold floorK; positivity
  rw [mul_comm floorK,mul_div_assoc] at h
  have he : floorK/C < r^2 := by
    apply lt_of_mul_lt_mul_left _ (sq_pos_of_pos hr).le
    linarith
  linarith only [mul_lt_mul_of_pos_right he hp,h]

theorem test_quarterTestLog {r C x : ℝ} (hc : 0 < C) (hr : 0 < r) (h1 : r ≤ 1)
    (h : floorK*r^2/(C*(1+Real.log (1/r))) < x) (h4 : x ≤ r^4) :
    2*(floorK/C)^4 < x := by
  have hp : 0 < floorK/C := by unfold floorK; positivity
  have hn := Real.log_nonneg ((one_le_div hr).mpr h1)
  have he : 1+Real.log (1/r) ≤ 1/r :=
    by linarith [Real.log_le_sub_one_of_pos (by positivity : 0 < 1/r)]
  have he' : floorK/C*r^3 < x := by
    apply lt_of_le_of_lt _ h
    rw [le_div_iff₀ (by positivity)]
    rw [le_div_iff₀ hr] at he
    have hu := mul_le_mul_of_nonneg_left he
      (show 0 ≤ floorK by unfold floorK; positivity)
    field_simp
    linarith
  have ht : floorK/C < r := by
    apply lt_of_mul_lt_mul_right _ (by positivity : 0 ≤ r^3)
    linarith
  have hu : (floorK/C)^3 ≤ r^3 := pow_le_pow_left₀ hp.le ht.le 3
  linarith only [mul_le_mul_of_nonneg_left hu hp.le,he']

theorem test_annuliExact {r : ℝ} (hr : 0 < r) (n : ℕ) :
    annuli r n = 2/r^2 - 1/(2^n*r^2) := by
  unfold annuli
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ,ih,pow_succ]
    field_simp
    ring

theorem test_annuliBound {r : ℝ} (hr : 0 < r) (n : ℕ) :
    annuli r n < 1/r^2 := by
  rw [annuliExact hr]
  linarith only [show 0 < 2/(2^n*r^2) by positivity]

theorem test_logBound {r : ℝ} (hr : 0 < r) :
    (1+Real.log (1/r))/r ≤ 1/r := by
  have he : 1+Real.log (1/r) ≤ 1/r :=
    by linarith [Real.log_le_sub_one_of_pos (by positivity : 0 < 1/r)]
  apply (div_le_div_of_nonneg_right he hr.le).trans
  rw [div_div,← sq]

theorem test_speciesFromPieces {Q : ℝ → ℝ} {A B D r g : ℝ} {N n : ℕ}
    (hg : 0 ≤ g) (hp : 0 < A+2*B+D) (hb : 0 ≤ B) (hd : 0 ≤ D) (hr : 0 < r)
    (h : 3/4 < 8*Real.pi*N*g*cost Q)
    (hu : cost Q ≤ 8/9*(A/r^2+B*annuli r n+D*((1+Real.log (1/r))/r))) :
    floorK*r^2/(A+B+D) < N*g := by
  apply speciesScale hg hp hr h
  apply hu.trans
  rw [mul_div_assoc]
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  have hB := mul_le_mul_of_nonneg_left (annuliBound hr n).le hb
  have hD := mul_le_mul_of_nonneg_left (logBound hr) hd
  apply le_trans (add_le_add (add_le_add le_rfl hB) hD)
  exact le_of_eq (by ring)

theorem test_affineImpulse {v R Ric : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hi : Continuous Ric)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) :
    -weighted a b R Ric = v b-v a := by
  have hc : Continuous (fun t => -(R t*Ric t)/2) := by fun_prop
  have he := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun t ht => hd t (by rwa [uIcc_of_le hab] at ht)) (hc.intervalIntegrable a b)
  rw [intervalIntegral.integral_div,intervalIntegral.integral_neg] at he
  unfold weighted
  linarith

theorem test_weightedReversal {v R Ric : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hi : Continuous Ric) (ha : v a < 0)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) :
    0 < v b ↔ 3*|v a| < -weighted a b R Ric := by
  rw [affineImpulse hab hr hi hd,abs_of_neg ha]
  constructor <;> intro h <;> linarith

theorem test_coupledSplit {R Ric C T : ℝ → ℝ} {a b G : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hc : Continuous C) (ht : Continuous T)
    (he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) :
    weighted a b R Ric = 8*Real.pi*G*(weighted a b R C - weighted a b R T) := by
  have hc' : Continuous (fun t => R t*C t) := by fun_prop
  have ht' : Continuous (fun t => R t*T t) := by fun_prop
  unfold weighted
  rw [← intervalIntegral.integral_add (hc'.intervalIntegrable _ _)
    (ht'.intervalIntegrable _ _),← intervalIntegral.integral_const_mul]
  apply intervalIntegral.integral_congr
  rw [uIcc_of_le hab]
  intro t h
  change R t*Ric t = 8*Real.pi*G*(R t*C t + R t*T t)
  rw [he t h]
  ring

theorem test_quantumReversal {v R Ric C T : ℝ → ℝ} {a b G : ℝ}
    (hab : a ≤ b) (hg : 0 < G) (hr : Continuous R) (hi : Continuous Ric)
    (hc : Continuous C) (ht : Continuous T) (ha : v a < 0)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t)
    (he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) :
    0 < v b ↔ |v a|/(3*Real.pi*G) + weighted a b R C < -weighted a b R T := by
  rw [weightedReversal hab hr hi ha hd,coupledSplit hab hr hc ht he,
    ← lt_sub_iff_add_lt,div_lt_iff₀ (by positivity)]
  constructor <;> intro h <;> linarith

theorem test_necFloor {v R Ric C T : ℝ → ℝ} {a b G : ℝ}
    (hab : a ≤ b) (hg : 0 < G) (hr : Continuous R) (hi : Continuous Ric)
    (hc : Continuous C) (ht : Continuous T) (ha : v a < 0) (hb : 0 < v b)
    (hp : ∀ t ∈ Icc a b, 0 < R t ∧ 0 ≤ C t)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t)
    (he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) :
    |v a|/(3*Real.pi*G) < -weighted a b R T := by
  have h := (quantumReversal hab hg hr hi hc ht ha hd he).mp hb
  have hn : 0 ≤ weighted a b R C :=
    intervalIntegral.integral_nonneg hab
      (fun t h => mul_nonneg (hp t h).1.le (hp t h).2)
  linarith

theorem test_noClassicalReversal {v R Ric : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hi : Continuous Ric) (ha : v a < 0)
    (hp : ∀ t ∈ Icc a b, 0 < R t ∧ 0 ≤ Ric t)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) :
    v b < v a ∧ v b < 0 := by
  have h := affineImpulse hab hr hi hd
  have hn : 0 ≤ weighted a b R Ric :=
    intervalIntegral.integral_nonneg hab
      (fun t h => mul_nonneg (hp t h).1.le (hp t h).2)
  constructor <;> linarith

end Focusing
