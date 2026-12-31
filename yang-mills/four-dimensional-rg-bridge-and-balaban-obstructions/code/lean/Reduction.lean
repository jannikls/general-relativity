import Mathlib
open Real Set Filter Topology
namespace Reduction

noncomputable def defect (r s : ℝ) := log r - log s

theorem ratioIVT (ρ : ℝ → ℝ) (r : ℝ)
    (hc : ContinuousOn ρ (Icc 0 1)) (h0 : ρ 0 = 1)
    (hr : 0 < r) (hs : 0 < ρ 1) (hu : r ≤ 1) (hd : 0 ≤ defect r (ρ 1)) :
    ∃ a ∈ Icc (0:ℝ) 1, ρ a = r := by
  apply intermediate_value_Icc' (zero_le_one' ℝ) hc
  exact ⟨(log_le_log_iff hs hr).mp (sub_nonneg.mp hd), by rwa [h0]⟩

theorem necessity (ρ : ℝ → ℝ) (r a : ℝ)
    (hm : AntitoneOn ρ (Icc 0 1)) (ha : a ∈ Icc (0:ℝ) 1)
    (hs : 0 < ρ 1) (he : ρ a = r) : 0 ≤ defect r (ρ 1) := by
  subst r
  exact sub_nonneg.mpr (log_le_log hs (hm ha (right_mem_Icc.mpr zero_le_one) ha.2))

theorem endpointIff (ρ : ℝ → ℝ) (r : ℝ)
    (hc : ContinuousOn ρ (Icc 0 1)) (h0 : ρ 0 = 1) (hm : AntitoneOn ρ (Icc 0 1))
    (hr : 0 < r) (hs : 0 < ρ 1) (hu : r ≤ 1) :
    (∃ a ∈ Icc (0:ℝ) 1, ρ a = r) ↔ 0 ≤ defect r (ρ 1) := by
  constructor
  · rintro ⟨a,ha,he⟩
    exact necessity ρ r a hm ha hs he
  · exact ratioIVT ρ r hc h0 hr hs hu

theorem uniqueMatch (ρ : ℝ → ℝ) (a b : ℝ)
    (hm : StrictAntiOn ρ (Icc 0 1)) (ha : a ∈ Icc (0:ℝ) 1)
    (hb : b ∈ Icc (0:ℝ) 1) (he : ρ a = ρ b) : a = b := by
  exact hm.injOn ha hb he

noncomputable def h (a t : ℝ) := exp (-t * (1-a) / a)

theorem invertBulk (a x : ℝ) (ha : 0 < a) (hb : a < 1) :
    (∃ t : ℝ, 0 ≤ t ∧ h a t = x) ↔ 0 < x ∧ x ≤ 1 := by
  constructor
  · rintro ⟨t, ht, rfl⟩
    exact ⟨exp_pos _, exp_le_one_iff.mpr (div_nonpos_of_nonpos_of_nonneg
      (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr ht) (sub_nonneg.mpr hb.le)) ha.le)⟩
  · rintro ⟨hx,hx1⟩
    have hl := log_nonpos hx.le hx1
    have hp : 0 < 1-a := by linarith
    refine ⟨-log x * a / (1-a), div_nonneg (mul_nonneg (neg_nonneg.mpr hl) ha.le) hp.le, ?_⟩
    unfold h
    convert exp_log hx using 2
    field_simp

theorem matchBoth (a z y B r s : ℝ) (ha : 0 < a) (hb : a < 1) (hp : 0 < B)
    (he : r = s) (hg : 0 < (z-y)/B ∧ (z-y)/B ≤ 1) :
    ∃ t : ℝ, 0 ≤ t ∧ z = y + B*h a t ∧
      z + log ((1+r)/2) = y + log ((1+s)/2) + B*h a t := by
  obtain ⟨t,ht,eq⟩ := (invertBulk a _ ha hb).mpr hg
  have E : z = y + B*h a t := by rw [eq]; field_simp; ring
  exact ⟨t,ht,E,by rw [he]; linarith⟩

theorem jointIff (a z y B r s : ℝ) (ha : 0 < a) (hb : a < 1)
    (hp : 0 < B) (hr : 0 < r) (hs : 0 < s) :
    (∃ t : ℝ, 0 ≤ t ∧ z = y + B*h a t ∧
      z + log ((1+r)/2) = y + log ((1+s)/2) + B*h a t) ↔
      r = s ∧ 0 < (z-y)/B ∧ (z-y)/B ≤ 1 := by
  constructor
  · rintro ⟨t,ht,he,htw⟩
    have H : log ((1+r)/2) = log ((1+s)/2) := by linarith
    have E := congrArg Real.exp H
    rw [exp_log (by positivity), exp_log (by positivity)] at E
    refine ⟨by linarith, (invertBulk a _ ha hb).mp ⟨t,ht,?_⟩⟩
    rw [eq_div_iff hp.ne']
    linarith
  · rintro ⟨he,hg⟩
    exact matchBoth a z y B r s ha hb hp he hg

theorem bulkLimit (f g d : ℝ → ℝ) (V : ℝ) (hv : 0 < V)
    (hf : Tendsto f atTop (𝓝 (72*V+3/2)))
    (hg : Tendsto g atTop (𝓝 (9/2*V+3/2)))
    (hd : Tendsto d atTop (𝓝 (108*V))) :
    Tendsto (fun b => (f b - g b)/d b) atTop (𝓝 (5/8)) := by
  have eq : (72*V+3/2-(9/2*V+3/2))/(108*V) = 5/8 := by field_simp; ring
  rw [← eq]
  exact (hf.sub hg).div hd (by positivity)

theorem eventuallyMatchable (x : ℝ → ℝ) (hx : Tendsto x atTop (𝓝 (5/8))) :
    ∀ᶠ b in atTop, 0 < x b ∧ x b ≤ 1 := by
  exact (hx.eventually (lt_mem_nhds (by norm_num : (0:ℝ)<5/8))).and
    (hx.eventually (ge_mem_nhds (by norm_num : (5:ℝ)/8<1)))

theorem transfer (f g : ℝ → ℝ) (a b : ℝ) (hlt : a < b)
    (hf : Tendsto f atTop (𝓝 a)) (hg : Tendsto g atTop (𝓝 b)) :
    ∃ B, ∀ x ≥ B, f x < g x := by
  exact eventually_atTop.mp (hf.eventually_lt hg hlt)

theorem scaledComparison (p f g : ℝ → ℝ) (a b : ℝ) (hlt : a < b)
    (hp : ∀ᶠ x in atTop, 0 < p x)
    (hf : Tendsto (fun x => p x * f x) atTop (𝓝 a))
    (hg : Tendsto (fun x => p x * g x) atTop (𝓝 b)) :
    ∀ᶠ x in atTop, f x < g x := by
  filter_upwards [hp, hf.eventually_lt hg hlt] with x hx hfg
  exact (mul_lt_mul_iff_right₀ hx).mp hfg

theorem abelianFirst (V z D : ℝ) (hv : 1 ≤ V) (hz : 1/2 < z) (hu : z < 1)
    (traceBound : ((16*V-1)*(1-z)+(7*V-1)*log z)/4 ≤ D) : 0 < D := by
  have hp : 0 < z := by linarith
  have H := log_le_sub_one_of_pos (inv_pos.mpr hp)
  rw [log_inv] at H
  have H1 : -2*(1-z) < log z := by
    have HH : z⁻¹-1 < 2*(1-z) := by
      field_simp
      nlinarith [mul_pos (sub_pos.mpr hz) (sub_pos.mpr hu)]
    linarith
  have H2 := mul_lt_mul_of_pos_left H1 (show 0 < 7*V-1 by linarith)
  have H3 := mul_pos (show 0 < 2*V+1 by linarith) (sub_pos.mpr hu)
  linarith

noncomputable def effective (d q K : ℝ) := K - (d+2)*q/6

theorem suDrift (k : ℕ) (K : ℝ) :
    effective 3 (1/16^k) (4*K-1)/4 - effective 3 (1/16^k) K =
      -1/4 + (5/8)/16^k := by
  unfold effective
  ring

theorem abelianDrift (k : ℕ) (K : ℝ) :
    effective 1 (1/16^k) (4*K)/4 - effective 1 (1/16^k) K =
      (3/8)/16^k := by
  unfold effective
  ring

theorem transient (k : ℕ) : (1:ℝ)/16^k/16 = 1/16^(k+1) := by
  rw [pow_succ, div_div]

theorem marginTwo : (1:ℝ)/4 + 0.00751 < 11 * log 2 / (3*π^2) := by
  rw [lt_div_iff₀ (by positivity)]
  have hs := pow_lt_pow_left₀ pi_lt_d6 pi_pos.le (by decide : 2 ≠ 0)
  linarith [log_two_gt_d9]

noncomputable def slope (b : ℝ) := (1-1/b^2)/log b

theorem slopeAnti : StrictAntiOn slope (Ioi 1) := by
  have hc : ContinuousOn slope (Ioi 1) := by
    intro x hx
    have h1 : 1 < x := hx
    have hx0 : 0 < x := by linarith
    have hl := log_pos h1
    unfold slope
    exact ContinuousAt.continuousWithinAt (by fun_prop (disch := positivity))
  apply strictAntiOn_of_deriv_neg (convex_Ioi _) hc
  intro x hx
  rw [isOpen_Ioi.interior_eq] at hx
  have hx1 : 1 < x := hx
  have hp : 0 < x := by linarith
  have hl := log_pos hx1
  have hd : HasDerivAt slope
      (((0 - (0*x^2 - 1*(2*x^1*1))/(x^2)^2)*log x - (1-1/x^2)*x⁻¹)/(log x)^2) x := by
    unfold slope
    simpa only [Nat.cast_ofNat] using! (((hasDerivAt_const x (1:ℝ)).sub
      ((hasDerivAt_const x (1:ℝ)).div ((hasDerivAt_id' x).pow 2) (pow_ne_zero 2 hp.ne'))).div
      (hasDerivAt_log hp.ne') hl.ne')
  rw [hd.deriv]
  apply div_neg_of_neg_of_pos _ (by positivity)
  have he := log_lt_sub_one_of_pos (show 0 < x^2 by positivity)
    (ne_of_gt (show 1 < x^2 by nlinarith))
  rw [log_pow] at he
  push_cast at he
  field_simp
  nlinarith

set_option maxHeartbeats 800000 in
theorem bracket : slope 1.92568097 > 11/π^2 ∧ slope 1.92568098 < 11/π^2 := by
  have H (x : ℝ) (hx : |x| < 1) := abs_le.mp (abs_log_sub_add_sum_range_le hx 7)
  have lo := H 0.037159515 (by norm_num)
  have hi := H 0.03715951 (by norm_num)
  norm_num [Finset.sum_range_succ] at lo hi
  have e1 : log 1.92568097 = log 2 + log (1-0.037159515) := by
    rw [← log_mul (by norm_num) (by norm_num)]
    norm_num
  have e2 : log 1.92568098 = log 2 + log (1-0.03715951) := by
    rw [← log_mul (by norm_num) (by norm_num)]
    norm_num
  unfold slope
  constructor
  · rw [gt_iff_lt, div_lt_div_iff₀ (by positivity) (log_pos (by norm_num))]
    have hs := pow_lt_pow_left₀ pi_gt_d20 (by norm_num) (by decide : 2 ≠ 0)
    linarith only [lo.2, e1, hs, log_two_lt_d9]
  · rw [div_lt_div_iff₀ (log_pos (by norm_num)) (by positivity)]
    have hs := pow_lt_pow_left₀ pi_lt_d20 pi_pos.le (by decide : 2 ≠ 0)
    linarith only [hi.1, e2, hs, log_two_gt_d9]

theorem critical :
    ∃ r ∈ Ioo (1.92568097:ℝ) 1.92568098, slope r = 11/π^2 ∧
      ∀ (N : ℕ), 2 ≤ N → ∀ b : ℝ, 1 < b →
      ((N:ℝ)^2/12*(1-1/b^2) ≤ (N:ℝ)^2/12*(11/π^2*log b) ↔ r ≤ b) := by
  have hc : ContinuousOn slope (Icc 1.92568097 1.92568098) := by
    intro x hx
    have hx0 : 0 < x := by linarith [hx.1]
    have hl := log_pos (show 1 < x by linarith [hx.1])
    unfold slope
    exact ContinuousAt.continuousWithinAt (by fun_prop (disch := positivity))
  obtain ⟨r,hr,he⟩ := intermediate_value_Icc' (by norm_num : (1.92568097:ℝ) ≤ 1.92568098)
    hc (show 11/π^2 ∈ Icc _ _ from ⟨bracket.2.le, bracket.1.le⟩)
  have hr1 : 1 < r := by linarith [hr.1]
  refine ⟨r, ⟨lt_of_le_of_ne hr.1 ?_,lt_of_le_of_ne hr.2 ?_⟩,he,?_⟩
  · intro e
    rw [← e] at he
    exact bracket.1.ne he.symm
  · intro e
    rw [e] at he
    exact bracket.2.ne he
  · intro N hN b hb
    have hn : (0:ℝ) < N := by exact_mod_cast (show 0 < N by omega)
    rw [mul_le_mul_iff_right₀ (by positivity), ← div_le_iff₀ (log_pos hb)]
    change slope b ≤ 11/π^2 ↔ r ≤ b
    rw [← he]
    constructor
    · intro hle
      exact le_of_not_gt fun hlt => (slopeAnti hb hr1 hlt).not_ge hle
    · exact fun hle => slopeAnti.antitoneOn hr1 hb hle

noncomputable def Seed (R : ℕ → ℝ) (C σ : ℝ) : Prop :=
  ∀ n : ℕ, 1 - R n ≤ C * exp (-σ * 4^n)

noncomputable def TY (R : ℕ → ℝ) (W : ℝ → ℝ) : Prop :=
  ∀ S : ℝ, 0 < S → ∃ w : ℕ → ℝ, Tendsto w atTop (𝓝 |W S|) ∧
    ∀ᶠ n : ℕ in atTop, 0 ≤ 1 - R n ∧ w n ≤ 2 * (((1 - R n)/2) ^ (S / (4:ℝ)^n))

noncomputable def Area (W : ℝ → ℝ) (σ : ℝ) : Prop :=
  ∀ S : ℝ, 0 < S → |W S| ≤ 2 * exp (-σ*S)

theorem areaOfShift (R : ℕ → ℝ) (W : ℝ → ℝ) (C σ : ℝ) (k : ℕ)
    (hc : 0 < C) (ht : TY R W)
    (hs : Seed (fun n => R (n+k)) C σ) : Area W (σ/4^k) := by
  intro S hS
  have grow : Tendsto (fun n : ℕ => (4:ℝ)^n) atTop atTop :=
    tendsto_pow_atTop_atTop_of_one_lt (by norm_num)
  have lim : Tendsto (fun n : ℕ => 2 * exp ((log (C/2)/(4:ℝ)^n - σ) * (S/4^k)))
      atTop (𝓝 (2*exp (-(σ/4^k)*S))) := by
    have H := (tendsto_const_nhds (x := log (C/2))).div_atTop grow
    have E : -(σ/4^k)*S = (0-σ)*(S/4^k) := by ring
    rw [E]
    exact (((H.sub_const σ).mul_const (S/4^k)).rexp).const_mul 2
  obtain ⟨w,hwlim,hbound⟩ := ht S hS
  have hadd : Tendsto (fun n : ℕ => n+k) atTop atTop := by
    refine tendsto_atTop.2 fun i => ?_
    filter_upwards [eventually_ge_atTop i] with n hn
    omega
  apply le_of_tendsto_of_tendsto (hwlim.comp hadd) lim
  obtain ⟨N,hN⟩ := eventually_atTop.mp hbound
  filter_upwards [eventually_ge_atTop N] with n hn
  obtain ⟨h0,hw⟩ := hN (n+k) (by omega)
  apply hw.trans
  apply mul_le_mul_of_nonneg_left _ (by norm_num)
  have hb : (1 - R (n+k))/2 ≤ C/2 * exp (-σ * 4^n) := by
    have hz : 1 - R (n+k) ≤ C * exp (-σ * 4^n) := hs n
    linarith
  apply (Real.rpow_le_rpow (by linarith : 0 ≤ (1-R (n+k))/2) hb
    (by positivity : 0 ≤ S/(4:ℝ)^(n+k))).trans
  rw [Real.rpow_def_of_pos (by positivity), log_mul (by positivity) (by positivity),
    log_exp, pow_add]
  apply le_of_eq
  congr 1
  field_simp
  ring

theorem mkIterate (R : ℕ → ℕ → ℝ)
    (step : ∀ i n, R (i+1) n ≤ R i (n+1)) (k i n : ℕ) :
    R (i+k) n ≤ R i (n+k) := by
  induction k generalizing n with
  | zero => simp
  | succ k ih =>
    have H := ih (n+1)
    rw [show n+1+k=n+(k+1) by omega] at H
    exact (step (i+k) n).trans H

theorem abelianNoGo (R : ℕ → ℕ → ℝ) (W : ℝ → ℝ)
    (itoSeed : ∃ k C σ, 0 < C ∧ 0 < σ ∧ Seed (R k) C σ)
    (ty : TY (R 0) W) (coulomb : ∀ s, 0 < s → ¬Area W s) :
    ¬ (∀ i n, R (i+1) n ≤ R i (n+1)) := by
  intro step
  obtain ⟨k,C,σ,hc,hσ,hs⟩ := itoSeed
  apply coulomb (σ/4^k) (by positivity)
  apply areaOfShift (R 0) W C σ k hc ty
  intro n
  have h := mkIterate R step k 0 n
  rw [zero_add] at h
  exact (sub_le_sub_left h 1).trans (hs n)

theorem sdmIterate (R : ℕ → ℝ → ℝ) (c B : ℝ) (hc : 0 < c)
    (step : ∀ n b, B ≤ b → R n (b-c) ≤ R (n+1) b)
    (k n : ℕ) (b : ℝ) (hb : B + k*c ≤ b + c) :
    R n (b-k*c) ≤ R (n+k) b := by
  induction k generalizing b with
  | zero => simp
  | succ k ih =>
    push_cast at hb ⊢
    have hp : (0:ℝ) ≤ k*c := by positivity
    have he : b - ((k:ℝ)+1)*c = b-c-k*c := by ring
    rw [he]
    exact (ih (b-c) (by linarith)).trans (step (n+k) b (by linarith))

theorem sdmArea (R : ℕ → ℝ → ℝ) (W : ℝ → ℝ) (c B C σ b : ℝ)
    (hc : 0 < c) (hC : 0 < C) (hσ : 0 < σ) (hb : B ≤ b)
    (step : ∀ n t, B ≤ t → R n (t-c) ≤ R (n+1) t)
    (seed : ∀ t ∈ Icc (B-c) B, Seed (fun n => R n t) C σ)
    (ty : TY (fun n => R n b) W) :
    Area W (σ/4^⌈(b-B)/c⌉₊) ∧
      σ/4*exp (-(2*log 2/c)*(b-B)) ≤ σ/4^⌈(b-B)/c⌉₊ := by
  let k := ⌈(b-B)/c⌉₊
  have hi : (k:ℝ) < (b-B)/c + 1 := Nat.ceil_lt_add_one
    (div_nonneg (by linarith) hc.le)
  have lo : (b-B)/c ≤ (k:ℝ) := Nat.le_ceil _
  have h1 := (div_le_iff₀ hc).mp lo
  have h2 := (lt_div_iff₀ hc).mp (show (k:ℝ)-1 < (b-B)/c by linarith)
  constructor
  · apply areaOfShift (fun n => R n b) W C σ k hC ty
    intro n
    have H := sdmIterate R c B hc step k n b (by linarith)
    exact (sub_le_sub_left H 1).trans (seed (b-k*c) ⟨by linarith, by linarith⟩ n)
  · have eq : log 4 = 2*log 2 := by
      convert log_pow 2 2 using 1; norm_num
    have hp := log_pos (by norm_num : (1:ℝ)<4)
    have ht := mul_le_mul_of_nonneg_right hi.le hp.le
    have he : -(2*log 2/c)*(b-B) ≤ log 4 - (k:ℝ)*log 4 := by
      rw [eq] at ht ⊢
      field_simp at ht ⊢
      linarith
    have H := exp_le_exp.mpr he
    rw [exp_sub, exp_natCast_mul, exp_log (by norm_num : (0:ℝ)<4)] at H
    exact (mul_le_mul_of_nonneg_left H (by positivity : 0 ≤ σ/4)).trans
      (le_of_eq (by change σ/4*(4/4^k) = σ/4^k; ring))

end Reduction
