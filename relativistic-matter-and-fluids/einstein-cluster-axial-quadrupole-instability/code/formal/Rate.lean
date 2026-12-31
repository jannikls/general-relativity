import Link

/-! Time-normalized local rate at the rational sample. The radial variable
is x = 30/r - 7. A degree-22 polynomial and its exact differential residual
enclose the integral defining the normalized lapse. -/
namespace Rate
open Axial Link Set
noncomputable section
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def coeff : List ℝ := [86205860359772448198957478259737, -1919917797302710101234756859129, 88122414273847645824093702719, 22174637020807042379695114, -122066724150002938705890594, 1032557173902127585726347, 239776535534157410206379, -4456088859868018437607, -539148719391443463134, 15741648479555139369, 1279968440431480723, -52785908591592209, -3102659622478244, 172965729658586, 7494738274833, -559427375407, -17612493911, 1792517982, 38859779, -5697752, -74567, 17971, 93]
def residual : List ℝ := [-13149243, 10632985, 42697856, -29844717, 53156293, 58041605, -77741575, 24034930, -87348163, -13493854, -94396335, -58267938, -73294447, 207837269, 96044149, -46027279, -117428918, 73500641, -164743928, -267992860, -140078846, -283713155, 40888450438, -773977831, -5322669]
def horner : List ℝ → ℝ → ℝ
  | [], _ => 0
  | a::p, x => a + x*horner p x

def slope : List ℝ → ℝ → ℝ
  | [], _ => 0
  | _::p, x => horner p x + x*slope p x

def total : List ℝ → ℝ
  | [] => 0
  | a::p => |a| + total p

theorem horner_bound (p : List ℝ) (x : ℝ) (hx : |x| ≤ 1) :
    |horner p x| ≤ total p := by
  induction p with
  | nil => simp [horner,total]
  | cons a p ih =>
    rw [horner,total]
    apply (abs_add_le _ _).trans
    rw [abs_mul]
    exact add_le_add le_rfl ((mul_le_of_le_one_left (abs_nonneg _) hx).trans ih)

theorem horner_deriv (p : List ℝ) (x : ℝ) : HasDerivAt (horner p) (slope p x) x := by
  induction p with
  | nil => exact hasDerivAt_const _ _
  | cons a p ih =>
    change HasDerivAt (fun z => a + z*horner p z) _ x
    simpa only [slope, one_mul] using (((hasDerivAt_id' x).fun_mul ih).const_add a)

def D (x : ℝ) := 1536*30^3 - 2662*(23-x)^2*(7+x)
def N (x : ℝ) := 1331*(23-x)^2

theorem residual_identity (x : ℝ) :
    D x*slope coeff x + N x*horner coeff x = horner residual x := by
  simp only [D,N,coeff,horner,residual,slope]
  ring

theorem residual_bound (x : ℝ) (hx : x ∈ Icc (-1:ℝ) 1) :
    |D x*slope coeff x + N x*horner coeff x| ≤ 10^13 := by
  rw [residual_identity]
  apply (horner_bound _ _ (abs_le.mpr hx)).trans
  norm_num [total,residual]

theorem D_bound (x : ℝ) (hx : x ∈ Icc (-1:ℝ) 1) : 10^7 < D x := by
  have : (23-x)^2 ≤ 24^2 := by nlinarith [hx.1,hx.2]
  unfold D
  nlinarith [mul_le_mul this (show 7+x ≤ 8 by linarith [hx.2])
    (show 0 ≤ 7+x by linarith [hx.1]) (by norm_num)]

def K (x : ℝ) := -N x/D x
def α (x : ℝ) := Real.sqrt (D (-1)/(1536*30^3)) * Real.exp (∫ t in (-1:ℝ)..x, K t)

theorem normalized : α (-1) = Real.sqrt (1-2*compactness 5) := by
  norm_num [α,D,compactness,mass]

theorem lapse_identity (x : ℝ) (hx : x ∈ Icc (-1:ℝ) 1) :
    K x = -velocitySq (30/(7+x))/(7+x) := by
  have hn : 0 < 7+x := by linarith [hx.1]
  have dp : 0 < D x := by linarith [D_bound x hx]
  have hu : compactness (30/(7+x)) = 1331*(23-x)^2*(7+x)/(1536*30^3) := by
    unfold compactness mass
    field_simp
    ring
  have hd : 1-2*compactness (30/(7+x)) = D x/(1536*30^3) := by
    rw [hu,D]
    ring
  rw [K,velocitySq,hd,hu,N]
  field_simp

theorem α_pos (x : ℝ) : 0 < α x := by
  unfold α
  apply mul_pos _ (Real.exp_pos _)
  apply Real.sqrt_pos.mpr
  norm_num [D]

theorem α_deriv (x : ℝ) (hx : x ∈ Icc (-1:ℝ) 1) :
    HasDerivAt α (α x*K x) x := by
  have hD (z : ℝ) (hz : z ∈ Icc (-1:ℝ) 1) : D z ≠ 0 := by linarith [D_bound z hz]
  have ho : IsOpen {z | D z ≠ 0} := isOpen_ne_fun (by unfold D; fun_prop) continuous_const
  have hK (z : ℝ) (hz : z ∈ {z | D z ≠ 0}) : ContinuousAt K z := by
    have hn : Continuous N := by unfold N; fun_prop
    have hd : Continuous D := by unfold D; fun_prop
    exact hn.continuousAt.neg.div hd.continuousAt hz
  have hc : ContinuousOn K (uIcc (-1:ℝ) x) := by
    rw [uIcc_of_le hx.1]
    intro z hz
    exact (hK z (hD z ⟨hz.1,hz.2.trans hx.2⟩)).continuousWithinAt
  have hi := intervalIntegral.integral_hasDerivAt_right hc.intervalIntegrable
    (ContinuousAt.stronglyMeasurableAtFilter ho hK x (hD x hx)) (hK x (hD x hx))
  unfold α
  rw [mul_assoc]
  exact hi.exp.const_mul _

def num (i x : ℝ) := i * horner coeff x + 10^7*(2+x)
def dn (i x : ℝ) := i * slope coeff x + 10^7
def ratio (i x : ℝ) := num i x / α x

theorem ratio_deriv (i x : ℝ) (hx : x ∈ Icc (-1:ℝ) 1) :
    HasDerivAt (ratio i)
      ((dn i x*α x - num i x*(α x*K x))/(α x)^2) x := by
  have hn : HasDerivAt (num i) (dn i x) x := by
    unfold dn num
    convert ((horner_deriv coeff x).const_mul i).fun_add
      (((hasDerivAt_id' x).const_add 2).const_mul (10^7)) using 1
    ring
  exact hn.fun_div (α_deriv x hx) (α_pos x).ne'

theorem monotone_ratio (i : ℝ) (hi : i = 1 ∨ i = -1) :
    MonotoneOn (ratio i) (Icc (-1:ℝ) 1) := by
  apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
  · intro x hx
    exact (ratio_deriv i x hx).continuousAt.continuousWithinAt
  · intro x hx
    exact (ratio_deriv i x (interior_subset hx)).differentiableAt.differentiableWithinAt
  intro x hx
  have h := interior_subset hx
  rw [(ratio_deriv i x h).deriv]
  apply div_nonneg _ (sq_nonneg _)
  have he : 0 ≤ D x*dn i x + N x*num i x := by
    have hh := abs_le.mp (residual_bound x h)
    have hn : 0 ≤ N x*(2+x) := by
      exact mul_nonneg (by unfold N; positivity) (by linarith [h.1])
    unfold dn num
    rcases hi with rfl|rfl <;> linarith [hh.1, hh.2, D_bound x h]
  have dp : 0 < D x := by linarith [D_bound x h]
  have ap := α_pos x
  rw [show dn i x*α x-num i x*(α x*K x) =
    (D x*dn i x+N x*num i x)*α x/D x by unfold K; field_simp; ring]
  exact div_nonneg (mul_nonneg he ap.le) dp.le

theorem left_boundary (i : ℝ) (hi : i = 1 ∨ i = -1) : i*10^32 ≤ ratio i (-1) := by
  rw [ratio, le_div_iff₀ (α_pos _)]
  have he : α (-1) = Real.sqrt (32272128/41472000) := by norm_num [α,D]
  rw [he]
  have lo : 882137555411097247468205635/10^27 < Real.sqrt (32272128/41472000) := by
    apply Real.lt_sqrt_of_sq_lt
    norm_num
  have hj : Real.sqrt (32272128/41472000) < 882137555411097247468205636/10^27 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  rcases hi with rfl|rfl <;> norm_num [num,coeff,horner] at lo hj ⊢ <;> linarith

def xq := 30 / sample - 7
def alo : ℝ := 851025911015041623643248 / 10^24
def ahi : ℝ := 851025911015041623643250 / 10^24

theorem alpha_sample : alo < α xq ∧ α xq < ahi := by
  have hx : xq ∈ Icc (-1:ℝ) 1 := by norm_num [xq,sample]
  have h (i : ℝ) (hi : i = 1 ∨ i = -1) : i*10^32*α xq ≤ num i xq := by
    rw [← le_div_iff₀ (α_pos _)]
    exact (left_boundary i hi).trans ((monotone_ratio i hi) (left_mem_Icc.mpr (by norm_num)) hx hx.1)
  have lo : num (-1) xq < -10^32*alo := by norm_num [num,xq,sample,coeff,horner,alo]
  have hu : num 1 xq < 10^32*ahi := by norm_num [num,xq,sample,coeff,horner,ahi]
  constructor <;> linarith [h (-1) (Or.inr rfl), h 1 (Or.inl rfl)]

def vlo : ℝ := 402451476094319355239252 / 10^24
def vhi : ℝ := 402451476094319355239253 / 10^24

theorem velocity_sample : vlo < Real.sqrt (velocitySq sample) ∧ Real.sqrt (velocitySq sample) < vhi := by
  constructor
  · apply Real.lt_sqrt_of_sq_lt
    norm_num [vlo,sample,velocitySq,compactness,mass]
  · rw [Real.sqrt_lt' (by norm_num [vhi])]
    norm_num [vhi,sample,velocitySq,compactness,mass]

def lambda (s : ℝ) := α xq * Real.sqrt (velocitySq sample) * s / sample

theorem rate_sample :
    ∃ s ∈ Ioo leftS rightS, (ringOperator s sample).det = 0 ∧
      35804901391090749943785 / 10^25 < lambda s ∧
      lambda s < 35804901391090749943786 / 10^25 := by
  obtain ⟨s,hs,hz,_⟩ := sample_root
  obtain ⟨ha,hb⟩ := alpha_sample
  obtain ⟨hv,hw⟩ := velocity_sample
  have hr : 0 < sample := by norm_num [sample]
  have va : 0 < vlo := by norm_num [vlo]
  have aa : 0 < alo := by norm_num [alo]
  have sa : 0 < leftS := by norm_num [leftS]
  have sv := va.trans hv
  have sh := sa.trans hs.1
  have ah := aa.trans ha
  have bh := ah.trans hb
  have wh := sv.trans hw
  refine ⟨s,hs,hz,?_,?_⟩
  · apply lt_of_lt_of_le (b := alo*vlo*leftS/sample)
    · norm_num [alo,vlo,leftS,sample]
    · unfold lambda
      gcongr
      exact hs.1.le
  · apply lt_of_le_of_lt (b := ahi*vhi*rightS/sample)
    · unfold lambda
      gcongr
      exact hs.2.le
    · norm_num [ahi,vhi,rightS,sample]

end
end Rate
