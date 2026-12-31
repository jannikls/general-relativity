import PoleTable
open Set Filter Topology
namespace Polar
noncomputable section
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

theorem lowCount : lowRows.length = 65 := by decide
theorem extraCount : extraRows.length = 40 := by decide
theorem lowNonempty : lowRows ≠ [] := by intro h; simpa [h] using lowCount
theorem extraNonempty : extraRows ≠ [] := by intro h; simpa [h] using extraCount
theorem lowChain : chain 2400 0 lowRows = true := by decide +kernel
theorem extraChain : chain 3848 2368 extraRows = true := by decide +kernel
theorem zeroPaid : lowRows.all (test f0 0) = true := by decide +kernel
theorem onePaid : lowRows.all (test f1 1) = true := by decide +kernel
theorem threePaid : lowRows.all (test f3 3) = true := by decide +kernel
theorem fivePaid : lowRows.all (test f5 5) = true := by decide +kernel
theorem fiveTight : lowRows.all (test (f5+1) 5) = false := by decide +kernel
theorem threeTight : lowRows.all (test (f3+1) 3) = false := by decide +kernel
theorem oneTight : lowRows.all (test (f1+1) 1) = false := by decide +kernel
theorem sixUnpaid : lowRows.all (test 0 6) = false := by decide +kernel
theorem extraPrices : extraRows.all (price 148000000) = true := by decide +kernel
theorem latePrices : extraRows.all fast = true := by decide +kernel
theorem fiveCell : (lowRows[5]).l = 185 ∧ (lowRows[5]).r = 222 ∧
    test (f5+1) 5 (lowRows[5]) = false := by decide
theorem singleCell : (lowRows[63]).l = 2331 ∧ (lowRows[63]).r = 2368 ∧
    test (f1+1) 1 (lowRows[63]) = false ∧ test (f3+1) 3 (lowRows[63]) = false := by decide
theorem startIndex : (lowRows[59]).l = 2183 ∧ (lowRows[59]).r = 2220 := by decide
theorem zeroEndpoint : (lowRows[0]).l = 0 := by decide
theorem finalEndpoint : (lowRows[64]).r = 2400 := by decide
theorem finalSpin : (((2400:ℕ):ℝ)/7400) = top := by norm_num [top]
theorem containsSeam : On (lowRows[59]) Repair.start := by
  unfold On L R
  rw [startIndex.1,startIndex.2]
  norm_num [Repair.start]

variable {O G P W : Field} {a θ n : ℝ} {k f : ℕ}

theorem continuousCover (h : a ∈ Ioc 0 top) : ∃ i ∈ lowRows, On i a := by
  apply cover lowChain lowNonempty
  rw [finalSpin]
  simpa only [Nat.cast_zero,zero_div] using (show a ∈ Icc (0:ℝ) top from ⟨h.1.le,h.2⟩)

theorem reserve (s : Supplemental W extraRows) : Reserve W :=
  extractReserve s extraChain extraNonempty extraPrices latePrices

theorem lowNorth (e : Evidence G P W lowRows) (ha : a ∈ Ioc 0 top)
    (t : lowRows.all (test f k) = true) (hn : n ∈ Icc (0:ℝ) k) :
    (f:ℝ)/10^9 ≤ scale a*mix G P W n a 0 := by
  obtain ⟨i,hi,hx⟩ := continuousCover ha
  exact lower e hi ha.1 hx (List.all_eq_true.mp t i hi) hn

theorem lowPoles (g : RealSum.Symmetric G) (p : RealSum.Symmetric P) (w : RealSum.Symmetric W)
    (e : Evidence G P W lowRows) (ha : a ∈ Ioc 0 top) (hp : pole θ)
    (t : lowRows.all (test f k) = true) (hn : n ∈ Icc (0:ℝ) k) :
    (f:ℝ)/10^9 ≤ scale a*mix G P W n a θ := by
  rw [reflectMix g p w hp]
  exact lowNorth e ha t hn

theorem lowFive (g : RealSum.Symmetric G) (p : RealSum.Symmetric P) (w : RealSum.Symmetric W)
    (e : Evidence G P W lowRows) (ha : a ∈ Ioc 0 top) (hp : pole θ)
    (hn : n ∈ Icc (0:ℝ) 5) : 0.008876542 ≤ scale a*mix G P W n a θ := by
  have h := lowPoles g p w e ha hp fivePaid (n:=n) (by simpa using hn)
  norm_num [f5] at h ⊢
  linarith

theorem lowPair (g : RealSum.Symmetric G) (p : RealSum.Symmetric P) (w : RealSum.Symmetric W)
    (e : Evidence G P W lowRows) (ha : a ∈ Ioc 0 top) (hp : pole θ) :
    0.035278259 ≤ scale a*(G a θ + P a θ + W a θ) ∧
    0.024819717 ≤ scale a*(G a θ + P a θ + 3*W a θ) := by
  have u := lowPoles g p w e ha hp onePaid (n:=1) (by norm_num)
  have v := lowPoles g p w e ha hp threePaid (n:=3) (by norm_num)
  norm_num [mix,f1,f3] at u v ⊢
  constructor <;> linarith

theorem toStart (H : Above O G P W) (e : Evidence G P W lowRows)
    (ha : a ∈ Ioc 0 Repair.start) (hp : pole θ) :
    0.035278259 ≤ scale a*(G a θ + P a θ + W a θ) ∧
    0.024819717 ≤ scale a*(G a θ + P a θ + 3*W a θ) :=
  lowPair H.sg H.sp H.sw e ⟨ha.1,ha.2.trans overlap.le⟩ hp

theorem atStart (H : Above O G P W) (e : Evidence G P W lowRows) (hp : pole θ) :
    0.024819717 ≤ scale Repair.start*(G Repair.start θ + P Repair.start θ + 3*W Repair.start θ) :=
  (lowPair H.sg H.sp H.sw e firstOverlap hp).2

/-- Direct stitch to the inherited all-latitude result. No supplemental rows required. -/
theorem allSpins (H : Above O G P W) (e : Evidence G P W lowRows) :
    ∀ x ∈ Ioo (0:ℝ) 1, ∀ z, pole z →
      0.010339 ≤ G x z + P x z + W x z ∧ 0.009387 ≤ G x z + P x z + 3*W x z := by
  intro x hx z hz
  rw [← domain] at hx
  rcases hx with l|r
  · obtain ⟨u,v⟩ := lowPair H.sg H.sp H.sw e l hz
    exact ⟨le_trans (by norm_num) (removeScale l.1 l.2 (by norm_num) u),
           le_trans (by norm_num) (removeScale l.1 l.2 (by norm_num) v)⟩
  · exact inherited H r hz

theorem strictPair (H : Above O G P W) (e : Evidence G P W lowRows)
    (ha : a ∈ Ioo (0:ℝ) 1) (hp : pole θ) :
    0 < G a θ + P a θ + W a θ ∧ 0 < G a θ + P a θ + 3*W a θ := by
  obtain ⟨u,v⟩ := allSpins H e a ha θ hp
  constructor <;> linarith

theorem betweenOneThree (H : Above O G P W) (e : Evidence G P W lowRows)
    (ha : a ∈ Ioo (0:ℝ) 1) (hp : pole θ) (hn : n ∈ Icc (1:ℝ) 3) :
    0.009387 ≤ mix G P W n a θ := by
  obtain ⟨u,v⟩ := allSpins H e a ha θ hp
  exact Repair.between (le_trans (by norm_num) u) v hn.1 hn.2

/-- New use of W-only cells on the two subintervals required by Reserve. -/
theorem allFive (H : Above O G P W) (e : Evidence G P W lowRows)
    (s : Supplemental W extraRows) :
    ∀ x ∈ Ioo (0:ℝ) 1, ∀ z, pole z → ∀ k ∈ Icc (0:ℝ) 5, 0.008435 ≤ mix G P W k x z := by
  intro x hx z hz k hk
  rcases le_total x top with h|h
  · have u := lowFive H.sg H.sp H.sw e ⟨hx.1,h⟩ hz hk
    exact le_trans (by norm_num) (removeScale hx.1 h (by norm_num) u)
  · exact highFive H (reserve s) ⟨h,hx.2⟩ hz hk

theorem integerCounts (H : Above O G P W) (e : Evidence G P W lowRows)
    (s : Supplemental W extraRows) (ha : a ∈ Ioo (0:ℝ) 1) (hp : pole θ)
    (j : ℕ) (hj : j ≤ 5) : 0 < G a θ + P a θ + (j:ℝ)*W a θ :=
  lt_of_lt_of_le (by norm_num) (allFive H e s a ha θ hp j
    ⟨Nat.cast_nonneg _,by exact_mod_cast hj⟩)

theorem northAndSouth (H : Above O G P W) (e : Evidence G P W lowRows)
    (s : Supplemental W extraRows) (ha : a ∈ Ioo (0:ℝ) 1) (hn : n ∈ Icc (0:ℝ) 5) :
    0 < mix G P W n a 0 ∧ 0 < mix G P W n a Real.pi :=
  ⟨lt_of_lt_of_le (by norm_num) (allFive H e s a ha 0 north n hn),
   lt_of_lt_of_le (by norm_num) (allFive H e s a ha Real.pi south n hn)⟩

theorem divergesAtOne (H : Above O G P W) (hp : pole θ) (hn : n ∈ Icc (0:ℝ) 5) :
    Tendsto (fun x => mix G P W n x θ) (𝓝[<] (1:ℝ)) atTop := by
  refine tendsto_atTop.2 fun B => ?_
  filter_upwards [highLimit H B] with x hx using (hx θ hp n hn).le

theorem slowBlowup (g : RealSum.Symmetric G) (p : RealSum.Symmetric P) (w : RealSum.Symmetric W)
    (e : Evidence G P W lowRows) (B : ℝ) :
    ∀ᶠ x in 𝓝[>] (0:ℝ), ∀ z, pole z → ∀ k ∈ Icc (0:ℝ) 5, B < mix G P W k x z := by
  have h : ContinuousAt (fun x => scale x * B) (0:ℝ) := by
    unfold scale
    fun_prop (disch := norm_num)
  have hh : ∀ᶠ x in 𝓝 (0:ℝ), scale x * B < 0.008876542 :=
    h.eventually (gt_mem_nhds (by norm_num [scale]))
  filter_upwards [hh.filter_mono nhdsWithin_le_nhds, Ioo_mem_nhdsGT top_pos] with x hx h1 z hz k hk
  exact lt_of_mul_lt_mul_left
    (hx.trans_le (lowFive g p w e ⟨h1.1,h1.2.le⟩ hz hk)) (scale_pos h1.1).le

theorem divergesAtZero (H : Above O G P W) (e : Evidence G P W lowRows)
    (hp : pole θ) (hn : n ∈ Icc (0:ℝ) 5) :
    Tendsto (fun x => mix G P W n x θ) (𝓝[>] (0:ℝ)) atTop := by
  refine tendsto_atTop.2 fun B => ?_
  filter_upwards [slowBlowup H.sg H.sp H.sw e B] with x hx using (hx θ hp n hn).le
end
end Polar
