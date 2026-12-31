import CapMatter
open Set Filter Topology KerrCover Matter
namespace HalfOpen
open Endpoint (κ)
set_option maxHeartbeats 4000000
set_option maxRecDepth 65536

theorem seam : spin 1040 = 1300/1301 ∧
    Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1 =
    Ico (18700/37469:ℝ) 1 ∧
    Icc (18700/37469:ℝ) (1300/1301) ∩ Ico (1300/1301:ℝ) 1 =
    {(1300/1301:ℝ)} := by
  refine ⟨Endpoint.seam, Endpoint.joinedDomains, ?_⟩
  ext a
  simp only [mem_inter_iff, mem_Icc, mem_Ico, mem_singleton_iff]
  constructor
  · exact fun h => le_antisymm h.1.2 h.2.1
  · rintro rfl
    norm_num

theorem unified (O G P W : Flux) (old : Complete.Inputs G P W)
    (fresh : CapMatter.Inputs O G P W) :
    ∀ a ∈ Ico (18700/37469:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.010339 ≤ total G P W 1 a θ ∧ 0.009387 ≤ total G P W 3 a θ := by
  intro a ha θ ht
  rw [← seam.2.1] at ha
  rcases ha with h | h
  · obtain ⟨one,three⟩ := Complete.unified270 G P W old a h θ ht
    constructor <;> linarith only [one,three]
  · obtain ⟨_,one,three,_⟩ := CapMatter.cap O G P W fresh a h θ ht
    constructor <;> linarith only [one,three]

theorem half (O G P W : Flux) (old : Complete.Inputs G P W)
    (fresh : CapMatter.Inputs O G P W) :
    ∀ a ∈ Ico (1/2:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.010339 ≤ total G P W 1 a θ ∧ 0.009387 ≤ total G P W 3 a θ := by
  intro a ha
  exact unified O G P W old fresh a ⟨le_trans (by norm_num) ha.1,ha.2⟩

theorem positive (O G P W : Flux) (old : Complete.Inputs G P W)
    (fresh : CapMatter.Inputs O G P W) :
    ∀ a ∈ Ico (18700/37469:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      ∀ n : ℕ, n = 1 ∨ n = 3 → 0 < total G P W n a θ := by
  intro a ha θ ht n hn
  obtain ⟨one,three⟩ := unified O G P W old fresh a ha θ ht
  rcases hn with rfl | rfl
  · exact lt_of_lt_of_le (by norm_num) one
  · exact lt_of_lt_of_le (by norm_num) three

/-- One eventual set works for all latitudes and both multiplicities. -/
theorem uniformBlowup (O G P W : Flux) (fresh : CapMatter.Inputs O G P W) (B : ℝ) :
    ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2),
    ∀ n : ℕ, n = 1 ∨ n = 3 → B < total G P W n a θ := by
  have h : ContinuousAt (fun a => κ a ^2 * B) (1:ℝ) := by
    unfold κ
    fun_prop (disch := norm_num)
  have hh : ∀ᶠ a in 𝓝 (1:ℝ), κ a ^2 * B < 0.000111411 :=
    h.eventually (gt_mem_nhds (by norm_num [κ]))
  filter_upwards [hh.filter_mono nhdsWithin_le_nhds,
    Ioo_mem_nhdsLT (show (1300/1301:ℝ) < 1 by norm_num)] with a he ha θ ht n hn
  obtain ⟨_,_,_,one,three⟩ := CapMatter.cap O G P W fresh a ⟨ha.1.le,ha.2⟩ θ ht
  apply lt_of_mul_lt_mul_left _ (sq_nonneg (κ a))
  rcases hn with rfl | rfl
  · linarith only [he,one,sq_nonneg (κ a)]
  · linarith only [he,three,sq_nonneg (κ a)]

theorem diverges (O G P W : Flux) (fresh : CapMatter.Inputs O G P W)
    (θ : ℝ) (ht : θ ∈ Icc 0 (Real.pi/2)) (n : ℕ) (hn : n = 1 ∨ n = 3) :
    Tendsto (fun a => total G P W n a θ) (𝓝[<] (1:ℝ)) atTop := by
  refine tendsto_atTop.2 fun B => ?_
  filter_upwards [uniformBlowup O G P W fresh B] with a ha using (ha θ ht n hn).le

theorem uniformPhoton (O G P W : Flux) (fresh : CapMatter.Inputs O G P W) (B : ℝ) :
    ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2), B < P a θ := by
  have h : ContinuousAt (fun a => κ a ^2 * B) (1:ℝ) := by
    unfold κ
    fun_prop (disch := norm_num)
  have hh : ∀ᶠ a in 𝓝 (1:ℝ), κ a ^2 * B < 0.000002455 :=
    h.eventually (gt_mem_nhds (by norm_num [κ]))
  filter_upwards [hh.filter_mono nhdsWithin_le_nhds,
    Ioo_mem_nhdsLT (show (1300/1301:ℝ) < 1 by norm_num)] with a he ha θ ht
  exact lt_of_mul_lt_mul_left
    (he.trans_le (CapMatter.scaledPhoton O G P W fresh a ⟨ha.1.le,ha.2⟩ θ ht))
    (sq_nonneg (κ a))

theorem main (O G P W : Flux) (old : Complete.Inputs G P W)
    (fresh : CapMatter.Inputs O G P W) :
    (∀ a ∈ Ico (18700/37469:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.010339 ≤ G a θ + P a θ + W a θ ∧
      0.009387 ≤ G a θ + P a θ + 3*W a θ) ∧
    (∀ B : ℝ, ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2),
      B < G a θ + P a θ + W a θ ∧ B < G a θ + P a θ + 3*W a θ) := by
  constructor
  · intro a ha θ ht
    obtain ⟨e,f⟩ := CapMatter.totals G P W a θ
    rw [← e,← f]
    exact unified O G P W old fresh a ha θ ht
  · intro B
    filter_upwards [uniformBlowup O G P W fresh B] with a ha θ ht
    obtain ⟨e,f⟩ := CapMatter.totals G P W a θ
    rw [← e,← f]
    exact ⟨ha θ ht 1 (Or.inl rfl),ha θ ht 3 (Or.inr rfl)⟩

#print axioms seam
#print axioms unified
#print axioms half
#print axioms positive
#print axioms uniformBlowup
#print axioms diverges
#print axioms uniformPhoton
#print axioms main
end HalfOpen
