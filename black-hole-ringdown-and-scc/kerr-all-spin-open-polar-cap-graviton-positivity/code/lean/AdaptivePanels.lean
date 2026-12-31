import Adaptive
open Set FiniteSpin
namespace AdaptivePanels
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def strips : List Strip := [
  ⟨⟨13080000, 13200000, 7756813, 2967109, 147097, 1741498, 73170, 2827939⟩,
    [(23390046, 8587797), (84105372, 7995819), (122125282, 5533824), (93222698, 3489522), (44357501, 1356448), (17038015, 367782), (7756813, 147097)]⟩,
  ⟨⟨12960000, 13080000, 7567680, 2820023, 147097, 1581839, 71850, 2946871⟩,
    [(22380963, 7792052), (78967430, 7228974), (115273454, 5269151), (89811499, 3428803), (43097281, 1355507), (16608512, 367782), (7567680, 147097)]⟩,
  ⟨⟨12840000, 12960000, 7381661, 2679045, 86744, 1467191, 70542, 3078139⟩,
    [(21388221, 8946810), (74050173, 8239854), (108671222, 5410816), (86477110, 3021881), (41856920, 993429), (16185724, 245559), (7381661, 86744)]⟩,
  ⟨⟨12720000, 12840000, 7198743, 2544779, 86744, 1335319, 69247, 3162654⟩,
    [(20412274, 8946810), (69346498, 8239854), (102312033, 5410816), (83218746, 3021881), (40636436, 993429), (15769640, 245559), (7198743, 86744)]⟩,
  ⟨⟨12600000, 12720000, 7018910, 2415546, 813544, 1234378, 67965, 2487477⟩,
    [(19453524, 9137250), (64849019, 8425471), (96188950, 5733429), (80035546, 3672821), (39435838, 2026240), (15360258, 1377863), (7018910, 813544)]⟩,
  ⟨⟨12480000, 12600000, 6841794, 2294161, 813544, 1114630, 66695, 2552764⟩,
    [(18505519, 9137250), (60523993, 8425471), (90255617, 5733429), (76910594, 3672821), (38250553, 2026240), (14956428, 1377863), (6841794, 813544)]⟩,
  ⟨⟨12360000, 12480000, 6667396, 2179107, 813544, 1034568, 65439, 2574738⟩,
    [(17569543, 9137250), (56370185, 8425471), (84511907, 5733429), (73844066, 3672821), (37080860, 2026240), (14558190, 1377863), (6667396, 813544)]⟩,
  ⟨⟨12240000, 12360000, 6496062, 2069885, 431428, 946404, 64195, 2984150⟩,
    [(16653001, 5032315), (52409918, 4632434), (78992558, 3322657), (70851511, 2153350), (35931423, 1130051), (14166686, 716108), (6496062, 431428)]⟩,
  ⟨⟨12120000, 12240000, 6327779, 1965018, 431428, 873545, 62963, 2994825⟩,
    [(15756129, 5032315), (48635378, 4632434), (73690824, 3322657), (67931594, 2153350), (34802248, 1130051), (13781899, 716108), (6327779, 431428)]⟩,
  ⟨⟨12000000, 12120000, 6162530, 1877446, 431428, 797719, 61745, 2994192⟩,
    [(14879145, 5032315), (45038745, 4632434), (68598399, 3322657), (65082529, 2153350), (33693325, 1130051), (13403814, 716108), (6162530, 431428)]⟩]

def rows := strips.map Strip.row

theorem zonesChecked : strips.all valid = true := by decide
theorem arithmetic : tiles 2487477 12000000 13200000 rows = true := by decide
theorem sizes : rows.length = 10 ∧ BarrierPanels.rows.length = 10 ∧ ModePanels.rows.length = 10 ∧
    LowPanels.rows.length = 8 ∧ cells.length = 8 ∧ HalfSpin.entire.length = 270 ∧
    Endpoint.capRows.length = 4 ∧ rows.length + BarrierPanels.rows.length +
    ModePanels.rows.length + LowPanels.rows.length + cells.length + Endpoint.allRows.length = 320 := by decide

theorem chart : spin 13200000 = 165/557 := by norm_num [spin]
theorem bridge (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ a ∈ Icc (165/557:ℝ) (12/37), ∀ θ ∈ Icc 0 (Real.pi/2),
      (2487477:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  apply uniform arithmetic (by decide) C
    (ModePanels.fromPanels C rows (localToPanels C zonesChecked h)) a _ (ha.2.trans (by norm_num)) θ ht
  rw [chart, BarrierPanels.chart]
  exact ha

theorem length : (1:ℝ) - 165/557 = 392/557 := by norm_num
theorem extension : (12/37:ℝ) - 165/557 = 579/20609 := by norm_num
theorem crossing : (3/10:ℝ) - 165/557 = 21/5570 ∧
    (3/10:ℝ) ∈ Ioo (165/557) (12/37) ∧ (7/10:ℝ) < 392/557 := by norm_num [mem_Ioo]

theorem threeTenths (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ θ ∈ Icc 0 (Real.pi/2), (2487477:ℝ)/1000000 ≤ C (3/10) θ :=
  bridge C h (3/10) (by norm_num [mem_Icc])

theorem closed :
    Icc (165/557:ℝ) (12/37) ∪ Icc (12/37:ℝ) (135/377) =
    Icc (165/557:ℝ) (135/377) := adjacent (by norm_num) (by norm_num)

theorem allDomains :
    Icc (165/557:ℝ) (12/37) ∪ Ico (12/37:ℝ) 1 =
    Ico (165/557:ℝ) 1 := by
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
  · rintro ⟨l,r⟩
    rcases le_total a (12/37) with h|h
    · exact Or.inl ⟨l,h⟩
    · exact Or.inr ⟨h,r⟩

theorem expanded :
    Icc (165/557:ℝ) (12/37) ∪
      (Icc (12/37:ℝ) (135/377) ∪
        (Icc (135/377:ℝ) (240/601) ∪
        ((Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2)) ∪
         (Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1)))) =
    Ico (165/557:ℝ) 1 := by rw [BarrierPanels.expanded, allDomains]

theorem continuum (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (prior : BarrierPanels.Local C BarrierPanels.strips)
    (previous : ModePanels.OnPanels C ModePanels.rows)
    (middle : Inputs C LowPanels.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (165/557:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  rw [← allDomains] at ha
  rcases ha with h|h
  · exact ⟨by norm_num, le_trans (by norm_num) (bridge C fresh a h θ ht)⟩
  · exact BarrierPanels.continuum O C prior previous middle old raised a h θ ht

theorem allLatitudes (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (prior : BarrierPanels.Local C BarrierPanels.strips)
    (previous : ModePanels.OnPanels C ModePanels.rows)
    (middle : Inputs C LowPanels.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows)
    (reflection : ∀ a ∈ Ico (165/557:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      C a θ = C a (Real.pi - θ)) :
    ∀ a ∈ Ico (165/557:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  have pos := continuum O C fresh prior previous middle old raised a ha
  rcases le_total θ (Real.pi/2) with h|h
  · exact pos θ ⟨ht.1,h⟩
  · rw [reflection a ha θ ht]
    exact pos _ ⟨sub_nonneg.mpr ht.2, by linarith⟩

end AdaptivePanels
#print axioms AdaptivePanels.zonesChecked
#print axioms AdaptivePanels.arithmetic
#print axioms AdaptivePanels.sizes
#print axioms AdaptivePanels.chart
#print axioms AdaptivePanels.bridge
#print axioms AdaptivePanels.length
#print axioms AdaptivePanels.extension
#print axioms AdaptivePanels.crossing
#print axioms AdaptivePanels.threeTenths
#print axioms AdaptivePanels.closed
#print axioms AdaptivePanels.allDomains
#print axioms AdaptivePanels.expanded
#print axioms AdaptivePanels.continuum
#print axioms AdaptivePanels.allLatitudes
