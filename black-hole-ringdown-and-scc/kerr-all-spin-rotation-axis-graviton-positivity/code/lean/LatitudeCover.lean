import Window
open Set FiniteSpin
namespace LatitudeCover
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def strips : List Strip := [
  ⟨⟨15600000, 15800000, 13102059, 1640815, 1739866, 5659630, 479668, 3582080⟩,
    [(58713390, 32859934), (235663918, 26928338), (287137108, 21475145), (180348767, 17804386), (75862350, 13606561), (27820795, 10012051), (19009338, 6335702), (14756456, 3016089), (13102059, 1739866), (12795073, 1247847)]⟩,
  ⟨⟨15400000, 15600000, 12647198, 1575891, 1577748, 5083551, 467662, 3942346⟩,
    [(55218550, 41560427), (220062518, 31427894), (271266938, 22624597), (172272924, 17322543), (72946695, 12437327), (26847830, 9090840), (18349995, 5842179), (14244927, 2779695), (12647198, 1577748), (12349466, 1111299)]⟩,
  ⟨⟨15200000, 15400000, 12203505, 1515159, 1415747, 4584861, 455813, 4231925⟩,
    [(52141169, 40394921), (205220932, 30262388), (256068153, 21459091), (164629663, 16157037), (70240493, 11272707), (25904537, 8228068), (17706734, 5364921), (13745899, 2545694), (12203505, 1415747), (11914869, 974347)]⟩,
  ⟨⟨15000000, 15200000, 11770149, 1454680, 1194025, 4116264, 444123, 4561057⟩,
    [(48519201, 26473829), (190928829, 20393925), (241368329, 15298618), (157142168, 12179591), (67573014, 9147083), (24980785, 7077628), (17077922, 4845655), (13258367, 2254928), (11770149, 1194025), (11490479, 776704)]⟩,
  ⟨⟨14800000, 15000000, 11347591, 1393311, 1092502, 3628296, 432590, 4800892⟩,
    [(45087950, 25598437), (177550506, 19518533), (227368455, 14423226), (149860518, 11304199), (64957590, 8272475), (24078289, 6412407), (16464339, 4463376), (12782873, 2087182), (11347591, 1092502), (11076740, 698379)]⟩,
  ⟨⟨14600000, 14800000, 10935398, 1333260, 957602, 3373383, 421215, 4849938⟩,
    [(41876653, 16194106), (164822860, 13235315), (213914853, 10498949), (142768712, 8643085), (62396313, 6796920), (23196354, 5561547), (15865374, 4063415), (12318934, 1888608), (10935398, 957602), (10673226, 585943)]⟩,
  ⟨⟨14400000, 14600000, 10533199, 1279568, 884849, 2957426, 409997, 5001359⟩,
    [(38853655, 15540174), (152433546, 12581382), (200832972, 9845016), (135840823, 7989152), (59889419, 6143241), (22334545, 5038220), (15280579, 3740988), (11866150, 1754811), (10533199, 884849), (10279569, 534820)]⟩,
  ⟨⟨14200000, 14400000, 10140788, 1227839, 797375, 2638667, 398937, 5077970⟩,
    [(35949655, 10794857), (140440126, 9016865), (188105195, 7410855), (129019720, 6348477), (57407086, 5210442), (21491472, 4450957), (14709648, 3423077), (11424290, 1610441), (10140788, 797375), (9895566, 467611)]⟩,
  ⟨⟨14000000, 14200000, 9757917, 1181040, 742183, 2358366, 388034, 5088294⟩,
    [(33229666, 10312241), (128879457, 8534249), (174827934, 6928240), (122377334, 5865862), (54980975, 4728155), (20667764, 4073440), (14152250, 3151787), (10993081, 1500844), (9757917, 742183), (9520969, 431936)]⟩,
  ⟨⟨13800000, 14000000, 9384958, 1134348, 683106, 2080187, 377288, 5110029⟩,
    [(30695276, 7227457), (118001223, 6389191), (161545383, 5532864), (115932090, 4928277), (52613089, 4265095), (19864214, 3817523), (13608916, 2890311), (10572940, 1389783), (9384958, 683106), (9156140, 391634)]⟩,
  ⟨⟨13600000, 13800000, 9022153, 1088415, 638380, 1850931, 366699, 5077728⟩,
    [(28339182, 7349592), (107970463, 6511327), (149136399, 5655000), (109695726, 5050413), (50302911, 4387491), (19081376, 3985448), (13080051, 2657025), (10164157, 1295706), (9022153, 638380), (8801303, 364926)]⟩,
  ⟨⟨13400000, 13600000, 8668795, 1043651, 590365, 1642923, 356266, 5035590⟩,
    [(26134476, 6578945), (98477105, 6203828), (137290280, 5753708), (103638681, 5415804), (48047731, 5036427), (18317851, 4761592), (12564646, 2434878), (9765941, 1201308), (8668795, 590365), (8455768, 333966)]⟩,
  ⟨⟨13200000, 13400000, 8324989, 1001019, 548001, 1438618, 345991, 4991360⟩,
    [(24107257, 7800706), (89609261, 7425590), (126114466, 6975470), (97806692, 6637565), (45857253, 6258455), (17574350, 6019096), (12062993, 2216462), (9378442, 1109693), (8324989, 548001), (8119626, 309822)]⟩]

def rows := strips.map Strip.row

theorem zonesChecked : strips.all valid = true := by decide
theorem arithmetic : tiles 3582080 13200000 15800000 rows = true := by decide
theorem sizes : rows.length = 13 ∧ AdaptiveCover.rows.length = 10 ∧ BarrierCover.rows.length = 10 ∧ PanelCover.rows.length = 10 ∧
    OuterCover.rows.length = 8 ∧ cells.length = 8 ∧ HalfSpin.entire.length = 270 ∧
    Endpoint.capRows.length = 4 ∧ rows.length + AdaptiveCover.rows.length + BarrierCover.rows.length +
    PanelCover.rows.length + OuterCover.rows.length + cells.length + Endpoint.allRows.length = 333 := by decide

theorem chart : spin 15800000 = 1580/6341 := by norm_num [spin]
theorem bridge (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ a ∈ Icc (1580/6341:ℝ) (165/557), ∀ θ ∈ Icc 0 (Real.pi/2),
      (3582080:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  apply uniform arithmetic (by decide) C
    (PanelCover.fromPanels C rows (localToPanels C zonesChecked h)) a _ (ha.2.trans (by norm_num)) θ ht
  rw [chart, AdaptiveCover.chart]
  exact ha

theorem length : (1:ℝ) - 1580/6341 = 4761/6341 := by norm_num
theorem extension : (165/557:ℝ) - 1580/6341 = 166205/3531937 := by norm_num
theorem crossing : (1/4:ℝ) - 1580/6341 = 21/25364 ∧
    (1/4:ℝ) ∈ Ioo (1580/6341) (165/557) ∧ (3/4:ℝ) < 4761/6341 := by norm_num [mem_Ioo]

theorem quarter (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ θ ∈ Icc 0 (Real.pi/2), (3582080:ℝ)/1000000 ≤ C (1/4) θ :=
  bridge C h (1/4) (by norm_num [mem_Icc])

theorem closed :
    Icc (1580/6341:ℝ) (165/557) ∪ Icc (165/557:ℝ) (12/37) =
    Icc (1580/6341:ℝ) (12/37) := adjacent (by norm_num) (by norm_num)

theorem allDomains :
    Icc (1580/6341:ℝ) (165/557) ∪ Ico (165/557:ℝ) 1 =
    Ico (1580/6341:ℝ) 1 := by
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
  · rintro ⟨l,r⟩
    rcases le_total a (165/557) with h|h
    · exact Or.inl ⟨l,h⟩
    · exact Or.inr ⟨h,r⟩

theorem expanded :
    Icc (1580/6341:ℝ) (165/557) ∪
      (Icc (165/557:ℝ) (12/37) ∪
        (Icc (12/37:ℝ) (135/377) ∪ (Icc (135/377:ℝ) (240/601) ∪
        ((Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2)) ∪
         (Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1))))) =
    Ico (1580/6341:ℝ) 1 := by rw [AdaptiveCover.expanded, allDomains]

theorem continuum (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (inherited : AdaptiveCover.Local C AdaptiveCover.strips) (prior : BarrierCover.Local C BarrierCover.strips)
    (previous : PanelCover.OnPanels C PanelCover.rows)
    (middle : Inputs C OuterCover.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (1580/6341:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  rw [← allDomains] at ha
  rcases ha with h|h
  · exact ⟨by norm_num, le_trans (by norm_num) (bridge C fresh a h θ ht)⟩
  · exact AdaptiveCover.continuum O C inherited prior previous middle old raised a h θ ht

theorem allLatitudes (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (inherited : AdaptiveCover.Local C AdaptiveCover.strips) (prior : BarrierCover.Local C BarrierCover.strips)
    (previous : PanelCover.OnPanels C PanelCover.rows)
    (middle : Inputs C OuterCover.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows)
    (reflection : ∀ a ∈ Ico (1580/6341:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      C a θ = C a (Real.pi - θ)) :
    ∀ a ∈ Ico (1580/6341:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  have pos := continuum O C fresh inherited prior previous middle old raised a ha
  rcases le_total θ (Real.pi/2) with h|h
  · exact pos θ ⟨ht.1,h⟩
  · rw [reflection a ha θ ht]
    exact pos _ ⟨sub_nonneg.mpr ht.2, by linarith⟩

end LatitudeCover
#print axioms LatitudeCover.zonesChecked
#print axioms LatitudeCover.arithmetic
#print axioms LatitudeCover.sizes
#print axioms LatitudeCover.chart
#print axioms LatitudeCover.bridge
#print axioms LatitudeCover.length
#print axioms LatitudeCover.extension
#print axioms LatitudeCover.crossing
#print axioms LatitudeCover.quarter
#print axioms LatitudeCover.closed
#print axioms LatitudeCover.allDomains
#print axioms LatitudeCover.expanded
#print axioms LatitudeCover.continuum
#print axioms LatitudeCover.allLatitudes
