import Numbers
open Set KerrCover
namespace Merger
set_option maxHeartbeats 4000000
set_option maxRecDepth 16384

/-- Require strict cell widths, equality at every seam and no spare ledger units. -/
def tiles (g last : ℕ) : ℕ → List Row → Bool
  | start, [] => decide (start = last)
  | start, i :: t =>
    decide (1000 ≤ i.l ∧ i.l < i.r ∧ i.r = start ∧ valid i g ∧
      i.net + i.direct + i.high + i.rest + i.tail = i.floor) &&
      tiles g last i.l t

theorem sound {g last start : ℕ} {s : List Row} (h : tiles g last start s = true) :
    Chain L R (spin last) (spin start) s ∧ ∀ i ∈ s, valid i g := by
  induction s generalizing start with
  | nil =>
    simp [tiles] at h
    subst start
    simp [Chain]
  | cons i t ih =>
    rw [tiles, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨hl, hw, hr, hv, _⟩, ht⟩ := h
    obtain ⟨hc, hk⟩ := ih ht
    subst start
    constructor
    · rw [Chain]
      exact ⟨le_rfl, spin_order hl hw.le, hc⟩
    · intro j hj
      rcases List.mem_cons.mp hj with rfl | hj
      · exact hv
      · exact hk j hj

def bridge : List Row :=
  [⟨2540, 2550, 135423, 22024, 19014, 23221, 9546, 61618⟩,
   ⟨2530, 2540, 134205, 21777, 19014, 22647, 9481, 61286⟩,
   ⟨2520, 2530, 132986, 21394, 19728, 22114, 9416, 60334⟩,
   ⟨2510, 2520, 131765, 20896, 19728, 21590, 9351, 60200⟩,
   ⟨2500, 2510, 130543, 20388, 19728, 20739, 9286, 60402⟩,
   ⟨2490, 2500, 102115, 20106, 26038, 20143, 9222, 26606⟩,
   ⟨2480, 2490, 101482, 19916, 26038, 19770, 9158, 26600⟩,
   ⟨2470, 2480, 100839, 19699, 26038, 18922, 9094, 27086⟩,
   ⟨2460, 2470, 100187, 19389, 17363, 18553, 9030, 35852⟩,
   ⟨2450, 2460, 99526, 18953, 17363, 18064, 8967, 36179⟩,
   ⟨2440, 2450, 98857, 18508, 17363, 17698, 8904, 36384⟩,
   ⟨2430, 2440, 98178, 18062, 11563, 17145, 8842, 42566⟩,
   ⟨2420, 2430, 97491, 17749, 11563, 16796, 8779, 42604⟩,
   ⟨2410, 2420, 96797, 17571, 11563, 16373, 8717, 42573⟩,
   ⟨2400, 2410, 96096, 17362, 7011, 16000, 8655, 47068⟩,
   ⟨2390, 2400, 95386, 17116, 7011, 15581, 8594, 47084⟩,
   ⟨2380, 2390, 94669, 16748, 7011, 15183, 8532, 47195⟩,
   ⟨2370, 2380, 93945, 16353, 4204, 14868, 8471, 50049⟩,
   ⟨2360, 2370, 93214, 15961, 4204, 14447, 8410, 50192⟩,
   ⟨2350, 2360, 92478, 15719, 4204, 13949, 8350, 50256⟩,
   ⟨2340, 2350, 91735, 15548, 4866, 13578, 8290, 49453⟩,
   ⟨2330, 2340, 90985, 15341, 4866, 13193, 8230, 49355⟩,
   ⟨2320, 2330, 90230, 15109, 4866, 12901, 8170, 49184⟩,
   ⟨2310, 2320, 89469, 14793, 4866, 12544, 8110, 49156⟩,
   ⟨2300, 2310, 88703, 14447, 2244, 12203, 8051, 51758⟩,
   ⟨2290, 2300, 87933, 14118, 2244, 11924, 7992, 51655⟩,
   ⟨2280, 2290, 87158, 13944, 2244, 11596, 7933, 51441⟩,
   ⟨2270, 2280, 86377, 13771, 2244, 11275, 7875, 51212⟩,
   ⟨2260, 2270, 85592, 13568, 1048, 10896, 7817, 52263⟩,
   ⟨2250, 2260, 84804, 13349, 1048, 10583, 7759, 52065⟩,
   ⟨2240, 2250, 84012, 13068, 1048, 10281, 7701, 51914⟩,
   ⟨2230, 2240, 83216, 12765, 1048, 10027, 7644, 51732⟩,
   ⟨2220, 2230, 82417, 12549, 966, 9737, 7587, 51578⟩,
   ⟨2210, 2220, 81615, 12385, 966, 9453, 7530, 51281⟩,
   ⟨2200, 2210, 80810, 12211, 966, 9168, 7474, 50991⟩,
   ⟨2190, 2200, 80002, 12013, 966, 8930, 7417, 50676⟩,
   ⟨2180, 2190, 79193, 11801, 966, 8609, 7361, 50456⟩,
   ⟨2170, 2180, 78380, 11545, 381, 8349, 7305, 50800⟩,
   ⟨2160, 2170, 77568, 11321, 381, 8092, 7250, 50524⟩,
   ⟨2150, 2160, 76753, 11164, 381, 7840, 7195, 50173⟩,
   ⟨2140, 2150, 75936, 11005, 381, 7596, 7140, 49814⟩,
   ⟨2130, 2140, 75119, 10834, 381, 7381, 7085, 49438⟩,
   ⟨2120, 2130, 74301, 10648, 322, 7147, 7030, 49154⟩,
   ⟨2110, 2120, 73483, 10444, 322, 6890, 6976, 48851⟩,
   ⟨2100, 2110, 72663, 10240, 322, 6665, 6922, 48514⟩,
   ⟨2090, 2100, 71844, 10091, 322, 6446, 6869, 48116⟩,
   ⟨2080, 2090, 71025, 9944, 322, 6232, 6815, 47712⟩,
   ⟨2070, 2080, 70207, 9790, 322, 6024, 6762, 47309⟩,
   ⟨2060, 2070, 69390, 9622, 254, 5819, 6709, 46986⟩,
   ⟨2050, 2060, 68572, 9443, 254, 5605, 6656, 46614⟩,
   ⟨2040, 2050, 67757, 9271, 254, 5410, 6604, 46218⟩,
   ⟨2030, 2040, 66943, 9135, 254, 5221, 6553, 45780⟩,
   ⟨2020, 2030, 66130, 9000, 254, 5035, 6501, 45340⟩,
   ⟨2010, 2020, 65318, 8856, 254, 4854, 6450, 44904⟩,
   ⟨2000, 2010, 64510, 8706, 254, 4678, 6398, 44474⟩]

def combined := bridge ++ ledger

theorem bridgeCheck : tiles 26600 2000 2550 bridge = true := by decide
theorem oldCheck : tiles 10739 1040 2000 ledger = true := by decide
theorem allCheck : tiles 10739 1040 2550 combined = true := by decide
theorem count : bridge.length = 55 ∧ ledger.length = 96 ∧ combined.length = 151 := by decide

theorem bottom : spin 2550 = 2040/3001 := by norm_num [spin]
theorem seam : spin 2000 = 4/5 := by norm_num [spin]

def Inputs (C : ℝ → ℝ → ℝ) (s : List Row) : Prop :=
  ∀ i ∈ s, ∀ a ∈ Icc (L i) (R i), ∀ θ ∈ Icc 0 (Real.pi/2), Estimate i (C a θ)

theorem lower (C : ℝ → ℝ → ℝ) (e : Inputs C bridge) :
    ∀ a ∈ Icc (2040/3001:ℝ) (4/5), ∀ θ ∈ Icc 0 (Real.pi/2),
      (26600:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  rw [← bottom, ← seam] at ha
  obtain ⟨hc, hv⟩ := sound bridgeCheck
  obtain ⟨i,hi,ha'⟩ := cover hc (by decide) a ha
  exact le_trans (assembly (hv i hi) (e i hi a ha' θ ht)).1
    (assembly (hv i hi) (e i hi a ha' θ ht)).2

theorem joinedDomains :
    Icc (2040/3001:ℝ) (4/5) ∪ Icc (4/5:ℝ) (1300/1301) = Icc (2040/3001:ℝ) (1300/1301) := by
  ext a
  simp only [mem_union,mem_Icc]
  constructor
  · rintro (⟨h,k⟩ | ⟨h,k⟩) <;> constructor <;> linarith
  · rintro ⟨h,k⟩
    rcases le_total a (4/5) with ha | ha
    · exact Or.inl ⟨h,ha⟩
    · exact Or.inr ⟨ha,k⟩

/-- Independent old and new premises. Only the same C is used on both pieces. -/
theorem unified (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) (old : Inputs C ledger) :
    ∀ a ∈ Icc (2040/3001:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (10739:ℝ)/1000000 ∧ (10739:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  rw [← joinedDomains] at ha
  rcases ha with ha | ha
  · exact ⟨by norm_num, (show (10739:ℝ)/1000000 ≤ 26600/1000000 by norm_num).trans
      (lower C fresh a ha θ ht)⟩
  · rw [← endpoint] at ha
    exact continuum C old a ha θ ht

/-- Second proof, via one list of all 151 cells. -/
theorem oneChain (C : ℝ → ℝ → ℝ) (e : Inputs C combined) :
    ∀ a ∈ Icc (2040/3001:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (10739:ℝ)/1000000 ∧ (10739:ℝ)/1000000 ≤ C a θ := by
  rw [← bottom, ← endpoint]
  obtain ⟨hc,hv⟩ := sound allCheck
  apply uniform (c := c) hc (by decide) (by norm_num)
  · intro i hi
    have q : (10739:ℝ) ≤ i.net := by exact_mod_cast (hv i hi).1
    unfold c
    linarith
  · intro i hi a ha θ ht
    exact (assembly (hv i hi) (e i hi a ha θ ht)).2

theorem requested (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) (old : Inputs C ledger) :
    ∀ a ∈ Icc (69/100:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.010739:ℝ) ∧ (0.010739:ℝ) ≤ C a θ := by
  intro a ha θ ht
  have b := unified C fresh old a ⟨le_trans (by norm_num) ha.1,ha.2⟩ θ ht
  exact ⟨by norm_num, le_trans (by norm_num) b.2⟩

theorem bridgeParts (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) :
    ∀ a ∈ Icc (69/100:ℝ) (7/10) ∪ Icc (7/10:ℝ) (4/5),
      ∀ θ ∈ Icc 0 (Real.pi/2), (0.026600:ℝ) ≤ C a θ := by
  intro a ha θ ht
  have h : a ∈ Icc (2040/3001:ℝ) (4/5) := by
    rcases ha with ⟨l,r⟩ | ⟨l,r⟩ <;> constructor <;> linarith
  exact le_trans (by norm_num) (lower C fresh a h θ ht)

/-- For the upper part of the bridge the last 45 rows suffice. -/
theorem upperBridge (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) :
    ∀ a ∈ Icc (7/10:ℝ) (4/5), ∀ θ ∈ Icc 0 (Real.pi/2), 0.036384 ≤ C a θ := by
  intro a ha θ ht
  have h : tiles 36384 2000 2450 (bridge.drop 10) = true := by decide
  obtain ⟨hc, hv⟩ := sound h
  have ha' : a ∈ Icc (spin 2450) (spin 2000) :=
    ⟨le_trans (by norm_num [spin]) ha.1, by rw [seam]; exact ha.2⟩
  obtain ⟨i,hi,mem⟩ := cover hc (by decide) a ha'
  have orig : i ∈ bridge := by
    rw [← List.take_append_drop 10 bridge]
    exact List.mem_append_right _ hi
  have z := assembly (hv i hi) (fresh i orig a mem θ ht)
  exact le_trans (by norm_num) (le_trans z.1 z.2)

theorem at69 (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) :
    ∀ θ ∈ Icc 0 (Real.pi/2), 0.026606 ≤ C (69/100) θ := by
  intro θ ht
  let i : Row := ⟨2490,2500,102115,20106,26038,20143,9222,26606⟩
  have hi : i ∈ bridge := by
    rw [← List.take_append_drop 5 bridge]
    exact List.mem_append_right _ (show i ∈ bridge.drop 5 from List.mem_cons_self)
  have h : (69/100:ℝ) ∈ Icc (L i) (R i) := by
    constructor <;> norm_num [L,R,i,spin]
  have z := assembly (g := 26606) (by decide) (fresh i hi (69/100) h θ ht)
  exact le_trans (by norm_num) (le_trans z.1 z.2)

theorem extended (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) (old : Inputs C ledger) :
    ∀ a ∈ Icc (17/25:ℝ) (1300/1301), ∀ θ ∈ Icc 0 (Real.pi/2), 0.010739 ≤ C a θ := by
  intro a ha θ ht
  have b := unified C fresh old a ⟨le_trans (by norm_num) ha.1,ha.2⟩ θ ht
  exact le_trans (by norm_num) b.2

theorem mergerValue (C : ℝ → ℝ → ℝ) (fresh : Inputs C bridge) :
    ∀ θ ∈ Icc 0 (Real.pi/2), 0.061618 ≤ C (17/25) θ := by
  intro θ ht
  let i : Row := ⟨2540,2550,135423,22024,19014,23221,9546,61618⟩
  have hi : i ∈ bridge := List.mem_cons_self
  have h : (17/25:ℝ) ∈ Icc (L i) (R i) := by
    constructor <;> norm_num [L,R,i,spin]
  have z := assembly (g := 61618) (by decide) (fresh i hi (17/25) h θ ht)
  exact le_trans (by norm_num) (le_trans z.1 z.2)

theorem separate (C : ℝ → ℝ → ℝ)
    (e : ∀ θ ∈ Icc 0 (Real.pi/2),
      Estimate ⟨0,0,183428,28316,26159,42638,10620,75695⟩ (C (13/20) θ)) :
    ∀ θ ∈ Icc 0 (Real.pi/2), (0.075695:ℝ) ≤ C (13/20) θ := by
  intro θ ht
  have h := assembly (g := 75695) (by decide) (e θ ht)
  exact le_trans (by norm_num) (le_trans h.1 h.2)

#print axioms sound
#print axioms bridgeCheck
#print axioms oldCheck
#print axioms allCheck
#print axioms count
#print axioms bottom
#print axioms seam
#print axioms lower
#print axioms joinedDomains
#print axioms unified
#print axioms oneChain
#print axioms requested
#print axioms bridgeParts
#print axioms upperBridge
#print axioms at69
#print axioms extended
#print axioms mergerValue
#print axioms separate
end Merger
