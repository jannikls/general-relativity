import Half
open Set Filter Topology KerrCover Merger HalfSpin
namespace Endpoint
set_option maxHeartbeats 14000000
set_option maxRecDepth 65536

def capRows : List Row :=
  [⟨1030, 1040, 11947, 1206, 22, 1, 153, 10565⟩,
   ⟨1020, 1030, 11711, 1257, 22, 1, 153, 10278⟩,
   ⟨1010, 1020, 11476, 1313, 22, 1, 153, 9987⟩,
   ⟨1000, 1010, 11241, 1373, 22, 1, 153, 9692⟩]

/-- Scaled lower bound in billionths, sorted by the smaller chart endpoint. -/
def nano (i : Row) : ℕ :=
  match i.l with
  | 1030 => 131286
  | 1020 => 123486
  | 1010 => 115827
  | 1000 => 108308
  | _ => if i.r ≤ 1160 then 49000 else 0

def credit (i : Row) : ℕ :=
  match i.l with
  | 1030 => 315470
  | 1020 => 532725
  | 1010 => 1135447
  | 1000 => 4289319
  | _ => if i.r ≤ 1160 then 6500 else 0

def raised (i : Row) : Row :=
  { i with floor := i.floor + credit i, net := i.net + credit i }

def allRows := entire ++ capRows
def price (i : Row) := decide (1000 ≤ i.r ∧
  (i.r^2 - 1000000)^2 * credit i ≤ 16000000000 * nano i)

theorem sizes : entire.length = 270 ∧ capRows.length = 4 ∧ allRows.length = 274 ∧
    (entire.filter (fun i => decide (i.r ≤ 1160))).length = 12 := by decide
theorem baseline : tiles 9692 1000 1040 capRows = true := by decide
theorem priced : allRows.all price = true := by decide
theorem scaledCheck : capRows.all (fun i => decide (108308 ≤ nano i)) = true := by decide
theorem capCheck : tiles 326035 1000 1040 (capRows.map raised) = true := by decide
theorem fullCheck : tiles 13296 1000 3740 (allRows.map raised) = true := by decide
theorem top : spin 1000 = 1 := by norm_num [spin]
theorem seam : spin 1040 = 1300/1301 := by norm_num [spin]

noncomputable def κ (a : ℝ) :=
  Real.sqrt (1-a^2) / (2*(1-Real.sqrt (1-a^2)))

theorem kRange {a : ℝ} {r : ℕ} (hr : 1000 ≤ r) (ha : spin r ≤ a) (h1 : a < 1) :
    0 < κ a ∧ κ a ≤ ((r^2 - 1000000 : ℕ) : ℝ)/4000000 := by
  have r0 : (1000:ℝ) ≤ r := by exact_mod_cast hr
  have rpos : (0:ℝ) < r := by linarith
  have rs : 1000000 ≤ r^2 := by nlinarith
  have rr : (1000000:ℝ) ≤ (r:ℝ)^2 := by exact_mod_cast rs
  let z := ((r:ℝ)^2-1000000)/((r:ℝ)^2+1000000)
  have hz : 0 ≤ z := div_nonneg (by linarith) (by positivity)
  have p : 0 < spin r := by unfold spin; positivity
  have ap := p.trans_le ha
  have ds : 0 < 1-a^2 := by nlinarith
  have hp := Real.sqrt_pos_of_pos ds
  have sq := Real.sq_sqrt ds.le
  have circle : z^2 + spin r ^2 = 1 := by
    unfold z spin
    rw [add_comm 1000000]
    field_simp
    ring
  have hd : Real.sqrt (1-a^2) ≤ z := by
    nlinarith [pow_le_pow_left₀ p.le ha 2]
  have hlt : Real.sqrt (1-a^2) < 1 := by nlinarith
  have den : 0 < 2*(1-Real.sqrt (1-a^2)) := by linarith
  unfold κ
  refine ⟨div_pos hp den, ?_⟩
  rw [Nat.cast_sub rs, Nat.cast_pow]
  push_cast
  rw [div_le_div_iff₀ den (by norm_num)]
  unfold z at hd
  rw [le_div_iff₀ (by positivity)] at hd
  linarith

theorem convertCredit {a : ℝ} {i : Row} (hc : price i = true)
    (ha : L i ≤ a) (h1 : a < 1) :
    0 < κ a ∧ κ a ^2 * ((credit i : ℝ)/1000000) ≤ (nano i : ℝ)/1000000000 := by
  simp only [price, decide_eq_true_eq] at hc
  obtain ⟨hp,hq⟩ := kRange hc.1 ha h1
  let u := ((i.r^2-1000000 : ℕ) : ℝ)
  have c : u^2 * (credit i:ℝ) ≤ 16000000000 * (nano i:ℝ) := by
    unfold u
    exact_mod_cast hc.2
  refine ⟨hp, ?_⟩
  have b : κ a ^2 * ((credit i:ℝ)/1000000) ≤ (u/4000000)^2 * ((credit i:ℝ)/1000000) :=
    mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hp.le hq 2) (by positivity)
  linarith

abbrev Flux := ℝ → ℝ → ℝ
/-- O is the ordinary sector. The second inequality bounds the omitted sector. -/
def DataOn (O C : Flux) (s : List Row) : Prop :=
  ∀ i ∈ s, ∀ a ∈ Icc (L i) (R i), a < 1 → ∀ θ ∈ Icc 0 (Real.pi/2),
    Estimate i (O a θ) ∧ (nano i:ℝ)/1000000000 ≤ κ a ^2 * (C a θ - O a θ)

theorem addCredit {i : Row} {o c a : ℝ} (p : price i = true)
    (b : L i ≤ a) (ht : a < 1) (e : Estimate i o)
    (g : (nano i:ℝ)/1000000000 ≤ κ a ^2 * (c-o)) : Estimate (raised i) c := by
  obtain ⟨hp,hq⟩ := convertCredit p b ht
  have cr := le_of_mul_le_mul_left (hq.trans g) (pow_pos hp 2)
  obtain ⟨F,D,H,P,T,hF,hD,hH,hP,hT,h⟩ := e
  refine ⟨F+credit i,D,H,P,T,?_,hD,hH,hP,hT,?_⟩
  · simp only [raised,Nat.cast_add]
    linarith
  · linarith

theorem cap (O C : Flux) (d : DataOn O C capRows) :
    ∀ a ∈ Ico (1300/1301:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0.009692 ≤ O a θ ∧ 0.326035 ≤ C a θ ∧ 0.000108308 ≤ κ a ^2 * C a θ := by
  intro a ha θ ht
  obtain ⟨hc,hv⟩ := sound baseline
  have ax : a ∈ Icc (spin 1040) (spin 1000) := by
    rw [seam,top]
    exact ⟨ha.1,ha.2.le⟩
  obtain ⟨i,hi,hi'⟩ := cover hc (by decide) a ax
  obtain ⟨e,g⟩ := d i hi a hi' ha.2 θ ht
  have ck := List.all_eq_true.mp priced i (List.mem_append_right entire hi)
  have e' := addCredit ck hi'.1 ha.2 e g
  have b := assembly (hv i hi) e
  have c' := assembly ((sound capCheck).2 _ (List.mem_map_of_mem hi)) e'
  have n : 108308 ≤ nano i := of_decide_eq_true (List.all_eq_true.mp scaledCheck i hi)
  have n' : (108308:ℝ) ≤ nano i := by exact_mod_cast n
  have op : 0 ≤ O a θ := by linarith [b.1,b.2]
  refine ⟨by linarith [b.1,b.2],by linarith [c'.1,c'.2],?_⟩
  linarith [mul_nonneg (sq_nonneg (κ a)) op]

theorem joinedDomains :
    Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1 =
    Ico (18700/37469:ℝ) 1 := by
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨h,k⟩ | ⟨h,k⟩) <;> constructor <;> linarith
  · rintro ⟨h,k⟩
    rcases le_total a (1300/1301) with ha | ha
    · exact Or.inl ⟨h,ha⟩
    · exact Or.inr ⟨ha,k⟩

theorem published (O C : Flux) (old : Inputs C entire) (d : DataOn O C capRows) :
    ∀ a ∈ Ico (18700/37469:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2), 0.010739 ≤ C a θ := by
  intro a ha θ ht
  rw [← Endpoint.joinedDomains] at ha
  rcases ha with h|h
  · exact HalfSpin.oneChain C old a h θ ht
  · linarith [(cap O C d a h θ ht).2.1]

theorem unified (O C : Flux) (d : DataOn O C allRows) :
    ∀ a ∈ Ico (18700/37469:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  obtain ⟨hc,hv⟩ := sound fullCheck
  have ax : a ∈ Icc (spin 3740) (spin 1000) := by
    rw [leftEnd,top]
    exact ⟨ha.1,ha.2.le⟩
  obtain ⟨j,hj,h⟩ := cover hc (by decide) a ax
  obtain ⟨i,hi,rfl⟩ := List.mem_map.mp hj
  obtain ⟨e,g⟩ := d i hi a h ha.2 θ ht
  have up := addCredit (List.all_eq_true.mp priced i hi) h.1 ha.2 e g
  have b := assembly (hv _ (List.mem_map_of_mem hi)) up
  exact ⟨by norm_num, (show (0.013296:ℝ) ≤ 13296/1000000 by norm_num).trans (b.1.trans b.2)⟩

theorem requested (O C : Flux) (d : DataOn O C allRows) :
    ∀ a ∈ Ico (1/2:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2), 0.013296 ≤ C a θ := by
  intro a ha θ ht
  exact (Endpoint.unified O C d a ⟨le_trans (by norm_num) ha.1,ha.2⟩ θ ht).2

theorem uniformBlowup (O C : Flux) (d : DataOn O C capRows) (B : ℝ) :
    ∀ᶠ a in 𝓝[<] (1:ℝ), ∀ θ ∈ Icc 0 (Real.pi/2), B < C a θ := by
  have h : ContinuousAt (fun a => κ a ^2 * B) (1:ℝ) := by
    unfold κ
    fun_prop (disch := norm_num)
  have hh : ∀ᶠ a in 𝓝 (1:ℝ), κ a ^2 * B < 0.000108308 :=
    h.eventually (gt_mem_nhds (by norm_num [κ]))
  filter_upwards [hh.filter_mono nhdsWithin_le_nhds,
    Ioo_mem_nhdsLT (show (1300/1301:ℝ) < 1 by norm_num)] with a he ha θ ht
  have g := (cap O C d a ⟨ha.1.le,ha.2⟩ θ ht).2.2
  exact lt_of_mul_lt_mul_left (he.trans_le g) (sq_nonneg (κ a))

theorem diverges (O C : Flux) (d : DataOn O C capRows)
    (θ : ℝ) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    Tendsto (fun a => C a θ) (𝓝[<] (1:ℝ)) atTop := by
  refine tendsto_atTop.2 fun B => ?_
  filter_upwards [uniformBlowup O C d B] with a ha using (ha θ ht).le


theorem mixingDenominator (b z R : ℝ) :
    (1-b)*(1-b*z^2)+b*(1+z^2+R) = 1+b*R+(b*z)^2 := by ring

/-- After multiplication by the positive common factor in the triangle inequality,
u is sqrt(F), r is sqrt(reflectance), d is the exact inner square root. -/
theorem amplification {L u r d D z b g : ℝ}
    (hu : 0 ≤ u) (hr : 0 ≤ r) (hz : 0 ≤ z) (hb : 0 ≤ b)
    (hd : d ≤ D) (hpos : 0 < D+z) (hf : 1+L ≤ u^2) (hg : r^2 = 1+g)
    (triangle : u ≤ r*(d+z*(1-b))) :
    (1+L)/(D+z)^2-1 ≤ g := by
  have t : u ≤ r*(D+z) := triangle.trans (mul_le_mul_of_nonneg_left
    (by nlinarith [mul_nonneg hz hb]) hr)
  have f := hf.trans (pow_le_pow_left₀ hu t 2)
  rw [mul_pow,hg] at f
  rw [sub_le_iff_le_add, div_le_iff₀ (by positivity)]
  linarith

theorem retained {p g n y : ℝ} (hn : 0 ≤ n) (hy : 0 ≤ y) :
    |p| * |g|  ≤ |p| * |g| *(1+n+y) :=
  le_mul_of_one_le_right (by positivity) (by linarith)

theorem weylBand {p Γ y n : ℝ} (hp : p < 0) (hg : 0 ≤ Γ) (h : 1/2 ≤ y-n) :
    |p| * Γ / 2 ≤ p * Γ * (n-y) := by
  rw [abs_of_neg hp]
  linarith [mul_le_mul_of_nonneg_left h (mul_nonneg (neg_nonneg.mpr hp.le) hg)]

theorem matter {k photon nu f g loss : ℝ}
    (hf : 310/100000000 ≤ f) (hg : 76/100000000000000 ≤ g)
    (hl : loss ≤ 1/100000000000000)
    (hp : f-loss ≤ k^2*photon) (hn : g-loss ≤ k^2*nu) :
    0 < photon ∧ 0 < nu ∧ 3/1000000 ≤ k^2 * photon ∧
    5/10000000000000 ≤ k^2 * nu := by
  have p : 0 < k^2*photon := by linarith
  have n : 0 < k^2*nu := by linarith
  exact ⟨pos_of_mul_pos_right p (sq_nonneg k),pos_of_mul_pos_right n (sq_nonneg k),
    by linarith, by linarith⟩

end Endpoint
#print axioms Endpoint.sizes
#print axioms Endpoint.baseline
#print axioms Endpoint.priced
#print axioms Endpoint.scaledCheck
#print axioms Endpoint.capCheck
#print axioms Endpoint.fullCheck
#print axioms Endpoint.top
#print axioms Endpoint.seam
#print axioms Endpoint.kRange
#print axioms Endpoint.convertCredit
#print axioms Endpoint.addCredit
#print axioms Endpoint.cap
#print axioms Endpoint.joinedDomains
#print axioms Endpoint.published
#print axioms Endpoint.unified
#print axioms Endpoint.requested
#print axioms Endpoint.uniformBlowup
#print axioms Endpoint.diverges
#print axioms Endpoint.mixingDenominator
#print axioms Endpoint.amplification
#print axioms Endpoint.retained
#print axioms Endpoint.weylBand
#print axioms Endpoint.matter
