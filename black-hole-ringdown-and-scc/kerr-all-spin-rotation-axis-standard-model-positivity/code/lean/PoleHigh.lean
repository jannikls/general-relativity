import PoleGeometry
open Set Filter Topology
namespace Polar
noncomputable section
set_option maxHeartbeats 15000000
set_option maxRecDepth 65536

structure Above (O G P W : Field) : Prop where
  old : Complete.Inputs G P W
  cap : CapMatter.Inputs O G P W
  east : FiniteSpin.Inputs G Bridge.east
  west : FiniteSpin.Inputs G Bridge.west
  matter : Bridge.Matter P W
  real : RealSum.Inputs G P W RealSum.rows
  photon : Photon.LossInputs G P W
  repair : Repair.Inputs G P W Repair.rows
  sg : RealSum.Symmetric G
  sp : RealSum.Symmetric P
  sw : RealSum.Symmetric W

structure Reserve (W : Field) : Prop where
  first : ∀ a ∈ Icc top Photon.start, -0.148 ≤ W a 0
  next : ∀ a ∈ Icc (2675/6037:ℝ) (13/25), -0.08 ≤ W a 0

variable {O G P W : Field} {a n θ : ℝ}

theorem inherited (H : Above O G P W) (ha : a ∈ Ico Repair.start 1) (p : pole θ) :
    0.010339 ≤ G a θ + P a θ + W a θ ∧ 0.009387 ≤ G a θ + P a θ + 3*W a θ :=
  (Repair.allLatitudes H.old H.cap H.east H.west H.matter H.real H.photon
    H.repair H.sg H.sp H.sw).1 a ha θ (admissible p)

theorem inheritedLimit (H : Above O G P W) (B : ℝ) :
    ∀ᶠ x in 𝓝[<] (1:ℝ), ∀ z ∈ Icc 0 Real.pi,
      B < G x z + P x z + W x z ∧ B < G x z + P x z + 3*W x z :=
  (Repair.allLatitudes H.old H.cap H.east H.west H.matter H.real H.photon
    H.repair H.sg H.sp H.sw).2 B

theorem halfNorth : (0:ℝ) ∈ Icc 0 (Real.pi/2) := ⟨le_rfl,by positivity⟩
theorem northBand : (0:ℝ) ∈ Icc ((↑(0:Fin 256).val:ℝ)*Real.pi/512)
    (((↑(0:Fin 256).val:ℝ)+1)*Real.pi/512) := Repair.pole

def initial (c : Repair.Cell) : Bool :=
  match c.panels[0]? with
  | none => false
  | some r => decide (752044+r.debit+r.photon ≤ r.basic+r.added)

theorem repairCheck : Repair.rows.all initial = true := by decide +kernel

theorem repairPair (H : Above O G P W) (ha : a ∈ Icc Repair.start Photon.start) :
    0.752044 ≤ G a 0 + P a 0 := by
  rw [← Repair.startEq, ← Repair.seamEq] at ha
  obtain ⟨c,cm,cx⟩ := Repair.locate Repair.tiled Repair.nonempty a ha
  have t := List.all_eq_true.mp repairCheck c cm
  unfold initial at t
  cases h : c.panels[0]? with
  | none => simp [h] at t
  | some r =>
    simp only [h,decide_eq_true_eq] at t
    have d : (752044:ℝ)+r.debit+r.photon ≤ r.basic+r.added := by exact_mod_cast t
    obtain ⟨g,p,_⟩ := H.repair c cm a cx 0 0 Repair.pole r h
    linarith

theorem repairFive (H : Above O G P W) (w : Reserve W) (ha : a ∈ Icc top Photon.start)
    (hn : n ∈ Icc (0:ℝ) 5) : 0.012044 ≤ mix G P W n a 0 := by
  have u := repairPair H ⟨overlap.le.trans ha.1,ha.2⟩
  have v := weightedTerm (w.first a ha) (by norm_num) hn.1 hn.2
  unfold mix
  linarith

def photonTest (r : Photon.Row) : Bool :=
  decide (186163 + r.cost + r.photon + 5*r.weyl ≤ r.basic + r.high)
theorem photonCheck : (Photon.rows.all fun c => (c.bands[3]?.map photonTest).getD false) = true :=
  by decide +kernel
theorem photonIndex : (Photon.region 0).val = 3 := by decide

theorem photonFive (H : Above O G P W) (ha : a ∈ Icc Photon.start RealSum.start)
    (hn : n ∈ Icc (0:ℝ) 5) : 0.186163 ≤ mix G P W n a 0 := by
  rw [← Photon.leftEnd, ← RealSum.leftEnd] at ha
  obtain ⟨c,cm,cx,sz,_⟩ := Photon.locate Photon.checked (by decide) a ha
  have lt : 3 < c.bands.length := by omega
  let r := c.bands[3]
  have hr : c.bands[3]? = some r := List.getElem?_eq_getElem lt
  have t := List.all_eq_true.mp photonCheck c cm
  simp only [hr,Option.map_some,Option.getD_some,photonTest,decide_eq_true_eq] at t
  have d : (186163:ℝ)+r.cost+r.photon+5*r.weyl ≤ r.basic+r.high := by exact_mod_cast t
  obtain ⟨g,p,v⟩ := H.photon c cm a cx 0 0 northBand r (by rw [photonIndex];exact hr)
  have f := mul_le_mul_of_nonneg_left v hn.1
  have u := mul_le_mul_of_nonneg_right hn.2 (Nat.cast_nonneg (α:=ℝ) r.weyl)
  unfold mix
  linarith only [g,p,f,u,d]

def realTest (r : RealSum.Ledger) : Bool :=
  decide (1144972+r.direct+r.grouped+r.other+r.tail+r.photon+5*r.weyl ≤ r.gain)
theorem realCheck : (RealSum.rows.all fun c => (c.bands[3]?.map realTest).getD false) = true :=
  by decide +kernel
theorem realIndex : (RealSum.region 0).val = 3 := by decide

theorem realFive (H : Above O G P W) (ha : a ∈ Icc RealSum.start (2675/6037:ℝ))
    (hn : n ∈ Icc (0:ℝ) 5) : 1.144972 ≤ mix G P W n a 0 := by
  rw [← RealSum.leftEnd, ← Bridge.westEnd] at ha
  obtain ⟨c,cm,cx,sz,_⟩ := RealSum.locate RealSum.checked (by decide) a ha
  have lt : 3 < c.bands.length := by omega
  let r := c.bands[3]
  have hr : c.bands[3]? = some r := List.getElem?_eq_getElem lt
  have t := List.all_eq_true.mp realCheck c cm
  simp only [hr,Option.map_some,Option.getD_some,realTest,decide_eq_true_eq] at t
  have d : (1144972:ℝ)+r.direct+r.grouped+r.other+r.tail+r.photon+5*r.weyl ≤ r.gain :=
    by exact_mod_cast t
  obtain ⟨_,_,_,_,_,hg,hd,hh,hr',ht,hc,hp,hw⟩ :=
    H.real c cm a cx 0 0 northBand r (by rw [realIndex];exact hr)
  have f := mul_le_mul_of_nonneg_left hw hn.1
  have u := mul_le_mul_of_nonneg_right hn.2 (Nat.cast_nonneg (α:=ℝ) r.weyl)
  unfold mix
  linarith only [hg,hd,hh,hr',ht,hc,hp,f,u,d]

theorem westFive (H : Above O G P W) (w : Reserve W) (ha : a ∈ Icc (2675/6037:ℝ) (8/17))
    (hn : n ∈ Icc (0:ℝ) 5) : 0.805891 ≤ mix G P W n a 0 := by
  have v := w.next a ⟨ha.1,ha.2.trans (by norm_num)⟩
  exact le_trans (by norm_num) (reduceFive (Bridge.westG H.west ha halfNorth)
    (H.matter.west a ha 0 halfNorth).1 v (by norm_num) hn.1 hn.2)

theorem eastFive (H : Above O G P W) (w : Reserve W) (ha : a ∈ Icc (8/17:ℝ) (18700/37469))
    (hn : n ∈ Icc (0:ℝ) 5) : 0.296387 ≤ mix G P W n a 0 := by
  have v := w.next a ⟨le_trans (by norm_num) ha.1,ha.2.trans (by norm_num)⟩
  exact le_trans (by norm_num) (reduceFive (Bridge.eastG H.east ha halfNorth)
    (H.matter.east a ha 0 halfNorth).1 v (by norm_num) hn.1 hn.2)

def test270 (i : Matter.Cell) : Bool :=
  decide (8435+i.photon.sum+5*i.neutrino.sum ≤ i.floor ∨
    (3700 ≤ i.old.l ∧ 8435+i.photon.sum+5*80000 ≤ i.floor))
theorem check270 : Complete.ledger270.all test270 = true := by decide +kernel
theorem pricedEnd : KerrCover.spin 3700 < 13/25 := by norm_num [KerrCover.spin]

theorem local270 {i : Matter.Cell} (hi : i ∈ Complete.ledger270)
    (x : a ∈ Icc (KerrCover.L i.old) (KerrCover.R i.old)) (ha : 18700/37469 ≤ a)
    (w : Reserve W) (hn : n ∈ Icc (0:ℝ) 5)
    (g : KerrCover.Estimate i.updated (G a 0)) (p : Matter.Paid i.photon (P a 0))
    (b : Matter.Paid i.neutrino (W a 0)) : 0.008435 ≤ mix G P W n a 0 := by
  have t := List.all_eq_true.mp check270 i hi
  simp only [test270,decide_eq_true_eq] at t
  have q := List.all_eq_true.mp Complete.checks i hi
  rw [Matter.test,decide_eq_true_eq] at q
  have ok : KerrCover.valid i.updated i.floor := ⟨le_rfl,q.2.1.le⟩
  have hg : (i.floor:ℝ)/1000000 ≤ G a 0 := (KerrCover.assembly ok g).2
  have hp := Matter.paid p
  unfold mix
  rcases t with h|⟨l,h⟩
  · have d : (8435:ℝ)+i.photon.sum+5*i.neutrino.sum ≤ i.floor := by exact_mod_cast h
    have v := mul_le_mul_of_nonneg_left (Matter.paid b) hn.1
    have u := mul_le_mul_of_nonneg_right hn.2 (Nat.cast_nonneg (α:=ℝ) i.neutrino.sum)
    linarith only [d,hg,hp,v,u]
  · have d : (8435:ℝ)+i.photon.sum+5*80000 ≤ i.floor := by exact_mod_cast h
    have m := KerrCover.spin_order (by decide : 1000 ≤ 3700) l
    have y := w.next a ⟨le_trans (by norm_num) ha,x.2.trans (m.trans pricedEnd.le)⟩
    have v := weightedTerm y (by norm_num) hn.1 hn.2
    linarith only [d,hg,hp,v]

theorem through270 (H : Above O G P W) (w : Reserve W)
    (ha : a ∈ Icc (18700/37469:ℝ) (1300/1301)) (hn : n ∈ Icc (0:ℝ) 5) :
    0.008435 ≤ mix G P W n a 0 := by
  obtain ⟨i,hi,x⟩ := Complete.locate270 a ha
  obtain ⟨g,p,b⟩ := H.old i hi a x 0 halfNorth
  exact local270 hi x ha.1 w hn g p b

theorem capW (H : Above O G P W) (ha : a ∈ Ico (1300/1301:ℝ) 1) : -0.000565 ≤ W a 0 := by
  obtain ⟨_,_,e,_⟩ := H.cap.2 a ha 0 halfNorth
  have p := Matter.paid e
  rw [CapMatter.charges.2.1] at p
  norm_num at p
  linarith

theorem capFive (H : Above O G P W) (ha : a ∈ Ico (1300/1301:ℝ) 1)
    (hn : n ∈ Icc (0:ℝ) 5) : 0.329111 ≤ mix G P W n a 0 := by
  have g := (Endpoint.cap O G H.cap.1 a ha 0 halfNorth).2.1
  have p := (CapMatter.cap O G P W H.cap a ha 0 halfNorth).1
  have v := weightedTerm (capW H ha) (by norm_num) hn.1 hn.2
  unfold mix
  linarith

theorem highNorth (H : Above O G P W) (w : Reserve W) (ha : a ∈ Ico top 1)
    (hn : n ∈ Icc (0:ℝ) 5) : 0.008435 ≤ mix G P W n a 0 := by
  rcases le_total a Photon.start with h|h
  · exact le_trans (by norm_num) (repairFive H w ⟨ha.1,h⟩ hn)
  rcases le_total a RealSum.start with j|j
  · exact le_trans (by norm_num) (photonFive H ⟨h,j⟩ hn)
  rcases le_total a (2675/6037) with k|k
  · exact le_trans (by norm_num) (realFive H ⟨j,k⟩ hn)
  rcases le_total a (8/17) with l|l
  · exact le_trans (by norm_num) (westFive H w ⟨k,l⟩ hn)
  rcases le_total a (18700/37469) with m|m
  · exact le_trans (by norm_num) (eastFive H w ⟨l,m⟩ hn)
  rcases le_total a (1300/1301) with r|r
  · exact through270 H w ⟨m,r⟩ hn
  · exact le_trans (by norm_num) (capFive H ⟨r,ha.2⟩ hn)

theorem highFive (H : Above O G P W) (w : Reserve W) (ha : a ∈ Ico top 1)
    (hp : pole θ) (hn : n ∈ Icc (0:ℝ) 5) : 0.008435 ≤ mix G P W n a θ := by
  rw [reflectMix H.sg H.sp H.sw hp]
  exact highNorth H w ha hn

theorem highLimit (H : Above O G P W) (B : ℝ) :
    ∀ᶠ x in 𝓝[<] (1:ℝ), ∀ z, pole z → ∀ k ∈ Icc (0:ℝ) 5, B < mix G P W k x z := by
  filter_upwards [HalfOpen.uniformPhoton O G P W H.cap (B+1),
    Ioo_mem_nhdsLT (show (1300/1301:ℝ) < 1 by norm_num)] with x he ha z hz k hk
  rw [reflectMix H.sg H.sp H.sw hz]
  have u : x ∈ Ico (1300/1301:ℝ) 1 := ⟨ha.1.le,ha.2⟩
  have g := (Endpoint.cap O G H.cap.1 x u 0 halfNorth).2.1
  have v := weightedTerm (capW H u) (by norm_num) hk.1 hk.2
  unfold mix
  linarith [he 0 halfNorth]
end
end Polar
