import Continuum
import Endpoint
open Set KerrCover Matter
namespace CapMatter
open Endpoint (κ capRows)
set_option maxHeartbeats 6000000
set_option maxRecDepth 65536

-- Millionths. Direct sectorals, other m>0, m=0, infinite complements.
def photons : Loss := ⟨205, 495, 847, 8⟩
def neutrinos : Loss := ⟨384, 173, 0, 8⟩

theorem charges : photons.sum = 1555 ∧ neutrinos.sum = 565 ∧
    photons.sum + 3*neutrinos.sum = 3250 := by decide

/-- Remainder means the full photon coefficient after removing one positive band. -/
def Inputs (O G P W : Flux) : Prop :=
  Endpoint.DataOn O G capRows ∧
  ∀ a ∈ Ico (1300/1301:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2), ∃ rest : ℝ,
    Paid photons rest ∧ Paid neutrinos (W a θ) ∧
    (3103:ℝ)/1000000000 ≤ κ a ^2 * (P a θ - rest)

def bonus (i : Row) : ℕ :=
  match i.l with
  | 1030 => 7456
  | 1020 => 13386
  | 1010 => 30418
  | 1000 => 122888
  | _ => 0

def testRow (i : Row) : Bool := decide (
  1000 ≤ i.r ∧ (i.r^2 - 1000000)^2 * bonus i ≤ 16000000000 * 3103 ∧
  7456 ≤ bonus i ∧ 326035 ≤ i.net + Endpoint.credit i ∧
  331371 + photons.sum + neutrinos.sum ≤ i.net + Endpoint.credit i + bonus i ∧
  330241 + photons.sum + 3*neutrinos.sum ≤ i.net + Endpoint.credit i + bonus i)

theorem table : capRows.all testRow = true := by decide
theorem sizes : Complete.ledger270.length + capRows.length = 274 := by decide

theorem photonPrice {a : ℝ} {i : Row} (hi : i ∈ capRows)
    (lo : L i ≤ a) (lt : a < 1) {p r : ℝ}
    (gain : (3103:ℝ)/1000000000 ≤ κ a ^2 * (p-r)) :
    (bonus i:ℝ)/1000000 ≤ p-r := by
  have t := List.all_eq_true.mp table i hi
  simp only [testRow, decide_eq_true_eq] at t
  obtain ⟨hp,hq⟩ := Endpoint.kRange t.1 lo lt
  have h : (((i.r^2 - 1000000 : ℕ):ℝ))^2 * (bonus i:ℝ) ≤ 16000000000 * 3103 := by
    exact_mod_cast t.2.1
  have b : κ a ^2 * ((bonus i:ℝ)/1000000) ≤
      (((i.r^2 - 1000000 : ℕ):ℝ)/4000000)^2 * ((bonus i:ℝ)/1000000) :=
    mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hp.le hq 2) (by positivity)
  apply le_of_mul_le_mul_left _ (pow_pos hp 2)
  linarith only [b,h,gain]

theorem totals (G P W : Flux) (a θ : ℝ) :
    total G P W 1 a θ = G a θ + P a θ + W a θ ∧
    total G P W 3 a θ = G a θ + P a θ + 3*W a θ := by
  obtain ⟨h,i,j,_⟩ := Channels.weights
  simp [total,h,i,j]

theorem row (O G P W : Flux) (d : Inputs O G P W)
    {i : Row} (hi : i ∈ capRows) {a θ : ℝ} (ha : a ∈ Ico (1300/1301:ℝ) 1)
    (hx : a ∈ Icc (L i) (R i)) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0.005901 ≤ P a θ ∧
    0.331371 ≤ total G P W 1 a θ ∧ 0.330241 ≤ total G P W 3 a θ ∧
    0.000111411 + 0.007572 * κ a ^2 ≤ κ a ^2 * total G P W 1 a θ ∧
    0.000111411 + 0.006442 * κ a ^2 ≤ κ a ^2 * total G P W 3 a θ := by
  obtain ⟨r,er,ew,hp⟩ := d.2 a ha θ ht
  obtain ⟨eo,hg⟩ := d.1 i hi a hx ha.2 θ ht
  have ph := photonPrice hi hx.1 ha.2 hp
  have t := List.all_eq_true.mp table i hi
  simp only [testRow, decide_eq_true_eq] at t
  obtain ⟨_,_,u,_,v,w⟩ := t
  have u' : (7456:ℝ) ≤ bonus i := by exact_mod_cast u
  have v' : (331371:ℝ) + photons.sum + neutrinos.sum ≤
      (i.net:ℝ) + Endpoint.credit i + bonus i := by exact_mod_cast v
  have w' : (330241:ℝ) + photons.sum + 3*neutrinos.sum ≤
      (i.net:ℝ) + Endpoint.credit i + bonus i := by exact_mod_cast w
  have pc := List.all_eq_true.mp Endpoint.priced i (List.mem_append_right HalfSpin.entire hi)
  have eg := Endpoint.addCredit pc hx.1 ha.2 eo hg
  have g : ((i.net:ℝ) + Endpoint.credit i)/1000000 ≤ G a θ := by
    simpa only [KerrCover.c, Endpoint.raised, Nat.cast_add] using
      (assembly ((Merger.sound Endpoint.capCheck).2 _ (List.mem_map_of_mem hi)) eg).2
  have on := (Endpoint.cap O G d.1 a ha θ ht).1
  have n : 108308 ≤ Endpoint.nano i :=
    of_decide_eq_true (List.all_eq_true.mp Endpoint.scaledCheck i hi)
  have n' : (108308:ℝ) ≤ Endpoint.nano i := by exact_mod_cast n
  have pr := paid er
  have nw := paid ew
  have pr' := pr
  have nw' := nw
  rw [charges.1] at pr'
  rw [charges.2.1] at nw'
  push_cast at pr' nw'
  have one : 0.007572 ≤ O a θ + r + W a θ := by linarith only [on,pr',nw']
  have three : 0.006442 ≤ O a θ + r + 3*W a θ := by linarith only [on,pr',nw']
  obtain ⟨e1,e3⟩ := totals G P W a θ
  rw [e1,e3]
  refine ⟨?_,?_,?_,?_,?_⟩
  · linarith only [ph,u',pr']
  · linarith only [ph,pr,nw,g,v']
  · linarith only [ph,pr,nw,g,w']
  · linarith only [mul_le_mul_of_nonneg_left one (sq_nonneg (κ a)),hp,hg,n']
  · linarith only [mul_le_mul_of_nonneg_left three (sq_nonneg (κ a)),hp,hg,n']

theorem cap (O G P W : Flux) (d : Inputs O G P W) :
    ∀ a ∈ Ico (1300/1301:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
    0.005901 ≤ P a θ ∧
    0.331371 ≤ total G P W 1 a θ ∧ 0.330241 ≤ total G P W 3 a θ ∧
    0.000111411 + 0.007572 * κ a ^2 ≤ κ a ^2 * total G P W 1 a θ ∧
    0.000111411 + 0.006442 * κ a ^2 ≤ κ a ^2 * total G P W 3 a θ := by
  intro a ha θ ht
  have hx : a ∈ Icc (spin 1040) (spin 1000) := by
    rw [Endpoint.seam,Endpoint.top]
    exact ⟨ha.1,ha.2.le⟩
  obtain ⟨i,hi,h⟩ := cover (Merger.sound Endpoint.baseline).1 (by decide) a hx
  exact row O G P W d hi ha h ht

theorem scaledPhoton (O G P W : Flux) (d : Inputs O G P W) :
    ∀ a ∈ Ico (1300/1301:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
    0.000002455 ≤ κ a ^2 * P a θ := by
  intro a ha θ ht
  obtain ⟨r,ep,_,h⟩ := d.2 a ha θ ht
  have pr := paid ep
  rw [charges.1] at pr
  push_cast at pr
  have k := Endpoint.kRange (r:=1040) (by decide) (Endpoint.seam.le.trans ha.1) ha.2
  have q : κ a ≤ 0.0204 := by norm_num at k; linarith [k.2]
  have z : -0.001555 ≤ r := by linarith
  linarith only [h, mul_le_mul_of_nonneg_left z (sq_nonneg (κ a)),pow_le_pow_left₀ k.1.le q 2]

#print axioms charges
#print axioms table
#print axioms sizes
#print axioms photonPrice
#print axioms totals
#print axioms row
#print axioms cap
#print axioms scaledPhoton
end CapMatter
