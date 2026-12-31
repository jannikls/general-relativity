import RealCover
open Set FiniteSpin
namespace Photon
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
abbrev Field := Bridge.Field

noncomputable def bonus : ℝ := 1 / 10^32

-- X2 is exp(2X), t is the magnitude of the signed transmission.
theorem srTransmission {X2 t : ℝ} (ht : 0 < t) (hx : X2 ≤ 85/100)
    (hu : 1-X2*(1+t) ≤ 10^24*t) : 1/10^26 ≤ t := by
  nlinarith [mul_le_mul_of_nonneg_right hx ht.le]

theorem srWeight {jac ang freq tr : ℝ} (a : 1/50 ≤ jac) (b : 1/2 ≤ ang)
    (c : 1/4 ≤ freq) (d : 1/10^26 ≤ tr) :
    bonus ≤ (1/100)*jac*ang*freq*tr := by
  have ha := mul_le_mul_of_nonneg_left a (by norm_num : (0:ℝ) ≤ 1/100)
  have hb := mul_le_mul ha b (by norm_num) (by linarith)
  have hc := mul_le_mul hb c (by norm_num) (by linarith)
  have hd := mul_le_mul hc d (by norm_num) (by linarith)
  exact le_trans (by norm_num [bonus]) hd

structure Row where
  basic : ℕ
  high : ℕ
  cost : ℕ
  ordinary : ℕ
  photon : ℕ
  weyl : ℕ
  one : ℕ
  three : ℕ

structure Cell where
  lo : ℕ
  hi : ℕ
  bands : List Row

def ok (u v : ℕ) (r : Row) : Bool :=
  decide (u ≤ r.one ∧ v ≤ r.three ∧
   r.one + r.cost + r.photon + r.weyl = r.basic + r.high + r.ordinary ∧
   r.three + r.cost + r.photon + 3*r.weyl = r.basic + r.high + r.ordinary)

def chain (u v stop : ℕ) : ℕ → List Cell → Bool
  | start, [] => decide (start = stop)
  | start, c :: t =>
    decide (2000000 ≤ c.lo ∧ c.lo < c.hi ∧ c.hi = start ∧ c.bands.length = 5)
      && c.bands.all (ok u v) && chain u v stop c.lo t

def region (j : Fin 256) : Fin 5 :=
  if j.val < 56 then 3 else if j.val < 108 then 2 else if j.val < 160 then 1
  else if j.val < 224 then 0 else 4

-- The graviton minimum is taken on the paired difference.
def Components (r : Row) (g p w : ℝ) : Prop :=
  (r.basic:ℝ)+r.high-r.cost ≤ 1000000*g ∧
  (∃ o sr loss : ℝ, (r.ordinary:ℝ) ≤ 1000000*o ∧ bonus ≤ sr ∧
     1000000*loss ≤ r.photon ∧ o+sr-loss ≤ p) ∧
  -(r.weyl:ℝ) ≤ 1000000*w

def Inputs (G P W : Field) (s : List Cell) : Prop :=
  ∀ c ∈ s, ∀ x ∈ Icc (spin c.hi) (spin c.lo), ∀ j : Fin 256,
    ∀ θ ∈ Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512),
    ∀ r, c.bands[(region j).val]? = some r → Components r (G x θ) (P x θ) (W x θ)

theorem weighted {r : Row} {u v : ℕ} {g p w : ℝ}
    (hv : ok u v r = true) (h : Components r g p w) :
    (u:ℝ)/1000000 + bonus ≤ g+p+w ∧ (v:ℝ)/1000000 + bonus ≤ g+p+3*w := by
  simp only [ok,decide_eq_true_eq] at hv
  obtain ⟨hu,hv,ha,hb⟩ := hv
  have U : (u:ℝ) ≤ r.one := by exact_mod_cast hu
  have V : (v:ℝ) ≤ r.three := by exact_mod_cast hv
  have A : (r.one:ℝ)+r.cost+r.photon+r.weyl = r.basic + r.high + r.ordinary := by
    exact_mod_cast ha
  have B : (r.three:ℝ)+r.cost+r.photon+3*r.weyl = r.basic + r.high + r.ordinary := by
    exact_mod_cast hb
  obtain ⟨hg,⟨o,s,l,ho,hs,hl,hp⟩,hw⟩ := h
  constructor <;> linarith

theorem locate {s : List Cell} {u v a b : ℕ} (h : chain u v b a s = true)
    (ne : s ≠ []) (x : ℝ) (hx : x ∈ Icc (spin a) (spin b)) :
    ∃ c ∈ s, x ∈ Icc (spin c.hi) (spin c.lo) ∧ c.bands.length = 5 ∧
      c.bands.all (ok u v) = true := by
  induction s generalizing a with
  | nil => contradiction
  | cons c t ih =>
    simp only [chain,Bool.and_eq_true,decide_eq_true_eq] at h
    obtain ⟨⟨⟨_,_,he,n⟩,hv⟩,hi⟩ := h
    subst a
    rcases le_or_gt x (spin c.lo) with hu|hu
    · exact ⟨c,by simp,⟨hx.1,hu⟩,n,hv⟩
    · have nt : t ≠ [] := by
        intro ht
        subst t
        simp only [chain,decide_eq_true_eq] at hi
        exact (not_le_of_gt hu) (by rw [hi]; exact hx.2)
      obtain ⟨i,hm,hh⟩ := ih hi nt ⟨hu.le,hx.2⟩
      exact ⟨i,List.mem_cons_of_mem _ hm,hh⟩

theorem closed {G P W : Field} {s : List Cell} {u v a b : ℕ}
    (h : chain u v b a s = true) (ne : s ≠ []) (input : Inputs G P W s)
    (x : ℝ) (hx : x ∈ Icc (spin a) (spin b)) (θ : ℝ) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    (u:ℝ)/1000000 + bonus ≤ G x θ + P x θ + W x θ ∧
    (v:ℝ)/1000000 + bonus ≤ G x θ + P x θ + 3*W x θ := by
  obtain ⟨c,cm,cx,n,hv⟩ := locate h ne x hx
  rw [← Window.latitude] at ht
  obtain ⟨j,hj⟩ := mem_iUnion.mp ht
  have hz : (region j).val < c.bands.length := by rw [n]; exact (region j).isLt
  have hk := List.all_eq_true.mp hv _ (List.getElem_mem hz)
  exact weighted hk (input c cm x cx j θ hj _ (List.getElem?_eq_getElem hz))

theorem panelMap :
    (∀ j : Fin 256, (region j = 0 ↔ 160 ≤ j.val ∧ j.val < 224) ∧
     (region j = 1 ↔ 108 ≤ j.val ∧ j.val < 160) ∧
     (region j = 2 ↔ 56 ≤ j.val ∧ j.val < 108) ∧
     (region j = 3 ↔ j.val < 56) ∧ (region j = 4 ↔ 224 ≤ j.val)) := by
  intro j
  unfold region
  split_ifs <;> simp <;> omega
end Photon
#print axioms Photon.srTransmission
#print axioms Photon.srWeight
#print axioms Photon.weighted
#print axioms Photon.locate
#print axioms Photon.closed
#print axioms Photon.panelMap
