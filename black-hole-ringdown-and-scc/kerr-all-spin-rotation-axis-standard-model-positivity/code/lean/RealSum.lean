import Bridge
import AdaptiveBounds
open Set FiniteSpin
namespace RealSum
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
abbrev Field := Bridge.Field

structure Ledger where
  gain : ℕ
  direct : ℕ
  grouped : ℕ
  other : ℕ
  tail : ℕ
  photon : ℕ
  weyl : ℕ
  one : ℕ
  three : ℕ

structure Cell where
  lo : ℕ
  hi : ℕ
  bands : List Ledger

def ok (u v : ℕ) (r : Ledger) : Bool :=
  decide (u ≤ r.one ∧ v ≤ r.three ∧
   r.one + r.direct + r.grouped + r.other + r.tail + r.photon + r.weyl = r.gain ∧
   r.three + r.direct + r.grouped + r.other + r.tail + r.photon + 3*r.weyl = r.gain)

def chain (u v stop : ℕ) : ℕ → List Cell → Bool
  | start, [] => decide (start = stop)
  | start, c :: t =>
    decide (2000000 ≤ c.lo ∧ c.lo < c.hi ∧ c.hi = start ∧ c.bands.length = 4)
      && c.bands.all (ok u v) && chain u v stop c.lo t

def region (j : Fin 256) : Fin 4 :=
  if j.val < 56 then 3 else if j.val < 108 then 2 else if j.val < 160 then 1 else 0

def Components (r : Ledger) (g p w : ℝ) : Prop :=
  ∃ F D H R T : ℝ, (r.gain:ℝ) ≤ F ∧ D ≤ r.direct ∧ H ≤ r.grouped ∧ R ≤ r.other ∧
    T ≤ r.tail ∧ F-D-H-R-T ≤ 1000000*g ∧
    -(r.photon:ℝ) ≤ 1000000*p ∧ -(r.weyl:ℝ) ≤ 1000000*w

def Inputs (G P W : Field) (s : List Cell) : Prop :=
  ∀ c ∈ s, ∀ x ∈ Icc (spin c.hi) (spin c.lo), ∀ j : Fin 256,
    ∀ θ ∈ Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512),
    ∀ r, c.bands[(region j).val]? = some r → Components r (G x θ) (P x θ) (W x θ)

theorem weighted {r : Ledger} {u v : ℕ} {g p w : ℝ}
    (hv : ok u v r = true) (h : Components r g p w) :
    (u:ℝ)/1000000 ≤ g+p+w ∧ (v:ℝ)/1000000 ≤ g+p+3*w := by
  simp only [ok,decide_eq_true_eq] at hv
  obtain ⟨hu,hv,ha,hb⟩ := hv
  have U : (u:ℝ) ≤ r.one := by exact_mod_cast hu
  have V : (v:ℝ) ≤ r.three := by exact_mod_cast hv
  have A : (r.one:ℝ)+r.direct+r.grouped+r.other+r.tail+r.photon+r.weyl = r.gain := by
    exact_mod_cast ha
  have B : (r.three:ℝ)+r.direct+r.grouped+r.other+r.tail+r.photon+3*r.weyl = r.gain := by
    exact_mod_cast hb
  obtain ⟨F,D,H,R,T,hF,hD,hH,hR,hT,hg,hp,hw⟩ := h
  constructor <;> linarith

theorem locate {s : List Cell} {u v a b : ℕ} (h : chain u v b a s = true)
    (ne : s ≠ []) (x : ℝ) (hx : x ∈ Icc (spin a) (spin b)) :
    ∃ c ∈ s, x ∈ Icc (spin c.hi) (spin c.lo) ∧ c.bands.length = 4 ∧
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
    (u:ℝ)/1000000 ≤ G x θ + P x θ + W x θ ∧
    (v:ℝ)/1000000 ≤ G x θ + P x θ + 3*W x θ := by
  obtain ⟨c,cm,cx,n,hv⟩ := locate h ne x hx
  rw [← Window.latitude] at ht
  obtain ⟨j,hj⟩ := mem_iUnion.mp ht
  have hz : (region j).val < c.bands.length := by rw [n]; exact (region j).isLt
  have hk := List.all_eq_true.mp hv _ (List.getElem_mem hz)
  exact weighted hk (input c cm x cx j θ hj _ (List.getElem?_eq_getElem hz))

def Symmetric (F : Field) : Prop := ∀ x θ, F x (Real.pi - θ) = F x θ

theorem reflect {G P W : Field} (g : Symmetric G) (p : Symmetric P) (w : Symmetric W)
    {a : ℝ} (h : Bridge.FromSpin G P W a)
    (x : ℝ) (hx : x ∈ Ico a 1) (θ : ℝ) (ht : θ ∈ Icc 0 Real.pi) :
    Bridge.Bounds G P W x θ := by
  rcases le_total θ (Real.pi/2) with t|t
  · exact h x hx θ ⟨ht.1,t⟩
  · have m := h x hx (Real.pi-θ) ⟨sub_nonneg.mpr ht.2,by linarith⟩
    unfold Bridge.Bounds at *
    rwa [g x θ,p x θ,w x θ] at m

theorem totals {p w : ℝ} (hp : 0 ≤ p) (hw : 0 ≤ w) :
    p+w ≤ p+3*w ∧ 0 ≤ p+w := by constructor <;> linarith

theorem windows :
    (∀ i : Fin 8, 168 ≤ 168+10*i.val ∧ 168+10*i.val ≤ 238) ∧
    (∀ i : Fin 4, 250 ≤ 250+10*i.val ∧ 250+10*i.val ≤ 280) := by decide
theorem panelMap :
    (∀ j : Fin 256, (region j = 0 ↔ 160 ≤ j.val) ∧
     (region j = 1 ↔ 108 ≤ j.val ∧ j.val < 160) ∧
     (region j = 2 ↔ 56 ≤ j.val ∧ j.val < 108) ∧
     (region j = 3 ↔ j.val < 56)) := by
  intro j
  unfold region
  split_ifs <;> simp <;> omega
end RealSum
#print axioms RealSum.weighted
#print axioms RealSum.locate
#print axioms RealSum.closed
#print axioms RealSum.reflect
#print axioms RealSum.panelMap
