import PhotonReserve
import Chord
open Set FiniteSpin
namespace Repair
set_option maxHeartbeats 1500000
abbrev Field := Bridge.Field
structure Row where
  basic : ℕ
  added : ℕ
  debit : ℕ
  photon : ℕ
  weyl : ℕ
deriving DecidableEq

def ok (u v : ℕ) (r : Row) : Bool :=
  decide (u+r.debit+r.photon+r.weyl ≤ r.basic+r.added ∧
          v+r.debit+r.photon+3*r.weyl ≤ r.basic+r.added)

structure Cell where
  lo : ℕ
  hi : ℕ
  panels : List Row

def chain (last : ℕ) : ℕ → List Cell → Bool
  | start, [] => decide (start = last)
  | start, c :: t =>
    decide (2000000 ≤ c.lo ∧ c.lo < c.hi ∧ c.hi = start) && chain last c.lo t

def ready (u v : ℕ) (c : Cell) : Prop :=
  c.panels.length = 256 ∧ c.panels.all (ok u v) = true

noncomputable def segment (c : Cell) := Icc (spin c.hi) (spin c.lo)
noncomputable def panel (j : Fin 256) :=
  Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512)

def Budget (r : Row) (g p w : ℝ) : Prop :=
  (r.basic:ℝ)+r.added-r.debit ≤ 1000000*g ∧
  -(r.photon:ℝ) ≤ 1000000*p ∧ -(r.weyl:ℝ) ≤ 1000000*w

def Inputs (G P W : Field) (s : List Cell) : Prop :=
  ∀ c ∈ s, ∀ x ∈ segment c, ∀ j : Fin 256, ∀ θ ∈ panel j, ∀ r,
    c.panels[j.val]? = some r → Budget r (G x θ) (P x θ) (W x θ)

theorem weighted {r : Row} {u v : ℕ} {g p w : ℝ}
    (hv : ok u v r = true) (h : Budget r g p w) :
    (u:ℝ)/1000000 ≤ g+p+w ∧ (v:ℝ)/1000000 ≤ g+p+3*w := by
  simp only [ok,decide_eq_true_eq] at hv
  have a : (u:ℝ)+r.debit+r.photon+r.weyl ≤ r.basic+r.added := by exact_mod_cast hv.1
  have b : (v:ℝ)+r.debit+r.photon+3*r.weyl ≤ r.basic+r.added := by exact_mod_cast hv.2
  obtain ⟨hg,hp,hw⟩ := h
  constructor <;> linarith

theorem between {a g p w n : ℝ} (one : a ≤ g+p+w) (three : a ≤ g+p+3*w)
    (lo : 1 ≤ n) (hi : n ≤ 3) : a ≤ g+p+n*w := by
  rcases le_total w 0 with h|h
  · nlinarith
  · nlinarith

theorem reprice {b h d d' p w u v : ℕ} (a : d' ≤ d)
    (r : ok u v ⟨b,h,d,p,w⟩ = true) : ok u v ⟨b,h,d',p,w⟩ = true := by
  simp only [ok,decide_eq_true_eq] at *
  omega

theorem discard {b h d p w u v : ℕ}
    (r : ok u v ⟨b,0,d,p,w⟩ = true) : ok u v ⟨b,h,d,p,w⟩ = true := by
  simp only [ok,decide_eq_true_eq] at *
  omega

theorem bonusFree {r : Row} {g p w t : ℝ}
    (b : Budget r g p w) (a : 0 ≤ t) : Budget r g (p+t) w :=
  ⟨b.1,by linarith [b.2.1],b.2.2⟩

theorem oneFromThree {r : Row} {u v : ℕ}
    (a : u ≤ v+2*r.weyl)
    (b : v+r.debit+r.photon+3*r.weyl ≤ r.basic+r.added) : ok u v r = true := by
  simp only [ok,decide_eq_true_eq]
  omega

theorem reflected {x : ℝ} (h : x ∈ Icc (Real.pi/2) Real.pi) :
    Real.pi-x ∈ Icc 0 (Real.pi/2) := ⟨sub_nonneg.mpr h.2,by linarith [h.1]⟩

theorem latitude : (⋃ j : Fin 256, panel j) = Icc 0 (Real.pi/2) := Window.latitude

theorem equator : Real.pi/2 ∈ panel 255 := by
  change Real.pi/2 ∈ Icc (((255:ℕ):ℝ)*Real.pi/512) ((((255:ℕ):ℝ)+1)*Real.pi/512)
  constructor <;> push_cast <;> linarith [Real.pi_pos]

theorem pole : (0:ℝ) ∈ panel 0 := by
  simp [panel]
  positivity

theorem shared (j : Fin 255) :
    (((j.val:ℝ)+1)*Real.pi/512) ∈ panel j.castSucc ∩ panel j.succ := by
  simp only [panel,mem_inter_iff,mem_Icc,Fin.val_castSucc,Fin.val_succ,Nat.cast_add,Nat.cast_one]
  constructor <;> constructor <;> linarith [Real.pi_pos]

theorem panelExists {θ : ℝ} (t : θ ∈ Icc 0 (Real.pi/2)) :
    ∃ j : Fin 256, θ ∈ panel j := mem_iUnion.mp (latitude.symm ▸ t : θ ∈ ⋃ j, panel j)

theorem rowExists {u v : ℕ} {c : Cell} (valid : ready u v c) (j : Fin 256) :
    ∃ r, c.panels[j.val]? = some r ∧ ok u v r = true := by
  have h : j.val < c.panels.length := by rw [valid.1]; exact j.isLt
  exact ⟨_,List.getElem?_eq_getElem h,List.all_eq_true.mp valid.2 _ (List.getElem_mem h)⟩

theorem locate {s : List Cell} {a b : ℕ} (h : chain b a s = true)
    (ne : s ≠ []) (x : ℝ) (hx : x ∈ Icc (spin a) (spin b)) :
    ∃ c ∈ s, x ∈ segment c := by
  induction s generalizing a with
  | nil => contradiction
  | cons c t ih =>
    simp only [chain,Bool.and_eq_true,decide_eq_true_eq] at h
    obtain ⟨⟨_,_,he⟩,hi⟩ := h
    subst a
    rcases le_or_gt x (spin c.lo) with hu|hu
    · exact ⟨c,by simp,hx.1,hu⟩
    · have nt : t ≠ [] := by
        intro ht
        subst t
        simp only [chain,decide_eq_true_eq] at hi
        exact (not_le_of_gt hu) (by rw [hi]; exact hx.2)
      obtain ⟨i,hm,hh⟩ := ih hi nt ⟨hu.le,hx.2⟩
      exact ⟨i,List.mem_cons_of_mem _ hm,hh⟩

variable {G P W : Field} {s : List Cell} {a b u v : ℕ}

theorem north (h : chain b a s = true) (ne : s ≠ [])
    (valid : ∀ c ∈ s, ready u v c) (i : Inputs G P W s)
    {x θ : ℝ} (hx : x ∈ Icc (spin a) (spin b)) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    (u:ℝ)/1000000 ≤ G x θ + P x θ + W x θ ∧ (v:ℝ)/1000000 ≤ G x θ + P x θ + 3*W x θ := by
  obtain ⟨c,cm,cx⟩ := locate h ne x hx
  obtain ⟨j,hj⟩ := panelExists ht
  obtain ⟨r,hr,pass⟩ := rowExists (valid c cm) j
  exact weighted pass (i c cm x cx j θ hj r hr)

theorem reflect (h : chain b a s = true) (ne : s ≠ [])
    (valid : ∀ c ∈ s, ready u v c) (i : Inputs G P W s)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W)
    {x θ : ℝ} (hx : x ∈ Icc (spin a) (spin b)) (ht : θ ∈ Icc 0 Real.pi) :
    (u:ℝ)/1000000 ≤ G x θ + P x θ + W x θ ∧ (v:ℝ)/1000000 ≤ G x θ + P x θ + 3*W x θ := by
  rcases le_total θ (Real.pi/2) with t|t
  · exact north h ne valid i hx ⟨ht.1,t⟩
  · have q := north h ne valid i hx (reflected ⟨t,ht.2⟩)
    rwa [sg x θ,sp x θ,sw x θ] at q

end Repair
#print axioms Repair.reflect
