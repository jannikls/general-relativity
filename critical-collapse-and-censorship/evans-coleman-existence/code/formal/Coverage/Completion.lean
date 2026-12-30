module
public import Coverage.Composition

/-! Conditional consequences of additional contour counts. These proofs
never insert a proposed tile into the certified ledger. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction
open Contours (reach reach_strict)

abbrev Supplement := ℕ → List Band

def Needed (P : ℕ → ℂ → Prop) (extra : Supplement) : Prop :=
  ∀ l, l < 194 → ∀ b ∈ extra l, TileCovered P l b

def insertBand (b : Band) : List Band → List Band
  | [] => [b]
  | c :: rest => if b.lo ≤ c.lo then b :: c :: rest else c :: insertBand b rest

def ordered : List Band → List Band
  | [] => []
  | b :: rest => insertBand b (ordered rest)

theorem mem_insertBand (a b : Band) (bs : List Band) :
    a ∈ insertBand b bs ↔ a = b ∨ a ∈ bs := by
  induction bs with
  | nil => simp [insertBand]
  | cons c cs ih =>
    rw [insertBand]
    split <;> simp [ih,or_left_comm]

theorem mem_ordered (a : Band) (bs : List Band) : a ∈ ordered bs ↔ a ∈ bs := by
  induction bs with
  | nil => rfl
  | cons b bs ih => rw [ordered,mem_insertBand,ih,List.mem_cons]

def combined (extra : Supplement) (l : ℕ) : List Band :=
  ordered (newTiles l ++ extra l)

def raised (extra : Supplement) (l : ℕ) : ℕ := reach (Charts.anchor l) (combined extra l)

variable {P A : ℕ → ℂ → Prop} {r : ℂ}

theorem additional {extra : Supplement} (D : Prior P r) (T : CertifiedTests P)
    (U : Needed P extra) {l : ℕ} (hl : l < 194) : Through P r l (raised extra l) := by
  intro s hs hi hp
  rcases le_or_gt (1000*|s.im|) (Charts.anchor l:ℝ) with h|h
  · exact Charts.anchored D T.finite.old hl s hs h hp
  apply False.elim
  refine (reach_strict (bs := combined extra l) ?_ h).not_ge hi
  intro b hb
  rw [combined,mem_ordered,List.mem_append] at hb
  rcases hb with ha|ha
  · exact T.finite.outside D hl hs hp b ha
  obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hp')
  by_contra! h
  exact (U l hl b ha z hz hr.le (by rw [him]; exact h.1)
    (by rw [him]; exact h.2)).excludes hp'

def sufficient (extra : Supplement) (l : ℕ) : Bool :=
  parentHit l (raised extra l) || decide (degreeCap ≤ l)

theorem sufficient_spectrum {extra : Supplement} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : CertifiedTests P)
    (U : Needed P extra) {l : ℕ} (h : sufficient extra l = true) :
    ∀ s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro s hs
  refine ⟨⟨?_,?_⟩,axial_exclusion axial l s hs⟩
  · intro hp
    have hu := R.prior_degree D hs hp
    have hl := hu.trans_le (by decide : degreeCap ≤ 194)
    have hh := (Bool.or_eq_true_iff.mp h).resolve_right (fun k ↦ hu.not_ge (of_decide_eq_true k))
    exact additional D T U hl s hs (R.parent_below D hl hh hs hp).le hp
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem sufficient_all {extra : Supplement} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : CertifiedTests P)
    (U : Needed P extra) (h : ∀ i : Fin 194, sufficient extra i.val = true) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l
  rcases lt_or_ge l 194 with hu|hu
  · exact sufficient_spectrum existsMode D axial R T U (h ⟨l,hu⟩)
  apply sufficient_spectrum existsMode D axial R T U
  simp [sufficient,le_trans (by decide : degreeCap ≤ 194) hu]

theorem sufficient_strip {extra : Supplement} {x : ℕ} (existsMode : P 0 r)
    (D : Prior P r) (axial : AxialReduction A) (R : Angular P) (T : CertifiedTests P)
    (U : Needed P extra) (h : ∀ i : Fin 194, x ≤ raised extra i.val ∨ sufficient extra i.val = true) :
    ∀ l s, HalfPlane s → |s.im| ≤ (x:ℝ)/1000 →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs hi
  refine ⟨⟨?_,?_⟩,axial_exclusion axial l s hs⟩
  · intro hp
    have hu := (R.prior_degree D hs hp).trans_le (by decide : degreeCap ≤ 194)
    rcases h ⟨l,hu⟩ with hb|hb
    · have he : (x:ℝ) ≤ raised extra l := by exact_mod_cast hb
      exact additional D T U hu s hs (by linarith) hp
    exact (sufficient_spectrum existsMode D axial R T U hb s hs).1.mp hp
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Coverage
