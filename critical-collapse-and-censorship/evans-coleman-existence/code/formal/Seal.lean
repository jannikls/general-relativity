module
public import EC
public import Coverage.Global

@[expose] public section
open Metric ModeBounds Reduction
open Contours (Return Tape)
namespace Coverage.Seal

-- Dimensionless units 10^(-79) for shots and the long atlas.
-- The short atlas is measured in units 10^(-21).
structure Errors where
  density : ℝ
  sonicRadius : ℝ
  shot : ℝ
  long : Fin 28 → Fin 2 → ℝ
  short : Fin 28 → Fin 2 → ℝ

def Coordinates (e : Errors) : Prop :=
  |e.density - 17.80264655551128703823443211355137128606| < 1 / 10^38 ∧
  |e.sonicRadius - 0.65394548091315959701876384239318305568| < 1 / 10^38

def Refined (e : Errors) : Prop :=
  Coordinates e ∧
  e.shot ≤ 3 + 1/100000000000 ∧
  ∀ i j, e.long i j ≤ 42 ∧ e.short i j ≤ 5

def Inside (e : Errors) : Prop :=
  Coordinates e ∧ e.shot + 6.99 < 10 ∧ ∀ i j,
    e.long i j + 19999900 < 20000000 ∧ e.short i j + 99994 < 100000

theorem transfer {e : Errors} (h : Refined e) : Inside e := by
  refine ⟨h.1,by linarith [h.2.1], ?_⟩
  intro i j
  obtain ⟨hl,hs⟩ := h.2.2 i j
  constructor <;> linarith

-- The old Tape index has T=2009 and 8 leaves. Use a fresh index.
def repaired (v : Return) : Return :=
  if v.row.id = 6077 then {v with T := 2082, pieces := 12, nodal := false} else v

theorem repairBand (v : Return) : (repaired v).band = v.band := by
  unfold repaired
  split <;> rfl

def old77 : Return :=
  ⟨⟨6077, 0, 1324240, 21460, (640678878483962,712632565280428),
    (582955017406590,661328267678667), (0,0), (0,0)⟩,
    652380, 671860, 2560, 2009, 8, true, true⟩

theorem at77 : (book 0)[21]? = some old77 ∧ old77.passed = true ∧
    (repaired old77).T + 2 + 476 = (repaired old77).m ∧
    (repaired old77).nodal = false ∧ (repaired old77).pieces = 12 ∧
    (repaired old77).ok 0 = true := by
  refine ⟨rfl,rfl,?_,rfl,rfl,?_⟩ <;> decide

-- Only the restricted physical predicate is used in the imported negative strip.
def right (P : ℕ → ℂ → Prop) (l : ℕ) (s : ℂ) := 0 ≤ s.re ∧ P l s

structure Records (P : ℕ → ℂ → Prop) : Prop where
  inherited : Contours.CertifiedTests P
  ordinary : ∀ l, l < 194 → ∀ v ∈ book l, v.passed = true →
    v.row.id ≠ 6077 → Nonempty (Tape P l v)
  replacement : ∀ l, l < 194 → ∀ v ∈ book l, v.passed = true →
    v.row.id = 6077 → Nonempty (Tape P l (repaired v))

variable {P A : ℕ → ℂ → Prop} {r : ℂ}

theorem rebuild (T : Records P) : FiniteTests P ∧ TileCovered P 0 old77.band := by
  have one : ∀ l, l < 194 → ∀ v ∈ book l, v.passed = true → TileCovered P l v.band := by
    intro l hl v hv hp
    by_cases h : v.row.id = 6077
    · obtain ⟨c⟩ := T.replacement l hl v hv hp h
      rw [← repairBand v]
      exact c.covered
    obtain ⟨c⟩ := T.ordinary l hl v hv hp h
    exact c.covered
  refine ⟨⟨T.inherited.finite.old,?_⟩,one 0 (by decide) old77
    (List.mem_of_getElem? at77.1) at77.2.1⟩
  intro l hl b hb
  rcases (tiles_iff hl b).mp hb with h | ⟨v,hv,hp,rfl⟩
  · exact T.inherited.finite.tiles l hl b h
  exact one l hl v hv hp

-- 6022 covers degree 99 right up to the angular cutoff.
-- This route dispenses with the Coverage restricted gauge estimate at 99.
set_option maxHeartbeats 6000000 in
set_option maxRecDepth 8192 in
theorem reach99 : ∀ i : Fin 100, 2 ≤ i.val → hit i.val (ceiling i.val) = true := by
  decide

theorem radiative (D : Prior P r) (old : Contours.Angular P)
    (added : ∀ t ∈ runs, t.Sweep P) (T : FiniteTests P)
    {l : ℕ} (hl : 2 ≤ l) {s : ℂ} (hs : HalfPlane s) : ¬ P l s := by
  intro hp
  have h100 : l < 100 := old.prior_degree D hs hp
  have hu : l < 194 := by omega
  have curr : RationalCurrent P l (cutoff l).1 (cutoff l).2 := by
    apply Charts.reduce_ratio (current_check ⟨l,hu⟩ hl)
    apply Charts.compose_valid (z := Contours.cutoff l) (old.current hl hu)
    intro v hv
    obtain ⟨t,ht,rfl⟩ := List.mem_map.mp hv
    exact accepted (List.all_eq_true.mp weights_check t ht) (added t ht)
  obtain ⟨_,ha,hb,hc⟩ := ratio_meets_iff.mp (reach99 ⟨l,h100⟩ hl)
  have ht := D.rational_cut curr hl ha hb hs hp
  have hq : (0:ℝ) < (cutoff l).2 := by exact_mod_cast hb
  have bound : 1000*|s.im| < (ceiling l:ℝ) := by
    apply (mul_lt_mul_iff_left₀ hq).mp
    nlinarith only [ht,hc]
  exact (by omega : l ≠ 0) (T.throughout D hu s hs bound.le hp).1

theorem dipole (D : Prior P r) (old : Contours.Angular P) (T : FiniteTests P)
    {s : ℂ} (hs : HalfPlane s) : ¬ P 1 s := by
  intro hp
  have hi := (Complex.abs_im_le_norm s).trans (old.modulus D hs hp).le
  have h : 1000*|s.im| ≤ (ceiling 1:ℝ) := by
    rw [terminal_chain.2.2.1]
    change |s.im| ≤ (723:ℝ) at hi
    norm_num
    linarith
  exact Nat.one_ne_zero (T.throughout D (by decide : 1 < 194) s hs h hp).1

-- No interpretation of the mode predicate or of algebraic simplicity is built in.
structure Spherical (P : ℕ → ℂ → Prop) (r : ℂ) : Prop where
  realRoot : r.im = 0
  enclosure : |r.re - 2.810552548827147555808200835860600700151836568628105| ≤ 1 / 10^34
  witness : P 0 r
  box : ∀ z, P 0 z → 0 ≤ z.re → z.re ≤ 5 → |z.im| ≤ 6 → z = r
  strip : ∀ z, P 0 z → 0 ≤ z.re → z.re ≤ 21/20 → |z.im| ≤ 39/5 → False
  energy : ∀ z, P 0 z → 1 < z.re → z.im = 0 ∧ z.re < 5
  tail : ∀ z, P 0 z → 0 ≤ z.re → |z.im| < 39/5

theorem monopole (S : Spherical P r) :
    0 < r.re ∧ ∀ s, 0 ≤ s.re → P 0 s → s = r := by
  have hr : 0 < r.re := by linarith [(abs_le.mp S.enclosure).1]
  obtain ⟨z,_,hu⟩ := EC.halfPlane (P 0) r hr S.witness S.box S.strip S.energy S.tail
  exact ⟨hr,fun s hs hm ↦ (hu s ⟨hs,hm⟩).trans (hu r ⟨hr.le,S.witness⟩).symm⟩

theorem reciprocal (S : Spherical P r) :
    |1/r.re - 0.35580192244308086478778287012629| < 1 / 10^32 := by
  have hr := (monopole S).1
  obtain ⟨a,b⟩ := abs_le.mp S.enclosure
  rw [abs_lt,lt_sub_iff_add_lt,sub_lt_iff_lt_add,lt_div_iff₀ hr,div_lt_iff₀ hr]
  constructor <;> linarith

abbrev V := Fin 3 → ℂ

-- The leading matching vector, adjugate identity and scalar slope stay explicit.
structure Pencil (r : ℂ) where
  M : ℂ → V →L[ℂ] V
  B : ℂ → V →L[ℂ] V
  M' : V →L[ℂ] V
  B' : V →L[ℂ] V
  f : ℂ → ℂ
  d : ℂ
  a : ℂ
  readout : V →L[ℂ] ℂ
  dm : HasDerivAt M M' r
  db : HasDerivAt B B' r
  df : HasDerivAt f d r
  adj : ∀ z x, B z (M z x) = f z • x
  zero : f r = 0
  slope : ‖1-a*d‖ ≤ 1/10
  sonic : ∀ v, M r v = 0 → readout v = 0 → v = 0
  x : V
  nonzero : x ≠ 0
  matchAt : M r x = 0

def Simple (C : Pencil r) : Prop :=
  (∀ v, C.M r v = 0 → ∃! c : ℂ, c • C.x = v) ∧
    ∀ x, x ≠ 0 → C.M r x = 0 → ∀ y, C.M' x + C.M r y ≠ 0

theorem pencil (C : Pencil r) : Simple C := by
  have hd := EC.slopeNonzero C.df (by norm_num : (1:ℝ)/10 < 1) C.slope
  rw [C.df.deriv] at hd
  refine ⟨EC.oneCentre _ _ C.sonic C.nonzero C.matchAt,?_⟩
  intro x hx hk y
  exact EC.pencilSimple C.dm C.db C.df C.adj C.zero hd hx hk y

structure Inputs (P A : ℕ → ℂ → Prop) (r : ℂ) : Prop where
  spherical : Spherical P r
  prior : Prior (right P) r
  axial : AxialReduction (right A)
  angular : Contours.Angular (right P)
  sweeps : ∀ t ∈ runs, t.Sweep (right P)
  records : Records (right P)

def Result (P A : ℕ → ℂ → Prop) (r : ℂ) : Prop :=
  0 < r.re ∧ r.im = 0 ∧
  |r.re - 2.810552548827147555808200835860600700151836568628105| ≤ 1 / 10^34 ∧
  |1/r.re - 0.35580192244308086478778287012629| < 1 / 10^32 ∧
  TileCovered (right P) 0 old77.band ∧
  ∀ l s, 0 ≤ s.re → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s

theorem spectral (I : Inputs P A r) : Result P A r := by
  obtain ⟨hr,hm⟩ := monopole I.spherical
  obtain ⟨T,h77⟩ := rebuild I.records
  refine ⟨hr,I.spherical.realRoot,I.spherical.enclosure,reciprocal I.spherical,h77,?_⟩
  intro l s hs
  have h : HalfPlane s := by unfold HalfPlane; linarith
  refine ⟨⟨?_,?_⟩,fun a ↦ axial_exclusion I.axial l s h ⟨hs,a⟩⟩
  · intro p
    rcases (show l = 0 ∨ l = 1 ∨ 2 ≤ l by omega) with rfl|rfl|hl
    · exact ⟨rfl,hm s hs p⟩
    · exact False.elim (dipole I.prior I.angular T h ⟨hs,p⟩)
    exact False.elim (radiative I.prior I.angular I.sweeps T hl h ⟨hs,p⟩)
  rintro ⟨rfl,rfl⟩
  exact I.spherical.witness

-- X carries the scaled shooting metric. Only the exact fixed point gets the transfer.
theorem master {X : Type*} [MetricSpace X] [CompleteSpace X]
    (F : X → X) (p : X) (e : X → Errors) (P A : X → ℕ → ℂ → Prop) (r : X → ℂ)
    (defect : dist (F p) p ≤ 27/100)
    (lip : ∀ x ∈ closedBall p 3, ∀ y ∈ closedBall p 3,
      dist (F x) (F y) ≤ (1/1000000) * dist x y)
    (chart : ∀ x ∈ closedBall p 3, F x = x → Refined (e x))
    (C : ∀ x, x ∈ closedBall p 3 → F x = x → Pencil (r x))
    (physical : ∀ x ∈ closedBall p 3, F x = x → Inside (e x) → Inputs (P x) (A x) (r x)) :
    (closedRows.length = 617 ∧ openRows = []) ∧
    ∃! x, (x ∈ closedBall p 3 ∧ F x = x) ∧ Inside (e x) ∧ Result (P x) (A x) (r x) ∧
      (∀ h g, Simple (C x h g)) ∧ (∀ y ∈ closedBall p 3, F y = y → y = x) := by
  obtain ⟨x,⟨hx,hf⟩,hu⟩ := EC.radii F p 3 (27/100) (1/1000000) 0
    (by norm_num) defect (by norm_num) (by simpa using lip) (by norm_num)
  have he := transfer (chart x hx hf)
  exact ⟨all_parents_closed,x,⟨⟨hx,hf⟩,he,spectral (physical x hx hf he),
    fun h g ↦ pencil (C x h g),fun y h g ↦ hu y ⟨h,g⟩⟩,fun y hy ↦ hu y hy.1⟩

end Coverage.Seal
#print axioms Coverage.Seal.transfer
#print axioms Coverage.Seal.repairBand
#print axioms Coverage.Seal.at77
#print axioms Coverage.Seal.rebuild
#print axioms Coverage.Seal.reach99
#print axioms Coverage.Seal.radiative
#print axioms Coverage.Seal.dipole
#print axioms Coverage.Seal.monopole
#print axioms Coverage.Seal.reciprocal
#print axioms Coverage.Seal.pencil
#print axioms Coverage.Seal.spectral
#print axioms Coverage.Seal.master
