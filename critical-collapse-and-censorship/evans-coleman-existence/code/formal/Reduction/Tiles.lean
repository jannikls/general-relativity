module
public import Reduction.Partial

/-!
Thirty-two refinement disks. A tile can use one Count or a
collection of counts covering all points of its closed rectangle.
-/
@[expose] public section
namespace Reduction

open ModeBounds

def monoTiles : List Band :=
  [⟨29700, 40500, 14060⟩, ⟨40500, 51000, 13831⟩, ⟨51000, 62000, 14214⟩,
   ⟨62000, 73000, 14214⟩, ⟨73000, 83100, 13530⟩]

def dipTiles : List Band :=
  [⟨45640, 58000, 15291⟩, ⟨58000, 70000, 15002⟩, ⟨70000, 82000, 15002⟩,
   ⟨82000, 94000, 15002⟩, ⟨94000, 106000, 15002⟩, ⟨106000, 118000, 15002⟩,
   ⟨118000, 130920, 15747⟩]

def quadTiles : List Band :=
  [⟨40485, 55000, 17080⟩, ⟨55000, 69000, 16645⟩,
   ⟨69000, 83500, 17068⟩, ⟨83500, 98000, 17068⟩]

def highTiles : List Band :=
  [⟨33849, 41220, 11635⟩, ⟨41220, 59330, 20224⟩,
   ⟨59330, 77450, 20233⟩, ⟨77450, 95547, 20213⟩]

def refinements : List (ℕ × Band) :=
  monoTiles.map (Prod.mk 0) ++ dipTiles.map (Prod.mk 1) ++ quadTiles.map (Prod.mk 2) ++
  [108,109,110,111].flatMap (fun l ↦ highTiles.map (Prod.mk l))

def linked (finish : ℕ) : ℕ → List Band → Bool
  | start, [] => decide (start = finish)
  | start, b :: bs => decide (b.lo = start) && linked finish b.hi bs

theorem tile_check : refinements.length = 32 ∧
    refinements.all (fun v ↦ v.2.valid) = true ∧
    linked 83100 29700 monoTiles = true ∧ linked 130920 45640 dipTiles = true ∧
    linked 98000 40485 quadTiles = true ∧ linked 95547 33849 highTiles = true := by
  decide

theorem tile_gap {l : ℕ} {b : Band} (hb : (l,b) ∈ refinements)
    {d : ℝ} (hd : 0 ≤ d) (hu : d ≤ 1.480741)
    {μ z : ℂ} (hre : μ.re ≤ 0) (him : μ.im^2 = (d*b.y)^2)
    (hp : ‖z-μ‖ ≤ d*b.R) {j : ℕ} (hj : 313 ≤ j) :
    56 < ‖(j:ℂ)-z‖ := by
  have hv : b.valid = true := List.all_eq_true.mp tile_check.2.1 (l,b) hb
  obtain ⟨hR,h0,hy,hcase⟩ := disk_envelope hv
  exact shifted_gap hd (hu.trans (by norm_num)) hR h0 (by linarith) hcase hre him hp hj

def TileCount (P : ℕ → ℂ → Prop) (l : ℕ) (b : Band) : Prop :=
  ∃ B : Count, B.known = ∅ ∧ ∀ s, HalfPlane s → s.re ≤ 8.9 →
    (b.lo:ℝ) ≤ 1000*s.im → 1000*s.im ≤ b.hi →
    s ∈ B.region.K ∧ (P l s → B.f s = 0)

def TileCovered (P : ℕ → ℂ → Prop) (l : ℕ) (b : Band) : Prop :=
  ∀ s, HalfPlane s → s.re ≤ 8.9 → (b.lo:ℝ) ≤ 1000*s.im →
    1000*s.im ≤ b.hi → Counted s (P l s)

theorem TileCount.covered {P : ℕ → ℂ → Prop} {l : ℕ} {b : Band}
    (c : TileCount P l b) : TileCovered P l b := by
  obtain ⟨B,h0,h⟩ := c
  exact fun s hs hr hlo hhi ↦ ⟨B,h0,h s hs hr hlo hhi⟩

def Through (P : ℕ → ℂ → Prop) (r : ℂ) (l n : ℕ) : Prop :=
  ∀ s, HalfPlane s → 1000*|s.im| ≤ n → P l s → l = 0 ∧ s = r

theorem chain_count {P : ℕ → ℂ → Prop} {l n m : ℕ} {bs : List Band}
    (chain : linked m n bs = true) (cert : ∀ b ∈ bs, TileCovered P l b)
    {s : ℂ} (hs : HalfPlane s) (hr : s.re ≤ 8.9)
    (hlo : (n:ℝ) < 1000*s.im) (hhi : 1000*s.im ≤ m) : Counted s (P l s) := by
  induction bs generalizing n with
  | nil =>
    simp [linked] at chain
    subst n
    exact False.elim (hlo.not_ge hhi)
  | cons b bs ih =>
    simp only [linked, Bool.and_eq_true, decide_eq_true_eq] at chain
    rcases le_or_gt (1000*s.im) (b.hi:ℝ) with h|h
    · exact cert b List.mem_cons_self s hs hr (by rw [chain.1]; exact hlo.le) h
    exact ih chain.2 (fun t ht ↦ cert t (List.mem_cons_of_mem _ ht)) h

theorem Prior.extend {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l n m : ℕ} {bs : List Band} (base : Through P r l n)
    (chain : linked m n bs = true) (cert : ∀ b ∈ bs, TileCovered P l b) : Through P r l m := by
  intro s hs hi hp
  rcases le_or_gt (1000*|s.im|) (n:ℝ) with h|h
  · exact base s hs h hp
  obtain ⟨z,hz,hp',hre,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hp')
  have hc := chain_count chain cert hz hr.le (by rw [him]; exact h) (by rw [him]; exact hi)
  exact False.elim (hc.excludes hp')

theorem Prior.extend_one {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) {l : ℕ} {b : Band}
    (base : Through P r l b.lo) (cert : TileCovered P l b) : Through P r l b.hi :=
  D.extend (bs := [b]) base (by simp [linked]) (by simpa using cert)

theorem Prior.through_first {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) {l n : ℕ}
    (grid : 2 ≤ l → l < 108 → First P l) (h : (n:ℝ) ≤ 1000*height l) :
    Through P r l n := by
  intro s hs hi
  exact D.first_height grid hs (by linarith)

theorem through_modulus {n k : ℕ} (h : n^2 + 8900^2 ≤ (1000*k)^2)
    {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9) (hi : 1000*|s.im| ≤ n) : ‖s‖ ≤ k := by
  have hx : (n:ℝ)^2 + 8900^2 ≤ (1000*(k:ℝ))^2 := by exact_mod_cast h
  unfold HalfPlane at hs
  have h1 : s.re^2 ≤ (8.9:ℝ)^2 := by nlinarith
  have h2 : (1000*|s.im|)^2 ≤ (n:ℝ)^2 := pow_le_pow_left₀ (by positivity) hi 2
  rw [mul_pow, sq_abs] at h2
  apply le_of_sq_le_sq _ (by positivity)
  rw [Complex.sq_norm, Complex.normSq_apply]
  nlinarith only [h1,h2,hx]

theorem Prior.through35 {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) {l : ℕ}
    (hl : 108 ≤ l) : Through P r l 33849 := by
  intro s hs hi hp
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l s hr) hp)
  have he := through_modulus (k := 35) (by decide) hs hr hi
  exact False.elim (gauge_iff.mp (D.strip.capped l s hs hl (by simpa using he)) hp)

theorem Prior.through47 {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) {l : ℕ}
    (hl : 112 ≤ l) : Through P r l 46149 := by
  intro s hs hi hp
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l s hr) hp)
  have he := through_modulus (k := 47) (by decide) hs hr hi
  have hg : plan[6]'(by decide) ∈ plan := List.getElem_mem _
  exact False.elim (gauge_iff.mp (D.caps _ hg (by decide) l s hs hl he) hp)

/-- A point may use a finer cover of either refinement. At degrees
108 to 111 the extra test is needed only above height 33.849. -/
theorem Prior.refined_height {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hi : |s.im| ≤ 40.485)
    (grid : 2 ≤ l → l < 108 → First P l)
    (mono : l = 0 → 29.70 < |s.im| → TileCovered P 0 monoTiles[0])
    (high : 108 ≤ l → l < 112 → 33.849 < |s.im| → TileCovered P l highTiles[0]) :
    P l s → l = 0 ∧ s = r := by
  by_cases h0 : l = 0
  · subst l
    have hb : Through P r 0 29700 := D.through_first grid (by norm_num [height])
    rcases le_or_gt |s.im| 29.70 with h|h
    · exact hb s hs (by norm_num; linarith)
    have hu : Through P r 0 40500 := D.extend_one hb (mono rfl h)
    exact hu s hs (by norm_num; linarith)
  rcases lt_or_ge l 108 with h108|h108
  · have h : 40.485 ≤ height l := by
      unfold height
      split_ifs <;> norm_num
    exact D.first_height grid hs (hi.trans h)
  rcases lt_or_ge l 112 with h112|h112
  · rcases le_or_gt |s.im| 33.849 with h|h
    · exact D.through35 h108 s hs (by norm_num; linarith)
    have hu : Through P r l 41220 := D.extend_one (D.through35 h108) (high h108 h112 h)
    exact hu s hs (by norm_num; linarith)
  exact D.through47 h112 s hs (by norm_num; linarith)

/-- Only five of the 32 refinement disks are needed after the 106
radiative first rectangles. No angular current assumption is needed. -/
theorem extended_strip {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (D : Prior P r) (axial : AxialReduction A)
    (grid : ∀ l, 2 ≤ l → l < 108 → First P l)
    (mono : TileCovered P 0 monoTiles[0])
    (high : ∀ l, 108 ≤ l → l < 112 → TileCovered P l highTiles[0]) :
    ∀ l s, HalfPlane s → |s.im| ≤ 40.485 → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs hi
  refine ⟨⟨D.refined_height hs hi (grid l) (fun _ _ ↦ mono) (fun a b _ ↦ high l a b),
    ?_⟩, axial_exclusion axial l s hs⟩
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem nonspherical_strip {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : ∀ l, 2 ≤ l → l < 108 → First P l)
    (high : ∀ l, 108 ≤ l → l < 112 → TileCovered P l highTiles[0]) :
    ∀ l s, 1 ≤ l → HalfPlane s → |s.im| ≤ 40.485 → ¬ P l s ∧ ¬ A l s := by
  intro l s hl hs hi
  have he := D.refined_height hs hi (grid l) (by intro h; omega) (fun a b _ ↦ high l a b)
  exact ⟨fun hp ↦ (Nat.ne_of_gt hl) (he hp).1, axial_exclusion axial l s hs⟩

theorem nonspherical_base {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : ∀ l, 2 ≤ l → l < 108 → First P l) :
    ∀ l s, 1 ≤ l → HalfPlane s → |s.im| ≤ 33.849 → ¬ P l s ∧ ¬ A l s := by
  intro l s hl hs hi
  have he := D.refined_height hs (hi.trans (by norm_num)) (grid l)
    (by intro h; omega) (fun _ _ h ↦ False.elim (hi.not_gt h))
  exact ⟨fun hp ↦ (Nat.ne_of_gt hl) (he hp).1, axial_exclusion axial l s hs⟩

theorem Prior.mono_chain {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (tiles : ∀ b ∈ monoTiles, TileCovered P 0 b) : Through P r 0 83100 :=
  D.extend (D.through_first (by omega) (by norm_num [height])) tile_check.2.2.1 tiles

theorem Prior.dip_chain {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (tiles : ∀ b ∈ dipTiles, TileCovered P 1 b) : Through P r 1 130920 :=
  D.extend (D.through_first (by omega) (by norm_num [height])) tile_check.2.2.2.1 tiles

theorem Prior.high_chain {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) {l : ℕ} (hl : 108 ≤ l)
    (tiles : ∀ b ∈ highTiles, TileCovered P l b) : Through P r l 95547 :=
  D.extend (D.through35 hl) tile_check.2.2.2.2.2 tiles

theorem Prior.quad_chain {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (grid : First P 2) (tiles : ∀ b ∈ quadTiles, TileCovered P 2 b) : Through P r 2 98000 := by
  have hb : Through P r 2 40485 := D.through_first (fun _ _ ↦ grid) (by norm_num [height])
  exact D.extend hb tile_check.2.2.2.2.1 tiles

theorem quadrupole_limit : 40 * L 2 < 98 := by
  have hs : (L 2)^2 = 6 := by norm_num [L, Real.sq_sqrt]
  nlinarith

/-- All-frequency quadrupole exclusion needs no higher-degree grids. -/
theorem quadrupole {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : First P 2) (tiles : ∀ b ∈ quadTiles, TileCovered P 2 b) (curr : UniformCurrent P) :
    ∀ s, HalfPlane s → ¬ P 2 s ∧ ¬ A 2 s := by
  have hu := D.quad_chain grid tiles
  intro s hs
  refine ⟨fun hp ↦ ?_, axial_exclusion axial 2 s hs⟩
  rcases le_or_gt (1000*|s.im|) (98000:ℝ) with h|h
  · exact (by decide : (2:ℕ) ≠ 0) (hu s hs (by simpa using h) hp).1
  obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact gauge_iff.mp (D.strip.growth 2 z hr) hp'
  have ht : High 2 z := ⟨le_rfl, by linarith [quadrupole_limit]⟩
  obtain ⟨a,b,c,d⟩ := parameters ht
  exact no_current (curr 2 z hz hr.le le_rfl a b c d hp')

end Reduction
