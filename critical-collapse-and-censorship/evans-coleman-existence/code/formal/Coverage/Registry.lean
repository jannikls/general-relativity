module
public import Coverage.Charges
public import Coverage.Limits
public import Coverage.Counts

/-! Every member of the return book has a positive physical piece count,
an analytic tape under the certificate premise, a budget and matching
coefficient records. Match the lists before using any per-chart bound. -/
@[expose] public section
namespace Coverage
open Contours (Return Tape)

theorem zip_left {α β : Type*} {xs : List α} {ys : List β} (hl : xs.length = ys.length)
    {x : α} (h : x ∈ xs) : ∃ y, (x,y) ∈ xs.zip ys := by
  induction xs generalizing ys with
  | nil => simp at h
  | cons a xs ih =>
    cases ys with
    | nil => simp at hl
    | cons b ys =>
      rcases List.mem_cons.mp h with rfl|hs
      · exact ⟨b,by simp⟩
      obtain ⟨y,hy⟩ := ih (ys := ys) (by simpa using hl) hs
      exact ⟨y,List.mem_cons_of_mem _ hy⟩

variable {l : ℕ} {v : Return}

theorem book_mem (hl : l < 194) (hv : v ∈ book l) : v ∈ returned :=
  List.mem_flatten.mpr ⟨_,List.mem_map.mpr ⟨l,List.mem_range.mpr hl,rfl⟩,hv⟩

theorem report_exists (hv : v ∈ returned) :
    ∃ r, report v.row.id = some r ∧ r.good v = true := by
  have ht := List.all_eq_true.mp reports_check.1 v hv
  cases h : report v.row.id with
  | none => simp [reported,h] at ht
  | some p => exact ⟨p,rfl,by simpa [reported,h] using ht⟩

theorem all_passed (hl : l < 194) (hv : v ∈ book l) : v.passed = true := by
  obtain ⟨p,_,hp⟩ := report_exists (book_mem hl hv)
  have he := (entry_checked hl hv).1
  simp only [Return.ok,Bool.and_eq_true,decide_eq_true_eq] at he
  apply he.2.2.2.2.mpr
  simp only [Report.good,Reading.good,Bool.and_eq_true,decide_eq_true_eq] at hp
  rw [hp.1.2.2.2]
  exact lt_of_lt_of_le (by decide : 0 < 4) hp.1.1.1.1.1.1.2.2.1

theorem book_tape {P : ℕ → ℂ → Prop} (T : CertifiedTests P)
    (hl : l < 194) (hv : v ∈ book l) : Nonempty (Tape P l v) :=
  T.material l hl v hv (all_passed hl hv) (entry_checked hl hv).1 (entry_checked hl hv).2

theorem chart_registered (hv : v ∈ returned) {g : Chart} (hg : g ∈ charts v.row.id) :
    g.valid v.m (precision v.row.id) = true ∧
    (∃ p a, budget v.row.id = some p ∧ (g,a) ∈ (charts v.row.id).zip p.caps ∧
      a.valid (dimension v.row.l) g = true) ∧
    (∃ q, (g,q) ∈ (charts v.row.id).zip (charges v.row.id) ∧ hasCharge (g,q) = true) := by
  refine ⟨recorded_chart hv hg,?_,?_⟩
  · obtain ⟨p,hp,hc⟩ := recorded_budget hv
    simp only [Budget.valid,Bool.and_eq_true,decide_eq_true_eq] at hc
    obtain ⟨a,ha⟩ := zip_left hc.1.1.1.2.1.symm hg
    exact ⟨p,a,hp,ha,List.all_eq_true.mp hc.1.1.2 _ ha⟩
  have h := List.all_eq_true.mp charges_check.1 v hv
  simp only [chargeStatus,Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨q,hq⟩ := zip_left h.1 hg
  exact ⟨q,hq,List.all_eq_true.mp h.2 _ hq⟩

theorem chart_growth (hv : v ∈ returned) {g : Chart} (hg : g ∈ charts v.row.id)
    (hp : 2 ≤ g.p) :
    ∃ q : Charge, (g,some q) ∈ (charts v.row.id).zip (charges v.row.id) ∧
      ∀ x y : ℝ, x ≤ q.rateNum/(q.rateDen:ℝ) → y ≤ q.ratioNum/(q.ratioDen:ℝ) →
        y * Real.exp x ≤ (2:ℝ)^g.b := by
  obtain ⟨q,hq,h⟩ := (chart_registered hv hg).2.2
  cases q with
  | none =>
    simp [hasCharge] at h
    omega
  | some q => exact ⟨q,hq,fun _ _ hx hy ↦ recorded_growth hv hq hx hy⟩

end Coverage
