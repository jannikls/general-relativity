import Joint.Costs
noncomputable section
namespace QG.Grid
open MeasureTheory Set Real
set_option linter.concreteInstances false
set_option maxHeartbeats 0
set_option maxRecDepth 100000

def ja (i : ℕ) := 2*i
def jb (i : ℕ) := 4+i

theorem finite_check :
    (List.range 18).all (fun i => check false (ja i)) = true ∧
    (List.range 32).all (fun i => check true (jb i)) = true ∧
    ((List.range 18).map (fun i => low false (ja i))).sum +
    ((List.range 32).map (fun i => low true (jb i))).sum ≤ 62130000 := by decide +kernel

variable [MeasurableSpace Atom] {μ : Measure Atom} {W : ℝ}

def upto (μ : Measure Atom) (W : ℝ) (n : ℕ) :=
  (∑ i ∈ Finset.range (18+n), slice μ W false (ja i)) +
  (∑ i ∈ Finset.range (32+n), slice μ W true (jb i))

theorem low_budget (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a) (hi : Integrable F μ) :
    upto μ W 0 ≤ 6213 := by
  obtain ⟨ha,hb,hc'⟩ := finite_check
  simp only [List.all_eq_true,List.mem_range] at ha hb
  have a := Finset.sum_le_sum (s := Finset.range 18) fun i h =>
    small hc hs hi false (ja i) (ha i (Finset.mem_range.mp h))
  have b := Finset.sum_le_sum (s := Finset.range 32) fun i h =>
    small hc hs hi true (jb i) (hb i (Finset.mem_range.mp h))
  have hh : ∀ (f : ℕ → ℤ) (n : ℕ), ((List.range n).map f).sum = ∑ k ∈ Finset.range n, f k := by
    intro f n
    induction n with
    | zero => simp
    | succ n ih => rw [List.sum_range_succ, ih, Finset.sum_range_succ]
  rw [hh,hh] at hc'
  have he := Int.cast_le (R := ℝ) |>.mpr hc'
  push_cast at he
  have hz := add_le_add a b
  rw [← Finset.sum_div,← Finset.sum_div] at hz
  apply hz.trans
  linarith only [he]
end QG.Grid
