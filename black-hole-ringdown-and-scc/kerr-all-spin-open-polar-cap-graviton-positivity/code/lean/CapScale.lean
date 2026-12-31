import CapRows
import Mathlib.Tactic.Ring

open Set
namespace Ultra
set_option maxHeartbeats 10000000
set_option maxRecDepth 32768

def cubic (r : Row) : Bool :=
  decide (121188328375000 ≤ r.l ^ 3 * r.axial ∧
          1908512875000 ≤ r.l ^ 3 * r.net)

theorem cubicCheck : rows.all cubic = true := by decide

theorem transport {k l m : ℕ} {a x : ℝ} (h : k ≤ l ^ 3 * m)
    (hl : spin l ≤ a) (hm : units m ≤ x) :
    (k : ℝ) / 1000000000000000 ≤ a ^ 3 * x := by
  have nh : (k : ℝ) ≤ (l : ℝ) ^ 3 * (m : ℝ) := by exact_mod_cast h
  have hn : 0 ≤ spin l := by unfold spin; positivity
  have hu : 0 ≤ units m := by unfold units; positivity
  calc
    _ ≤ (l : ℝ) ^ 3 * (m : ℝ) / 1000000000000000 := by
      exact div_le_div_of_nonneg_right nh (by norm_num)
    _ = spin l ^ 3 * units m := by unfold spin units; ring
    _ ≤ a ^ 3 * x :=
      mul_le_mul (pow_le_pow_left₀ hn hl 3) hm hu (pow_nonneg (hn.trans hl) 3)

theorem scaled (C : ℝ → ℝ → ℝ) (e : Inputs C rows) (p : PoleInputs C rows)
    (a : ℝ) (ha : a ∈ Icc (1/20:ℝ) (1/5)) :
    121188328375000 / 1000000000000000 ≤ a^3 * C a 0 ∧
    ∀ θ ∈ Icc (0:ℝ) (1/4), 1908512875000 / 1000000000000000 ≤ a^3 * C a θ := by
  obtain ⟨r, hr, ho, hx⟩ := covered a ha
  have h := List.all_eq_true.mp cubicCheck r hr
  unfold cubic at h
  obtain ⟨hp, hc⟩ := of_decide_eq_true h
  constructor
  · have hs : ok 4063772 r.axial 1334 r :=
      ⟨ho.1,ho.2.1,ho.2.2.1,le_rfl,ho.2.2.2.2⟩
    exact transport hp hx.1 (atPole (C := C) (a := a) hs (p r hr a hx))
  · intro θ ht
    exact transport hc hx.1 (assembly ho (e r hr a hx θ ht)).2

def Isolated (C : ℝ → ℝ → ℝ) (a : ℝ) (f d : ℕ) : Prop :=
  ∃ gain debit : ℝ, units f ≤ gain ∧ debit ≤ units d ∧ gain - debit ≤ C a 0

theorem isolated (C : ℝ → ℝ → ℝ)
    (p : Isolated C (1/40) 9495290729 2008396404)
    (q : Isolated C (1/100) 144865108205 33467580926) :
    units 7486894325 ≤ C (1/40) 0 ∧ units 111397527279 ≤ C (1/100) 0 := by
  obtain ⟨g,d,hg,hd,h⟩ := p
  obtain ⟨u,v,hu,hv,k⟩ := q
  unfold units at *
  constructor <;> norm_num at * <;> linarith

#print axioms cubicCheck
#print axioms scaled
#print axioms isolated
end Ultra
