import KdsAll
open KdsAll KdsAll.Charts KdsAll.Geometry KdsAll.Right
open MeasureTheory Filter Topology Set
noncomputable section
namespace TestExample
set_option maxHeartbeats 1500000

-- Identical real and imaginary components on [-1/2,1/2], extended by zero as form tests.
def test : Test where
  l := -1/2
  r := 1/2
  s u := Real.sqrt 15 / 4 * (1-4*u^2)
  t u := -2*Real.sqrt 15*u
  hl := by norm_num
  hr := by norm_num
  hlr := by norm_num
  ds := by
    intro u _
    convert ((((hasDerivAt_id' u).pow 2).const_mul 4).const_sub 1).const_mul
      (Real.sqrt 15 / 4) using 1
    norm_num
    ring
  dt := by fun_prop
  left := by norm_num
  right := by norm_num

def prim (u : ℝ) := 15/16 * (u - 8/3*u^3 + 16/5*u^5)

theorem half_mass : mass test = 1/2 := by
  have der (u : ℝ) : HasDerivAt prim ((test.s u)^2) u := by
    have hu := hasDerivAt_id' u
    convert ((hu.sub ((hu.pow 3).const_mul (8/3))).add ((hu.pow 5).const_mul (16/5))).const_mul
      (15/16) using 1 <;> try rfl
    norm_num [test, mul_pow, div_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 15)]
    ring
  have h : IntervalIntegrable (fun u => (test.s u)^2) volume test.l test.r := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le test.hlr]
    exact test.cs.pow 2
  rw [mass, intervalIntegral.integral_eq_sub_of_hasDerivAt (f := prim) (fun u _ => der u) h]
  norm_num [prim,test]

def val (m z α : ℝ) := 2 * Charts.energy test m z α
def linD (m α u : ℝ) := -2*(1+α)*(m+2*u)/g α u*(test.s u)^2
def quadD (α u : ℝ) := p u/g α u*(test.s u)^2
def k1 (m α : ℝ) := 2 * ∫ u in test.l..test.r, linD m α u
def k2 (α : ℝ) := 2 * ∫ u in test.l..test.r, quadD α u

theorem admissible (m z α : ℝ) : ClosedValue m z α (val m z α) := by
  refine ⟨fun _ => test, fun _ => test, ?_, ?_⟩
  · have eq : mass test + mass test = 1 := by rw [half_mass]; norm_num
    simp only [eq]
    exact tendsto_const_nhds
  · rw [val, two_mul]
    exact tendsto_const_nhds

theorem pencil_test {x c : ℝ} (t : Triangle x c) (m Ω : ℝ) :
    val m (a x c*Ω) (α x c) =
    angular x c (val m 0 (α x c)) (k1 m (α x c)) (k2 (α x c)) 1 Ω := by
  let z := a x c*Ω
  let A := α x c
  have ha : 0 ≤ A := t.α_nn
  have hn (u : ℝ) : g A u ≠ 0 := by unfold g; positivity
  have hn' : ∀ x ∈ uIcc (-1 / 2 : ℝ) (1 / 2), 1 + A * x ^ 2 ≠ 0 := fun x _ => hn x
  have li : IntervalIntegrable (linD m A) volume test.l test.r := by
    apply ContinuousOn.intervalIntegrable
    unfold linD g
    dsimp [test]
    fun_prop (disch := assumption)
  have qi : IntervalIntegrable (quadD A) volume test.l test.r := by
    apply ContinuousOn.intervalIntegrable
    unfold quadD p g
    dsimp [test]
    fun_prop (disch := assumption)
  have eq : Charts.energy test m z A = Charts.energy test m 0 A +
      z * (∫ u in test.l..test.r, linD m A u) + z^2 * (∫ u in test.l..test.r, quadD A u) := by
    unfold Charts.energy
    rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
        ← intervalIntegral.integral_add (density_integrable test m 0 A ha) (li.const_mul z),
        ← intervalIntegral.integral_add ((density_integrable test m 0 A ha).add (li.const_mul z))
          (qi.const_mul (z^2))]
    apply intervalIntegral.integral_congr
    intro u hu
    rw [uIcc_of_le test.hlr] at hu
    simp only [density, linD, quadD]
    rw [← pencil_physical ha (test.inside u hu) m z, pencil_coefficients ha]
    ring
  unfold angular val k1 k2
  rw [eq, ← t.a_sq]
  unfold z A
  ring

def mid (x c : ℝ) := βMinus x c+βPlus x c

theorem inhabited_window {x c : ℝ} (t : Triangle x c) (hx : 0 < x) :
    Window x c (mid x c) 2 := by
  have e := (t.β_order hx).2
  refine ⟨t,hx,by norm_num,?_,?_⟩ <;> unfold mid <;> linarith

theorem specialization {x c τ : ℝ} (t : Triangle x c) (hx : 0 < x) (ht : 0 < τ) (ht' : τ ≤ 1) :
    let ω := τ*mid x c
    let m := τ*2
    let L := angular x c (val 2 0 (α x c)) (k1 2 (α x c)) (k2 (α x c)) τ ω
    let b := n x c*L+Z x c+1
    ∃ k, Allowed (o x c ω m) (Z x c) (U x c ω m) (Q x c ω m) k ∧
      0 < VStar (o x c ω m) (Z x c) (U x c ω m) b (Q x c ω m) k (Z x c) ∧
      ∀ l r, ¬ Matched (o x c ω m) (Z x c) (U x c ω m) b (Q x c ω m) k l r := by
  have h1 := admissible 2 (a x c*mid x c) (α x c)
  rw [pencil_test t] at h1
  exact (inhabited_window t hx).exclusion (Or.inr le_rfl) (admissible _ _ _) h1 ht ht'

#print axioms specialization
end TestExample
