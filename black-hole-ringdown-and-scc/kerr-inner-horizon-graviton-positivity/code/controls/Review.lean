import Third
open Lean
set_option maxHeartbeats 0
set_option maxRecDepth 16384
run_cmd do
  let env ← getEnv
  let targets := [`Finite,`Cover,`Numbers,`Merger,`Half,`Joined,`Endpoint,`LocalBounds,
                  `Middle,`Frequency,`Previous,`Barrier,`Comparison,`Bridge,`Third]
  let mut found := 0
  for mod in targets do
    let some idx := env.header.moduleNames.idxOf? mod | throwError "missing {mod}"
    let mut count := 0
    for ci in env.header.moduleData[idx]!.constants do
      let ax ← collectAxioms ci.name
      for a in ax do
        unless [`propext,`Classical.choice,`Quot.sound].contains a do
          throwError "unexpected dependency {a} in {ci.name}"
      IO.println s!"DECL {mod} {ci.name} {ax}"
      count := count + 1
    if count == 0 then throwError "empty module {mod}"
    IO.println s!"MODULE {mod} {count}"
    found := found + count
  IO.println s!"AXIOMS PASS {found}"
-- Compute the assignment from the six boundary indices in the reverse order.
example : ∀ j : Fin 256, (Bridge.zone j).val =
    ([236,226,216,206,195,185].filter fun t => decide (j.val < t)).length := by decide
-- Explicitly characterize the logical content of the existential budget.
example (i : FiniteSpin.Row) (c : ℝ) : FiniteSpin.Estimate i c ↔
    (i.gain : ℝ) - i.direct - i.high - i.rest - i.tail ≤ 1000000*c := by
  constructor
  · rintro ⟨f,d,h,p,t,hf,hd,hh,hp,ht,he⟩
    linarith
  · intro h
    exact ⟨i.gain,i.direct,i.high,i.rest,i.tail,le_rfl,le_rfl,le_rfl,le_rfl,le_rfl,h⟩
-- Lift the stronger one-third value, which the delivered exactThird gives on a hemisphere.
example (C : ℝ → ℝ → ℝ) (h : Bridge.Local C Bridge.strips)
    (sym : ∀ θ ∈ Set.Icc 0 Real.pi, C (1/3) θ = C (1/3) (Real.pi - θ)) :
    ∀ θ ∈ Set.Icc 0 Real.pi, 1.867073 ≤ C (1/3) θ := by
  intro θ hθ
  rcases le_total θ (Real.pi/2) with ht|ht
  · exact Bridge.exactThird C h θ ⟨hθ.1,ht⟩
  · rw [sym θ hθ]
    exact Bridge.exactThird C h _ ⟨sub_nonneg.mpr hθ.2, by linarith⟩
