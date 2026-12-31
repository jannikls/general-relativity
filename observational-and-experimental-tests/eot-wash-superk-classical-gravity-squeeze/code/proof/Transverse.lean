import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

set_option autoImplicit false

theorem transverse_floor {α β : ℝ} (trans : 3*β < α) :
    α/3 < (α-β)/2 ∧ α/3 = (8/9)*(3*α/8) := by
  constructor
  · linarith
  · ring

#print axioms transverse_floor
