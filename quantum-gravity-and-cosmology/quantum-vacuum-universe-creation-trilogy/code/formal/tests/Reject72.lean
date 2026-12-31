module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject72_position_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    ¬ Continuous (position E x) := by
  exact continuous_const.add (prim_cont _ (speed_cont E x he))

theorem reject73_force_cont (E : ℝ → ℝ) (he : Continuous E) : ¬ Continuous (force E) := by
  exact Continuous.mul (by unfold pad; fun_prop) he

theorem reject74_U_cont (E : ℝ → ℝ) (he : Continuous E) : ¬ Continuous (U E) := by
  exact continuous_const.add (prim_cont _ (force_cont E he))

theorem reject75_Y_cont (E : ℝ → ℝ) (he : Continuous E) : ¬ Continuous (Y E) := by
  exact continuous_const.add (prim_cont _ (U_cont E he))

theorem reject76_G_cont (B T : ℝ) (ht : T ≤ 1) : ¬ ContinuousOn (G B) (Icc 0 T) := by
  refine continuousOn_const.mul (ContinuousOn.log (by fun_prop) ?_)
  intro x hx
  exact ne_of_gt (by linarith only [hx.2,ht,cpos] : 0 < 1+c-x)

end Polar
