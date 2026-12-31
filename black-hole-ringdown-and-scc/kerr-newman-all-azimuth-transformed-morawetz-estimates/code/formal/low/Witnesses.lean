import Mathlib
namespace AdditionalTests
-- Numerical contradictions for the modified conclusions with valid premises.
theorem wrongMixed : let X : ℝ := 8; let z : ℝ := 1/8
    X*z=1 ∧ X*(z/2) ≠ z/2 := by norm_num
theorem wrongCost : let M : ℝ := 1; let v : ℝ := 3/4
    0<M ∧ ¬ (v+v/2 ≤ M*v^2+1/(4*M)+(1/2)^2/M) := by norm_num
theorem wrongShare : let M : ℝ := 1; let u : ℝ := 2/3; let v : ℝ := 3/4
    0<M ∧ 1/(3*M)≤u/2 ∧ ¬ (v+v/2 ≤ M*v^2+u/3+(1/2)^2/M) := by norm_num
theorem wrongStatic : let B : ℝ := 1/1000000
    1/1000000 ≤ B ∧ ¬ (1/1000 ≤ B) := by norm_num
theorem wrongCover : ¬ ((0:ℝ)+1 ≤ 0+0*0+0*0^2) := by norm_num
theorem wrongTail : (1:ℝ)/(1+2*1)*(1+1)-1 ≠ 0 := by norm_num
theorem wrongCenter : ¬ ((1:ℝ)/10 ≤ (1/(1+2)+0)/8+3*(1/5)/(4*(1+2))) := by norm_num
theorem wrongGap : let l : ℝ := 2; let k : ℝ := 2
    k^2=l^2+l-2 ∧ ¬ ((l^2-3)*(0^2+1^2) ≤ k^2-4) := by norm_num
end AdditionalTests
