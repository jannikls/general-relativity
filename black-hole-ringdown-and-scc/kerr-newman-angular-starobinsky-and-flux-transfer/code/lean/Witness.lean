import Regular
open Coupled Set
namespace Examples
-- p(u)=u, v(u)=-7/8, L=2, x=7/16, k=0 is a nonconstant regular solution.
theorem example_mode : reg (7/16) 2 0 (fun u => u) (fun _ => -7/8) := by
  refine ⟨continuous_id, continuous_const, ?_⟩
  intro u _
  refine ⟨1,0,hasDerivAt_id' u,hasDerivAt_const _ _,?_,?_⟩ <;> simp only [A,B] <;> ring

theorem wrong_slope :
    ¬ HasDerivAt (en (fun u => u) (fun _ => -7/8))
      (2*((3/2-2)/(7/16)+(3/2+2))*(1/2)*(-7/8)+5*(1/2)*(-7/8)^2) (1/2) := by
  intro bad
  have good := en_deriv (by norm_num) example_mode (show (1/2:ℝ) ∈ Ioo (-1:ℝ) 1 from by constructor <;> norm_num)
  have := good.unique bad
  norm_num at this
#print axioms example_mode
#print axioms wrong_slope
end Examples
