import Prelude
namespace Love
set_option maxHeartbeats 5000000
def legWeight (l : ℚ) (mag : Bool) : ℚ := if mag then -(l^2-1)/(2*l) else -l/2
def beta (l : ℚ) (mag : Bool) : ℚ := if mag then 1/l else 0
theorem monodromy (l : ℚ) (mag : Bool) (hl : 0 < l) :
    2*legWeight l mag + l = beta l mag := by
  cases mag <;> simp [legWeight,beta]
  · ring
  · field_simp
    ring
def total (ls : Fin 4 → ℚ) := ∑ i, ls i
def ap (ls : Fin 4 → ℚ) (b : Fin 4 → Bool) := ∑ i, legWeight (ls i) (b i)
def ratio (ls : Fin 4 → ℚ) (b : Fin 4 → Bool) :=
  1+(∑ i, beta (ls i) (b i))/total ls
theorem scheme (ls : Fin 4 → ℚ) (b : Fin 4 → Bool) (hl : ∀ i, 2 ≤ ls i)
    (fp fm I : ℚ) (hm : I = -ap ls b*fp + (total ls+ap ls b)*fm) :
    (-fp+I/total ls)/4 = (fm-fp)/8 * ratio ls b := by
  have hw : 0 < total ls := Finset.sum_pos (fun i _ => lt_of_lt_of_le (by norm_num) (hl i)) Finset.univ_nonempty
  have hb : (∑ i, beta (ls i) (b i)) = 2*ap ls b + total ls := by
    unfold ap total
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    exact (monodromy _ _ (lt_of_lt_of_le (by norm_num) (hl i))).symm
  unfold ratio
  rw [hb, hm]
  field_simp
  ring
theorem pure_electric (ls : Fin 4 → ℚ) : ratio ls (fun _ => false) = 1 := by
  simp [ratio,beta]
theorem pure_magnetic (ls : Fin 4 → ℚ) :
    ratio ls (fun _ => true) = 1+(∑ i, 1/ls i)/total ls := by
  simp only [ratio,beta,ite_true]
-- Endpoint Euler cancellation with the second-order radial Ricci equation.
theorem endpoint (w t tp f K kp u up g h d : ℚ) (hw : w^2=1)
    (hr : -2*w*kp+2*w*up-d-4*g+2*w*h=0) :
    2*w*(t*g+K*f)-up*t-u*tp-2*w*u*f +
      w/2*(4*u*f-2*w*t*h+2*w*(tp*K+kp*t)+2*w*u*tp+t*d) =
    (tp+2*w*f)*K := by
  linear_combination (-w*t/2)*hr + (tp*K+u*tp+t*up)*hw
theorem hook :
    ((-24576/6125 : ℚ)/8-(-36864/6125)/6)/4 = 768/6125 := by norm_num
theorem tilted_ms :
    ((47218688/165375 : ℚ)/8-(-36864/6125)/6-244736/4725)/4 = -69376/18375 := by norm_num
theorem tilted_sym :
    ((37888/1575 : ℚ)-244736/4725)/8 = -16384/4725 := by norm_num
theorem tilted_reduced :
    (-69376/18375 : ℚ)-768/6125 = (9/8)*(-16384/4725) := by norm_num
theorem tilted_column :
    4*((-144 : ℚ)*(-1412/55125)+288*(-76/4725)) = -69376/18375 := by norm_num
theorem tilted_projected :
    4*((-144 : ℚ)*(-8/315)+288*(-76/4725)) = -2048/525 := by norm_num
theorem tensor23 :
    (128/189 : ℚ)*(64/63)/21000 = 1024/31255875 := by norm_num
theorem tensor22 :
    (128/105 : ℚ)*(48/35)/1080 = 256/165375 := by norm_num
end Love
