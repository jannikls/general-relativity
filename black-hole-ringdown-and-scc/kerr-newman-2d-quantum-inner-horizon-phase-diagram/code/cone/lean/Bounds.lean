import Roots
namespace Audit
open KNCone
noncomputable section
set_option maxHeartbeats 1500000
def back (s : ℝ) := s^2 / (1-s^2)
theorem back_pos {s : ℝ} (p : 0 < s) (h : s < 1) : 0 < back s := by
  unfold back; exact div_pos (sq_pos_of_pos p) (by nlinarith)
theorem back_inv {s : ℝ} (p : 0 < s) (h : s < 1) : slope (back s) = s := by
  have d : 0 < 1-s^2 := by nlinarith
  have a : 0 < 1+back s := by linarith [back_pos p h]
  have e : back s / (1 + back s) = s^2 := by
    apply (div_eq_iff a.ne').mpr
    unfold back; field_simp; ring
  unfold slope; rw [e,Real.sqrt_sq p.le]
theorem bracket {f : ℝ → ℝ} {l r y : ℝ} (p : 0 < l) (q : l < r) (s : r < 1)
    (hy : 0 < y) (z : f y = 0)
    (h : ∀ {i j : ℝ}, 0 < i → i < j → 0 ≤ f i → 0 < f j)
    (a : f (back l) < 0) (b : 0 < f (back r)) : l < slope y ∧ slope y < r := by
  have pl := back_pos p (q.trans s)
  have pr := back_pos (p.trans q) s
  have left : back l < y := by
    rcases lt_trichotomy (back l) y with u|u|u
    · exact u
    · rw [u,z] at a; exact (lt_irrefl _ a).elim
    · exact (not_lt.mpr a.le (h hy u z.ge)).elim
  have right : y < back r := by
    rcases lt_trichotomy y (back r) with u|u|u
    · exact u
    · rw [← u,z] at b; exact (lt_irrefl _ b).elim
    · exact ((ne_of_gt (h pr u b.le)) z).elim
  have lo := slope_strict pl left
  have hi := slope_strict hy right
  rw [back_inv p (q.trans s)] at lo
  rw [back_inv (p.trans q) s] at hi
  exact ⟨lo,hi⟩

theorem pole_lambda55 {y : ℝ} (h : Root 1 y) :
    6746365703881101537119002368308590742040195317660516562/10^55 < slope y ∧ slope y < 6746365703881101537119002368308590742040195317660516563/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h) ?_ ?_ <;> (unfold back Phi F0 F2; norm_num)
theorem avg_lambda55 {y : ℝ} (h : Root 0 y) :
    6884853618073002999486365536655762065911275701248491180/10^55 < slope y ∧ slope y < 6884853618073002999486365536655762065911275701248491181/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h) ?_ ?_ <;> (unfold back Phi F0 F2; norm_num)
theorem equator_lambda55 {y : ℝ} (h : Root (-1/2) y) :
    7072673132100274889371344234292800017110383651094165593/10^55 < slope y ∧ slope y < 7072673132100274889371344234292800017110383651094165594/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h) ?_ ?_ <;> (unfold back Phi F0 F2; norm_num)
theorem neutrino_lambda55 {y : ℝ} (h : WeylRoot y) :
    8667047162544250260990674696112002667124937568466256739/10^55 < slope y ∧ slope y < 8667047162544250260990674696112002667124937568466256740/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Nu_mono hi hij h) ?_ ?_ <;> (unfold back Nu; norm_num)
end
end Audit
#print axioms Audit.back_pos
#print axioms Audit.back_inv
#print axioms Audit.bracket
#print axioms Audit.pole_lambda55
#print axioms Audit.avg_lambda55
#print axioms Audit.equator_lambda55
#print axioms Audit.neutrino_lambda55
