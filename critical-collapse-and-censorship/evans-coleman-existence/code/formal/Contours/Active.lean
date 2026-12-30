module
public import Contours.ExplicitCurrent

/-! Derive the scalar endpoint estimate from the actual light current,
the three active entry bounds, and the vanishing fourth row. -/
@[expose] public section
namespace Contours
open Reduction Matrix

abbrev idxa : Four := .inl (.inl (.inl ()))
abbrev idxb : Four := .inl (.inl (.inr ()))
abbrev idxc : Four := .inl (.inr ())
abbrev idxd : Four := .inr ()

noncomputable def entryReal (x a y : ℂ) : ℝ := (star x * (a*y)).re

theorem entry_diag (x : ℂ) (a : ℝ) : entryReal x a x = a*‖x‖^2 := by
  unfold entryReal
  rw [show star x*((a:ℂ)*x)=(a:ℂ)*(star x*x) by ring,Complex.star_def,mul_comm _ x,Complex.mul_conj,
      Complex.normSq_eq_norm_sq,← Complex.ofReal_mul,Complex.ofReal_re]

theorem entry_off (x y : ℂ) (a : ℝ) :
    entryReal x (Complex.I*a) y ≤ ‖x‖ * |a| * ‖y‖ := by
  apply (Complex.re_le_norm _).trans
  simp [Complex.norm_real,Real.norm_eq_abs,mul_assoc]

theorem four_expansion (W : Form) (V : State) :
    qform W V =
      entryReal (V idxa) (W idxa idxa) (V idxa) +
      entryReal (V idxa) (W idxa idxb) (V idxb) +
      entryReal (V idxa) (W idxa idxc) (V idxc) +
      entryReal (V idxa) (W idxa idxd) (V idxd) +
      entryReal (V idxb) (W idxb idxa) (V idxa) +
      entryReal (V idxb) (W idxb idxb) (V idxb) +
      entryReal (V idxb) (W idxb idxc) (V idxc) +
      entryReal (V idxb) (W idxb idxd) (V idxd) +
      entryReal (V idxc) (W idxc idxa) (V idxa) +
      entryReal (V idxc) (W idxc idxb) (V idxb) +
      entryReal (V idxc) (W idxc idxc) (V idxc) +
      entryReal (V idxc) (W idxc idxd) (V idxd) +
      entryReal (V idxd) (W idxd idxa) (V idxa) +
      entryReal (V idxd) (W idxd idxb) (V idxb) +
      entryReal (V idxd) (W idxd idxc) (V idxc) +
      entryReal (V idxd) (W idxd idxd) (V idxd) := by
  simp only [qform,dotProduct,mulVec,Pi.star_apply,Fintype.sum_sum_type,Fintype.sum_unique,
    mul_add,Complex.add_re,entryReal]
  ring


theorem active_bound {r : Run} (h : r.Normalized)
    (U : Four → Four → ℝ) (V : State) (hs : ∀ i j, U j i = -U i j)
    (hz : ∀ i, U i idxd = 0) :
    let a := ‖V idxa‖
    let b := ‖V idxb‖
    let c := 7/4 * ‖V idxc‖
    qform (r.initial false 1 U) V ≤ -a^2 - b^2 - Real.exp 4/49*c^2 +
      2*(|U idxa idxb| * a*b + 4/7 * |U idxa idxc| * a*c + 4/7 * |U idxb idxc| * b*c) := by
  dsimp only
  have ha := entry_off (V idxa) (V idxb) (U idxa idxb)
  have hb := entry_off (V idxa) (V idxc) (U idxa idxc)
  have hc := entry_off (V idxb) (V idxc) (U idxb idxc)
  have hd := entry_off (V idxb) (V idxa) (-U idxa idxb)
  have he := entry_off (V idxc) (V idxa) (-U idxa idxc)
  have hf := entry_off (V idxc) (V idxb) (-U idxb idxc)
  simp only [abs_neg] at hd he hf
  have zero (x y : ℂ) : entryReal x 0 y = 0 := by simp [entryReal]
  have z' (i : Four) : U idxd i = 0 := by rw [hs,hz,neg_zero]
  rw [four_expansion]
  simp only [Run.initial,Run.light_weights h,idxa,idxb,idxc,idxd,axis,
    Sum.inl.injEq,reduceCtorEq,ite_true,ite_false,entry_diag]
  simp only [hz,z',Complex.ofReal_zero,mul_zero,zero,hs idxa idxb,hs idxa idxc,hs idxb idxc]
  linarith only [ha,hb,hc,hd,he,hf]


structure LightData (r : Run) (V : State) (η ε α F : ℝ) where
  U : Four → Four → ℝ
  B : Four → ℝ
  G : Form
  value : F = qform (r.matrix 1 ε B G (r.initial false 1 U)) V
  skew : ∀ i j, U j i = -U i j
  last : ∀ i, U i idxd = 0
  acoustic : |U idxa idxb| ≤ η * 130/60 + (ε*α) * 26000/(73*60)
  first : 4/7 * |U idxa idxc| ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000)
  second : 4/7 * |U idxb idxc| ≤ 16/7 * (ε*α) / (73*65/10000)
  fine : 5/12 < η → η ≤ 25/53 → |U idxa idxb| ≤ η * 1280/614 + (ε*α) * 260000/(73*614)
  signed : 25/53 < η → |U idxa idxb| ≤ η * 74/60 + (ε*α) * 26000/(73*60)

theorem LightData.endpoint {r : Run} {V : State} {η ε α F : ℝ}
    (t : LightData r V η ε α F) (h : r.Normalized) : Endpoint η ε α F := by
  refine ⟨|t.U idxa idxb|,4/7 * |t.U idxa idxc|,4/7 * |t.U idxb idxc|,
    ‖V idxa‖,‖V idxb‖,7/4 * ‖V idxc‖,by positivity,by positivity,by positivity,
    t.acoustic,t.first,t.second,t.fine,t.signed,?_⟩
  apply t.value.le.trans
  rw [Run.modified_light h]
  exact active_bound h t.U V t.skew t.last

end Contours
