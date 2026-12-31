import Match
import Dispersion

namespace Link
noncomputable section
open Cold Axial
set_option maxHeartbeats 2500000
set_option maxRecDepth 8192

theorem determinant_link (b : Background) (u d s : ℝ)
    (hu : u ≠ 0) (hk : 1-2*u ≠ 0) (cu : b.u = u) (cd : b.d = d)
    (cw : b.w = ↑(u/(1-2*u))) (ct : b.τ = b.v*s) :
    b.Δ = b.w^2*↑(localOperator s u d (u/(1-2*u))).det := by
  have q : b.p = b.w*s^2 := by rw [Background.p,ct,mul_pow,Background.w]
  have q' : b.w*(↑d/↑u) = ↑d*(1+2*b.w) := by
    have ul : (u : ℂ) ≠ 0 := by exact_mod_cast hu
    have kl : (1:ℂ)-2*u ≠ 0 := by exact_mod_cast hk
    have we : b.w*(1-2*u) = (u:ℂ) := (eq_div_iff kl).mp (by exact_mod_cast cw)
    rw [← mul_div_assoc, div_eq_iff ul]
    linear_combination ↑d*we
  rw [Background.Δ, q, Background.B, Background.C₀, cu, cd, a11_det]
  simp only [Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_sub, Complex.ofReal_pow,
    Complex.ofReal_ofNat, Complex.ofReal_div] at *
  rw [← cw]
  have r : b.w^2*((s:ℂ)^2-6*↑u+↑d/↑u+2*↑d)*((s:ℂ)^2-6*↑u+↑d/↑u-↑d*b.w/2) =
      (b.w*((s:ℂ)^2-6*↑u)+b.w*(↑d/↑u)+2*b.w*↑d)*
      (b.w*((s:ℂ)^2-6*↑u)+b.w*(↑d/↑u)-↑d*b.w^2/2) := by ring
  rw [q'] at r
  linear_combination -r

/-- A fixed rational sample close to the numerically located stationary point. -/
def sample : ℝ := 395222994566910155890565728969070273795993 / 10^41
def leftS : ℝ := 413169618027559577118391037387734624151214814688970 / 10^52
def rightS : ℝ := 413169618027559577118391037387734624151214814688971 / 10^52
def F (s : ℝ) := (ringOperator s sample).det

theorem sample_signs : 0 < leftS ∧ leftS < rightS ∧ F leftS < 0 ∧ 0 < F rightS := by
  norm_num [F, ringOperator, a11_det, sample, leftS, rightS, velocitySq, compactness, mass, density]

theorem sample_unique (x y : ℝ) (hx : 0 ≤ x) (hxy : x < y) : F x < F y := by
  have H (a b : ℝ) (hab : 0 < 4+a+b) :
      (x^2+a)*(x^2+b)+4*x^2 < (y^2+a)*(y^2+b)+4*y^2 := by
    have hy := lt_of_le_of_lt hx hxy
    rw [← sub_pos,show (y^2+a)*(y^2+b)+4*y^2-((x^2+a)*(x^2+b)+4*x^2) =
      (y-x)*(y+x)*(y^2+x^2+(4+a+b)) by ring]
    exact mul_pos (mul_pos (sub_pos.mpr hxy) (by positivity)) (by positivity)
  simp only [F, ringOperator, a11_det, sub_eq_add_neg, add_assoc]
  apply H
  norm_num [sample,velocitySq,compactness,mass,density]

theorem sample_root :
    ∃ s ∈ Set.Ioo leftS rightS, (ringOperator s sample).det = 0 ∧
      ∀ t : ℝ, 0 ≤ t → (ringOperator t sample).det = 0 → t = s := by
  obtain ⟨hl,hh,hn,hp⟩ := sample_signs
  have hc : Continuous F := by
    unfold F
    simp only [ringOperator,a11_det]
    fun_prop
  obtain ⟨s,hs,he⟩ := intermediate_value_Ioo hh.le hc.continuousOn
    (show (0 : ℝ) ∈ Set.Ioo (F leftS) (F rightS) from ⟨hn,hp⟩)
  refine ⟨s, hs, he, ?_⟩
  intro t ht hz
  change F t = 0 at hz
  rcases lt_trichotomy t s with h|h|h
  · exact False.elim ((sample_unique _ _ ht h).ne (hz.trans he.symm))
  · exact h
  · exact False.elim ((sample_unique _ _ (hl.trans hs.1).le h).ne (he.trans hz.symm))

end
end Link
