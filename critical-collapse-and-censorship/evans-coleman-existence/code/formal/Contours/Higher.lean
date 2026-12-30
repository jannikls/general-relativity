module
public import Contours.Branches

/-! Slabs beyond η = 2/3 use the stronger lower bound on the degree. -/
@[expose] public section
namespace Contours
open Reduction Charts

theorem higher_parameters {l : ℕ} (hl : 78 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 20/27)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/105 ∧ α * η * α ≤ 1/8300 := by
  have hl' : (78:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/6162 := by
    have hu : (6162:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/78 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem higher_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 20/27) (hε : ε ≤ 1/105) (hεα : εα ≤ 1/8300)
    (hu : u ≤ η * 74/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v < 995/1000 ∧ u+w < 995/1000 ∧ v+w < 88/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem Endpoint.higher {l : ℕ} {η α F : ℝ} (h : Endpoint η (α*η) α F)
    (hl : 78 ≤ l) (hb : η ≤ 20/27)
    (ha : 0 ≤ α) (he : 0 ≤ η) (hc : α^2 * (l:ℝ) * (l+1) = 1) : F ≤ 0 := by
  rcases le_or_gt η (2/3) with h0|h0
  · exact h.sign (Or.inr (Or.inr (Or.inr (Or.inr ⟨le_trans (by decide) hl,h0⟩)))) ha he hc
  obtain ⟨u,v,w,a,b,c,hu,hv,hw,_,hv',hw',_,hg,hF⟩ := h
  obtain ⟨h₁,h₂⟩ := higher_parameters hl ha he hb hc
  obtain ⟨ha',hb',hc'⟩ := higher_rows hb h₁ h₂ (hg (by linarith)) hv' hw'
  exact hF.trans ((fine_flux hu hv hw ⟨by linarith, by linarith, by linarith⟩ a b c).trans
    (mul_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)))

def Run.allowed (r : Run) : Bool :=
  r.legal || (r.weights.valid && (r.pair.map Signed.valid).getD true &&
    decide (0 < r.p ∧ r.p ≤ r.q ∧ r.q ≤ 100 ∧ 0 < r.slab.den ∧
      r.slab.lo ≤ r.slab.hi ∧ 78 ≤ r.slab.first ∧ 27*r.slab.hi ≤ 20*r.slab.den))

theorem Run.all_accepted {r : Run} {P : ℕ → ℂ → Prop} (h : r.allowed = true)
    (w : r.Sweep P) : r.slab.Accepted P := by
  simp only [allowed,Bool.or_eq_true,Bool.and_eq_true,decide_eq_true_eq] at h
  rcases h with legal|⟨⟨hW,hD⟩,_,_,_,hd,_,hf,hs⟩
  · exact Run.accepted legal (w.certified legal)
  have hn : r.Normalized := by
    refine ⟨hW,?_⟩
    intro d he
    simpa [he] using hD
  intro l hl hu s h hp hi ha hb H
  obtain ⟨m⟩ := w l hl hu s h hp hi ha hb H
  obtain ⟨c,hc,A,B,α,hα,hα',h0,h1,jump,test⟩ := m.multiplier hn
  have hd' : (0:ℝ) < r.slab.den := by exact_mod_cast hd
  have hs' : 27*(r.slab.hi:ℝ) ≤ 20*r.slab.den := by exact_mod_cast hs
  exact ⟨c,hc,A,B,h0,h1.higher (hf.trans hl) (hb.trans ((div_le_iff₀ hd').mpr (by linarith)))
    hα (le_trans (by positivity) ha) hα',jump,test⟩

end Contours
