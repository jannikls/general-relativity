module
public import Contours.Higher

/-! A light-boundary estimate for all the new slabs. Rescale the third
active entry by an extra quarter. The radial interior tests still have
to be supplied separately for every slab. -/
@[expose] public section
namespace Coverage

open Reduction Contours

theorem parameters {l : ℕ} (hl : 49 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 10/13)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/63 ∧ α * η * α ≤ 1/3150 := by
  have hl' : (49:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/2450 := by
    have hu : (2450:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/49 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem quarter_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 10/13) (hε : ε ≤ 1/63) (hεα : εα ≤ 1/3150)
    (hu : u ≤ η * 74/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v/4 ≤ 99/100 ∧ u+w/4 ≤ 99/100 ∧ 4*(v+w) ≤ 99/100 := by
  constructor
  · linarith
  constructor <;> linarith

theorem quarter_flux {u v w : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (h : u+v/4 ≤ 99/100 ∧ u+w/4 ≤ 99/100 ∧ 4*(v+w) ≤ 99/100) (a b c : ℝ) :
    -a^2 - b^2 - Real.exp 4 / 49*c^2 + 2*(u*a*b + v*a*c + w*b*c)
      ≤ -(1/100)*(a^2+b^2+c^2) := by
  have he : 1 ≤ Real.exp 4 / 49 := by
    have hi := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 4
    rw [← Real.exp_natCast_mul] at hi
    norm_num at hi
    linarith
  obtain ⟨ha,hb,hc⟩ := h
  nlinarith only [mul_nonneg hu (sq_nonneg (a-b)), mul_nonneg hv (sq_nonneg (a-4*c)),
    mul_nonneg hw (sq_nonneg (b-4*c)), mul_le_mul_of_nonneg_right he (sq_nonneg c),
    mul_le_mul_of_nonneg_right ha (sq_nonneg a), mul_le_mul_of_nonneg_right hb (sq_nonneg b),
    mul_le_mul_of_nonneg_right hc (sq_nonneg c)]

theorem light {l : ℕ} {η α F : ℝ} (h : Endpoint η (α*η) α F)
    (hl : 49 ≤ l) (hb : η ≤ 10/13)
    (ha : 0 ≤ α) (he : 0 ≤ η) (hc : α^2 * (l:ℝ) * (l+1) = 1) : F ≤ 0 := by
  rcases le_or_gt η (2/3) with h0|h0
  · exact h.sign (Or.inr (Or.inr (Or.inr (Or.inr ⟨hl,h0⟩)))) ha he hc
  obtain ⟨u,v,w,a,b,c,hu,hv,hw,_,hv',hw',_,hg,hF⟩ := h
  obtain ⟨h₁,h₂⟩ := parameters hl ha he hb hc
  apply hF.trans
  apply (quarter_flux hu hv hw (quarter_rows hb h₁ h₂ (hg (by linarith)) hv' hw') a b c).trans
  exact mul_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)

def allowed (r : Run) : Bool :=
  r.weights.valid && (r.pair.map Signed.valid).getD true &&
    decide (0 < r.p ∧ r.p ≤ r.q ∧ r.q ≤ 100 ∧ 0 < r.slab.den ∧
      r.slab.lo ≤ r.slab.hi ∧ 49 ≤ r.slab.first ∧ r.slab.first ≤ r.slab.last ∧
      13*r.slab.hi ≤ 10*r.slab.den)

theorem accepted {r : Run} {P : ℕ → ℂ → Prop} (h : allowed r = true)
    (w : r.Sweep P) : r.slab.Accepted P := by
  simp only [allowed,Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨⟨hW,hD⟩,_,_,_,hd,_,hf,_,hs⟩ := h
  have hn : r.Normalized := by
    refine ⟨hW,?_⟩
    intro d he
    simpa [he] using hD
  intro l hl hu s h hp hi ha hb H
  obtain ⟨m⟩ := w l hl hu s h hp hi ha hb H
  obtain ⟨c,hc,A,B,α,hα,hα',h0,h1,jump,test⟩ := m.multiplier hn
  have hd' : (0:ℝ) < r.slab.den := by exact_mod_cast hd
  have hs' : 13*(r.slab.hi:ℝ) ≤ 10*r.slab.den := by exact_mod_cast hs
  exact ⟨c,hc,A,B,h0,light h1 (hf.trans hl) (hb.trans ((div_le_iff₀ hd').mpr (by linarith)))
    hα (le_trans (by positivity) ha) hα',jump,test⟩

end Coverage
