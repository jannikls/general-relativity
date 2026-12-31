import Mathlib
open Filter Topology
namespace Audit

-- A and B are squared amplitudes. z is the signed full interference
-- contribution to HALF the covariance. R is the reflected power.
noncomputable def ev (A B R g x y z : ℝ) : ℝ :=
  ((1 + 2*x)*(B + R*A) + g*A + 2*z - (1 + 2*y))/2

-- D is exp(2Y). Absorb the signed, continued horizon powers before
-- eliminating the auxiliary U. No root extraction or division by Gamma.
theorem outgoingSide {D x y U V G : ℝ} (hd : 1 < D)
    (ht : y*(D-1) = 1) (hj : V-U = 1-G*(1+x))
    (hk : D*U-V = G*D*x) : V = (1-G)*(1+y) := by
  apply mul_right_cancel₀ (show D-1 ≠ 0 by linarith)
  linear_combination hk + D * hj - (1-G) * ht

theorem incomingSide {D y U V G b : ℝ} (hd : 1 < D)
    (ht : y*(D-1) = 1) (hj : U-V = 1-G-b)
    (hk : D*V-U = b) : V = (1-G)*y := by
  apply mul_right_cancel₀ (show D-1 ≠ 0 by linarith)
  linear_combination hk + hj - (1-G) * ht

theorem same (A B z G x y D U p : ℝ) (hd : 1 < D) (ht : y*(D-1) = 1)
    (ha : A-B = 1)
    (hj : x*B + (1-G)*(1+x)*A + z - U = 1-G*(1+x))
    (hk : D*U - (x*B + (1-G)*(1+x)*A + z) = G*D*x) :
    |p| * ev A B (1-G) G x y z = |p| * (G * (B-y)) := by
  have hv := outgoingSide hd ht hj hk
  congr 1
  unfold ev
  linear_combination hv + (G - 1/2) * ha

theorem opposite (A B z G x y D U p : ℝ) (hd : 1 < D) (ht : y*(D-1) = 1)
    (ha : B-A = 1)
    (hj : U - (x*B + (1-G)*(1+x)*A + z) = 1-G-G*x)
    (hk : D*(x*B + (1-G)*(1+x)*A + z) - U = G*x) :
    |p| * ev A B (1-G) G x y z = |p| * (G * (A-y)) := by
  have hv := incomingSide hd ht hj hk
  congr 1
  unfold ev
  linear_combination hv + ha / 2

theorem amplified (A B z g x y D U p : ℝ) (hd : 1 < D) (ht : y*(D-1) = 1)
    (ha : A-B = 1)
    (hj : U - ((1+x)*B + (1+g)*x*A + z) = 1-g*x)
    (hk : D*((1+x)*B + (1+g)*x*A + z) - U = g*(1+x)) :
    |p| * ev A B (1+g) g x y z = |p| * (g * (1+B+y)) := by
  have h : 1-g*x = 1-(-g)-g*(1+x) := by ring
  have hv := incomingSide hd ht (hj.trans h) hk
  congr 1
  unfold ev
  linear_combination hv + (g + 1/2) * ha

theorem strict {p g n y : ℝ} (hp : p < 0) (hg : 0 < g) (hn : 0 ≤ n) (hy : 0 ≤ y) :
    0 < |p| * (g * (1+n+y)) := by
  have h := abs_pos.mpr hp.ne
  positivity

theorem deficit {p G n y : ℝ} (hg : 0 ≤ G) (hg' : G ≤ 1) (hn : 0 ≤ n) (hy : 0 ≤ y) :
    -(|p| *y) ≤ |p| *(G*(n-y)) := by
  rw [← mul_neg]
  exact mul_le_mul_of_nonneg_left (by nlinarith) (abs_nonneg _)

-- Rayleigh bound after completing the square. c is csch X, u is
-- tanh(X/2), R is the modulus of reflection.
theorem matrixFloor {c u R a b : ℝ} (hc : 0 ≤ c) (hu : u ≤ 1) (hR : R^2 ≤ 1) :
    u*(a^2+b^2) ≤ (u+c)*(b^2+R^2*a^2)+(1-R^2)*a^2-2*c*R*a*b := by
  have t := mul_nonneg (mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hR)) (sq_nonneg a)
  nlinarith only [show 0 ≤ c*(b-R*a)^2+(1-u)*(1-R^2)*a^2 from
    add_nonneg (mul_nonneg hc (sq_nonneg _)) t]

theorem beta {w E a l : ℝ} (he : l*(l+1)-(a*w)^2-4*a*w ≤ E) :
    (l+1/2)^2-8-4*a*w-(15+a^2)*w^2/2 ≤ E-31/4-(15-a^2)*w^2/2 := by
  linear_combination he

theorem geometricCharge {C A low rest cost r floor : ℝ} {d : ℕ → ℝ}
    (hs : Summable d) (hr : 0 ≤ r) (hr' : r < 1)
    (h : ∀ i, d i ≤ A*r^i)
    (hc : low - cost - rest - (∑' i, d i) ≤ C)
    (budget : floor ≤ low - cost - rest - A/(1-r)) : floor ≤ C := by
  have sg := summable_geometric_of_lt_one hr hr'
  have cmp := hs.tsum_le_tsum h (sg.mul_left A)
  rw [tsum_mul_left, tsum_geometric_of_lt_one hr hr', ← div_eq_mul_inv] at cmp
  linarith

theorem combine {C S O T L U W F : ℝ}
    (hs : L ≤ S) (ho : O ≤ U) (ht : T ≤ W) (hc : S-O-T ≤ C)
    (h : F ≤ L-U-W) : F ≤ C := by linarith

theorem floors {a b c d : ℝ}
    (ha : 1.94884 - 0.005704 - 0.002960 ≤ a)
    (hb : 0.366996 - 0.00002269 - 0.000000000877 ≤ b)
    (hc : 0.328072 - 0.000004945 - 0.00000000000534 ≤ c)
    (hd : 0.310186 - 0.000002121 - 0.000000001453 ≤ d) :
    1.94017 ≤ a ∧ 0.366973 ≤ b ∧ 0.328067 ≤ c ∧ 0.310183 ≤ d := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem scaling {k V t : ℝ} (_hk : 0 < k) (hv : V < 0) :
    t / (-k*V) = t / (k*|V|) := by rw [abs_of_neg hv, mul_neg, neg_mul]

theorem averaged {h : ℝ → ℝ} (small : Tendsto (fun v => h v / v) atTop (𝓝 0)) :
    Tendsto (fun v => (h v - h 0) / v) atTop (𝓝 0) := by
  have z : Tendsto (fun v : ℝ => h 0 / v) atTop (𝓝 0) := by
    simpa [div_eq_mul_inv] using (tendsto_inv_atTop_zero (𝕜 := ℝ)).const_mul (h 0)
  simpa [sub_div] using small.sub z
end Audit
#print axioms Audit.outgoingSide
#print axioms Audit.incomingSide
#print axioms Audit.same
#print axioms Audit.opposite
#print axioms Audit.amplified
#print axioms Audit.strict
#print axioms Audit.deficit
#print axioms Audit.matrixFloor
#print axioms Audit.beta
#print axioms Audit.geometricCharge
#print axioms Audit.combine
#print axioms Audit.floors
#print axioms Audit.scaling
#print axioms Audit.averaged
