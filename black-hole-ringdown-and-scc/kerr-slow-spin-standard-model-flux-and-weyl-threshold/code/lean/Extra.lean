import Derivation
open SMProfile Real
example : chain wD 10931 1 0 3600 direct = true := by decide
example : chain wD 5839 3 0 3600 direct = true := by decide
example : chain wD 747 5 0 3600 direct = true := by decide
example : chain wT 12071 1 0 530 translated = true := by decide
example : chain wT 6729 3 0 530 translated = true := by decide
example : ∀ r ∈ direct, 16713 * 1000000 ≤ r.2.2.1 * wD r.1 := by decide
example : chain wT 746 5 0 530 (translated.eraseIdx 10) = true := by decide
example (b : ℝ) : b^2 * (2*b) * 2 = 2*b^3 := by ring
example (y x p b : ℝ) (hy : 0 < y) (hp : p = y^3) (hb : b = p*x) :
    y^2*x = b/y^2 := site_division y x p b hy hp hb
example {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) :
    575.6747143809607358519620 < (c2+c1)/(-ch) := (refined_ratio h).1
