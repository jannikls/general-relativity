import Mathlib.Tactic.Linarith

example : ¬ (∀ (c b e d j : ℤ) (_h : 2*b ≤ c) (_g : 2*d ≤ e) (_l : 0 < j), 2*(b+d-j) < c+e-2) := by
  intro h
  have bad := h 2 1 2 1 1 (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (c b e d j : ℤ) (_h : 2*b ≤ c) (_g : 2*d ≤ e) (_l : 0 ≤ j) (_t : 2*(b+d-j) = c+e), j = 1 ∧ c = 2*b ∧ e = 2*d) := by
  intro h
  have bad := h 2 1 2 1 0 (by decide) (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (c b e d j : ℤ) (_h : 4*b ≤ c) (_g : 4*d ≤ e) (_l : 0 ≤ j) (_t : 4*(b+d-j) = c+e), j = 0 ∧ c = 4*b ∧ e = 4*d+1) := by
  intro h
  have bad := h 4 1 8 2 0 (by decide) (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (c b j : ℤ) (_h : 2*b ≤ c) (_l : j ≥ 1), 2*(b-j) < c-2) := by
  intro h
  have bad := h 4 2 1 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (c b r : ℤ) (_h : 2*b ≤ c) (_g : r ≤ -1), 2*(b+r) < c-2) := by
  intro h
  have bad := h 4 2 (-1) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (c b : ℤ) (_h : 2*b ≤ c), 2*((b+1)-1) < c) := by
  intro h
  have bad := h 4 2 (by decide)
  revert bad
  decide

example : ¬ (∀ (a : ℤ) (_hp : 0 < 2*a), 3 ≤ 2*a) := by
  intro h
  have bad := h 1 (by decide)
  revert bad
  decide

example : ¬ (∀ (a : ℤ) (_hp : 0 < 2*a) (_h : 2*a ≠ 2), 5 ≤ 2*a) := by
  intro h
  have bad := h 2 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (b c : ℤ) (_h : b ≤ 1) (_g : 2 ≤ c), 3*b ≤ c) := by
  intro h
  have bad := h 1 2 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (b c : ℤ) (_h : b ≤ 1) (_g : 0 ≤ c) (_l : b = 1 → 4 ≤ c), 5*b ≤ c) := by
  intro h
  have bad := h 1 4 (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (b d c e : ℤ) (_h : 2*b ≤ c) (_g : d ≤ 1) (_l : 2 ≤ e), 2*(b+d) < c+e) := by
  intro h
  have bad := h 2 1 4 2 (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (b d c e : ℤ) (_h : 2*b ≤ c) (_g : d ≤ 1) (_l : 2 ≤ e) (_t : 2*(b+d) = c+e), e = 3 ∧ d = 1 ∧ 2*b = c) := by
  intro h
  have bad := h 2 1 4 2 (by decide) (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (b c : ℤ) (_h : 2*b ≤ c+2), 2*(b-1) < c) := by
  intro h
  have bad := h 3 4 (by decide)
  revert bad
  decide

example : ¬ (∀ (c b B : ℤ) (_h : b ≤ B) (_g : c = 2*b), c < 2*B) := by
  intro h
  have bad := h 4 2 2 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (a b : ℤ) (_hb : b = 1) (_ha : a = 2), a - 2*b = 1) := by
  intro h
  have bad := h 2 1 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (i j m n : ℤ) (_h : 2*(i-j) = 4*m) (_g : i+j = 2*n+2), False) := by
  intro h
  have bad := h 2 0 1 0 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (i j : ℤ) (_h : i+j = 1), 2*(i-j) ≠ 0 ∧ 2*(i-j) ≠ 4 ∧ 2*(i-j) ≠ -2) := by
  intro h
  have bad := h 0 1 (by decide)
  revert bad
  decide

example : ¬ (∀ (p q : ℤ) (_h : p-q = 1), p%2 = q%2) := by
  intro h
  have bad := h 2 1 (by decide)
  revert bad
  decide

example : ¬ (∀ (p q d : ℕ) (_h : 2*(p+q)+d = 2) (_g : 0 < p+q), p ≠ q ∧ d = 1) := by
  intro h
  have bad := h 1 0 0 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (p q : ℤ) (_h : 2*(p-q) = 0), p=q+1) := by
  intro h
  have bad := h 1 1 (by decide)
  revert bad
  decide

example : ¬ (∀ (a b c d : ℕ) (_hab : a ≤ b) (_hc : c < a) (_hd : d < a), c+d < a+b-2) := by
  intro h
  have bad := h 2 2 1 1 (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (a b : ℕ) (_h : a+b=0), a=0 ∧ b=1) := by
  intro h
  have bad := h 0 0 (by decide)
  revert bad
  decide

example : ¬ (∀ (a b : ℕ) (_h : a ≤ b) (_g : b ≤ a), False) := by
  intro h
  have bad := h 1 1 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (j i : ℤ) (_h : j+2*i = -1) (k : ℤ), (j+2*k ≤ -1 ↔ k < i)) := by
  intro h
  have bad := h (-1) 0 (by decide) 0
  revert bad
  decide

example : ¬ (∀ (a b c : ℕ) (_h : 4 ≤ a) (_g : 4 ≤ b) (_u : 4 ≤ c), 13 ≤ a+b+c) := by
  intro h
  have bad := h 4 4 4 (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (a b c : ℕ) (_h : 4 ≤ a) (_g : 4 ≤ b) (_u : 4 ≤ c) (_t : a+b+c ≤ 12), a=4 ∧ b=4 ∧ c=5) := by
  intro h
  have bad := h 4 4 4 (by decide) (by decide) (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (d : ℤ) (_h : 4*(d-1) ≤ 8-2), d ≤ 1) := by
  intro h
  have bad := h 2 (by decide)
  revert bad
  decide

example : ¬ (∀ (d : ℤ) (_h : 4*(d-1) ≤ 10-2), d ≤ 2) := by
  intro h
  have bad := h 3 (by decide)
  revert bad
  decide

example : ¬ (∀ (d : ℤ) (_h : 4*(d-1) ≤ 12-2), d ≤ 2) := by
  intro h
  have bad := h 3 (by decide)
  revert bad
  decide

example : ¬ (∀ (d : ℤ) (_h : 3*(d-1) ≤ 14-2), d ≤ 4) := by
  intro h
  have bad := h 5 (by decide)
  revert bad
  decide

example : ¬ (∀ (d : ℤ) (_h : 3*(d-1) ≤ 16-2), d ≤ 4) := by
  intro h
  have bad := h 5 (by decide)
  revert bad
  decide

example : ¬ (∀ (d w : ℤ), 4*(d-1) > w-2 ↔ d ≥ (w-2)/4+3) := by
  intro h
  have bad := h 5 14
  revert bad
  decide

example : ¬ (∀ (d n : ℤ) (_h : d-1 ≤ n-2), d < n-1) := by
  intro h
  have bad := h 5 6 (by decide)
  revert bad
  decide

example : ¬ (∀ (a b : ℕ) (_h : a ≤ 14) (_g : b ≤ 4), a+b ≤ 17) := by
  intro h
  have bad := h 14 4 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (d : ℤ) (_h : d-1 ≤ 19-2) (_g : 18 ≤ d), False) := by
  intro h
  have bad := h 18 (by decide) (by decide)
  revert bad
  decide

example : ¬ (∀ (m j : ℤ) (_hm : j ≤ 2*m), j < 2*m+0) := by
  intro h
  have bad := h 2 4 (by decide)
  revert bad
  decide

example : ¬ (∀ (j : ℤ) (_h : 2*j ≤ 0), j < 0) := by
  intro h
  have bad := h 0 (by decide)
  revert bad
  decide

example : ¬ (∀ (c m : ℤ) (_hm : c < m), m+c < 2*m-1) := by
  intro h
  have bad := h 1 2 (by decide)
  revert bad
  decide
