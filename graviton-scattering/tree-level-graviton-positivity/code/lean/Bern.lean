import Joint.Core
namespace Cert
abbrev P := List ℤ
def plus : P → P → P
| [], q => q
| p, [] => p
| a::p, b::q => (a+b)::plus p q

def times (c : ℤ) (p : P) := p.map (fun x => c*x)
def sh (c : ℤ) : P → P
| [] => []
| a::p => let q := sh c p; plus (a::q) (times c q)
def half : P → P
| [] => []
| a::p => (2^p.length*a)::half p
def controls (p : P) := sh 1 p.reverse

def test : ℕ → P → Bool
| 0, p => (controls p).all (fun t => decide (0 ≤ t))
| n+1, p => (controls p).all (fun t => decide (0 ≤ t)) ||
             (test n (half p) && test n (sh 1 (half p)))

noncomputable section
def ev (x : ℝ) : P → ℝ
| [] => 0
| a::p => a + x * ev x p

theorem ep (x : ℝ) (p q : P) : ev x (plus p q) = ev x p + ev x q := by
  induction p generalizing q with
  | nil => simp [plus,ev]
  | cons a p ih =>
    cases q with
    | nil => simp [plus,ev]
    | cons b q => simp only [plus,ev,Int.cast_add,ih]; ring

theorem et (x : ℝ) (c : ℤ) (p : P) : ev x (times c p) = c * ev x p := by
  induction p with
  | nil => simp [times,ev]
  | cons a p ih => simp only [times] at *; simp only [List.map_cons,ev,Int.cast_mul,ih]; ring

theorem es (x : ℝ) (c : ℤ) (p : P) : ev x (sh c p) = ev (x+c) p := by
  induction p with
  | nil => simp [sh,ev]
  | cons a p ih => simp only [sh,ep,et,ev,ih]; ring

theorem eh (x : ℝ) (p : P) : ev x (half p) = 2^p.length * ev (x/2) p / 2 := by
  induction p with
  | nil => simp [half,ev]
  | cons a p ih =>
    simp only [half,ev,ih,Int.cast_mul,Int.cast_pow,Int.cast_ofNat,List.length_cons,pow_succ]
    ring

theorem ea (x : ℝ) (p q : P) : ev x (p++q) = ev x p + x^p.length * ev x q := by
  induction p with
  | nil => simp [ev]
  | cons a p ih => simp only [List.cons_append,ev,ih,List.length_cons,pow_succ]; ring

theorem er (x : ℝ) (hx : x ≠ 0) (p : P) :
    x * ev x p.reverse = x^p.length * ev x⁻¹ p := by
  induction p with
  | nil => simp [ev]
  | cons a p ih =>
    rw [List.reverse_cons, ea, mul_add, ih]
    simp only [ev,mul_zero,add_zero,List.length_reverse,List.length_cons,pow_succ]
    field_simp
    ring

theorem coeffs {p : P} (h : p.all (fun t => decide (0 ≤ t)) = true)
    {x : ℝ} (hx : 0 ≤ x) : 0 ≤ ev x p := by
  induction p with
  | nil => simp [ev]
  | cons a p ih =>
    simp only [List.all_cons,Bool.and_eq_true,decide_eq_true_eq] at h
    exact add_nonneg (by exact_mod_cast h.1 : (0:ℝ) ≤ a) (mul_nonneg hx (ih h.2))

theorem back (p : P) {x : ℝ} (hx : 0 < x)
    (h : 0 ≤ ev x⁻¹ p.reverse) : 0 ≤ ev x p := by
  have v := er x⁻¹ (by positivity) p
  rw [inv_inv] at v
  apply nonneg_of_mul_nonneg_right _ (pow_pos (inv_pos.mpr hx) p.length)
  rw [← v]; exact mul_nonneg (by positivity) h

theorem bern (p : P) {x : ℝ} (h0 : 0 ≤ x) (_h1 : x ≤ 1)
    (h : 0 ≤ ev (x⁻¹-1) (controls p)) (hz : 0 ≤ ev 0 p) : 0 ≤ ev x p := by
  rcases h0.eq_or_lt with he|hp
  · exact he ▸ hz
  apply back p hp
  simpa [controls,es] using h

theorem ct_zero {p : P} (h : (controls p).all (fun t => decide (0 ≤ t)) = true) :
    0 ≤ ev 0 p := by
  cases p with
  | nil => simp [ev]
  | cons a p =>
    have top : ∀ q : P, ∃ t, sh 1 (q ++ [a]) = t ++ [a] ∧ t.length = q.length := by
      intro q
      induction q with
      | nil => exact ⟨[], by simp [sh,plus,times]⟩
      | cons b q ih =>
        obtain ⟨t,ht,hl⟩ := ih
        have ext : ∀ r s : P, r.length = s.length →
            plus (r++[a]) s = plus r s ++ [a] := by
          intro r s
          induction r generalizing s with
          | nil => cases s <;> simp [plus]
          | cons z r ih =>
            cases s with
            | nil => simp
            | cons w s => simp [plus]; exact ih s
        have len : ∀ r s : P, r.length = s.length → (plus r s).length = r.length := by
          intro r s
          induction r generalizing s with
          | nil => cases s <;> simp [plus]
          | cons z r ih =>
            cases s with
            | nil => simp
            | cons w s => simp [plus]; exact ih s
        rw [List.cons_append, sh, ht]
        have hh : (b::t).length = (times 1 (t++[a])).length := by simp [times]
        exact ⟨_, ext (b::t) _ hh, by rw [len _ _ hh]; simp [hl]⟩
    obtain ⟨t,ht,_⟩ := top p.reverse
    simp only [controls,List.reverse_cons,ht,List.all_append,Bool.and_eq_true,List.all_cons,
      decide_eq_true_eq,List.all_nil,and_true] at h
    simpa [ev] using (show (0:ℝ) ≤ a by exact_mod_cast h.2)

theorem sound (n : ℕ) (p : P) (h : test n p = true)
    {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ 1) : 0 ≤ ev x p := by
  have base : ∀ q : P, (controls q).all (fun t => decide (0 ≤ t)) = true →
      ∀ y : ℝ, 0 ≤ y → y ≤ 1 → 0 ≤ ev y q := by
    intro q hv y hy hu
    rcases hy.eq_or_lt with he|hp
    · exact he ▸ ct_zero hv
    apply bern q hp.le hu _ (ct_zero hv)
    exact coeffs hv (sub_nonneg.mpr (one_le_inv₀ hp |>.mpr hu))
  induction n generalizing p x with
  | zero => exact base p (by simpa only [test] using h) x h0 h1
  | succ n ih =>
    simp only [test,Bool.or_eq_true,Bool.and_eq_true] at h
    rcases h with hh|⟨hl,hr⟩
    · exact base p hh x h0 h1
    have hh : 0 ≤ ev (2*x) (half p) := by
      by_cases h : 2*x ≤ 1
      · exact ih _ hl (by positivity) h
      · have u := ih _ hr (x := 2*x-1) (by linarith) (by linarith)
        simpa [es] using u
    rw [eh,show 2*x/2 = x by ring] at hh
    exact nonneg_of_mul_nonneg_right (by linarith only [hh] : 0 ≤ 2^p.length * ev x p)
      (by positivity)
end
end Cert
