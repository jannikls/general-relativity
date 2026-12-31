import Assembly

namespace Bridge
open Assembly KerrLift

abbrev Row := ℕ × ℕ × ℕ × ℕ
abbrev Reading := ℕ × ℕ × ℕ

/-- All raw inputs are directed integers at 10^-14. -/
structure Run where
  direct : List Reading
  translated : List Reading
  gain : ℕ
  lowBand : ℕ
  highBand : ℕ
  thermal : ℕ
  tail : ℕ
  net : ℕ

def losses (r : Run) := r.lowBand + r.highBand + r.thermal + r.tail

def compareRows : List Row → List Reading → Bool
  | [], [] => true
  | (x,y,f,_)::xs, (u,v,g)::ys =>
    x == u && y == v && decide (10000 * f ≤ g) && compareRows xs ys
  | _, _ => false

def valid (r : Run) : Bool :=
  compareRows directRows r.direct &&
  compareRows (farRows ++ midRows) r.translated &&
  decide (losses r + 560000000000 ≤ r.gain) &&
  decide (r.gain ≤ losses r + r.net) &&
  decide (losses r + r.net ≤ r.gain + 5)

theorem read_row (s : List Row) (t : List Reading)
    (h : compareRows s t = true) (r : Row) (hr : r ∈ s) :
    ∃ n : ℕ, (r.1, r.2.1, n) ∈ t ∧ 10000*r.2.2.1 ≤ n := by
  induction s generalizing t with
  | nil => simp at hr
  | cons a xs ih =>
    obtain ⟨x,y,f,c⟩ := a
    cases t with
    | nil => simp [compareRows] at h
    | cons b ys =>
      obtain ⟨u,v,g⟩ := b
      simp only [compareRows, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at h
      obtain ⟨⟨⟨hu,hv⟩,hf⟩,htt⟩ := h
      rcases List.mem_cons.mp hr with e | e
      · subst r
        exact ⟨g, List.mem_cons.mpr (Or.inl (by simp [hu,hv])), hf⟩
      · obtain ⟨n,hn,le⟩ := ih ys htt e
        exact ⟨n, List.mem_cons_of_mem _ hn, le⟩

theorem lower_after_charge (f n k : ℕ) (h : 10000*f ≤ n) :
    (f:ℝ)/10^10 - (k:ℝ)/10^10 ≤ (n:ℝ)/10^14 - (k:ℝ)/10^10 := by
  have h' : (10000:ℝ)*f ≤ n := by exact_mod_cast h
  linarith

theorem outer_after_charge (r : Run) (h : valid r = true) :
    (56:ℝ)/10^4 - 3/10^6 ≤ ((r.gain:ℝ) - (losses r:ℝ))/10^14 - 3/10^6 := by
  simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at h
  have h' : (losses r:ℝ) + 560000000000 ≤ r.gain := by exact_mod_cast h.1.1.2
  linarith

/-- Analytic interpretation of one run, separate from the integer tests. -/
structure Interpretation (r : Run) (C : ℝ → ℝ → ℝ) : Prop where
  direct : ∀ (x y n : ℕ), (x,y,n) ∈ r.direct → ∀ a z, 0 < a → a ≤ a0 →
    (x:ℝ)/1000 ≤ z → z ≤ (y:ℝ)/1000 →
    (n:ℝ)/10^14 - 700000/10^10 ≤ a^6 * C a (z*a)
  translated : ∀ (x y n : ℕ), (x,y,n) ∈ r.translated → ∀ a z g, 0 < a → a ≤ a0 →
    0 < g → z*g^2 = 1 → z ≤ 10^6 → (x:ℝ)/1000 ≤ g → g ≤ (y:ℝ)/1000 →
    (n:ℝ)/10^14 - (if x < 100 then 20000000 else 12500000)/10^10 ≤ z^3*(a^6*C a (z*a))
  exterior : ∀ a z rho, 0 < a → a ≤ a0 → 10^6 ≤ z → z*a ≤ 1 → 0 < rho →
    rho^2 = 1+z^2 → ((r.gain:ℝ) - (losses r:ℝ))/10^14 - 3/10^6 ≤ a^6*C a (z*a)*rho^3

theorem direct_prices : directRows.all (fun r => r.2.2.2 == 700000) = true := by decide +kernel

theorem translated_prices : (farRows ++ midRows).all
    (fun r => r.2.2.2 == (if r.1 < 100 then 20000000 else 12500000)) = true := by decide +kernel

theorem regions_of_run (r : Run) (C : ℝ → ℝ → ℝ) (h : valid r = true)
    (H : Interpretation r C) : Regions C := by
  have h' := h
  simp only [valid, Bool.and_eq_true] at h'
  refine ⟨?_, ?_, ?_⟩
  · intro j hj a z ha hc hz hz'
    obtain ⟨n,hn,hle⟩ := read_row _ _ h'.1.1.1.1 j hj
    have e : j.2.2.2 = 700000 := by
      simpa only [beq_iff_eq] using List.all_eq_true.mp direct_prices j hj
    rw [e]
    have p := lower_after_charge _ _ 700000 hle
    apply p.trans
    norm_num
    have q := H.direct _ _ _ hn a z ha hc hz hz'
    norm_num at q
    exact q
  · intro j hj a z g ha hc hg he ht hz hz'
    obtain ⟨n,hn,hle⟩ := read_row _ _ h'.1.1.1.2 j hj
    have e : j.2.2.2 = (if j.1 < 100 then 20000000 else 12500000) := by
      simpa only [beq_iff_eq] using List.all_eq_true.mp translated_prices j hj
    apply (lower_after_charge _ _ j.2.2.2 hle).trans
    rw [e]
    have q := H.translated _ _ _ hn a z g ha hc hg he ht hz hz'
    split <;> rename_i hh <;> simp only [hh, ite_true, ite_false, Nat.cast_ofNat] at q ⊢ <;> exact q
  · intro a z rho ha hc hz hx hr he
    exact (outer_after_charge r h).trans (H.exterior a z rho ha hc hz hx hr he)

end Bridge

