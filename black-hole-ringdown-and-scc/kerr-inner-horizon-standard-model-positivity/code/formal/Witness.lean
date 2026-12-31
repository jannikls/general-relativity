import Bridge
import SmallSpin
open Set Matter Endpoint
set_option maxHeartbeats 15000000
set_option maxRecDepth 65536
namespace Ref
noncomputable def U (a : ℝ) := (κ a ^ 2)⁻¹
theorem un (a : ℝ) : 0 ≤ U a := inv_nonneg.mpr (sq_nonneg _)
theorem pk (a : ℝ) (hp : 0 < κ a) : κ a ^ 2 * U a = 1 :=
  mul_inv_cancel₀ (pow_ne_zero 2 hp.ne')
theorem free (l : Loss) {v : ℝ} (h : 0 ≤ v) : Paid l v := by
  refine ⟨0,0,0,0,le_rfl,le_rfl,le_rfl,le_rfl,?_,?_,?_,?_,?_⟩
  all_goals first | positivity | linarith
theorem coarse (i : KerrCover.Row) (x : ℝ) (big : 1000 ≤ x)
    (bd : i.floor ≤ 1000000000) : KerrCover.Estimate i x := by
  have b : (i.floor:ℝ) ≤ 1000000000 := by exact_mod_cast bd
  refine ⟨i.floor,0,0,0,0,le_rfl,?_,?_,?_,?_,?_⟩
  all_goals first | positivity | linarith
theorem fresh (s : List FiniteSpin.Row) (b : s.all (fun r => decide (r.gain ≤ 1000000000)) = true) :
    FiniteSpin.Inputs (fun a _ => 1000 + U a) s := by
  intro i hi a _ _ θ _
  have j := List.all_eq_true.mp b i hi
  have h : i.gain ≤ 1000000000 := of_decide_eq_true j
  have v : (i.gain:ℝ) ≤ 1000000000 := by exact_mod_cast h
  refine ⟨i.gain,0,0,0,0,le_rfl,?_,?_,?_,?_,?_⟩
  all_goals first | positivity | linarith [un a]
theorem consistent : ∃ O G P W : Bridge.Field,
    Complete.Inputs G P W ∧ CapMatter.Inputs O G P W ∧
    FiniteSpin.Inputs G Bridge.east ∧ FiniteSpin.Inputs G Bridge.west ∧
    Bridge.Matter P W := by
  refine ⟨fun _ _ => 1000,fun a _ => 1000 + U a,fun a _ => U a,fun _ _ => 0,
    ?_,⟨?_,?_⟩,fresh _ (by decide),fresh _ (by decide),⟨?_,?_⟩⟩
  · intro i hi a _ θ _
    have chk : Complete.ledger270.all (fun r => decide (r.gain ≤ 1000000000)) = true := by decide
    have h : i.gain ≤ 1000000000 := of_decide_eq_true (List.all_eq_true.mp chk i hi)
    exact ⟨coarse _ _ (by linarith [un a]) h, free _ (un a), free _ le_rfl⟩
  · intro i hi a ha ht θ _
    have chk : capRows.all (fun r => decide (r.floor ≤ 1000000000 ∧
        nano r ≤ 1000000000 ∧ 1000 ≤ r.r)) = true := by decide
    have h : i.floor ≤ 1000000000 ∧ nano i ≤ 1000000000 ∧ 1000 ≤ i.r :=
      of_decide_eq_true (List.all_eq_true.mp chk i hi)
    have t : (nano i:ℝ) ≤ 1000000000 := by exact_mod_cast h.2.1
    refine ⟨coarse _ _ le_rfl h.1,?_⟩
    rw [add_sub_cancel_left,pk a (kRange h.2.2 ha.1 ht).1]
    linarith
  · intro a ha θ _
    have hp := (kRange (r:=1040) (by decide) (Endpoint.seam.le.trans ha.1) ha.2).1
    refine ⟨0,free _ le_rfl,free _ le_rfl,?_⟩
    rw [sub_zero,pk a hp]
    norm_num
  all_goals intro a _ θ _; constructor <;> linarith [un a]

open SmallSpin
noncomputable def profile (c y x : ℝ) := if x = 0 then y else c/x^3
theorem matched (c y : ℝ) : Matches (profile c y) c := by
  intro r hr
  have h := (thresholdPositive.trans_le hr).ne'
  simp only [profile,h,↓reduceIte]
  rw [mul_div_cancel₀ _ (pow_ne_zero 3 h),sub_self,abs_zero]
  unfold allowance
  positivity
theorem arbitraryZero (y : ℝ) : ∃ g p w : ℝ, ∃ G P W : Profile,
    Landau g p w ∧ Matches G g ∧ Matches P p ∧ Matches W w ∧
    sm G P W 1 0 = y ∧ sm G P W 3 0 = y := by
  refine ⟨0.19535373,-0.000814919,-0.000337932,profile _ y, profile _ 0,
    profile _ 0,?_,matched _ _,matched _ _,matched _ _,?_,?_⟩
  · constructor <;> norm_num [mem_Icc]
  all_goals simp [sm,profile]
#print axioms consistent
#print axioms arbitraryZero
end Ref
