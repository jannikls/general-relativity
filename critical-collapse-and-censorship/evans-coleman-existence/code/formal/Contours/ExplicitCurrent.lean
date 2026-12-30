module
public import Contours.Transport
public import Contours.Pairs

/-! Explicit polynomial currents and their relation to the branch tests.
The radial geometry, imaginary-pair inputs and analytic enclosures are
still supplied by the physical reduction and the interval proof. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction Charts Matrix Set

/-- Order of the four physical variables in the nested sum. -/
def axis : Four → ℕ
  | .inl (.inl (.inl _)) => 0
  | .inl (.inl (.inr _)) => 1
  | .inl (.inr _) => 2
  | .inr _ => 3

noncomputable def Run.diagonal (r : Run) (inner : Bool) (x : ℝ) (i : Four) : ℝ :=
  let p := r.weights.poly (axis i) x
  match axis i with
  | 0 => -p
  | 1 => p*(if inner then Real.exp (7*x) else -1)
  | 2 => -p*Real.exp (4*x)/16
  | _ => (1-x)*p*Real.exp (10*x-4*x^3)/16

noncomputable def Run.realPair (r : Run) (x : ℝ) (i j : Four) : ℝ :=
  match r.pair with
  | none => 0
  | some d =>
    match axis i,axis j with
    | 0,1 | 1,0 => d.first x
    | 2,3 | 3,2 => d.second x
    | _,_ => 0

/-- U is the real skew matrix, including its endpoint factors. -/
noncomputable def Run.initial (r : Run) (inner : Bool) (x : ℝ)
    (U : Four → Four → ℝ) : Form := fun i j ↦
  if i = j then r.diagonal inner x i else Complex.I * U i j

noncomputable def Run.adjust (r : Run) (x ε : ℝ) (B : Four → ℝ) (G : Form) : Form :=
  fun i j ↦ if i = j then 0 else
    r.gamma*Complex.I*ε*(clipped (10*x)*clipped ((56-100*x)/6):ℝ)*G i j / (B j - (B i:ℂ))

noncomputable def Run.matrix (r : Run) (x ε : ℝ) (B : Four → ℝ) (G H : Form) : Form :=
  fun i j ↦ H i j + r.adjust x ε B G i j + (ε:ℂ)*r.realPair x i j

theorem Run.off_support (r : Run) {x : ℝ} (hh : 1 ≤ Real.sqrt 3*x)
    (ε : ℝ) (B : Four → ℝ) (G : Form) : r.adjust x ε B G = 0 := by
  ext i j
  simp [adjust,clipped_support hh]

def Run.Normalized (r : Run) : Prop :=
  r.weights.valid = true ∧ ∀ d, r.pair = some d → d.valid = true

theorem Run.normalized_of_legal {r : Run} (h : r.legal = true) : r.Normalized := by
  refine ⟨?_,fun _ hd ↦ Run.pair_valid h hd⟩
  simp only [legal,Bool.and_eq_true] at h
  exact h.1.1.1

theorem Run.first_at_light {r : Run} (h : r.Normalized) (i j : Four) :
    r.realPair 1 i j = 0 := by
  unfold realPair
  cases hd : r.pair with
  | none => rfl
  | some d =>
    obtain ⟨_,_,h₃,h₄⟩ := Signed.ends (h.2 d hd)
    simp only
    split <;> first | exact h₃ | exact h₄ | rfl

theorem Run.light_weights {r : Run} (h : r.Normalized) (i : Four) :
    r.diagonal false 1 i =
      (match axis i with
       | 0 => -1
       | 1 => -1
       | 2 => -Real.exp 4/16
       | _ => 0) := by
  have hi : axis i < 4 := by
    rcases i with (((_|_)|_)|_) <;> norm_num [axis]
  unfold diagonal
  rw [(WeightData.light h.1 hi (by norm_num : (0:ℝ) ≤ 1) le_rfl).2]
  rcases i with (((_|_)|_)|_) <;> norm_num [axis]

theorem Run.modified_light {r : Run} (h : r.Normalized)
    (ε : ℝ) (B : Four → ℝ) (G H : Form) : r.matrix 1 ε B G H = H := by
  have hs : 1 ≤ Real.sqrt 3 * 1 := by
    rw [mul_one]
    norm_num
  have he := r.off_support hs ε B G
  ext i j
  simp [matrix,he,Run.first_at_light h]

theorem Run.adjust_pair (r : Run) {ε : ℝ} (he : ε ≠ 0) {B : Four → ℝ}
    {i j : Four} (hd : B j ≠ B i) (x : ℝ) (G : Form) :
    let K := r.adjust x ε B G i j
    G i j + ((-Complex.I)*B i/ε*K + K*(Complex.I*B j/ε)) =
      (1-r.gamma*(clipped (10*x)*clipped ((56-100*x)/6):ℂ))*G i j := by
  have h : i ≠ j := by rintro rfl; exact hd rfl
  simp only [adjust,h,ite_false, Complex.ofReal_mul]
  exact r.transport (by exact_mod_cast he) (by exact_mod_cast hd) _ _

end Contours
