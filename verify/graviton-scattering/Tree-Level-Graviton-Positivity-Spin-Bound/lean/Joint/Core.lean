import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.FieldSimp
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Data.Nat.Choose.Basic

-- The two channels, their kernels and the common measure.
set_option linter.concreteInstances false
noncomputable section
namespace QG

-- A is false and B is true. Sign averaging in A allows both parities at one node.
structure Atom where
  B : Bool
  J : ℕ
  x : ℝ

def Admiss (a : Atom) : Prop :=
  (if a.B then 4 ≤ a.J else a.J % 2 = 0) ∧ 0 < a.x ∧ a.x ≤ 1

def cas (j : ℕ) : ℝ := (j : ℝ) * (j + 1)
def K (B : Bool) (L x : ℝ) : ℝ := if B then x * (21 - L) else -x * L

-- Ordered coefficient minus its transpose. Each product is the Jacobi
-- numerator divided by (k!)². Total degree fixes the power of x.
def jac (L : ℝ) (ell k : ℕ) : ℝ :=
  (∏ r ∈ Finset.range k, (L - (ell + r : ℝ) * (ell + r + 1))) / (Nat.factorial k : ℝ)^2

def ordered (B : Bool) (L : ℝ) (i j : ℕ) : ℝ :=
  if B then jac L 4 j else
    ∑ k ∈ Finset.range (j+1), (-1 : ℝ)^(i+j-k) * Nat.choose (i+j-k) i * jac L 0 k

def diff (i j : ℕ) (B : Bool) (L x : ℝ) : ℝ :=
  x^(i+j) * (ordered B L i j - ordered B L j i)

def mass (_ : Atom) : ℝ := 1
def inB (a : Atom) : ℝ := if a.B then 1 else 0
def inB4 (a : Atom) : ℝ := if a.B && a.J == 4 then 1 else 0

def exchange (a : Atom) : ℝ := K a.B (cas a.J) a.x

open MeasureTheory
set_option linter.concreteInstances false
variable [MeasurableSpace Atom] {μ : Measure Atom}

def row (n : Bool → ℝ → ℝ → ℝ) (a : Atom) : ℝ := n a.B (cas a.J) a.x

structure Mean (μ : Measure Atom) (f : Atom → ℝ) (m : ℝ) : Prop where
  integrable : Integrable f μ
  value : (∫ a, f a ∂μ) = m

variable {f g : Atom → ℝ} {m n : ℝ}

theorem Mean.add (hf : Mean μ f m) (hg : Mean μ g n) :
    Mean μ (fun a => f a + g a) (m+n) :=
  ⟨hf.integrable.add hg.integrable, by rw [integral_add hf.integrable hg.integrable, hf.value, hg.value]⟩

theorem Mean.sub (hf : Mean μ f m) (hg : Mean μ g n) :
    Mean μ (fun a => f a - g a) (m-n) :=
  ⟨hf.integrable.sub hg.integrable, by rw [integral_sub hf.integrable hg.integrable, hf.value, hg.value]⟩

theorem Mean.scale (hf : Mean μ f m) (r : ℝ) :
    Mean μ (fun a => r * f a) (r*m) :=
  ⟨hf.integrable.const_mul r, by rw [integral_const_mul, hf.value]⟩

theorem Mean.nonneg (hf : Mean μ f m) (h : ∀ᵐ a ∂μ, 0 ≤ f a) : 0 ≤ m :=
  hf.value ▸ integral_nonneg_of_ae h

theorem Mean.vanish (hf : Mean μ f 0) (h : ∀ᵐ a ∂μ, f a ≤ 0) :
    ∀ᵐ a ∂μ, f a = 0 := by
  have he := (integral_eq_iff_of_ae_le hf.integrable (integrable_zero Atom ℝ μ) h).mp
    (by simpa using hf.value)
  exact he

-- In particular, the projected sign hypothesis follows from a pointwise
-- A sign average in [-1,1], zero on B.
theorem projected_sign {σ : Atom → ℝ} {h b : ℝ} (hs : Mean μ σ h)
    (hb : Mean μ inB b) (ho : Mean μ mass 1)
    (hσ : ∀ᵐ a ∂μ, |σ a| ≤ 1 - inB a) : b ≤ 1 - |h| := by
  have h₁ := ((ho.sub hb).sub hs).nonneg (by
    filter_upwards [hσ] with a ha using sub_nonneg.mpr ((le_abs_self _).trans ha))
  have h₂ := ((ho.sub hb).add hs).nonneg (by
    filter_upwards [hσ] with a ha
    change 0 ≤ 1 - inB a + σ a
    linarith [(neg_le_abs _).trans ha])
  rw [le_sub_comm]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

end QG
