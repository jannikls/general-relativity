import GRLean

/-! Compactified octants, low bit first. The external leaf judgments are
parameters of the cover theorem. The indexing, volumes, and completeness
of the subdivision itself are independent of these judgments. -/
namespace KdsAll.Cover
open GRLean

inductive Oct where
  | p | b
  | oct (c0 c1 c2 c3 c4 c5 c6 c7 : Oct)

def count (tag : ℕ) : Oct → ℕ
  | .p => if tag = 1 then 1 else 0
  | .b => if tag = 2 then 1 else 0
  | .oct a b₁ c d e f g h =>
    (if tag = 0 then 1 else 0) +
    count tag a + count tag b₁ + count tag c + count tag d +
    count tag e + count tag f + count tag g + count tag h

def height : Oct → ℕ
  | .p | .b => 0
  | .oct a b₁ c d e f g h =>
    1 + max (max (max (height a) (height b₁)) (max (height c) (height d)))
      (max (max (height e) (height f)) (max (height g) (height h)))

def leaves : Oct → ℕ → ℕ
  | .p, k | .b, k => if k = 0 then 1 else 0
  | .oct _ _ _ _ _ _ _ _, 0 => 0
  | .oct a b₁ c d e f g h, k+1 =>
    leaves a k + leaves b₁ k + leaves c k + leaves d k +
    leaves e k + leaves f k + leaves g k + leaves h k

def profile (t : Oct) : List ℚ := (List.range 8).map (fun i => (leaves t i : ℚ))
def mass (t : Oct) : ℚ := (profile t).foldr (fun a z => a+z/8) 0

def every (F : Bool → QInterval → QInterval → QInterval → Prop) :
    Oct → QInterval → QInterval → QInterval → Prop
  | .p, i,j,k => F false i j k
  | .b, i,j,k => F true i j k
  | .oct a b₁ c d e f g h, i,j,k =>
    every F a i.left j.left k.left ∧ every F b₁ i.right j.left k.left ∧
    every F c i.left j.right k.left ∧ every F d i.right j.right k.left ∧
    every F e i.left j.left k.right ∧ every F f i.right j.left k.right ∧
    every F g i.left j.right k.right ∧ every F h i.right j.right k.right

theorem cover {F : Bool → ℝ → ℝ → ℝ → Prop} (t : Oct) {i j k : QInterval}
    (ok : every (fun label a b c => ∀ x y z : ℝ,
      a.Mem x → b.Mem y → c.Mem z → F label x y z) t i j k)
    {x y z : ℝ} (hx : i.Mem x) (hy : j.Mem y) (hz : k.Mem z) :
    F false x y z ∨ F true x y z := by
  induction t generalizing i j k with
  | p => exact Or.inl (ok _ _ _ hx hy hz)
  | b => exact Or.inr (ok _ _ _ hx hy hz)
  | oct _ _ _ _ _ _ _ _ ia ib ic id ie iff' ig ih =>
    obtain ⟨a,b,c,d,e,f,g,h⟩ := ok
    rcases QInterval.bisect_sound hz with l|r <;>
      rcases QInterval.bisect_sound hy with m|n <;>
      rcases QInterval.bisect_sound hx with u|v
    · exact ia a u m l
    · exact ib b v m l
    · exact ic c u n l
    · exact id d v n l
    · exact ie e u m r
    · exact iff' f v m r
    · exact ig g u n r
    · exact ih h v n r

end KdsAll.Cover
