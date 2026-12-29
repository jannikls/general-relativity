import ICb8
import ICs8
import ICg8
import ICb10
import ICs10
import ICg10
import ICb22
import ICs22
import ICg22
import ICb28
import ICs28
import ICg28
import ICb32
import ICs32
import ICg32
import Joint.Complete
import Example32

noncomputable section
namespace QG
open MeasureTheory
set_option linter.concreteInstances false

def B32 : ℝ := 830056546233739153797178784387000391942763617271176887237177432160 /
  1147184434906478542100979535455055422542697924080674719253081566731
def S32 : ℝ := 23474449836927012268019762001894807464444672434139617851730131 /
  32279087688831579653176797454961330155210693642179201969142192
def G32 : ℝ := 3756418336570864348079392920985359666824001632602481195145577060309774800 /
  5127754406674795928519544751792230041014045791510228722517007934268377491
def lower : ℝ := 7235598051851984238300800167054867 / 10^34

theorem reduced32 [MeasurableSpace Atom] {μ : Measure Atom} {q : ℝ}
    (H : Cert.Reduced μ q 32) (one : Mean μ mass 1) :
    q ≤ B32 ∧ q - lower < 1147/10^15 := by
  have h : q ≤ B32 := by simpa only [B32,mul_one] using (Cb32.bound H one).1
  have w : B32 - lower < 1147/10^15 := by norm_num [B32,lower]
  exact ⟨h,lt_of_le_of_lt (sub_le_sub_right h _) w⟩

theorem Joint.prices32 [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ}
    (H : Joint μ q h w 32) : q < min B32 (S32*(1-|h|)) ∧ q < G32*w :=
  ⟨lt_min (H.b32 le_rfl) (H.s32 le_rfl),H.g32 le_rfl⟩

attribute [local instance] Wit.waves
theorem compatible32 :
    ∃ q w, Joint (Wit.μ Wit.extra) q 0 w 32 ∧ Compatible (Wit.μ Wit.extra) q 0 w ∧
      0 < q ∧ q < min B32 (S32*(1-|0|)) ∧ q < G32*w := by
  obtain ⟨q,w,H⟩ := Wit.joint32
  exact ⟨q,w,H,H.compatibility (by decide),H.positive,H.prices32⟩

end QG
#print axioms QG.reduced32
#print axioms QG.Joint.prices32
#print axioms QG.compatible32
