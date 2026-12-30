module
public import Reduction.Resolvent

/-!
ModeBounds's 617 rows compressed by consecutive degrees. Degrees use [first,stop).
Coordinates and outer radii are integer thousandths. Each disk is sampled at
half the outer radius.
-/
@[expose] public section
namespace Reduction

structure Band where
  lo : ℕ
  hi : ℕ
  r : ℕ

noncomputable def Band.y (b : Band) : ℝ := ((b.lo:ℝ) + b.hi) / 2000
noncomputable def Band.R (b : Band) : ℝ := (b.r:ℝ) / 1000

def Band.valid (b : Band) : Bool := decide (
  b.lo < b.hi ∧ b.hi^2 + b.lo^2 + 9002^2 < b.r^2 + 2*b.lo*b.hi ∧
  2*b.r + 2000 ≤ b.lo + b.hi ∧ b.r ≤ 614000 ∧
  (b.r ≤ 560000 ∨ 4*b.r^2 + 13000000000 ≤ (b.lo + b.hi)^2))

def contiguous : ℕ → List Band → Bool
  | start, [] => decide (start = 945000)
  | start, b :: bs => decide (b.lo = start) && contiguous b.hi bs

structure Family where
  first : ℕ
  stop : ℕ
  start : ℕ
  cap : ℕ
  bands : List Band

def Family.valid (g : Family) : Bool :=
  contiguous g.start g.bands && g.bands.all Band.valid && decide (
    (g.cap = 0 ∧ (
      (g.first = 0 ∧ g.stop = 1 ∧ g.start ≤ 29700) ∨
      (g.first = 1 ∧ g.stop = 2 ∧ g.start ≤ 45640) ∨
      (g.stop ≤ 16 ∧ g.start ≤ 15495) ∨
      (16 ≤ g.first ∧ g.stop ≤ 28 ∧ g.start ≤ 15630) ∨
      (28 ≤ g.first ∧ g.stop ≤ 108 ∧ g.start ≤ 15740))) ∨
    (0 < g.cap ∧ g.start^2 + 8900^2 ≤ (1000*g.cap)^2))

def consecutive : ℕ → List Family → Bool
  | n, [] => decide (n = 194)
  | n, g :: gs => decide (g.first = n ∧ n < g.stop) && consecutive g.stop gs

def plan : List Family :=
  [⟨0, 1, 29700, 0, [⟨29700, 83100, 54154⟩, ⟨83100, 243300, 160453⟩, ⟨243300, 723900, 480685⟩, ⟨723900, 945000, 221284⟩]⟩,
   ⟨1, 2, 45640, 0, [⟨45640, 130920, 85754⟩, ⟨130920, 386760, 255999⟩, ⟨386760, 945000, 558313⟩]⟩,
   ⟨2, 16, 15495, 0, [⟨15495, 40485, 26562⟩, ⟨40485, 115455, 75509⟩, ⟨115455, 340365, 225091⟩, ⟨340365, 945000, 604703⟩]⟩,
   ⟨16, 28, 15630, 0, [⟨15630, 40890, 26817⟩, ⟨40890, 116670, 76313⟩, ⟨116670, 344010, 227519⟩, ⟨344010, 945000, 601058⟩]⟩,
   ⟨28, 108, 15740, 0, [⟨15740, 41220, 27024⟩, ⟨41220, 117660, 76969⟩, ⟨117660, 346980, 229497⟩, ⟨346980, 945000, 598088⟩]⟩,
   ⟨108, 112, 33849, 35, [⟨33849, 95547, 62352⟩, ⟨95547, 280641, 185313⟩, ⟨280641, 835923, 555355⟩, ⟨835923, 945000, 109448⟩]⟩,
   ⟨112, 118, 46149, 47, [⟨46149, 132447, 86767⟩, ⟨132447, 391341, 259051⟩, ⟨391341, 945000, 553733⟩]⟩,
   ⟨118, 124, 64387, 65, [⟨64387, 187161, 123104⟩, ⟨187161, 555483, 368432⟩, ⟨555483, 945000, 389622⟩]⟩,
   ⟨124, 132, 85538, 86, [⟨85538, 250614, 165322⟩, ⟨250614, 745842, 495310⟩, ⟨745842, 945000, 199362⟩]⟩,
   ⟨132, 140, 113652, 114, [⟨113652, 334956, 221488⟩, ⟨334956, 945000, 610111⟩]⟩,
   ⟨140, 150, 144726, 145, [⟨144726, 428178, 283595⟩, ⟨428178, 945000, 516901⟩]⟩,
   ⟨150, 162, 189791, 190, [⟨189791, 563373, 373691⟩, ⟨563373, 945000, 381734⟩]⟩,
   ⟨162, 170, 249841, 250, [⟨249841, 743523, 493765⟩, ⟨743523, 945000, 201679⟩]⟩,
   ⟨170, 180, 309872, 310, [⟨309872, 923616, 613811⟩, ⟨923616, 945000, 23202⟩]⟩,
   ⟨180, 194, 399900, 400, [⟨399900, 945000, 545175⟩]⟩]

theorem plan_check : consecutive 0 plan = true ∧ plan.all Family.valid = true ∧
    (plan.map fun g ↦ (g.stop-g.first)*g.bands.length).sum = 617 := by
  decide

theorem plan_valid {g : Family} (hg : g ∈ plan) : g.valid = true :=
  List.all_eq_true.mp plan_check.2.1 g hg

theorem band_valid {g : Family} (hg : g ∈ plan) {b : Band} (hb : b ∈ g.bands) :
    b.valid = true := by
  have h := plan_valid hg
  simp only [Family.valid, Bool.and_eq_true] at h
  exact List.all_eq_true.mp h.1.2 b hb

theorem find_family {n l : ℕ} {gs : List Family} (hc : consecutive n gs = true)
    (hl : n ≤ l) (hu : l < 194) : ∃ g ∈ gs, g.first ≤ l ∧ l < g.stop := by
  induction gs generalizing n with
  | nil =>
    simp [consecutive] at hc
    omega
  | cons g gs ih =>
    simp only [consecutive, Bool.and_eq_true, decide_eq_true_eq] at hc
    rcases lt_or_ge l g.stop with h|h
    · exact ⟨g, List.mem_cons_self, hc.1.1.le.trans hl, h⟩
    obtain ⟨f,hf,he⟩ := ih hc.2 h
    exact ⟨f, List.mem_cons_of_mem _ hf, he⟩

theorem find_band {n : ℕ} {bs : List Band} (hc : contiguous n bs = true)
    {t : ℝ} (hl : (n:ℝ) ≤ t) (hu : t < 945000) :
    ∃ b ∈ bs, (b.lo:ℝ) ≤ t ∧ t ≤ b.hi := by
  induction bs generalizing n with
  | nil =>
    simp [contiguous] at hc
    subst n
    norm_num at hl
    exact (hu.not_ge hl).elim
  | cons b bs ih =>
    simp only [contiguous, Bool.and_eq_true, decide_eq_true_eq] at hc
    rcases le_or_gt t (b.hi:ℝ) with h|h
    · exact ⟨b, List.mem_cons_self, by rw [hc.1]; exact hl, h⟩
    obtain ⟨f,hf,he⟩ := ih hc.2 h.le
    exact ⟨f, List.mem_cons_of_mem _ hf, he⟩

theorem sampling_disk {b : Band} (hb : b.valid = true) {s : ℂ}
    (h1 : -0.001 ≤ s.re) (h2 : s.re ≤ 8.9)
    (h3 : (b.lo:ℝ) ≤ 1000*s.im) (h4 : 1000*s.im ≤ b.hi) :
    (s.re-4.5)^2 + (s.im-b.y)^2 < (b.R/2)^2 := by
  simp only [Band.valid, decide_eq_true_eq] at hb
  have h : (b.hi:ℝ)^2 + b.lo^2 + 9002^2 < (b.r:ℝ)^2 + 2*b.lo*b.hi := by
    exact_mod_cast hb.2.1
  have hr : (s.re-4.5)^2 ≤ (4.501:ℝ)^2 := by nlinarith
  have hi := mul_nonneg (sub_nonneg.mpr h3) (sub_nonneg.mpr h4)
  unfold Band.R Band.y
  nlinarith only [h, hr, hi]

theorem disk_envelope {b : Band} (hb : b.valid = true) :
    b.R ≤ 614 ∧ 0 ≤ b.R ∧ b.R + 1 ≤ b.y ∧ (b.R ≤ 560 ∨ 3250 ≤ b.y^2 - b.R^2) := by
  simp only [Band.valid, decide_eq_true_eq] at hb
  obtain ⟨_,_,h1,h2,h3⟩ := hb
  have hy : 2*(b.r:ℝ) + 2000 ≤ (b.lo:ℝ) + b.hi := by exact_mod_cast h1
  have hu : (b.r:ℝ) ≤ 614000 := by exact_mod_cast h2
  unfold Band.R Band.y
  refine ⟨by linarith, by positivity, by linarith, ?_⟩
  rcases h3 with h|h
  · have hx : (b.r:ℝ) ≤ 560000 := by exact_mod_cast h
    exact Or.inl (by linarith)
  have hx : 4*(b.r:ℝ)^2 + 13000000000 ≤ ((b.lo:ℝ) + b.hi)^2 := by exact_mod_cast h
  exact Or.inr (by nlinarith only [hx])

theorem table_gap {g : Family} (hg : g ∈ plan) {b : Band} (hb : b ∈ g.bands)
    {d : ℝ} (hd : 0 ≤ d) (hu : d ≤ 1.480741)
    {μ z : ℂ} (hre : μ.re ≤ 0) (him : μ.im^2 = (d*b.y)^2)
    (hp : ‖z-μ‖ ≤ d*b.R) {j : ℕ} (hj : 313 ≤ j) :
    56 < ‖(j:ℂ)-z‖ := by
  obtain ⟨hR,h0,hy,hcase⟩ := disk_envelope (band_valid hg hb)
  exact shifted_gap hd (hu.trans (by norm_num)) hR h0 (by linarith) hcase hre him hp hj

end Reduction
