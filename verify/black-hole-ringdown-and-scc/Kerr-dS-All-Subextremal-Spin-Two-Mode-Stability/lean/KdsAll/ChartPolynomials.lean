import Mathlib.Tactic

/-! Integer certificates for the five charts of Corner Closure §4.
Rows increase in the exponent of u, columns in the exponent of v.
The exact rational substitutions are checked by identities over ℝ. -/
namespace KdsAll.Charts
noncomputable section

def D (x c : ℝ) := 1 + x + x^2 + c*(1+x) + c^2
def d (x c : ℝ) := 1 + x + c
def E₀ (x c : ℝ) := 1 + x + 2*d x c
def J (x c : ℝ) := (x+d x c)*(c-1) + 3*(1+d x c)*(c-x)
def H (x c : ℝ) := d x c * (2*d x c-c) + x
def bracket (x c : ℝ) := D x c * (2*x + d x c + x*d x c) - E₀ x c * x*c
def den (x c : ℝ) := (x+d x c)*(1+d x c)*(c+d x c)
def P₀ (x c : ℝ) := 9*(5*D x c - J x c)*(d x c)^2*bracket x c -
    50*x*c*(1+d x c)^2*(x+d x c)^2*(c+d x c)
def P₁ (x c : ℝ) := (D x c)^3*(H x c)^2 - 4*x*c*d x c*(den x c)^2
def P₂ (x c : ℝ) := 5*(1+x)*(D x c)^2*H x c - 24*x*c*d x c*(x+d x c)^2*(c+d x c)

def row (v : ℝ) : List ℕ → ℝ
  | [] => 0
  | a :: as => a + v * row v as

def grid (u v : ℝ) : List (List ℕ) → ℝ
  | [] => 0
  | a :: as => row v a + u * grid u v as

def certificate (a : List (List ℕ)) (nx ny least : ℕ) : Bool :=
  a.length == nx + 1 && a.all (fun r => r.length == ny + 1) &&
  a.flatten.all (fun n => decide (least ≤ n)) && a.flatten.contains least

set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

def eventNear : List (List ℕ) :=
  [[1296, 15984, 85104, 254160, 461376, 511488, 322560, 89856],
   [12744, 146232, 725712, 2031088, 3491048, 3723896, 2308096, 646752],
   [55908, 585876, 2643128, 6733800, 10665732, 10775220, 6585760, 1895952],
   [148860, 1406816, 5610252, 12410288, 17044628, 15535776, 9344420, 2883984],
   [275056, 2374000, 8359216, 15488472, 16686848, 11863088, 6724448, 2440968],
   [367530, 3022620, 9946546, 16484620, 14292846, 6678372, 2768886, 1295028],
   [338176, 2765702, 9133752, 15422806, 13922480, 6681666, 2138328, 719010],
   [187230, 1552150, 5296522, 9554874, 9784098, 5806746, 2094390, 465750],
   [46000, 386760, 1359344, 2584152, 2878704, 1914840, 745200, 145800]]

theorem eventNear_coefficients : certificate eventNear 8 7 1296 = true := by
  decide +kernel

theorem eventNear_identity (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    P₀ (u/(1+u)) (1+2*v/(1+v)) * (1+u)^8*(1+v)^7 = grid u v eventNear := by
  have du : 0 < 1+u := by positivity
  have dv : 0 < 1+v := by positivity
  simp only [P₀, bracket, E₀, J, d, D, eventNear, grid, row, Nat.cast_ofNat]
  field_simp
  ring

theorem eventNear_pos (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0 < P₀ (u/(1+u)) (1+2*v/(1+v)) := by
  have eq := eventNear_identity u v hu hv
  have pos : 0 < grid u v eventNear := by
    simp only [eventNear, grid, row, Nat.cast_ofNat]
    positivity
  rw [← eq] at pos
  exact pos_of_mul_pos_left (pos_of_mul_pos_left pos (by positivity)) (by positivity)

def eventFar : List (List ℕ) :=
  [[89856, 153216, 115776, 50328, 13581, 2268, 216, 9],
   [646752, 1109584, 864278, 392914, 111266, 19393, 1907, 81],
   [1895952, 3342952, 2768913, 1347786, 404137, 73271, 7364, 315],
   [2883984, 5421734, 5008230, 2675924, 852536, 159624, 16233, 693],
   [2440968, 5181164, 5694182, 3399469, 1144805, 219050, 22330, 945],
   [1295028, 3148155, 4315161, 2861463, 1002826, 193633, 19621, 819],
   [719010, 1447371, 2237727, 1572035, 559271, 107523, 10752, 441],
   [465750, 582930, 755289, 516879, 181212, 34246, 3359, 135],
   [145800, 137700, 126360, 77562, 26046, 4784, 458, 18]]

theorem eventFar_coefficients : certificate eventFar 8 7 9 = true := by
  decide +kernel

theorem eventFar_identity (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    P₀ (u/(1+u)) (3+v) * (1+u)^8 = grid u v eventFar := by
  have du : 0 < 1+u := by positivity
  have dv : 0 < 1+v := by positivity
  simp only [P₀, bracket, E₀, J, d, D, eventFar, grid, row, Nat.cast_ofNat]
  field_simp
  ring

theorem eventFar_pos (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0 < P₀ (u/(1+u)) (3+v) := by
  have eq := eventFar_identity u v hu hv
  have pos : 0 < grid u v eventFar := by
    simp only [eventFar, grid, row, Nat.cast_ofNat]
    positivity
  rw [← eq] at pos
  exact pos_of_mul_pos_left pos (by positivity)

def bendF : List (List ℕ) :=
  [[972, 4536, 9747, 12663, 10989, 6642, 2826, 834, 163, 19, 1],
   [11664, 52704, 111222, 143469, 124360, 75118, 31800, 9262, 1768, 199, 10],
   [61128, 266976, 556665, 720009, 629038, 381800, 161082, 46266, 8614, 936, 45],
   [183456, 771240, 1602924, 2107395, 1875564, 1149772, 483828, 136870, 24824, 2604, 120],
   [347712, 1393312, 2925150, 3984608, 3657257, 2274318, 954406, 265510, 46858, 4746, 210],
   [434304, 1620464, 3509152, 5090232, 4884100, 3090626, 1291992, 352842, 60536, 5922, 252],
   [365792, 1199904, 2774512, 4459356, 4535600, 2924428, 1215450, 325262, 54208, 5124, 210],
   [214656, 537248, 1408208, 2657252, 2900368, 1903720, 784532, 205346, 33224, 3036, 120],
   [94080, 131520, 432056, 1038912, 1225884, 816252, 332448, 84960, 13339, 1179, 45],
   [31744, 16640, 72000, 243696, 310112, 208188, 83496, 20800, 3168, 271, 10],
   [6144, 2048, 5376, 26496, 35736, 23984, 9436, 2288, 338, 28, 1]]

theorem bendF_coefficients : certificate bendF 10 10 1 = true := by
  decide +kernel

theorem bendF_identity (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    P₁ (u/(1+u)) (1+v) * (1+u)^10 = grid u v bendF := by
  have du : 0 < 1+u := by positivity
  have dv : 0 < 1+v := by positivity
  simp only [P₁, H, den, d, D, bendF, grid, row, Nat.cast_ofNat]
  field_simp
  ring

theorem bendF_pos (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0 < P₁ (u/(1+u)) (1+v) := by
  have eq := bendF_identity u v hu hv
  have pos : 0 < grid u v bendF := by
    simp only [bendF, grid, row, Nat.cast_ofNat]
    positivity
  rw [← eq] at pos
  exact pos_of_mul_pos_left pos (by positivity)

def bendNear : List (List ℕ) :=
  [[270, 2385, 8820, 17475, 19560, 11725, 2940],
   [2304, 19815, 71499, 138583, 152207, 89827, 22255],
   [8112, 67558, 236907, 448237, 483007, 281185, 69089],
   [15328, 122372, 413562, 759539, 801285, 460839, 112825],
   [17080, 128380, 410944, 722530, 740421, 420423, 103163],
   [11776, 81196, 238460, 388736, 377818, 209829, 51887],
   [5088, 31720, 82580, 118176, 102500, 53422, 13215],
   [1152, 6720, 15880, 19760, 14328, 6320, 1450]]

theorem bendNear_coefficients : certificate bendNear 7 6 270 = true := by
  decide +kernel

theorem bendNear_identity (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    P₂ (u/(1+u)) (1+1*v/(1+v)) * (1+u)^7*(1+v)^6 = grid u v bendNear := by
  have du : 0 < 1+u := by positivity
  have dv : 0 < 1+v := by positivity
  simp only [P₂, H, d, D, bendNear, grid, row, Nat.cast_ofNat]
  field_simp
  ring

theorem bendNear_pos (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0 < P₂ (u/(1+u)) (1+1*v/(1+v)) := by
  have eq := bendNear_identity u v hu hv
  have pos : 0 < grid u v bendNear := by
    simp only [bendNear, grid, row, Nat.cast_ofNat]
    positivity
  rw [← eq] at pos
  exact pos_of_mul_pos_left (pos_of_mul_pos_left pos (by positivity)) (by positivity)

def bendFar : List (List ℕ) :=
  [[2940, 5915, 5035, 2315, 605, 85, 5],
   [22255, 43703, 36897, 17075, 4547, 657, 40],
   [69089, 133349, 113417, 53721, 14723, 2182, 135],
   [112825, 216111, 189465, 93711, 26640, 4030, 250],
   [103163, 198555, 185751, 98184, 29095, 4465, 275],
   [51887, 101493, 106978, 61986, 19175, 2965, 180],
   [13215, 25868, 33615, 21904, 7057, 1092, 65],
   [1450, 2380, 4478, 3352, 1118, 172, 10]]

theorem bendFar_coefficients : certificate bendFar 7 6 5 = true := by
  decide +kernel

theorem bendFar_identity (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    P₂ (u/(1+u)) (2+v) * (1+u)^7 = grid u v bendFar := by
  have du : 0 < 1+u := by positivity
  have dv : 0 < 1+v := by positivity
  simp only [P₂, H, d, D, bendFar, grid, row, Nat.cast_ofNat]
  field_simp
  ring

theorem bendFar_pos (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0 < P₂ (u/(1+u)) (2+v) := by
  have eq := bendFar_identity u v hu hv
  have pos : 0 < grid u v bendFar := by
    simp only [bendFar, grid, row, Nat.cast_ofNat]
    positivity
  rw [← eq] at pos
  exact pos_of_mul_pos_left pos (by positivity)

/-- The lower charts omit their upper endpoints, which the upper charts include. -/
theorem five_charts {x c : ℝ} (hx : 0 ≤ x) (h1 : x < 1) (hc : 1 ≤ c) :
    0 < P₀ x c ∧ 0 < P₁ x c ∧ 0 < P₂ x c := by
  let u := x/(1-x)
  have hu : 0 ≤ u := div_nonneg hx (by linarith)
  have hxu : u/(1+u) = x := by
    have hu1 : 0 < 1+u := by positivity
    rw [div_eq_iff hu1.ne']
    unfold u
    field_simp
    ring
  refine ⟨?_, ?_, ?_⟩
  · rcases lt_or_ge c 3 with h|h
    · let v := (c-1)/(3-c)
      have hv : 0 ≤ v := div_nonneg (by linarith) (by linarith)
      have hv1 : 0 < 1+v := by positivity
      have e : 1+2*v/(1+v) = c := by
        rw [← eq_sub_iff_add_eq', div_eq_iff hv1.ne']
        unfold v
        field_simp
        ring
      exact hxu ▸ e ▸ eventNear_pos u v hu hv
    · have e : 3 + (c-3) = c := by ring
      exact hxu ▸ e ▸ eventFar_pos u (c-3) hu (by linarith)
  · have e : 1 + (c-1) = c := by ring
    exact hxu ▸ e ▸ bendF_pos u (c-1) hu (by linarith)
  · rcases lt_or_ge c 2 with h|h
    · let v := (c-1)/(2-c)
      have hv : 0 ≤ v := div_nonneg (by linarith) (by linarith)
      have hv1 : 0 < 1+v := by positivity
      have e : 1+1*v/(1+v) = c := by
        rw [← eq_sub_iff_add_eq', div_eq_iff hv1.ne']
        unfold v
        field_simp
        ring
      exact hxu ▸ e ▸ bendNear_pos u v hu hv
    · have e : 2 + (c-2) = c := by ring
      exact hxu ▸ e ▸ bendFar_pos u (c-2) hu (by linarith)

end
end KdsAll.Charts
