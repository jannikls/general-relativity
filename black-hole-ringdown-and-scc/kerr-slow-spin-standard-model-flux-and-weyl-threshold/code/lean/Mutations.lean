import Derivation
open SMProfile Real

-- 1 photon kernel with the Fermi sign of the subtraction
example (A r t q : ℝ) (hr : 1 - r ≠ 0) (hq : 1 - q ≠ 0) (h : A * (1 - r) = t) :
    t * (r / (1 - r) - q / (1 - q)) = A + t / (1 - q) := photon_kernel A r t q hr hq h
-- 2 Weyl kernel with the Bose denominator
example (A r t q : ℝ) (hr : 1 + r ≠ 0) (hq : 1 + q ≠ 0) (h : A * (1 + r) = 1) :
    t * (r / (1 + r) - q / (1 + q)) = t / (1 - q) - t * A := weyl_kernel A r t q hr hq h
-- 3 wrong coefficient in the Fermi-Bose relation
example (x : ℝ) (h1 : x - 1 ≠ 0) (h2 : x + 1 ≠ 0) : 1 / (x + 1) = 1 / (x - 1) - 1 / (x ^ 2 - 1) := fermi_from_bose x h1 h2
-- 4 factor 7/8 (the t^3 weight) instead of 3/4
example (z : ℝ) : z - 2 * (z * (1 / 2) ^ 3) = 7 / 8 * z := by ring
-- 5 reversed Fermi-Bose order
example (t : ℝ) (ht : 0 < t) : t / (exp (2 * π * t) - 1) < t / (exp (2 * π * t) + 1) := fermi_lt_bose t ht
-- 6 tilt with the wrong sign
example {R : Type*} [Ring R] (d u a : R) (h : d * u = u * d + 1) (ha : ∀ x : R, x * a = a * x) :
    (d + (u * u - a)) * (-d + (u * u - a)) = -(d * d) + (u * u - a) * (u * u - a) - 2 * u := susy_weyl d u a h ha
-- 7 photon determinant with 5 alpha
example (y e α : ℝ) : (y * e / 2) ^ 2 + (y ^ 3) ^ 2 / 4 - (α * y ^ 2 + y ^ 6 / 4) = y ^ 2 * (e ^ 2 - 5 * α) / 4 := by ring
-- 8 threshold 576 instead of 575
example {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) (N : ℕ) : 0 < c2 + c1 + N * ch ↔ N ≤ 576 := flavour_threshold h N
-- 9 threshold 574
example {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) : (c2 + c1) / (-ch) < 575 := (crit_bounds h).2
-- 10 photon threshold 240
example {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) (n : ℕ) : 0 < c2 + n * c1 ↔ n ≤ 240 := photon_threshold h n
-- 11 no flip at 576
example {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) (Fh F1 F2 : ℝ) (hh : |Fh - ch| ≤ 3.641e-11)
    (h1 : |F1 - c1| ≤ 3.641e-11) (h2 : |F2 - c2| ≤ 3.641e-11) : 0 < F2 + F1 + 576 * Fh := (flip_at_large_xi h Fh F1 F2 hh h1 h2).2
-- 12 cover stops short of the seam
example : chain wD cThree 3 0 3599 direct = true := by decide
-- 13 cover with the first cell missing
example : chain wD cThree 3 0 3600 direct.tail = true := by decide
-- 14 translated cover past its end
example : chain wT cThree 3 0 531 translated = true := by decide
-- 15 budget for many more species than certified
example : chain wD cMax (Mmax + 2) 0 3600 direct = true := by decide
-- 16 a constant twice as large
example : chain wD (2 * cThree) 3 0 3600 direct = true := by decide
-- 17 a row whose photon loss is ten times larger
example : valid wD cThree 3 (0, 20, 16260, -33090, -2500) = true := by decide
-- 18 seam latitude moved
example (x : ℝ) (h : 3600 / 1000 < x) : 1 / Real.sqrt x ≤ 520 / 1000 := (seam x h).2.1
-- 19 graviton constant three times as large
example : ∀ r ∈ direct, 3 * cGrav * 1000000 ≤ r.2.2.1 * wD r.1 := by decide
-- 20 photon determinant with 5a
example {R : Type*} [Ring R] (d u a : R) (h : d * u = u * d + 1) (ha : ∀ x : R, x * a = a * x) :
    (d + (u * u - a)) * ((d + (u * u - a)) * ((-d + (u * u - a)) * (-d + (u * u - a)))) =
      (-(d * d) + (u * u - a) * (u * u - a) + 4 * u) * (-(d * d) + (u * u - a) * (u * u - a) + 4 * u) - 5 * a := susy_photon d u a h ha
-- 21 restore the old site
example (y x p b : ℝ) (hy : 0 < y) (hp : p = y^3) (hb : b = p*x) :
    y^2*x = b*Real.sqrt y := site_division y x p b hy hp hb
-- 22 lose the reflected sign
example (y x p b : ℝ) (hy : 0 < y) (hp : p = y^3) (hb : b = p*x) :
    y^2*(-x) = b/y := site_negative y x p b hy hp hb
-- 23 use the bulk power in the scaled layer
example (a : ℝ) (ha : 0 < a) : a^3 * (a^2 * (1/a^2)^2 * (1/a^3) * (1/a)) = 1 := mode_power a ha
-- 24 drop one Jacobian
example (y : ℝ) : 6*y^5*y^2*y^2/4 = 3*y^7/2 := by ring
-- 25 lose the radial mass term
example (y E α : ℝ) :
    ((y*E/2)^2+(y^3)^2/4-(α*y^2+y^6/4))*((y*E/2)^2+9*(y^3)^2/4-9*(α*y^2+y^6/4))+12*(y*E/2)*y^3+9 =
    y^4*(E^4-40*α*E^2+96*E+144*α^2)/16 := by ring
-- 26 erase the factor 1/2 in thermal scaling
example (t : ℝ) (ht : 0 < t) : fermi t = bose t - bose (2*t) := thermal_density t ht
-- 27 shift the lower threshold above the root
example {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) :
    575.677 < (c2+c1)/(-ch) := (sharp_threshold h).1
-- 28 corrupt the first translated edge
example : chain wT cOne 1 1 530 translated = true := by decide
-- 29 remove graviton gain in the first interval
example : valid wD cOne 1 (0,20,0,-3236,-2546) = true := by decide
-- 30 make the graviton threshold too optimistic by 20 units
example : ∀ r ∈ direct, (cGrav+20)*1000000 ≤ r.2.2.1*wD r.1 := by decide
-- 31 corrupt the sign of the well coordinate
example (a b g d : ℝ) (hg : 0 < g) (hr : 0 < a+b) (hd : g*d=b^2-a^2) :
    (a-b)*Real.sqrt a/g = d*Real.sqrt a/(a+b) := well_site b g d a hg hr hd
-- 32 increase to six species
example : chain wD cMax 6 0 3600 direct = true := by decide
-- 33 use a 7/8 factor for the actual integral
example : (∫ t in Set.Ioi (0 : ℝ), fermi t) = 7/8*(∫ t in Set.Ioi (0 : ℝ), bose t) := exact_thermal_ratio
-- 34 delete the factor y^2 from the lattice spacing
example (a d y m t : ℝ) (hd : 0 < d) (hy : 0 < y) :
    (((t-a*m)/d-y^6/4)/y^2)-(((t-a*(m+1))/d-y^6/4)/y^2) = a/d := lattice_step a d y m t hd hy
