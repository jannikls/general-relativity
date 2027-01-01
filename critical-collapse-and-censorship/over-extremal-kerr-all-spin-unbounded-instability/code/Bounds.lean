import Mathlib
namespace OverExtremalKerr
-- Conditional consequences of outward decimal intervals. See check.py.
theorem pole0_re (x : ℝ) (h : (782990384972/1000000000000) ≤ x ∧ x ≤ (782990384973/1000000000000)) : 782990383/1000000000 < x ∧ x < 782990386/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole0_im (x : ℝ) (h : (791192148745/1000000000000) ≤ x ∧ x ≤ (791192148746/1000000000000)) : 791192147/1000000000 < x ∧ x < 791192150/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole0_angular (x : ℝ) (h : (5020132658952/1000000000000) ≤ x ∧ x ≤ (5020132658953/1000000000000)) : 5020132657/1000000000 < x ∧ x < 5020132660/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole1_re (x : ℝ) (h : (782990010162/1000000000000) ≤ x ∧ x ≤ (782990010163/1000000000000)) : 782990009/1000000000 < x ∧ x < 782990012/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole1_im (x : ℝ) (h : (791191388631/1000000000000) ≤ x ∧ x ≤ (791191388632/1000000000000)) : 791191387/1000000000 < x ∧ x < 791191390/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole1_angular (x : ℝ) (h : (5020131787899/1000000000000) ≤ x ∧ x ≤ (5020131787900/1000000000000)) : 5020131786/1000000000 < x ∧ x < 5020131789/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole2_re (x : ℝ) (h : (781118735878/1000000000000) ≤ x ∧ x ≤ (781118735879/1000000000000)) : 781118734/1000000000 < x ∧ x < 781118737/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole2_im (x : ℝ) (h : (787416301852/1000000000000) ≤ x ∧ x ≤ (787416301853/1000000000000)) : 787416300/1000000000 < x ∧ x < 787416303/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole2_angular (x : ℝ) (h : (5015805080733/1000000000000) ≤ x ∧ x ≤ (5015805080734/1000000000000)) : 5015805079/1000000000 < x ∧ x < 5015805082/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole3_re (x : ℝ) (h : (745297068541/1000000000000) ≤ x ∧ x ≤ (745297068542/1000000000000)) : 745297067/1000000000 < x ∧ x < 745297070/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole3_im (x : ℝ) (h : (721570520490/1000000000000) ≤ x ∧ x ≤ (721570520491/1000000000000)) : 721570519/1000000000 < x ∧ x < 721570522/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole3_angular (x : ℝ) (h : (4940287545905/1000000000000) ≤ x ∧ x ≤ (4940287545906/1000000000000)) : 4940287544/1000000000 < x ∧ x < 4940287547/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole4_re (x : ℝ) (h : (781119650914/1000000000000) ≤ x ∧ x ≤ (781119650915/1000000000000)) : 781119649/1000000000 < x ∧ x < 781119652/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole4_im (x : ℝ) (h : (787418138231/1000000000000) ≤ x ∧ x ≤ (787418138232/1000000000000)) : 787418137/1000000000 < x ∧ x < 787418140/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole4_angular (x : ℝ) (h : (5015807185745/1000000000000) ≤ x ∧ x ≤ (5015807185746/1000000000000)) : 5015807184/1000000000 < x ∧ x < 5015807187/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole5_re (x : ℝ) (h : (782990010169/1000000000000) ≤ x ∧ x ≤ (782990010170/1000000000000)) : 782990009/1000000000 < x ∧ x < 782990012/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole5_im (x : ℝ) (h : (791191388646/1000000000000) ≤ x ∧ x ≤ (791191388647/1000000000000)) : 791191387/1000000000 < x ∧ x < 791191390/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole5_angular (x : ℝ) (h : (5020131787916/1000000000000) ≤ x ∧ x ≤ (5020131787917/1000000000000)) : 5020131786/1000000000 < x ∧ x < 5020131789/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole6_im (x : ℝ) (h : (7070660100319/1000000000000) ≤ x ∧ x ≤ (7070660100320/1000000000000)) : 7070660099/1000000000 < x ∧ x < 7070660102/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole6_angular (x : ℝ) (h : (17374503140777/1000000000000) ≤ x ∧ x ≤ (17374503140778/1000000000000)) : 17374503139/1000000000 < x ∧ x < 17374503142/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole7_im (x : ℝ) (h : (6748231307094/1000000000000) ≤ x ∧ x ≤ (6748231307095/1000000000000)) : 6748231306/1000000000 < x ∧ x < 6748231309/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole7_angular (x : ℝ) (h : (14177778379686/1000000000000) ≤ x ∧ x ≤ (14177778379687/1000000000000)) : 14177778378/1000000000 < x ∧ x < 14177778381/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole8_im (x : ℝ) (h : (6748232244433/1000000000000) ≤ x ∧ x ≤ (6748232244434/1000000000000)) : 6748232243/1000000000 < x ∧ x < 6748232246/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem pole8_angular (x : ℝ) (h : (14177786420346/1000000000000) ≤ x ∧ x ≤ (14177786420347/1000000000000)) : 14177786419/1000000000 < x ∧ x < 14177786422/1000000000 := by constructor <;> linarith [h.1,h.2]
theorem edge0_rate (x : ℝ) (h : (135520238730/1000000000000) ≤ x ∧ x ≤ (135520238731/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge0_band (x : ℝ) (h : (999161151175/1000000000000) ≤ x ∧ x ≤ (999161151176/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge1_rate (x : ℝ) (h : (120317084873/1000000000000) ≤ x ∧ x ≤ (120317084874/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge1_band (x : ℝ) (h : (998509264150/1000000000000) ≤ x ∧ x ≤ (998509264151/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge2_rate (x : ℝ) (h : (113571816042/1000000000000) ≤ x ∧ x ≤ (113571816043/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge2_band (x : ℝ) (h : (997908041337/1000000000000) ≤ x ∧ x ≤ (997908041338/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge3_rate (x : ℝ) (h : (135450930802/1000000000000) ≤ x ∧ x ≤ (135450930803/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge3_band (x : ℝ) (h : (999819430514/1000000000000) ≤ x ∧ x ≤ (999819430515/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge4_rate (x : ℝ) (h : (135412871916/1000000000000) ≤ x ∧ x ≤ (135412871917/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge4_band (x : ℝ) (h : (999960986666/1000000000000) ≤ x ∧ x ≤ (999960986667/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge5_rate (x : ℝ) (h : (135392793200/1000000000000) ≤ x ∧ x ≤ (135392793201/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge5_band (x : ℝ) (h : (999991561539/1000000000000) ≤ x ∧ x ≤ (999991561540/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge6_rate (x : ℝ) (h : (135412017473/1000000000000) ≤ x ∧ x ≤ (135412017474/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge6_band (x : ℝ) (h : (999998180128/1000000000000) ≤ x ∧ x ≤ (999998180129/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem edge7_rate (x : ℝ) (h : (135417977845/1000000000000) ≤ x ∧ x ≤ (135417977846/1000000000000)) : 0.0974 < x ∧ x < 0.136 := by constructor <;> linarith [h.1,h.2]
theorem edge7_band (x : ℝ) (h : (999999606904/1000000000000) ≤ x ∧ x ≤ (999999606905/1000000000000)) : 0.997 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth0 (x : ℝ) (h : (1042874812/1000000000) ≤ x ∧ x ≤ (1042874813/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth1 (x : ℝ) (h : (960627832/1000000000) ≤ x ∧ x ≤ (960627833/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth2 (x : ℝ) (h : (1021430478/1000000000) ≤ x ∧ x ≤ (1021430479/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth3 (x : ℝ) (h : (980845103/1000000000) ≤ x ∧ x ≤ (980845104/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth4 (x : ℝ) (h : (1026343667/1000000000) ≤ x ∧ x ≤ (1026343668/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth5 (x : ℝ) (h : (976146056/1000000000) ≤ x ∧ x ≤ (976146057/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth6 (x : ℝ) (h : (1010736723/1000000000) ≤ x ∧ x ≤ (1010736724/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth7 (x : ℝ) (h : (990281594/1000000000) ≤ x ∧ x ≤ (990281595/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth8 (x : ℝ) (h : (1018345335/1000000000) ≤ x ∧ x ≤ (1018345336/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth9 (x : ℝ) (h : (982880813/1000000000) ≤ x ∧ x ≤ (982880814/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth10 (x : ℝ) (h : (1007823028/1000000000) ≤ x ∧ x ≤ (1007823029/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth11 (x : ℝ) (h : (992652096/1000000000) ≤ x ∧ x ≤ (992652097/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth12 (x : ℝ) (h : (1004100102/1000000000) ≤ x ∧ x ≤ (1004100103/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth13 (x : ℝ) (h : (996264339/1000000000) ≤ x ∧ x ≤ (996264340/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth14 (x : ℝ) (h : (1006618253/1000000000) ≤ x ∧ x ≤ (1006618254/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth15 (x : ℝ) (h : (993781487/1000000000) ≤ x ∧ x ≤ (993781488/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth16 (x : ℝ) (h : (1019604130/1000000000) ≤ x ∧ x ≤ (1019604131/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth17 (x : ℝ) (h : (981653144/1000000000) ≤ x ∧ x ≤ (981653145/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth18 (x : ℝ) (h : (1001789191/1000000000) ≤ x ∧ x ≤ (1001789192/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth19 (x : ℝ) (h : (998410269/1000000000) ≤ x ∧ x ≤ (998410270/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth20 (x : ℝ) (h : (1003903895/1000000000) ≤ x ∧ x ≤ (1003903896/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth21 (x : ℝ) (h : (996317127/1000000000) ≤ x ∧ x ≤ (996317128/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth22 (x : ℝ) (h : (1012031552/1000000000) ≤ x ∧ x ≤ (1012031553/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth23 (x : ℝ) (h : (988926494/1000000000) ≤ x ∧ x ≤ (988926495/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem growth24 (x : ℝ) (h : (1001158604/1000000000) ≤ x ∧ x ≤ (1001158605/1000000000)) : 1 < x ∧ x < 1.05 := by constructor <;> linarith [h.1,h.2]
theorem growth25 (x : ℝ) (h : (998958265/1000000000) ≤ x ∧ x ≤ (998958266/1000000000)) : 0.95 < x ∧ x < 1 := by constructor <;> linarith [h.1,h.2]
theorem turns10 (n : ℤ) (h : |(n:ℝ)-0| ≤ 1/1000) : n = 0 := by
  have h' := abs_le.mp h
  have ha : (0:ℤ)-1 < n := by exact_mod_cast (show (0:ℝ)-1 < (n:ℝ) by linarith [h'.1])
  have hb : n < (0:ℤ)+1 := by exact_mod_cast (show (n:ℝ) < (0:ℝ)+1 by linarith [h'.2])
  omega
theorem turns11 (n : ℤ) (h : |(n:ℝ)-1| ≤ 1/1000) : n = 1 := by
  have h' := abs_le.mp h
  have ha : (1:ℤ)-1 < n := by exact_mod_cast (show (1:ℝ)-1 < (n:ℝ) by linarith [h'.1])
  have hb : n < (1:ℤ)+1 := by exact_mod_cast (show (n:ℝ) < (1:ℝ)+1 by linarith [h'.2])
  omega
theorem turns12 (n : ℤ) (h : |(n:ℝ)-1| ≤ 1/1000) : n = 1 := by
  have h' := abs_le.mp h
  have ha : (1:ℤ)-1 < n := by exact_mod_cast (show (1:ℝ)-1 < (n:ℝ) by linarith [h'.1])
  have hb : n < (1:ℤ)+1 := by exact_mod_cast (show (n:ℝ) < (1:ℝ)+1 by linarith [h'.2])
  omega
theorem turns20 (n : ℤ) (h : |(n:ℝ)-2| ≤ 1/1000) : n = 2 := by
  have h' := abs_le.mp h
  have ha : (2:ℤ)-1 < n := by exact_mod_cast (show (2:ℝ)-1 < (n:ℝ) by linarith [h'.1])
  have hb : n < (2:ℤ)+1 := by exact_mod_cast (show (n:ℝ) < (2:ℝ)+1 by linarith [h'.2])
  omega
theorem turns21 (n : ℤ) (h : |(n:ℝ)-2| ≤ 1/1000) : n = 2 := by
  have h' := abs_le.mp h
  have ha : (2:ℤ)-1 < n := by exact_mod_cast (show (2:ℝ)-1 < (n:ℝ) by linarith [h'.1])
  have hb : n < (2:ℤ)+1 := by exact_mod_cast (show (n:ℝ) < (2:ℝ)+1 by linarith [h'.2])
  omega
theorem turns22 (n : ℤ) (h : |(n:ℝ)-4| ≤ 1/1000) : n = 4 := by
  have h' := abs_le.mp h
  have ha : (4:ℤ)-1 < n := by exact_mod_cast (show (4:ℝ)-1 < (n:ℝ) by linarith [h'.1])
  have hb : n < (4:ℤ)+1 := by exact_mod_cast (show (n:ℝ) < (4:ℝ)+1 by linarith [h'.2])
  omega
end OverExtremalKerr
