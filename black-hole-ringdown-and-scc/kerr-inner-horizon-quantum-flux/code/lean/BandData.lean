module
public import Loss

@[expose] public section
open Real MeasureTheory Set Filter Topology
open Complex (normSq)
open scoped ComplexConjugate Matrix
noncomputable section
namespace FluxCore

/- Exact signed lower endpoints in units of 10^(-23), indexed by
   degree l and by m+l. Only |m| ≤ l is used. -/
def rowsE90 (l : ℕ) (m : ℤ) : ℤ :=
  match l with
  | 6 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -627
    | 6 => -3543361
    | 8 => -17950668699
    | 10 => 242377255896314
    | 11 => 0
    | 12 => 1943379686848562509
    | _ => 0
  | 7 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -14
    | 6 => -5428
    | 8 => -311221822
    | 10 => 18217912488
    | 12 => 132462573997420
    | 13 => 0
    | 14 => 1801074120438563094
    | _ => 0
  | 8 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -4
    | 6 => -696
    | 8 => -24090148798
    | 10 => -6567772717
    | 12 => -3898948403958
    | 14 => 65408773949099
    | 15 => 0
    | 16 => 1588052240681721559
    | _ => 0
  | 9 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -16
    | 8 => -3102293
    | 10 => -32831800376
    | 12 => -60319383661
    | 14 => -46513177403
    | 16 => 29728404686085
    | 17 => 0
    | 18 => 1354133602268561502
    | _ => 0
  | 10 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -6
    | 8 => -764
    | 10 => -3964651
    | 12 => -337914302745
    | 14 => -6071250117
    | 16 => -76090123737
    | 18 => 12108203994496
    | 19 => 0
    | 20 => 1127404984395785903
    | _ => 0
  | 11 => match (m + (l : ℤ)).toNat with
    | 22 => 922046605587364132
    | _ => 0
  | 12 => match (m + (l : ℤ)).toNat with
    | 24 => 743782684631225524
    | _ => 0
  | 13 => match (m + (l : ℤ)).toNat with
    | 26 => 593468289389098235
    | _ => 0
  | 14 => match (m + (l : ℤ)).toNat with
    | 28 => 469360371449576738
    | _ => 0
  | 15 => match (m + (l : ℤ)).toNat with
    | 30 => 368506354629497400
    | _ => 0
  | 16 => match (m + (l : ℤ)).toNat with
    | 32 => 287559666234481121
    | _ => 0
  | 17 => match (m + (l : ℤ)).toNat with
    | 34 => 223232631462930106
    | _ => 0
  | 18 => match (m + (l : ℤ)).toNat with
    | 36 => 172525788316995614
    | _ => 0
  | 19 => match (m + (l : ℤ)).toNat with
    | 38 => 132822953246133408
    | _ => 0
  | 20 => match (m + (l : ℤ)).toNat with
    | 40 => 101904524783234969
    | _ => 0
  | 21 => match (m + (l : ℤ)).toNat with
    | 42 => 77942963577615840
    | _ => 0
  | 22 => match (m + (l : ℤ)).toNat with
    | 44 => 59443197831167206
    | _ => 0
  | 23 => match (m + (l : ℤ)).toNat with
    | 46 => 45282931924799678
    | _ => 0
  | 24 => match (m + (l : ℤ)).toNat with
    | 48 => 34397551775219682
    | _ => 0
  | 25 => match (m + (l : ℤ)).toNat with
    | 50 => 26079346231971621
    | _ => 0
  | 26 => match (m + (l : ℤ)).toNat with
    | 52 => 19738761443570118
    | _ => 0
  | 27 => match (m + (l : ℤ)).toNat with
    | 54 => 14916419184319911
    | _ => 0
  | 28 => match (m + (l : ℤ)).toNat with
    | 56 => 11255938119411844
    | _ => 0
  | 29 => match (m + (l : ℤ)).toNat with
    | 58 => 8473620974166562
    | _ => 0
  | 30 => match (m + (l : ℤ)).toNat with
    | 60 => 6370866257693735
    | _ => 0
  | _ => 0

def rowsE95 (l : ℕ) (m : ℤ) : ℤ :=
  match l with
  | 6 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -14
    | 6 => -1217317
    | 8 => -5087172834
    | 10 => 6892094254121
    | 11 => 0
    | 12 => 694660898303175003
    | _ => 0
  | 7 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -478
    | 8 => -204452967
    | 10 => -653635808057
    | 12 => 4394169363137
    | 13 => 0
    | 14 => 540156112780210254
    | _ => 0
  | 8 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -15
    | 8 => -30918156928
    | 10 => -1158532943021
    | 12 => -2063001041
    | 14 => 2160222323533
    | 15 => 0
    | 16 => 405877008304290144
    | _ => 0
  | 9 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -8568
    | 10 => -22698774124
    | 12 => -2496200803655
    | 14 => -2477362146
    | 16 => 866719316848
    | 17 => 0
    | 18 => 297735838240824237
    | _ => 0
  | 10 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -17
    | 10 => -1853657
    | 12 => -108197413553
    | 14 => -740552164095
    | 16 => -437159927
    | 18 => 288217804661
    | 19 => 0
    | 20 => 214571437372564831
    | _ => 0
  | 11 => match (m + (l : ℤ)).toNat with
    | 22 => 152554428896088989
    | _ => 0
  | 12 => match (m + (l : ℤ)).toNat with
    | 24 => 107310213818315224
    | _ => 0
  | 13 => match (m + (l : ℤ)).toNat with
    | 26 => 74837708122331846
    | _ => 0
  | 14 => match (m + (l : ℤ)).toNat with
    | 28 => 51823928409880504
    | _ => 0
  | 15 => match (m + (l : ℤ)).toNat with
    | 30 => 35676221783198683
    | _ => 0
  | 16 => match (m + (l : ℤ)).toNat with
    | 32 => 24437664057164717
    | _ => 0
  | 17 => match (m + (l : ℤ)).toNat with
    | 34 => 16668172493882366
    | _ => 0
  | 18 => match (m + (l : ℤ)).toNat with
    | 36 => 11326787049910728
    | _ => 0
  | 19 => match (m + (l : ℤ)).toNat with
    | 38 => 7672517002056143
    | _ => 0
  | 20 => match (m + (l : ℤ)).toNat with
    | 40 => 5178128360272022
    | _ => 0
  | _ => 0

def rowsE99 (l : ℕ) (m : ℤ) : ℤ :=
  match l with
  | 6 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -711390
    | 8 => -615120942401
    | 10 => -150364281995
    | 11 => 0
    | 12 => 83839793888198484
    | _ => 0
  | 7 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -5
    | 8 => -5970032409
    | 10 => -4224205371
    | 12 => -192675462163
    | 13 => 0
    | 14 => 51473485388972117
    | _ => 0
  | 8 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -10258552226
    | 10 => -595670702
    | 12 => -146847039316
    | 14 => 1308008100
    | 15 => 0
    | 16 => 30826190107510290
    | _ => 0
  | 9 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -7
    | 10 => -48182442593
    | 12 => -7251619940
    | 14 => -169664024359
    | 16 => -32755849463
    | 17 => 0
    | 18 => 18125359529145234
    | _ => 0
  | 10 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => 0
    | 10 => -8896
    | 12 => -18279980128
    | 14 => -159957710208
    | 16 => -375293055
    | 18 => 11175822
    | 19 => 0
    | 20 => 10510273642324960
    | _ => 0
  | _ => 0

def rowsE : Spin → ℕ → ℤ → ℤ
  | .a90 => rowsE90
  | .a95 => rowsE95
  | .a99 => rowsE99

theorem sumE90 : integerTotal .a90 (rowsE .a90) = 12133633697495232020 := by
  decide +kernel

theorem sumE95 : integerTotal .a95 (rowsE .a95) = 2640496445408935577 := by
  decide +kernel

theorem sumE99 : integerTotal .a99 (rowsE .a99) = 194773541351508380 := by
  decide +kernel

def rowsT90 (l : ℕ) (m : ℤ) : ℤ :=
  match l with
  | 6 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -726
    | 6 => -3791520
    | 8 => -20900725748
    | 10 => 200896114734646
    | 11 => 11715076830452625
    | 12 => 420143658624445703
    | _ => 0
  | 7 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -14
    | 6 => -3410
    | 8 => -191045712
    | 10 => 18844304402
    | 12 => 139682583578842
    | 13 => 7734184477336008
    | 14 => 311380648805629429
    | _ => 0
  | 8 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -4
    | 6 => -132
    | 8 => -1747541347
    | 10 => -1105945342
    | 12 => -2599142750639
    | 14 => 79603278656495
    | 15 => 4758094871806914
    | 16 => 219727366753053852
    | _ => 0
  | 9 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -13
    | 8 => -201212
    | 10 => -2127845843
    | 12 => -8391670
    | 14 => -19099919231
    | 16 => 39207122047542
    | 17 => 2793153653945655
    | 18 => 150082314620988514
    | _ => 0
  | 10 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -6
    | 8 => -359
    | 10 => -2317631
    | 12 => -154923820683
    | 14 => -761830542
    | 16 => -11390837122
    | 18 => 16556646544295
    | 19 => 1584005263112789
    | 20 => 100175597347658977
    | _ => 0
  | 11 => match (m + (l : ℤ)).toNat with
    | 22 => 65731377155389397
    | _ => 0
  | 12 => match (m + (l : ℤ)).toNat with
    | 24 => 42568233939971290
    | _ => 0
  | 13 => match (m + (l : ℤ)).toNat with
    | 26 => 27283553755041975
    | _ => 0
  | 14 => match (m + (l : ℤ)).toNat with
    | 28 => 17341450524251318
    | _ => 0
  | 15 => match (m + (l : ℤ)).toNat with
    | 30 => 10946716561272489
    | _ => 0
  | 16 => match (m + (l : ℤ)).toNat with
    | 32 => 6870493681633210
    | _ => 0
  | 17 => match (m + (l : ℤ)).toNat with
    | 34 => 4291216495979541
    | _ => 0
  | 18 => match (m + (l : ℤ)).toNat with
    | 36 => 2669099232624190
    | _ => 0
  | 19 => match (m + (l : ℤ)).toNat with
    | 38 => 1654179502219167
    | _ => 0
  | 20 => match (m + (l : ℤ)).toNat with
    | 40 => 1021863558326901
    | _ => 0
  | 21 => match (m + (l : ℤ)).toNat with
    | 42 => 629432986254245
    | _ => 0
  | 22 => match (m + (l : ℤ)).toNat with
    | 44 => 386611113835245
    | _ => 0
  | 23 => match (m + (l : ℤ)).toNat with
    | 46 => 237320642200753
    | _ => 0
  | 24 => match (m + (l : ℤ)).toNat with
    | 48 => 145255613522358
    | _ => 0
  | 25 => match (m + (l : ℤ)).toNat with
    | 50 => 88749507919931
    | _ => 0
  | 26 => match (m + (l : ℤ)).toNat with
    | 52 => 54138627175213
    | _ => 0
  | 27 => match (m + (l : ℤ)).toNat with
    | 54 => 32977641404747
    | _ => 0
  | 28 => match (m + (l : ℤ)).toNat with
    | 56 => 20060827887569
    | _ => 0
  | 29 => match (m + (l : ℤ)).toNat with
    | 58 => 12174100909393
    | _ => 0
  | 30 => match (m + (l : ℤ)).toNat with
    | 60 => 7379736411577
    | _ => 0
  | _ => 0

def rowsT95 (l : ℕ) (m : ℤ) : ℤ :=
  match l with
  | 6 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => -9
    | 6 => -274168
    | 8 => -78088820
    | 10 => 9047156184860
    | 11 => 224463632009254
    | 12 => 15600163103847529
    | _ => 0
  | 7 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -550
    | 8 => -237691897
    | 10 => -290455946662
    | 12 => 4549432885563
    | 13 => 94301480560494
    | 14 => 6711646136702988
    | _ => 0
  | 8 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -17
    | 8 => -36808554970
    | 10 => -1634021578053
    | 12 => -2325373033
    | 14 => 1657135095854
    | 15 => 34481733315780
    | 16 => 2798026115177077
    | _ => 0
  | 9 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -2145
    | 10 => -5675742476
    | 12 => -2166343618838
    | 14 => -3999662802
    | 16 => 473388026267
    | 17 => 11542546819033
    | 18 => 1141158804558720
    | _ => 0
  | 10 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -12
    | 10 => -404559
    | 12 => -6773689118
    | 14 => -170650515356
    | 16 => -775324151
    | 18 => 108525855213
    | 19 => 3605892718573
    | 20 => 457989314906149
    | _ => 0
  | 11 => match (m + (l : ℤ)).toNat with
    | 22 => 181569962291763
    | _ => 0
  | 12 => match (m + (l : ℤ)).toNat with
    | 24 => 71294685332757
    | _ => 0
  | 13 => match (m + (l : ℤ)).toNat with
    | 26 => 27778854007168
    | _ => 0
  | 14 => match (m + (l : ℤ)).toNat with
    | 28 => 10755252838053
    | _ => 0
  | 15 => match (m + (l : ℤ)).toNat with
    | 30 => 4142242393672
    | _ => 0
  | 16 => match (m + (l : ℤ)).toNat with
    | 32 => 1588229575501
    | _ => 0
  | 17 => match (m + (l : ℤ)).toNat with
    | 34 => 606649785263
    | _ => 0
  | 18 => match (m + (l : ℤ)).toNat with
    | 36 => 230953640203
    | _ => 0
  | 19 => match (m + (l : ℤ)).toNat with
    | 38 => 87675466597
    | _ => 0
  | 20 => match (m + (l : ℤ)).toNat with
    | 40 => 33167307150
    | _ => 0
  | _ => 0

def rowsT99 (l : ℕ) (m : ℤ) : ℤ :=
  match l with
  | 6 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -1019111
    | 8 => -1407565537212
    | 10 => -36701842468
    | 11 => 156504359566
    | 12 => 33017203970458
    | _ => 0
  | 7 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => -5
    | 8 => -90772150
    | 10 => -8473825107
    | 12 => -16366182171
    | 13 => 25149856738
    | 14 => 5693008022032
    | _ => 0
  | 8 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -15746695843
    | 10 => -481495494
    | 12 => -196797068523
    | 14 => 43616275
    | 15 => 3715196813
    | 16 => 959604976963
    | _ => 0
  | 9 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => -7
    | 10 => -78595325877
    | 12 => -15453971718
    | 14 => -120985916979
    | 16 => -444047154
    | 17 => 648035649
    | 18 => 159068276894
    | _ => 0
  | 10 => match (m + (l : ℤ)).toNat with
    | 0 => 0
    | 2 => 0
    | 4 => 0
    | 6 => 0
    | 8 => 0
    | 10 => -18
    | 12 => -3701189965
    | 14 => -403344543561
    | 16 => -138869971
    | 18 => 40743
    | 19 => 65769945
    | 20 => 26036737206
    | _ => 0
  | _ => 0

def rowsT : Spin → ℕ → ℤ → ℤ
  | .a90 => rowsT90
  | .a95 => rowsT95
  | .a99 => rowsT99

theorem sumT90 : integerTotal .a90 (rowsT .a90) = 1412559539635558291 := by
  decide +kernel

theorem sumT95 : integerTotal .a95 (rowsT .a95) = 27386983924833845 := by
  decide +kernel

theorem sumT99 : integerTotal .a99 (rowsT .a99) = 37736160555948 := by
  decide +kernel

theorem data_budget (s : Spin) :
    -tolerance s < (integerTotal s (rowsE s) : ℝ)/10^23 - equatorCost s ∧
    0 < initialSample s + (integerTotal s (rowsT s) : ℝ)/10^23 - sampleCost s := by
  cases s
  · rw [sumE90, sumT90]
    norm_num [tolerance, equatorCost, initialSample, sampleCost]
  · rw [sumE95, sumT95]
    norm_num [tolerance, equatorCost, initialSample, sampleCost]
  · rw [sumE99, sumT99]
    norm_num [tolerance, equatorCost, initialSample, sampleCost]

theorem three_spins (f : Spin → Modes) (g : Spin → Envelope)
    (h : ∀ s, Inputs s (f s) (g s) (rowsE s) (rowsT s)) :
    ∀ s, Conclusion s (f s) := by
  intro s
  exact all_degrees s (f s) (g s) (rowsE s) (rowsT s) (h s)
    (data_budget s).1 (data_budget s).2

def boundRB : Spin → ℝ
  | .a90 => 1209163369/10^13
  | .a95 => 262849644/10^13
  | .a99 => 18937354/10^13

def boundE : Spin → ℝ
  | .a90 => 1432775450/10^13
  | .a95 => 569123885/10^13
  | .a99 => 163794024/10^13

def boundT : Spin → ℝ
  | .a90 => 85559115/10^13
  | .a95 => 21142161/10^13
  | .a99 => 6836391/10^13

theorem data_floor (s : Spin) :
    boundRB s < (integerTotal s (rowsE s) : ℝ)/10^23 - equatorCost s ∧
    boundE s < lowEquator s + (integerTotal s (rowsE s) : ℝ)/10^23 - equatorCost s ∧
    boundT s < initialSample s + (integerTotal s (rowsT s) : ℝ)/10^23 - sampleCost s := by
  cases s
  · rw [sumE90, sumT90]
    norm_num [lowEquator, equatorCost, initialSample, sampleCost, boundE, boundT, boundRB]
  · rw [sumE95, sumT95]
    norm_num [lowEquator, equatorCost, initialSample, sampleCost, boundE, boundT, boundRB]
  · rw [sumE99, sumT99]
    norm_num [lowEquator, equatorCost, initialSample, sampleCost, boundE, boundT, boundRB]

theorem numerical_limits (s : Spin) (f : Modes) (g : Envelope)
    (h : Inputs s f g (rowsE s) (rowsT s)) :
    total f 0 ≤ upperPole s ∧ boundRB s < RB s f ∧ boundE s < total f (π/2) ∧
      boundT s < total f (surface s) := by
  have he := panel_reduce _ _ _ _ h.rowsE
  have ht := panel_reduce _ _ _ _ h.rowsT
  have ha : π/2 ∈ band := ⟨by positivity, le_rfl⟩
  obtain ⟨hr, hq, hs⟩ := data_floor s
  refine ⟨h.pole, ?_, ?_, ?_⟩
  · linarith only [hr, he, h.capE, narrow_charged s f g h.dom h.parity]
  · linarith only [hq, he, h.capE, h.lowE, full_charged s f g h.dom _ ha]
  · linarith only [hs, ht, h.capT, h.lowT, full_charged s f g h.dom _ (sample_band s).1]

theorem focusing_contrast (s : Spin) (f : Modes) (g : Envelope)
    (h : Inputs s f g (rowsE s) (rowsT s)) (θ S C : ℝ) (hc : 0 < C) :
    C * (boundE s - upperPole s) <
      ray θ S C (total f 0) - ray θ S C (total f (π/2)) := by
  obtain ⟨hp, _, he, _⟩ := numerical_limits s f g h
  have hm := mul_lt_mul_of_pos_left
    (show boundE s - upperPole s < total f (π/2) - total f 0 by linarith) hc
  unfold ray
  linarith

end FluxCore
