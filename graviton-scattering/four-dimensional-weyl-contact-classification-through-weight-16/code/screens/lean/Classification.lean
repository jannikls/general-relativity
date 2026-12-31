import Ledger
import Matrices
namespace W16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def s_8_3_0 : Sector := ⟨8, 3, 0, 2,
  ⟨⟨37, 36, 26, 26⟩, ⟨12, 11, 0, 0⟩, ⟨4, 4, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_8_3_0 : Sound s_8_3_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_8_3_1 : Sector := ⟨8, 3, 1, 2,
  ⟨⟨54, 51, 54, 51⟩, ⟨15, 12, 15, 12⟩, ⟨2, 2, 2, 2⟩, ⟨3, 2, 3, 2⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_8_3_1 : Sound s_8_3_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_8_3_2 : Sector := ⟨8, 3, 2, 2,
  ⟨⟨54, 54, 51, 51⟩, ⟨15, 15, 12, 12⟩, ⟨3, 3, 2, 2⟩, ⟨2, 2, 2, 2⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_8_3_2 : Sound s_8_3_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_8_3_3 : Sector := ⟨8, 3, 3, 2,
  ⟨⟨37, 26, 36, 26⟩, ⟨12, 0, 11, 0⟩, ⟨0, 0, 0, 0⟩, ⟨4, 0, 4, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_8_3_3 : Sound s_8_3_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_8_4_0 : Sector := ⟨8, 4, 0, 0,
  ⟨⟨8, 7, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_8_4_0, V_A_8_4_0⟩
theorem sound_8_4_0 : Sound s_8_4_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_8_4_0,D_F_8_4_0,verify_F_8_4_0⟩, ⟨U_A_8_4_0,D_A_8_4_0,verify_A_8_4_0⟩⟩

def s_8_4_1 : Sector := ⟨8, 4, 1, 0,
  ⟨⟨5, 4, 5, 4⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_8_4_1 : Sound s_8_4_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_8_4_2 : Sector := ⟨8, 4, 2, 0,
  ⟨⟨9, 6, 6, 4⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_8_4_2, V_A_8_4_2⟩
theorem sound_8_4_2 : Sound s_8_4_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_8_4_2,D_F_8_4_2,verify_F_8_4_2⟩, ⟨U_A_8_4_2,D_A_8_4_2,verify_A_8_4_2⟩⟩

def s_8_4_3 : Sector := ⟨8, 4, 3, 0,
  ⟨⟨5, 5, 4, 4⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_8_4_3 : Sound s_8_4_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_8_4_4 : Sector := ⟨8, 4, 4, 0,
  ⟨⟨8, 0, 7, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_8_4_0, V_A_8_4_0⟩
theorem sound_8_4_4 : Sound s_8_4_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_8_4_0,D_F_8_4_0,verify_F_8_4_0⟩, ⟨U_A_8_4_0,D_A_8_4_0,verify_A_8_4_0⟩⟩

def s_10_3_0 : Sector := ⟨10, 3, 0, 4,
  ⟨⟨180, 172, 147, 141⟩, ⟨81, 75, 46, 43⟩, ⟨36, 31, 26, 22⟩, ⟨26, 26, 0, 0⟩, ⟨12, 11, 0, 0⟩, ⟨5, 4, 0, 0⟩⟩, 0, [], []⟩
theorem sound_10_3_0 : Sound s_10_3_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_3_1 : Sector := ⟨10, 3, 1, 4,
  ⟨⟨344, 323, 329, 309⟩, ⟨146, 128, 135, 118⟩, ⟨51, 39, 51, 39⟩, ⟨54, 51, 46, 43⟩, ⟨15, 12, 15, 12⟩, ⟨3, 2, 3, 2⟩⟩, 0, [], []⟩
theorem sound_10_3_1 : Sound s_10_3_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_3_2 : Sector := ⟨10, 3, 2, 4,
  ⟨⟨344, 329, 323, 309⟩, ⟨146, 135, 128, 118⟩, ⟨54, 46, 51, 43⟩, ⟨51, 51, 39, 39⟩, ⟨15, 15, 12, 12⟩, ⟨3, 3, 2, 2⟩⟩, 0, [], []⟩
theorem sound_10_3_2 : Sound s_10_3_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_3_3 : Sector := ⟨10, 3, 3, 4,
  ⟨⟨180, 147, 172, 141⟩, ⟨81, 46, 75, 43⟩, ⟨26, 0, 26, 0⟩, ⟨36, 26, 31, 22⟩, ⟨12, 0, 11, 0⟩, ⟨5, 0, 4, 0⟩⟩, 0, [], []⟩
theorem sound_10_3_3 : Sound s_10_3_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_4_0 : Sector := ⟨10, 4, 0, 2,
  ⟨⟨91, 87, 62, 61⟩, ⟨24, 22, 0, 0⟩, ⟨7, 7, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_4_0, V_A_10_4_0⟩
theorem sound_10_4_0 : Sound s_10_4_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_4_0,D_F_10_4_0,verify_F_10_4_0⟩, ⟨U_A_10_4_0,D_A_10_4_0,verify_A_10_4_0⟩⟩

def s_10_4_1 : Sector := ⟨10, 4, 1, 2,
  ⟨⟨150, 147, 150, 147⟩, ⟨33, 30, 33, 30⟩, ⟨4, 4, 4, 4⟩, ⟨5, 4, 5, 4⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_10_4_1 : Sound s_10_4_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_4_2 : Sector := ⟨10, 4, 2, 2,
  ⟨⟨230, 214, 214, 201⟩, ⟨50, 40, 40, 32⟩, ⟨6, 6, 4, 4⟩, ⟨6, 4, 6, 4⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_4_2, V_A_10_4_2⟩
theorem sound_10_4_2 : Sound s_10_4_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_4_2,D_F_10_4_2,verify_F_10_4_2⟩, ⟨U_A_10_4_2,D_A_10_4_2,verify_A_10_4_2⟩⟩

def s_10_4_3 : Sector := ⟨10, 4, 3, 2,
  ⟨⟨150, 150, 147, 147⟩, ⟨33, 33, 30, 30⟩, ⟨5, 5, 4, 4⟩, ⟨4, 4, 4, 4⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_10_4_3 : Sound s_10_4_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_4_4 : Sector := ⟨10, 4, 4, 2,
  ⟨⟨91, 62, 87, 61⟩, ⟨24, 0, 22, 0⟩, ⟨0, 0, 0, 0⟩, ⟨7, 0, 7, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_4_0, V_A_10_4_0⟩
theorem sound_10_4_4 : Sound s_10_4_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_4_0,D_F_10_4_0,verify_F_10_4_0⟩, ⟨U_A_10_4_0,D_A_10_4_0,verify_A_10_4_0⟩⟩

def s_10_5_0 : Sector := ⟨10, 5, 0, 0,
  ⟨⟨12, 11, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_5_0, V_A_10_5_0⟩
theorem sound_10_5_0 : Sound s_10_5_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_5_0,D_F_10_5_0,verify_F_10_5_0⟩, ⟨U_A_10_5_0,D_A_10_5_0,verify_A_10_5_0⟩⟩

def s_10_5_1 : Sector := ⟨10, 5, 1, 0,
  ⟨⟨8, 7, 8, 7⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_10_5_1 : Sound s_10_5_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_5_2 : Sector := ⟨10, 5, 2, 0,
  ⟨⟨15, 12, 10, 8⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_5_2, V_A_10_5_2⟩
theorem sound_10_5_2 : Sound s_10_5_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_5_2,D_F_10_5_2,verify_F_10_5_2⟩, ⟨U_A_10_5_2,D_A_10_5_2,verify_A_10_5_2⟩⟩

def s_10_5_3 : Sector := ⟨10, 5, 3, 0,
  ⟨⟨15, 10, 12, 8⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_5_2, V_A_10_5_2⟩
theorem sound_10_5_3 : Sound s_10_5_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_5_2,D_F_10_5_2,verify_F_10_5_2⟩, ⟨U_A_10_5_2,D_A_10_5_2,verify_A_10_5_2⟩⟩

def s_10_5_4 : Sector := ⟨10, 5, 4, 0,
  ⟨⟨8, 8, 7, 7⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_10_5_4 : Sound s_10_5_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_10_5_5 : Sector := ⟨10, 5, 5, 0,
  ⟨⟨12, 0, 11, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_10_5_0, V_A_10_5_0⟩
theorem sound_10_5_5 : Sound s_10_5_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_10_5_0,D_F_10_5_0,verify_F_10_5_0⟩, ⟨U_A_10_5_0,D_A_10_5_0,verify_A_10_5_0⟩⟩

def s_12_3_0 : Sector := ⟨12, 3, 0, 6,
  ⟨⟨575, 560, 518, 506⟩, ⟨318, 298, 236, 221⟩, ⟨172, 156, 141, 127⟩, ⟨147, 141, 76, 72⟩, ⟨81, 75, 46, 43⟩, ⟨37, 36, 26, 26⟩⟩, 0, [], []⟩
theorem sound_12_3_0 : Sound s_12_3_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_3_1 : Sector := ⟨12, 3, 1, 6,
  ⟨⟨1278, 1233, 1225, 1182⟩, ⟨677, 618, 617, 562⟩, ⟨323, 278, 309, 265⟩, ⟨329, 309, 283, 265⟩, ⟨146, 128, 135, 118⟩, ⟨54, 51, 54, 51⟩⟩, 0, [], []⟩
theorem sound_12_3_1 : Sound s_12_3_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_3_2 : Sector := ⟨12, 3, 2, 6,
  ⟨⟨1278, 1225, 1233, 1182⟩, ⟨677, 617, 618, 562⟩, ⟨329, 283, 309, 265⟩, ⟨323, 309, 278, 265⟩, ⟨146, 135, 128, 118⟩, ⟨54, 54, 51, 51⟩⟩, 0, [], []⟩
theorem sound_12_3_2 : Sound s_12_3_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_3_3 : Sector := ⟨12, 3, 3, 6,
  ⟨⟨575, 518, 560, 506⟩, ⟨318, 236, 298, 221⟩, ⟨147, 76, 141, 72⟩, ⟨172, 141, 156, 127⟩, ⟨81, 46, 75, 43⟩, ⟨37, 26, 36, 26⟩⟩, 0, [], []⟩
theorem sound_12_3_3 : Sound s_12_3_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_4_0 : Sector := ⟨12, 4, 0, 4,
  ⟨⟨651, 626, 515, 498⟩, ⟨239, 222, 128, 119⟩, ⟨87, 77, 61, 53⟩, ⟨62, 61, 0, 0⟩, ⟨24, 22, 0, 0⟩, ⟨8, 7, 0, 0⟩⟩, 2, V_F_12_4_0, V_A_12_4_0⟩
theorem sound_12_4_0 : Sound s_12_4_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_4_0,D_F_12_4_0,verify_F_12_4_0⟩, ⟨U_A_12_4_0,D_A_12_4_0,verify_A_12_4_0⟩⟩

def s_12_4_1 : Sector := ⟨12, 4, 1, 4,
  ⟨⟨1512, 1448, 1436, 1376⟩, ⟨518, 479, 472, 436⟩, ⟨147, 126, 147, 126⟩, ⟨150, 147, 124, 121⟩, ⟨33, 30, 33, 30⟩, ⟨5, 4, 5, 4⟩⟩, 1, V_F_12_4_1, V_A_12_4_1⟩
theorem sound_12_4_1 : Sound s_12_4_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_4_1,D_F_12_4_1,verify_F_12_4_1⟩, ⟨U_A_12_4_1,D_A_12_4_1,verify_A_12_4_1⟩⟩

def s_12_4_2 : Sector := ⟨12, 4, 2, 4,
  ⟨⟨2209, 2063, 2063, 1930⟩, ⟨756, 655, 655, 568⟩, ⟨214, 164, 201, 153⟩, ⟨214, 201, 164, 153⟩, ⟨50, 40, 40, 32⟩, ⟨9, 6, 6, 4⟩⟩, 2, V_F_12_4_2, V_A_12_4_2⟩
theorem sound_12_4_2 : Sound s_12_4_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_4_2,D_F_12_4_2,verify_F_12_4_2⟩, ⟨U_A_12_4_2,D_A_12_4_2,verify_A_12_4_2⟩⟩

def s_12_4_3 : Sector := ⟨12, 4, 3, 4,
  ⟨⟨1512, 1436, 1448, 1376⟩, ⟨518, 472, 479, 436⟩, ⟨150, 124, 147, 121⟩, ⟨147, 147, 126, 126⟩, ⟨33, 33, 30, 30⟩, ⟨5, 5, 4, 4⟩⟩, 1, V_F_12_4_1, V_A_12_4_1⟩
theorem sound_12_4_3 : Sound s_12_4_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_4_1,D_F_12_4_1,verify_F_12_4_1⟩, ⟨U_A_12_4_1,D_A_12_4_1,verify_A_12_4_1⟩⟩

def s_12_4_4 : Sector := ⟨12, 4, 4, 4,
  ⟨⟨651, 515, 626, 498⟩, ⟨239, 128, 222, 119⟩, ⟨62, 0, 61, 0⟩, ⟨87, 61, 77, 53⟩, ⟨24, 0, 22, 0⟩, ⟨8, 0, 7, 0⟩⟩, 2, V_F_12_4_0, V_A_12_4_0⟩
theorem sound_12_4_4 : Sound s_12_4_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_4_0,D_F_12_4_0,verify_F_12_4_0⟩, ⟨U_A_12_4_0,D_A_12_4_0,verify_A_12_4_0⟩⟩

def s_12_5_0 : Sector := ⟨12, 5, 0, 2,
  ⟨⟨176, 172, 119, 118⟩, ⟨41, 39, 0, 0⟩, ⟨11, 11, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_5_0, V_A_12_5_0⟩
theorem sound_12_5_0 : Sound s_12_5_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_5_0,D_F_12_5_0,verify_F_12_5_0⟩, ⟨U_A_12_5_0,D_A_12_5_0,verify_A_12_5_0⟩⟩

def s_12_5_1 : Sector := ⟨12, 5, 1, 2,
  ⟨⟨333, 323, 333, 323⟩, ⟨63, 58, 63, 58⟩, ⟨7, 7, 7, 7⟩, ⟨8, 7, 8, 7⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_12_5_1 : Sound s_12_5_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_5_2 : Sector := ⟨12, 5, 2, 2,
  ⟨⟨574, 558, 534, 521⟩, ⟨105, 95, 84, 76⟩, ⟨12, 12, 8, 8⟩, ⟨10, 8, 10, 8⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_5_2, V_A_12_5_2⟩
theorem sound_12_5_2 : Sound s_12_5_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_5_2,D_F_12_5_2,verify_F_12_5_2⟩, ⟨U_A_12_5_2,D_A_12_5_2,verify_A_12_5_2⟩⟩

def s_12_5_3 : Sector := ⟨12, 5, 3, 2,
  ⟨⟨574, 534, 558, 521⟩, ⟨105, 84, 95, 76⟩, ⟨10, 10, 8, 8⟩, ⟨12, 8, 12, 8⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_5_2, V_A_12_5_2⟩
theorem sound_12_5_3 : Sound s_12_5_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_5_2,D_F_12_5_2,verify_F_12_5_2⟩, ⟨U_A_12_5_2,D_A_12_5_2,verify_A_12_5_2⟩⟩

def s_12_5_4 : Sector := ⟨12, 5, 4, 2,
  ⟨⟨333, 333, 323, 323⟩, ⟨63, 63, 58, 58⟩, ⟨8, 8, 7, 7⟩, ⟨7, 7, 7, 7⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_12_5_4 : Sound s_12_5_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_5_5 : Sector := ⟨12, 5, 5, 2,
  ⟨⟨176, 119, 172, 118⟩, ⟨41, 0, 39, 0⟩, ⟨0, 0, 0, 0⟩, ⟨11, 0, 11, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_5_0, V_A_12_5_0⟩
theorem sound_12_5_5 : Sound s_12_5_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_5_0,D_F_12_5_0,verify_F_12_5_0⟩, ⟨U_A_12_5_0,D_A_12_5_0,verify_A_12_5_0⟩⟩

def s_12_6_0 : Sector := ⟨12, 6, 0, 0,
  ⟨⟨18, 16, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_12_6_0, V_A_12_6_0⟩
theorem sound_12_6_0 : Sound s_12_6_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_6_0,D_F_12_6_0,verify_F_12_6_0⟩, ⟨U_A_12_6_0,D_A_12_6_0,verify_A_12_6_0⟩⟩

def s_12_6_1 : Sector := ⟨12, 6, 1, 0,
  ⟨⟨12, 11, 12, 11⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_12_6_1 : Sound s_12_6_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_6_2 : Sector := ⟨12, 6, 2, 0,
  ⟨⟨24, 21, 16, 14⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_6_2, V_A_12_6_2⟩
theorem sound_12_6_2 : Sound s_12_6_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_6_2,D_F_12_6_2,verify_F_12_6_2⟩, ⟨U_A_12_6_2,D_A_12_6_2,verify_A_12_6_2⟩⟩

def s_12_6_3 : Sector := ⟨12, 6, 3, 0,
  ⟨⟨25, 20, 20, 16⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_6_3, V_A_12_6_3⟩
theorem sound_12_6_3 : Sound s_12_6_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_6_3,D_F_12_6_3,verify_F_12_6_3⟩, ⟨U_A_12_6_3,D_A_12_6_3,verify_A_12_6_3⟩⟩

def s_12_6_4 : Sector := ⟨12, 6, 4, 0,
  ⟨⟨24, 16, 21, 14⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_12_6_2, V_A_12_6_2⟩
theorem sound_12_6_4 : Sound s_12_6_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_6_2,D_F_12_6_2,verify_F_12_6_2⟩, ⟨U_A_12_6_2,D_A_12_6_2,verify_A_12_6_2⟩⟩

def s_12_6_5 : Sector := ⟨12, 6, 5, 0,
  ⟨⟨12, 12, 11, 11⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_12_6_5 : Sound s_12_6_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_12_6_6 : Sector := ⟨12, 6, 6, 0,
  ⟨⟨18, 0, 16, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_12_6_0, V_A_12_6_0⟩
theorem sound_12_6_6 : Sound s_12_6_6 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_12_6_0,D_F_12_6_0,verify_F_12_6_0⟩, ⟨U_A_12_6_0,D_A_12_6_0,verify_A_12_6_0⟩⟩

def s_14_3_0 : Sector := ⟨14, 3, 0, 8,
  ⟨⟨1510, 1471, 1399, 1364⟩, ⟨926, 879, 773, 734⟩, ⟨560, 511, 506, 461⟩, ⟨518, 506, 356, 347⟩, ⟨318, 298, 236, 221⟩, ⟨180, 172, 147, 141⟩⟩, 0, [], []⟩
theorem sound_14_3_0 : Sound s_14_3_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_3_1 : Sector := ⟨14, 3, 1, 8,
  ⟨⟨3623, 3509, 3495, 3385⟩, ⟨2171, 2027, 2005, 1870⟩, ⟨1233, 1092, 1182, 1045⟩, ⟨1225, 1182, 1070, 1031⟩, ⟨677, 618, 617, 562⟩, ⟨344, 323, 329, 309⟩⟩, 0, [], []⟩
theorem sound_14_3_1 : Sound s_14_3_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_3_2 : Sector := ⟨14, 3, 2, 8,
  ⟨⟨3623, 3495, 3509, 3385⟩, ⟨2171, 2005, 2027, 1870⟩, ⟨1225, 1070, 1182, 1031⟩, ⟨1233, 1182, 1092, 1045⟩, ⟨677, 617, 618, 562⟩, ⟨344, 329, 323, 309⟩⟩, 0, [], []⟩
theorem sound_14_3_2 : Sound s_14_3_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_3_3 : Sector := ⟨14, 3, 3, 8,
  ⟨⟨1510, 1399, 1471, 1364⟩, ⟨926, 773, 879, 734⟩, ⟨518, 356, 506, 347⟩, ⟨560, 506, 511, 461⟩, ⟨318, 236, 298, 221⟩, ⟨180, 147, 172, 141⟩⟩, 0, [], []⟩
theorem sound_14_3_3 : Sound s_14_3_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_4_0 : Sector := ⟨14, 4, 0, 6,
  ⟨⟨3009, 2927, 2641, 2575⟩, ⟨1382, 1300, 966, 910⟩, ⟨626, 570, 498, 451⟩, ⟨515, 498, 242, 232⟩, ⟨239, 222, 128, 119⟩, ⟨91, 87, 62, 61⟩⟩, 1, V_F_14_4_0, V_A_14_4_0⟩
theorem sound_14_4_0 : Sound s_14_4_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_4_0,D_F_14_4_0,verify_F_14_4_0⟩, ⟨U_A_14_4_0,D_A_14_4_0,verify_A_14_4_0⟩⟩

def s_14_4_1 : Sector := ⟨14, 4, 1, 6,
  ⟨⟨8355, 8098, 7936, 7692⟩, ⟨3661, 3404, 3277, 3045⟩, ⟨1448, 1293, 1376, 1227⟩, ⟨1436, 1376, 1197, 1146⟩, ⟨518, 479, 472, 436⟩, ⟨150, 147, 150, 147⟩⟩, 0, [], []⟩
theorem sound_14_4_1 : Sound s_14_4_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_4_2 : Sector := ⟨14, 4, 2, 6,
  ⟨⟨11976, 11459, 11459, 10973⟩, ⟨5250, 4727, 4727, 4258⟩, ⟨2063, 1739, 1930, 1624⟩, ⟨2063, 1930, 1739, 1624⟩, ⟨756, 655, 655, 568⟩, ⟨230, 214, 214, 201⟩⟩, 2, V_F_14_4_2, V_A_14_4_2⟩
theorem sound_14_4_2 : Sound s_14_4_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_4_2,D_F_14_4_2,verify_F_14_4_2⟩, ⟨U_A_14_4_2,D_A_14_4_2,verify_A_14_4_2⟩⟩

def s_14_4_3 : Sector := ⟨14, 4, 3, 6,
  ⟨⟨8355, 7936, 8098, 7692⟩, ⟨3661, 3277, 3404, 3045⟩, ⟨1436, 1197, 1376, 1146⟩, ⟨1448, 1376, 1293, 1227⟩, ⟨518, 472, 479, 436⟩, ⟨150, 150, 147, 147⟩⟩, 0, [], []⟩
theorem sound_14_4_3 : Sound s_14_4_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_4_4 : Sector := ⟨14, 4, 4, 6,
  ⟨⟨3009, 2641, 2927, 2575⟩, ⟨1382, 966, 1300, 910⟩, ⟨515, 242, 498, 232⟩, ⟨626, 498, 570, 451⟩, ⟨239, 128, 222, 119⟩, ⟨91, 62, 87, 61⟩⟩, 1, V_F_14_4_0, V_A_14_4_0⟩
theorem sound_14_4_4 : Sound s_14_4_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_4_0,D_F_14_4_0,verify_F_14_4_0⟩, ⟨U_A_14_4_0,D_A_14_4_0,verify_A_14_4_0⟩⟩

def s_14_5_0 : Sector := ⟨14, 5, 0, 4,
  ⟨⟨1666, 1615, 1300, 1263⟩, ⟨532, 503, 276, 262⟩, ⟨172, 157, 118, 107⟩, ⟨119, 118, 0, 0⟩, ⟨41, 39, 0, 0⟩, ⟨12, 11, 0, 0⟩⟩, 3, V_F_14_5_0, V_A_14_5_0⟩
theorem sound_14_5_0 : Sound s_14_5_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_5_0,D_F_14_5_0,verify_F_14_5_0⟩, ⟨U_A_14_5_0,D_A_14_5_0,verify_A_14_5_0⟩⟩

def s_14_5_1 : Sector := ⟨14, 5, 1, 4,
  ⟨⟨4486, 4321, 4244, 4089⟩, ⟨1327, 1231, 1199, 1112⟩, ⟨323, 284, 323, 284⟩, ⟨333, 323, 271, 262⟩, ⟨63, 58, 63, 58⟩, ⟨8, 7, 8, 7⟩⟩, 2, V_F_14_5_1, V_A_14_5_1⟩
theorem sound_14_5_1 : Sound s_14_5_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_5_1,D_F_14_5_1,verify_F_14_5_1⟩, ⟨U_A_14_5_1,D_A_14_5_1,verify_A_14_5_1⟩⟩

def s_14_5_2 : Sector := ⟨14, 5, 2, 4,
  ⟨⟨7875, 7545, 7341, 7037⟩, ⟨2283, 2105, 1969, 1816⟩, ⟨558, 481, 521, 448⟩, ⟨534, 521, 408, 397⟩, ⟨105, 95, 84, 76⟩, ⟨15, 12, 10, 8⟩⟩, 6, V_F_14_5_2, V_A_14_5_2⟩
theorem sound_14_5_2 : Sound s_14_5_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_5_2,D_F_14_5_2,verify_F_14_5_2⟩, ⟨U_A_14_5_2,D_A_14_5_2,verify_A_14_5_2⟩⟩

def s_14_5_3 : Sector := ⟨14, 5, 3, 4,
  ⟨⟨7875, 7341, 7545, 7037⟩, ⟨2283, 1969, 2105, 1816⟩, ⟨534, 408, 521, 397⟩, ⟨558, 521, 481, 448⟩, ⟨105, 84, 95, 76⟩, ⟨15, 10, 12, 8⟩⟩, 6, V_F_14_5_2, V_A_14_5_2⟩
theorem sound_14_5_3 : Sound s_14_5_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_5_2,D_F_14_5_2,verify_F_14_5_2⟩, ⟨U_A_14_5_2,D_A_14_5_2,verify_A_14_5_2⟩⟩

def s_14_5_4 : Sector := ⟨14, 5, 4, 4,
  ⟨⟨4486, 4244, 4321, 4089⟩, ⟨1327, 1199, 1231, 1112⟩, ⟨333, 271, 323, 262⟩, ⟨323, 323, 284, 284⟩, ⟨63, 63, 58, 58⟩, ⟨8, 8, 7, 7⟩⟩, 2, V_F_14_5_1, V_A_14_5_1⟩
theorem sound_14_5_4 : Sound s_14_5_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_5_1,D_F_14_5_1,verify_F_14_5_1⟩, ⟨U_A_14_5_1,D_A_14_5_1,verify_A_14_5_1⟩⟩

def s_14_5_5 : Sector := ⟨14, 5, 5, 4,
  ⟨⟨1666, 1300, 1615, 1263⟩, ⟨532, 276, 503, 262⟩, ⟨119, 0, 118, 0⟩, ⟨172, 118, 157, 107⟩, ⟨41, 0, 39, 0⟩, ⟨12, 0, 11, 0⟩⟩, 3, V_F_14_5_0, V_A_14_5_0⟩
theorem sound_14_5_5 : Sound s_14_5_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_5_0,D_F_14_5_0,verify_F_14_5_0⟩, ⟨U_A_14_5_0,D_A_14_5_0,verify_A_14_5_0⟩⟩

def s_14_6_0 : Sector := ⟨14, 6, 0, 2,
  ⟨⟨304, 297, 204, 202⟩, ⟨65, 62, 0, 0⟩, ⟨16, 16, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_14_6_0, V_A_14_6_0⟩
theorem sound_14_6_0 : Sound s_14_6_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_6_0,D_F_14_6_0,verify_F_14_6_0⟩, ⟨U_A_14_6_0,D_A_14_6_0,verify_A_14_6_0⟩⟩

def s_14_6_1 : Sector := ⟨14, 6, 1, 2,
  ⟨⟨612, 602, 612, 602⟩, ⟨105, 100, 105, 100⟩, ⟨11, 11, 11, 11⟩, ⟨12, 11, 12, 11⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_14_6_1 : Sound s_14_6_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_6_2 : Sector := ⟨14, 6, 2, 2,
  ⟨⟨1201, 1162, 1116, 1083⟩, ⟨195, 180, 156, 144⟩, ⟨21, 21, 14, 14⟩, ⟨16, 14, 16, 14⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 3, V_F_14_6_2, V_A_14_6_2⟩
theorem sound_14_6_2 : Sound s_14_6_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_6_2,D_F_14_6_2,verify_F_14_6_2⟩, ⟨U_A_14_6_2,D_A_14_6_2,verify_A_14_6_2⟩⟩

def s_14_6_3 : Sector := ⟨14, 6, 3, 2,
  ⟨⟨1362, 1322, 1322, 1285⟩, ⟨216, 195, 195, 176⟩, ⟨20, 20, 16, 16⟩, ⟨20, 16, 20, 16⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_6_3, V_A_14_6_3⟩
theorem sound_14_6_3 : Sound s_14_6_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_6_3,D_F_14_6_3,verify_F_14_6_3⟩, ⟨U_A_14_6_3,D_A_14_6_3,verify_A_14_6_3⟩⟩

def s_14_6_4 : Sector := ⟨14, 6, 4, 2,
  ⟨⟨1201, 1116, 1162, 1083⟩, ⟨195, 156, 180, 144⟩, ⟨16, 16, 14, 14⟩, ⟨21, 14, 21, 14⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 3, V_F_14_6_2, V_A_14_6_2⟩
theorem sound_14_6_4 : Sound s_14_6_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_6_2,D_F_14_6_2,verify_F_14_6_2⟩, ⟨U_A_14_6_2,D_A_14_6_2,verify_A_14_6_2⟩⟩

def s_14_6_5 : Sector := ⟨14, 6, 5, 2,
  ⟨⟨612, 612, 602, 602⟩, ⟨105, 105, 100, 100⟩, ⟨12, 12, 11, 11⟩, ⟨11, 11, 11, 11⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_14_6_5 : Sound s_14_6_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_6_6 : Sector := ⟨14, 6, 6, 2,
  ⟨⟨304, 204, 297, 202⟩, ⟨65, 0, 62, 0⟩, ⟨0, 0, 0, 0⟩, ⟨16, 0, 16, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_14_6_0, V_A_14_6_0⟩
theorem sound_14_6_6 : Sound s_14_6_6 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_6_0,D_F_14_6_0,verify_F_14_6_0⟩, ⟨U_A_14_6_0,D_A_14_6_0,verify_A_14_6_0⟩⟩

def s_14_7_0 : Sector := ⟨14, 7, 0, 0,
  ⟨⟨24, 23, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_7_0, V_A_14_7_0⟩
theorem sound_14_7_0 : Sound s_14_7_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_7_0,D_F_14_7_0,verify_F_14_7_0⟩, ⟨U_A_14_7_0,D_A_14_7_0,verify_A_14_7_0⟩⟩

def s_14_7_1 : Sector := ⟨14, 7, 1, 0,
  ⟨⟨18, 16, 18, 16⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_14_7_1 : Sound s_14_7_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_7_2 : Sector := ⟨14, 7, 2, 0,
  ⟨⟨36, 33, 24, 22⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_7_2, V_A_14_7_2⟩
theorem sound_14_7_2 : Sound s_14_7_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_7_2,D_F_14_7_2,verify_F_14_7_2⟩, ⟨U_A_14_7_2,D_A_14_7_2,verify_A_14_7_2⟩⟩

def s_14_7_3 : Sector := ⟨14, 7, 3, 0,
  ⟨⟨40, 35, 32, 28⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_7_3, V_A_14_7_3⟩
theorem sound_14_7_3 : Sound s_14_7_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_7_3,D_F_14_7_3,verify_F_14_7_3⟩, ⟨U_A_14_7_3,D_A_14_7_3,verify_A_14_7_3⟩⟩

def s_14_7_4 : Sector := ⟨14, 7, 4, 0,
  ⟨⟨40, 32, 35, 28⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_7_3, V_A_14_7_3⟩
theorem sound_14_7_4 : Sound s_14_7_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_7_3,D_F_14_7_3,verify_F_14_7_3⟩, ⟨U_A_14_7_3,D_A_14_7_3,verify_A_14_7_3⟩⟩

def s_14_7_5 : Sector := ⟨14, 7, 5, 0,
  ⟨⟨36, 24, 33, 22⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_7_2, V_A_14_7_2⟩
theorem sound_14_7_5 : Sound s_14_7_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_7_2,D_F_14_7_2,verify_F_14_7_2⟩, ⟨U_A_14_7_2,D_A_14_7_2,verify_A_14_7_2⟩⟩

def s_14_7_6 : Sector := ⟨14, 7, 6, 0,
  ⟨⟨18, 18, 16, 16⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_14_7_6 : Sound s_14_7_6 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_14_7_7 : Sector := ⟨14, 7, 7, 0,
  ⟨⟨24, 0, 23, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_14_7_0, V_A_14_7_0⟩
theorem sound_14_7_7 : Sound s_14_7_7 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_14_7_0,D_F_14_7_0,verify_F_14_7_0⟩, ⟨U_A_14_7_0,D_A_14_7_0,verify_A_14_7_0⟩⟩

def s_16_3_0 : Sector := ⟨16, 3, 0, 10,
  ⟨⟨3385, 3322, 3218, 3160⟩, ⟨2248, 2152, 1983, 1899⟩, ⟨1471, 1372, 1364, 1271⟩, ⟨1399, 1364, 1112, 1083⟩, ⟨926, 879, 773, 734⟩, ⟨575, 560, 518, 506⟩⟩, 0, [], []⟩
theorem sound_16_3_0 : Sound s_16_3_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_3_1 : Sector := ⟨16, 3, 1, 10,
  ⟨⟨8570, 8372, 8323, 8131⟩, ⟨5589, 5294, 5234, 4955⟩, ⟨3509, 3208, 3385, 3092⟩, ⟨3495, 3385, 3129, 3028⟩, ⟨2171, 2027, 2005, 1870⟩, ⟨1278, 1233, 1225, 1182⟩⟩, 0, [], []⟩
theorem sound_16_3_1 : Sound s_16_3_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_3_2 : Sector := ⟨16, 3, 2, 10,
  ⟨⟨8570, 8323, 8372, 8131⟩, ⟨5589, 5234, 5294, 4955⟩, ⟨3495, 3129, 3385, 3028⟩, ⟨3509, 3385, 3208, 3092⟩, ⟨2171, 2005, 2027, 1870⟩, ⟨1278, 1225, 1233, 1182⟩⟩, 0, [], []⟩
theorem sound_16_3_2 : Sound s_16_3_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_3_3 : Sector := ⟨16, 3, 3, 10,
  ⟨⟨3385, 3218, 3322, 3160⟩, ⟨2248, 1983, 2152, 1899⟩, ⟨1399, 1112, 1364, 1083⟩, ⟨1471, 1364, 1372, 1271⟩, ⟨926, 773, 879, 734⟩, ⟨575, 518, 560, 506⟩⟩, 0, [], []⟩
theorem sound_16_3_3 : Sound s_16_3_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_4_0 : Sector := ⟨16, 4, 0, 8,
  ⟨⟨10904, 10636, 9922, 9687⟩, ⟨5687, 5401, 4542, 4317⟩, ⟨2927, 2688, 2575, 2362⟩, ⟨2641, 2575, 1679, 1635⟩, ⟨1382, 1300, 966, 910⟩, ⟨651, 626, 515, 498⟩⟩, 2, V_F_16_4_0, V_A_16_4_0⟩
theorem sound_16_4_0 : Sound s_16_4_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_4_0,D_F_16_4_0,verify_F_16_4_0⟩, ⟨U_A_16_4_0,D_A_16_4_0,verify_A_16_4_0⟩⟩

def s_16_4_1 : Sector := ⟨16, 4, 1, 8,
  ⟨⟨33301, 32363, 31836, 30939⟩, ⟨16900, 15908, 15314, 14409⟩, ⟨8098, 7313, 7692, 6942⟩, ⟨7936, 7692, 6726, 6515⟩, ⟨3661, 3404, 3277, 3045⟩, ⟨1512, 1448, 1436, 1376⟩⟩, 1, V_F_16_4_1, V_A_16_4_1⟩
theorem sound_16_4_1 : Sound s_16_4_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_4_1,D_F_16_4_1,verify_F_16_4_1⟩, ⟨U_A_16_4_1,D_A_16_4_1,verify_A_16_4_1⟩⟩

def s_16_4_2 : Sector := ⟨16, 4, 2, 8,
  ⟨⟨47810, 46039, 46039, 44346⟩, ⟨24210, 22307, 22307, 20558⟩, ⟨11459, 9957, 10973, 9531⟩, ⟨11459, 10973, 9957, 9531⟩, ⟨5250, 4727, 4727, 4258⟩, ⟨2209, 2063, 2063, 1930⟩⟩, 3, V_F_16_4_2, V_A_16_4_2⟩
theorem sound_16_4_2 : Sound s_16_4_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_4_2,D_F_16_4_2,verify_F_16_4_2⟩, ⟨U_A_16_4_2,D_A_16_4_2,verify_A_16_4_2⟩⟩

def s_16_4_3 : Sector := ⟨16, 4, 3, 8,
  ⟨⟨33301, 31836, 32363, 30939⟩, ⟨16900, 15314, 15908, 14409⟩, ⟨7936, 6726, 7692, 6515⟩, ⟨8098, 7692, 7313, 6942⟩, ⟨3661, 3277, 3404, 3045⟩, ⟨1512, 1436, 1448, 1376⟩⟩, 1, V_F_16_4_1, V_A_16_4_1⟩
theorem sound_16_4_3 : Sound s_16_4_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_4_1,D_F_16_4_1,verify_F_16_4_1⟩, ⟨U_A_16_4_1,D_A_16_4_1,verify_A_16_4_1⟩⟩

def s_16_4_4 : Sector := ⟨16, 4, 4, 8,
  ⟨⟨10904, 9922, 10636, 9687⟩, ⟨5687, 4542, 5401, 4317⟩, ⟨2641, 1679, 2575, 1635⟩, ⟨2927, 2575, 2688, 2362⟩, ⟨1382, 966, 1300, 910⟩, ⟨651, 515, 626, 498⟩⟩, 2, V_F_16_4_0, V_A_16_4_0⟩
theorem sound_16_4_4 : Sound s_16_4_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_4_0,D_F_16_4_0,verify_F_16_4_0⟩, ⟨U_A_16_4_0,D_A_16_4_0,verify_A_16_4_0⟩⟩

def s_16_5_0 : Sector := ⟨16, 5, 0, 6,
  ⟨⟨10143, 9897, 8763, 8559⟩, ⟨4058, 3848, 2747, 2606⟩, ⟨1615, 1491, 1263, 1164⟩, ⟨1300, 1263, 581, 562⟩, ⟨532, 503, 276, 262⟩, ⟨176, 172, 119, 118⟩⟩, 4, V_F_16_5_0, V_A_16_5_0⟩
theorem sound_16_5_0 : Sound s_16_5_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_5_0,D_F_16_5_0,verify_F_16_5_0⟩, ⟨U_A_16_5_0,D_A_16_5_0,verify_A_16_5_0⟩⟩

def s_16_5_1 : Sector := ⟨16, 5, 1, 6,
  ⟨⟨33135, 32202, 31301, 30422⟩, ⟨12581, 11807, 11141, 10451⟩, ⟨4321, 3914, 4089, 3700⟩, ⟨4244, 4089, 3473, 3344⟩, ⟨1327, 1231, 1199, 1112⟩, ⟨333, 323, 333, 323⟩⟩, 5, V_F_16_5_1, V_A_16_5_1⟩
theorem sound_16_5_1 : Sound s_16_5_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_5_1,D_F_16_5_1,verify_F_16_5_1⟩, ⟨U_A_16_5_1,D_A_16_5_1,verify_A_16_5_1⟩⟩

def s_16_5_2 : Sector := ⟨16, 5, 2, 6,
  ⟨⟨59043, 56997, 56256, 54316⟩, ⟨22201, 20538, 19846, 18358⟩, ⟨7545, 6678, 7037, 6224⟩, ⟨7341, 7037, 6126, 5868⟩, ⟨2283, 2105, 1969, 1816⟩, ⟨574, 558, 534, 521⟩⟩, 9, V_F_16_5_2, V_A_16_5_2⟩
theorem sound_16_5_2 : Sound s_16_5_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_5_2,D_F_16_5_2,verify_F_16_5_2⟩, ⟨U_A_16_5_2,D_A_16_5_2,verify_A_16_5_2⟩⟩

def s_16_5_3 : Sector := ⟨16, 5, 3, 6,
  ⟨⟨59043, 56256, 56997, 54316⟩, ⟨22201, 19846, 20538, 18358⟩, ⟨7341, 6126, 7037, 5868⟩, ⟨7545, 7037, 6678, 6224⟩, ⟨2283, 1969, 2105, 1816⟩, ⟨574, 534, 558, 521⟩⟩, 9, V_F_16_5_2, V_A_16_5_2⟩
theorem sound_16_5_3 : Sound s_16_5_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_5_2,D_F_16_5_2,verify_F_16_5_2⟩, ⟨U_A_16_5_2,D_A_16_5_2,verify_A_16_5_2⟩⟩

def s_16_5_4 : Sector := ⟨16, 5, 4, 6,
  ⟨⟨33135, 31301, 32202, 30422⟩, ⟨12581, 11141, 11807, 10451⟩, ⟨4244, 3473, 4089, 3344⟩, ⟨4321, 4089, 3914, 3700⟩, ⟨1327, 1199, 1231, 1112⟩, ⟨333, 333, 323, 323⟩⟩, 5, V_F_16_5_1, V_A_16_5_1⟩
theorem sound_16_5_4 : Sound s_16_5_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_5_1,D_F_16_5_1,verify_F_16_5_1⟩, ⟨U_A_16_5_1,D_A_16_5_1,verify_A_16_5_1⟩⟩

def s_16_5_5 : Sector := ⟨16, 5, 5, 6,
  ⟨⟨10143, 8763, 9897, 8559⟩, ⟨4058, 2747, 3848, 2606⟩, ⟨1300, 581, 1263, 562⟩, ⟨1615, 1263, 1491, 1164⟩, ⟨532, 276, 503, 262⟩, ⟨176, 119, 172, 118⟩⟩, 4, V_F_16_5_0, V_A_16_5_0⟩
theorem sound_16_5_5 : Sound s_16_5_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_5_0,D_F_16_5_0,verify_F_16_5_0⟩, ⟨U_A_16_5_0,D_A_16_5_0,verify_A_16_5_0⟩⟩

def s_16_6_0 : Sector := ⟨16, 6, 0, 4,
  ⟨⟨3463, 3374, 2679, 2616⟩, ⟨1004, 957, 512, 490⟩, ⟨297, 276, 202, 186⟩, ⟨204, 202, 0, 0⟩, ⟨65, 62, 0, 0⟩, ⟨18, 16, 0, 0⟩⟩, 7, V_F_16_6_0, V_A_16_6_0⟩
theorem sound_16_6_0 : Sound s_16_6_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_0,D_F_16_6_0,verify_F_16_6_0⟩, ⟨U_A_16_6_0,D_A_16_6_0,verify_A_16_6_0⟩⟩

def s_16_6_1 : Sector := ⟨16, 6, 1, 4,
  ⟨⟨10266, 9970, 9685, 9408⟩, ⟨2725, 2582, 2449, 2320⟩, ⟨602, 550, 602, 550⟩, ⟨612, 602, 493, 484⟩, ⟨105, 100, 105, 100⟩, ⟨12, 11, 12, 11⟩⟩, 6, V_F_16_6_1, V_A_16_6_1⟩
theorem sound_16_6_1 : Sound s_16_6_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_1,D_F_16_6_1,verify_F_16_6_1⟩, ⟨U_A_16_6_1,D_A_16_6_1,verify_A_16_6_1⟩⟩

def s_16_6_2 : Sector := ⟨16, 6, 2, 4,
  ⟨⟨20764, 19991, 19327, 18616⟩, ⟨5353, 4963, 4605, 4270⟩, ⟨1162, 1026, 1083, 954⟩, ⟨1116, 1083, 852, 825⟩, ⟨195, 180, 156, 144⟩, ⟨24, 21, 16, 14⟩⟩, 18, V_F_16_6_2, V_A_16_6_2⟩
theorem sound_16_6_2 : Sound s_16_6_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_2,D_F_16_6_2,verify_F_16_6_2⟩, ⟨U_A_16_6_2,D_A_16_6_2,verify_A_16_6_2⟩⟩

def s_16_6_3 : Sector := ⟨16, 6, 3, 4,
  ⟨⟨25009, 23967, 23967, 22972⟩, ⟨6338, 5838, 5838, 5378⟩, ⟨1322, 1141, 1285, 1108⟩, ⟨1322, 1285, 1141, 1108⟩, ⟨216, 195, 195, 176⟩, ⟨25, 20, 20, 16⟩⟩, 14, V_F_16_6_3, V_A_16_6_3⟩
theorem sound_16_6_3 : Sound s_16_6_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_3,D_F_16_6_3,verify_F_16_6_3⟩, ⟨U_A_16_6_3,D_A_16_6_3,verify_A_16_6_3⟩⟩

def s_16_6_4 : Sector := ⟨16, 6, 4, 4,
  ⟨⟨20764, 19327, 19991, 18616⟩, ⟨5353, 4605, 4963, 4270⟩, ⟨1116, 852, 1083, 825⟩, ⟨1162, 1083, 1026, 954⟩, ⟨195, 156, 180, 144⟩, ⟨24, 16, 21, 14⟩⟩, 18, V_F_16_6_2, V_A_16_6_2⟩
theorem sound_16_6_4 : Sound s_16_6_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_2,D_F_16_6_2,verify_F_16_6_2⟩, ⟨U_A_16_6_2,D_A_16_6_2,verify_A_16_6_2⟩⟩

def s_16_6_5 : Sector := ⟨16, 6, 5, 4,
  ⟨⟨10266, 9685, 9970, 9408⟩, ⟨2725, 2449, 2582, 2320⟩, ⟨612, 493, 602, 484⟩, ⟨602, 602, 550, 550⟩, ⟨105, 105, 100, 100⟩, ⟨12, 12, 11, 11⟩⟩, 6, V_F_16_6_1, V_A_16_6_1⟩
theorem sound_16_6_5 : Sound s_16_6_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_1,D_F_16_6_1,verify_F_16_6_1⟩, ⟨U_A_16_6_1,D_A_16_6_1,verify_A_16_6_1⟩⟩

def s_16_6_6 : Sector := ⟨16, 6, 6, 4,
  ⟨⟨3463, 2679, 3374, 2616⟩, ⟨1004, 512, 957, 490⟩, ⟨204, 0, 202, 0⟩, ⟨297, 202, 276, 186⟩, ⟨65, 0, 62, 0⟩, ⟨18, 0, 16, 0⟩⟩, 7, V_F_16_6_0, V_A_16_6_0⟩
theorem sound_16_6_6 : Sound s_16_6_6 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_6_0,D_F_16_6_0,verify_F_16_6_0⟩, ⟨U_A_16_6_0,D_A_16_6_0,verify_A_16_6_0⟩⟩

def s_16_7_0 : Sector := ⟨16, 7, 0, 2,
  ⟨⟨478, 470, 320, 317⟩, ⟨96, 93, 0, 0⟩, ⟨23, 23, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_16_7_0, V_A_16_7_0⟩
theorem sound_16_7_0 : Sound s_16_7_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_7_0,D_F_16_7_0,verify_F_16_7_0⟩, ⟨U_A_16_7_0,D_A_16_7_0,verify_A_16_7_0⟩⟩

def s_16_7_1 : Sector := ⟨16, 7, 1, 2,
  ⟨⟨1022, 1005, 1022, 1005⟩, ⟨164, 156, 164, 156⟩, ⟨16, 16, 16, 16⟩, ⟨18, 16, 18, 16⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_16_7_1 : Sound s_16_7_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_7_2 : Sector := ⟨16, 7, 2, 2,
  ⟨⟨2132, 2093, 1981, 1948⟩, ⟨320, 305, 256, 244⟩, ⟨33, 33, 22, 22⟩, ⟨24, 22, 24, 22⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 3, V_F_16_7_2, V_A_16_7_2⟩
theorem sound_16_7_2 : Sound s_16_7_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_7_2,D_F_16_7_2,verify_F_16_7_2⟩, ⟨U_A_16_7_2,D_A_16_7_2,verify_A_16_7_2⟩⟩

def s_16_7_3 : Sector := ⟨16, 7, 3, 2,
  ⟨⟨2763, 2676, 2678, 2597⟩, ⟨396, 366, 357, 330⟩, ⟨35, 35, 28, 28⟩, ⟨32, 28, 32, 28⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 3, V_F_16_7_3, V_A_16_7_3⟩
theorem sound_16_7_3 : Sound s_16_7_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_7_3,D_F_16_7_3,verify_F_16_7_3⟩, ⟨U_A_16_7_3,D_A_16_7_3,verify_A_16_7_3⟩⟩

def s_16_7_4 : Sector := ⟨16, 7, 4, 2,
  ⟨⟨2763, 2678, 2676, 2597⟩, ⟨396, 357, 366, 330⟩, ⟨32, 32, 28, 28⟩, ⟨35, 28, 35, 28⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 3, V_F_16_7_3, V_A_16_7_3⟩
theorem sound_16_7_4 : Sound s_16_7_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_7_3,D_F_16_7_3,verify_F_16_7_3⟩, ⟨U_A_16_7_3,D_A_16_7_3,verify_A_16_7_3⟩⟩

def s_16_7_5 : Sector := ⟨16, 7, 5, 2,
  ⟨⟨2132, 1981, 2093, 1948⟩, ⟨320, 256, 305, 244⟩, ⟨24, 24, 22, 22⟩, ⟨33, 22, 33, 22⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 3, V_F_16_7_2, V_A_16_7_2⟩
theorem sound_16_7_5 : Sound s_16_7_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_7_2,D_F_16_7_2,verify_F_16_7_2⟩, ⟨U_A_16_7_2,D_A_16_7_2,verify_A_16_7_2⟩⟩

def s_16_7_6 : Sector := ⟨16, 7, 6, 2,
  ⟨⟨1022, 1022, 1005, 1005⟩, ⟨164, 164, 156, 156⟩, ⟨18, 18, 16, 16⟩, ⟨16, 16, 16, 16⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_16_7_6 : Sound s_16_7_6 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_7_7 : Sector := ⟨16, 7, 7, 2,
  ⟨⟨478, 320, 470, 317⟩, ⟨96, 0, 93, 0⟩, ⟨0, 0, 0, 0⟩, ⟨23, 0, 23, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_16_7_0, V_A_16_7_0⟩
theorem sound_16_7_7 : Sound s_16_7_7 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_7_0,D_F_16_7_0,verify_F_16_7_0⟩, ⟨U_A_16_7_0,D_A_16_7_0,verify_A_16_7_0⟩⟩

def s_16_8_0 : Sector := ⟨16, 8, 0, 0,
  ⟨⟨33, 31, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_16_8_0, V_A_16_8_0⟩
theorem sound_16_8_0 : Sound s_16_8_0 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_0,D_F_16_8_0,verify_F_16_8_0⟩, ⟨U_A_16_8_0,D_A_16_8_0,verify_A_16_8_0⟩⟩

def s_16_8_1 : Sector := ⟨16, 8, 1, 0,
  ⟨⟨24, 23, 24, 23⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_16_8_1 : Sound s_16_8_1 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_8_2 : Sector := ⟨16, 8, 2, 0,
  ⟨⟨54, 48, 36, 32⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_16_8_2, V_A_16_8_2⟩
theorem sound_16_8_2 : Sound s_16_8_2 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_2,D_F_16_8_2,verify_F_16_8_2⟩, ⟨U_A_16_8_2,D_A_16_8_2,verify_A_16_8_2⟩⟩

def s_16_8_3 : Sector := ⟨16, 8, 3, 0,
  ⟨⟨60, 55, 48, 44⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_16_8_3, V_A_16_8_3⟩
theorem sound_16_8_3 : Sound s_16_8_3 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_3,D_F_16_8_3,verify_F_16_8_3⟩, ⟨U_A_16_8_3,D_A_16_8_3,verify_A_16_8_3⟩⟩

def s_16_8_4 : Sector := ⟨16, 8, 4, 0,
  ⟨⟨64, 56, 56, 49⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_16_8_4, V_A_16_8_4⟩
theorem sound_16_8_4 : Sound s_16_8_4 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_4,D_F_16_8_4,verify_F_16_8_4⟩, ⟨U_A_16_8_4,D_A_16_8_4,verify_A_16_8_4⟩⟩

def s_16_8_5 : Sector := ⟨16, 8, 5, 0,
  ⟨⟨60, 48, 55, 44⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 1, V_F_16_8_3, V_A_16_8_3⟩
theorem sound_16_8_5 : Sound s_16_8_5 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_3,D_F_16_8_3,verify_F_16_8_3⟩, ⟨U_A_16_8_3,D_A_16_8_3,verify_A_16_8_3⟩⟩

def s_16_8_6 : Sector := ⟨16, 8, 6, 0,
  ⟨⟨54, 36, 48, 32⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_16_8_2, V_A_16_8_2⟩
theorem sound_16_8_6 : Sound s_16_8_6 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_2,D_F_16_8_2,verify_F_16_8_2⟩, ⟨U_A_16_8_2,D_A_16_8_2,verify_A_16_8_2⟩⟩

def s_16_8_7 : Sector := ⟨16, 8, 7, 0,
  ⟨⟨24, 24, 23, 23⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 0, [], []⟩
theorem sound_16_8_7 : Sound s_16_8_7 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   certified_empty, certified_empty⟩

def s_16_8_8 : Sector := ⟨16, 8, 8, 0,
  ⟨⟨33, 0, 31, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩, ⟨0, 0, 0, 0⟩⟩, 2, V_F_16_8_0, V_A_16_8_0⟩
theorem sound_16_8_8 : Sound s_16_8_8 :=
  ⟨by decide +kernel, by decide +kernel, by decide +kernel,
   ⟨U_F_16_8_0,D_F_16_8_0,verify_F_16_8_0⟩, ⟨U_A_16_8_0,D_A_16_8_0,verify_A_16_8_0⟩⟩

def w8 : List Sector := [s_8_3_0, s_8_3_1, s_8_3_2, s_8_3_3, s_8_4_0, s_8_4_1, s_8_4_2, s_8_4_3, s_8_4_4]
theorem all_8 : AllSound w8 :=
  extend_sound sound_8_3_0 ( extend_sound sound_8_3_1 ( extend_sound sound_8_3_2 ( extend_sound sound_8_3_3 ( extend_sound sound_8_4_0 ( extend_sound sound_8_4_1 ( extend_sound sound_8_4_2 ( extend_sound sound_8_4_3 ( extend_sound sound_8_4_4 (empty_sound)))))))))
theorem coverage_8 :
    (w8.map (fun s => (s.w,s.m,s.b))) =
      ((List.range 2).flatMap fun i =>
        (List.range (i+4)).map fun b => (8,i+3,b)) := by decide +kernel
theorem distinct_8 :
    (w8.map (fun s => (s.m,s.b))).Nodup := by decide +kernel

theorem helicities_8_3 :
    ((w8.filter fun s => s.m == 3).map Sector.n) = [0, 0, 0, 0] := by decide +kernel
theorem multiplicity_8_3 (t : Test) :
    rankSum ℚ t (w8.filter fun s => s.m == 3) = 0 := by
  rw [sum_rank ℚ (select_sound all_8 _) t]
  decide +kernel

theorem helicities_8_4 :
    ((w8.filter fun s => s.m == 4).map Sector.n) = [1, 0, 1, 0, 1] := by decide +kernel
theorem multiplicity_8_4 (t : Test) :
    rankSum ℚ t (w8.filter fun s => s.m == 4) = 3 := by
  rw [sum_rank ℚ (select_sound all_8 _) t]
  decide +kernel

theorem total_8 (t : Test) : rankSum ℚ t w8 = 3 := by
  rw [sum_rank ℚ all_8 t]
  decide +kernel
theorem rigid_8 (t : Test) (x : Coefficients ℚ w8) (h : evalAll ℚ w8 t x = 0) : x = 0 :=
  direct_kernel ℚ all_8 t x h

def w10 : List Sector := [s_10_3_0, s_10_3_1, s_10_3_2, s_10_3_3, s_10_4_0, s_10_4_1, s_10_4_2, s_10_4_3, s_10_4_4, s_10_5_0, s_10_5_1, s_10_5_2, s_10_5_3, s_10_5_4, s_10_5_5]
theorem all_10 : AllSound w10 :=
  extend_sound sound_10_3_0 ( extend_sound sound_10_3_1 ( extend_sound sound_10_3_2 ( extend_sound sound_10_3_3 ( extend_sound sound_10_4_0 ( extend_sound sound_10_4_1 ( extend_sound sound_10_4_2 ( extend_sound sound_10_4_3 ( extend_sound sound_10_4_4 ( extend_sound sound_10_5_0 ( extend_sound sound_10_5_1 ( extend_sound sound_10_5_2 ( extend_sound sound_10_5_3 ( extend_sound sound_10_5_4 ( extend_sound sound_10_5_5 (empty_sound)))))))))))))))
theorem coverage_10 :
    (w10.map (fun s => (s.w,s.m,s.b))) =
      ((List.range 3).flatMap fun i =>
        (List.range (i+4)).map fun b => (10,i+3,b)) := by decide +kernel
theorem distinct_10 :
    (w10.map (fun s => (s.m,s.b))).Nodup := by decide +kernel

theorem helicities_10_3 :
    ((w10.filter fun s => s.m == 3).map Sector.n) = [0, 0, 0, 0] := by decide +kernel
theorem multiplicity_10_3 (t : Test) :
    rankSum ℚ t (w10.filter fun s => s.m == 3) = 0 := by
  rw [sum_rank ℚ (select_sound all_10 _) t]
  decide +kernel

theorem helicities_10_4 :
    ((w10.filter fun s => s.m == 4).map Sector.n) = [1, 0, 1, 0, 1] := by decide +kernel
theorem multiplicity_10_4 (t : Test) :
    rankSum ℚ t (w10.filter fun s => s.m == 4) = 3 := by
  rw [sum_rank ℚ (select_sound all_10 _) t]
  decide +kernel

theorem helicities_10_5 :
    ((w10.filter fun s => s.m == 5).map Sector.n) = [1, 0, 1, 1, 0, 1] := by decide +kernel
theorem multiplicity_10_5 (t : Test) :
    rankSum ℚ t (w10.filter fun s => s.m == 5) = 4 := by
  rw [sum_rank ℚ (select_sound all_10 _) t]
  decide +kernel

theorem total_10 (t : Test) : rankSum ℚ t w10 = 7 := by
  rw [sum_rank ℚ all_10 t]
  decide +kernel
theorem rigid_10 (t : Test) (x : Coefficients ℚ w10) (h : evalAll ℚ w10 t x = 0) : x = 0 :=
  direct_kernel ℚ all_10 t x h

def w12 : List Sector := [s_12_3_0, s_12_3_1, s_12_3_2, s_12_3_3, s_12_4_0, s_12_4_1, s_12_4_2, s_12_4_3, s_12_4_4, s_12_5_0, s_12_5_1, s_12_5_2, s_12_5_3, s_12_5_4, s_12_5_5, s_12_6_0, s_12_6_1, s_12_6_2, s_12_6_3, s_12_6_4, s_12_6_5, s_12_6_6]
theorem all_12 : AllSound w12 :=
  extend_sound sound_12_3_0 ( extend_sound sound_12_3_1 ( extend_sound sound_12_3_2 ( extend_sound sound_12_3_3 ( extend_sound sound_12_4_0 ( extend_sound sound_12_4_1 ( extend_sound sound_12_4_2 ( extend_sound sound_12_4_3 ( extend_sound sound_12_4_4 ( extend_sound sound_12_5_0 ( extend_sound sound_12_5_1 ( extend_sound sound_12_5_2 ( extend_sound sound_12_5_3 ( extend_sound sound_12_5_4 ( extend_sound sound_12_5_5 ( extend_sound sound_12_6_0 ( extend_sound sound_12_6_1 ( extend_sound sound_12_6_2 ( extend_sound sound_12_6_3 ( extend_sound sound_12_6_4 ( extend_sound sound_12_6_5 ( extend_sound sound_12_6_6 (empty_sound))))))))))))))))))))))
theorem coverage_12 :
    (w12.map (fun s => (s.w,s.m,s.b))) =
      ((List.range 4).flatMap fun i =>
        (List.range (i+4)).map fun b => (12,i+3,b)) := by decide +kernel
theorem distinct_12 :
    (w12.map (fun s => (s.m,s.b))).Nodup := by decide +kernel

theorem helicities_12_3 :
    ((w12.filter fun s => s.m == 3).map Sector.n) = [0, 0, 0, 0] := by decide +kernel
theorem multiplicity_12_3 (t : Test) :
    rankSum ℚ t (w12.filter fun s => s.m == 3) = 0 := by
  rw [sum_rank ℚ (select_sound all_12 _) t]
  decide +kernel

theorem helicities_12_4 :
    ((w12.filter fun s => s.m == 4).map Sector.n) = [2, 1, 2, 1, 2] := by decide +kernel
theorem multiplicity_12_4 (t : Test) :
    rankSum ℚ t (w12.filter fun s => s.m == 4) = 8 := by
  rw [sum_rank ℚ (select_sound all_12 _) t]
  decide +kernel

theorem helicities_12_5 :
    ((w12.filter fun s => s.m == 5).map Sector.n) = [1, 0, 1, 1, 0, 1] := by decide +kernel
theorem multiplicity_12_5 (t : Test) :
    rankSum ℚ t (w12.filter fun s => s.m == 5) = 4 := by
  rw [sum_rank ℚ (select_sound all_12 _) t]
  decide +kernel

theorem helicities_12_6 :
    ((w12.filter fun s => s.m == 6).map Sector.n) = [2, 0, 1, 1, 1, 0, 2] := by decide +kernel
theorem multiplicity_12_6 (t : Test) :
    rankSum ℚ t (w12.filter fun s => s.m == 6) = 7 := by
  rw [sum_rank ℚ (select_sound all_12 _) t]
  decide +kernel

theorem total_12 (t : Test) : rankSum ℚ t w12 = 19 := by
  rw [sum_rank ℚ all_12 t]
  decide +kernel
theorem rigid_12 (t : Test) (x : Coefficients ℚ w12) (h : evalAll ℚ w12 t x = 0) : x = 0 :=
  direct_kernel ℚ all_12 t x h

def w14 : List Sector := [s_14_3_0, s_14_3_1, s_14_3_2, s_14_3_3, s_14_4_0, s_14_4_1, s_14_4_2, s_14_4_3, s_14_4_4, s_14_5_0, s_14_5_1, s_14_5_2, s_14_5_3, s_14_5_4, s_14_5_5, s_14_6_0, s_14_6_1, s_14_6_2, s_14_6_3, s_14_6_4, s_14_6_5, s_14_6_6, s_14_7_0, s_14_7_1, s_14_7_2, s_14_7_3, s_14_7_4, s_14_7_5, s_14_7_6, s_14_7_7]
theorem all_14 : AllSound w14 :=
  extend_sound sound_14_3_0 ( extend_sound sound_14_3_1 ( extend_sound sound_14_3_2 ( extend_sound sound_14_3_3 ( extend_sound sound_14_4_0 ( extend_sound sound_14_4_1 ( extend_sound sound_14_4_2 ( extend_sound sound_14_4_3 ( extend_sound sound_14_4_4 ( extend_sound sound_14_5_0 ( extend_sound sound_14_5_1 ( extend_sound sound_14_5_2 ( extend_sound sound_14_5_3 ( extend_sound sound_14_5_4 ( extend_sound sound_14_5_5 ( extend_sound sound_14_6_0 ( extend_sound sound_14_6_1 ( extend_sound sound_14_6_2 ( extend_sound sound_14_6_3 ( extend_sound sound_14_6_4 ( extend_sound sound_14_6_5 ( extend_sound sound_14_6_6 ( extend_sound sound_14_7_0 ( extend_sound sound_14_7_1 ( extend_sound sound_14_7_2 ( extend_sound sound_14_7_3 ( extend_sound sound_14_7_4 ( extend_sound sound_14_7_5 ( extend_sound sound_14_7_6 ( extend_sound sound_14_7_7 (empty_sound))))))))))))))))))))))))))))))
theorem coverage_14 :
    (w14.map (fun s => (s.w,s.m,s.b))) =
      ((List.range 5).flatMap fun i =>
        (List.range (i+4)).map fun b => (14,i+3,b)) := by decide +kernel
theorem distinct_14 :
    (w14.map (fun s => (s.m,s.b))).Nodup := by decide +kernel

theorem helicities_14_3 :
    ((w14.filter fun s => s.m == 3).map Sector.n) = [0, 0, 0, 0] := by decide +kernel
theorem multiplicity_14_3 (t : Test) :
    rankSum ℚ t (w14.filter fun s => s.m == 3) = 0 := by
  rw [sum_rank ℚ (select_sound all_14 _) t]
  decide +kernel

theorem helicities_14_4 :
    ((w14.filter fun s => s.m == 4).map Sector.n) = [1, 0, 2, 0, 1] := by decide +kernel
theorem multiplicity_14_4 (t : Test) :
    rankSum ℚ t (w14.filter fun s => s.m == 4) = 4 := by
  rw [sum_rank ℚ (select_sound all_14 _) t]
  decide +kernel

theorem helicities_14_5 :
    ((w14.filter fun s => s.m == 5).map Sector.n) = [3, 2, 6, 6, 2, 3] := by decide +kernel
theorem multiplicity_14_5 (t : Test) :
    rankSum ℚ t (w14.filter fun s => s.m == 5) = 22 := by
  rw [sum_rank ℚ (select_sound all_14 _) t]
  decide +kernel

theorem helicities_14_6 :
    ((w14.filter fun s => s.m == 6).map Sector.n) = [2, 0, 3, 1, 3, 0, 2] := by decide +kernel
theorem multiplicity_14_6 (t : Test) :
    rankSum ℚ t (w14.filter fun s => s.m == 6) = 11 := by
  rw [sum_rank ℚ (select_sound all_14 _) t]
  decide +kernel

theorem helicities_14_7 :
    ((w14.filter fun s => s.m == 7).map Sector.n) = [1, 0, 1, 1, 1, 1, 0, 1] := by decide +kernel
theorem multiplicity_14_7 (t : Test) :
    rankSum ℚ t (w14.filter fun s => s.m == 7) = 6 := by
  rw [sum_rank ℚ (select_sound all_14 _) t]
  decide +kernel

theorem total_14 (t : Test) : rankSum ℚ t w14 = 43 := by
  rw [sum_rank ℚ all_14 t]
  decide +kernel
theorem rigid_14 (t : Test) (x : Coefficients ℚ w14) (h : evalAll ℚ w14 t x = 0) : x = 0 :=
  direct_kernel ℚ all_14 t x h

def w16 : List Sector := [s_16_3_0, s_16_3_1, s_16_3_2, s_16_3_3, s_16_4_0, s_16_4_1, s_16_4_2, s_16_4_3, s_16_4_4, s_16_5_0, s_16_5_1, s_16_5_2, s_16_5_3, s_16_5_4, s_16_5_5, s_16_6_0, s_16_6_1, s_16_6_2, s_16_6_3, s_16_6_4, s_16_6_5, s_16_6_6, s_16_7_0, s_16_7_1, s_16_7_2, s_16_7_3, s_16_7_4, s_16_7_5, s_16_7_6, s_16_7_7, s_16_8_0, s_16_8_1, s_16_8_2, s_16_8_3, s_16_8_4, s_16_8_5, s_16_8_6, s_16_8_7, s_16_8_8]
theorem all_16 : AllSound w16 :=
  extend_sound sound_16_3_0 ( extend_sound sound_16_3_1 ( extend_sound sound_16_3_2 ( extend_sound sound_16_3_3 ( extend_sound sound_16_4_0 ( extend_sound sound_16_4_1 ( extend_sound sound_16_4_2 ( extend_sound sound_16_4_3 ( extend_sound sound_16_4_4 ( extend_sound sound_16_5_0 ( extend_sound sound_16_5_1 ( extend_sound sound_16_5_2 ( extend_sound sound_16_5_3 ( extend_sound sound_16_5_4 ( extend_sound sound_16_5_5 ( extend_sound sound_16_6_0 ( extend_sound sound_16_6_1 ( extend_sound sound_16_6_2 ( extend_sound sound_16_6_3 ( extend_sound sound_16_6_4 ( extend_sound sound_16_6_5 ( extend_sound sound_16_6_6 ( extend_sound sound_16_7_0 ( extend_sound sound_16_7_1 ( extend_sound sound_16_7_2 ( extend_sound sound_16_7_3 ( extend_sound sound_16_7_4 ( extend_sound sound_16_7_5 ( extend_sound sound_16_7_6 ( extend_sound sound_16_7_7 ( extend_sound sound_16_8_0 ( extend_sound sound_16_8_1 ( extend_sound sound_16_8_2 ( extend_sound sound_16_8_3 ( extend_sound sound_16_8_4 ( extend_sound sound_16_8_5 ( extend_sound sound_16_8_6 ( extend_sound sound_16_8_7 ( extend_sound sound_16_8_8 (empty_sound)))))))))))))))))))))))))))))))))))))))
theorem coverage_16 :
    (w16.map (fun s => (s.w,s.m,s.b))) =
      ((List.range 6).flatMap fun i =>
        (List.range (i+4)).map fun b => (16,i+3,b)) := by decide +kernel
theorem distinct_16 :
    (w16.map (fun s => (s.m,s.b))).Nodup := by decide +kernel

theorem helicities_16_3 :
    ((w16.filter fun s => s.m == 3).map Sector.n) = [0, 0, 0, 0] := by decide +kernel
theorem multiplicity_16_3 (t : Test) :
    rankSum ℚ t (w16.filter fun s => s.m == 3) = 0 := by
  rw [sum_rank ℚ (select_sound all_16 _) t]
  decide +kernel

theorem helicities_16_4 :
    ((w16.filter fun s => s.m == 4).map Sector.n) = [2, 1, 3, 1, 2] := by decide +kernel
theorem multiplicity_16_4 (t : Test) :
    rankSum ℚ t (w16.filter fun s => s.m == 4) = 9 := by
  rw [sum_rank ℚ (select_sound all_16 _) t]
  decide +kernel

theorem helicities_16_5 :
    ((w16.filter fun s => s.m == 5).map Sector.n) = [4, 5, 9, 9, 5, 4] := by decide +kernel
theorem multiplicity_16_5 (t : Test) :
    rankSum ℚ t (w16.filter fun s => s.m == 5) = 36 := by
  rw [sum_rank ℚ (select_sound all_16 _) t]
  decide +kernel

theorem helicities_16_6 :
    ((w16.filter fun s => s.m == 6).map Sector.n) = [7, 6, 18, 14, 18, 6, 7] := by decide +kernel
theorem multiplicity_16_6 (t : Test) :
    rankSum ℚ t (w16.filter fun s => s.m == 6) = 76 := by
  rw [sum_rank ℚ (select_sound all_16 _) t]
  decide +kernel

theorem helicities_16_7 :
    ((w16.filter fun s => s.m == 7).map Sector.n) = [2, 0, 3, 3, 3, 3, 0, 2] := by decide +kernel
theorem multiplicity_16_7 (t : Test) :
    rankSum ℚ t (w16.filter fun s => s.m == 7) = 16 := by
  rw [sum_rank ℚ (select_sound all_16 _) t]
  decide +kernel

theorem helicities_16_8 :
    ((w16.filter fun s => s.m == 8).map Sector.n) = [2, 0, 2, 1, 1, 1, 2, 0, 2] := by decide +kernel
theorem multiplicity_16_8 (t : Test) :
    rankSum ℚ t (w16.filter fun s => s.m == 8) = 11 := by
  rw [sum_rank ℚ (select_sound all_16 _) t]
  decide +kernel

theorem total_16 (t : Test) : rankSum ℚ t w16 = 148 := by
  rw [sum_rank ℚ all_16 t]
  decide +kernel
theorem rigid_16 (t : Test) (x : Coefficients ℚ w16) (h : evalAll ℚ w16 t x = 0) : x = 0 :=
  direct_kernel ℚ all_16 t x h

def through16 := w8 ++ w10 ++ w12 ++ w14 ++ w16

theorem append_sound {xs ys : List Sector} (x : AllSound xs) (y : AllSound ys) :
    AllSound (xs ++ ys) := by
  intro s h
  rcases List.mem_append.mp h with p | p
  · exact x s p
  · exact y s p

theorem all_through16 : AllSound through16 :=
  append_sound (append_sound (append_sound (append_sound all_8 all_10) all_12) all_14) all_16

theorem ranks_through16 (t : Test) : rankSum ℚ t through16 = 220 := by
  rw [sum_rank ℚ all_through16 t]
  decide +kernel

theorem five_through16 (t : Test) :
    rankSum ℚ t (through16.filter fun s => s.m == 5) = 66 := by
  rw [sum_rank ℚ (select_sound all_through16 _) t]
  decide +kernel

theorem ranks_through14 (t : Test) :
    rankSum ℚ t (through16.filter fun s => s.w ≤ 14) = 72 := by
  rw [sum_rank ℚ (select_sound all_through16 _) t]
  decide +kernel

theorem injective16 (F : Type) [Field F] [CharZero F] (t : Test) :
    Function.Injective (evalAll F w16 t) := direct_injective F all_16 t

theorem zero_through16 (F : Type) [Field F] [CharZero F] (t : Test)
    (x : Coefficients F through16) (h : evalAll F through16 t x = 0) : x = 0 :=
  direct_kernel F all_through16 t x h

end W16
