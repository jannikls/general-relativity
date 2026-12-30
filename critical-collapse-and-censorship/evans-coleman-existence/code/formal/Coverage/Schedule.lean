module
public import Coverage.Grid
public import Coverage.Endpoint
public import Contours.Schedule

/-! Extend Contours with the actual reciprocal slabs. Each new range
reuses the indicated coefficient arrays. -/
@[expose] public section
namespace Coverage

open Reduction
open Contours (Run)

def slab_foam55 : Run :=
  ⟨⟨55, 55, 925, 1060, 1961⟩, Contours.run_foam.weights, 1, 1, Contours.run_foam.pair⟩

def slab_tidal : Run :=
  ⟨⟨94, 99, 340, 370, 629⟩, Contours.run_tidal.weights, 1, 1, Contours.run_tidal.pair⟩

def slab_tidal55 : Run :=
  ⟨⟨55, 60, 34140, 37000, 63159⟩, Contours.run_tidal.weights, 1, 1, Contours.run_tidal.pair⟩

def slab_band160 : Run :=
  ⟨⟨94, 99, 80, 85, 136⟩, Contours.run_band160.weights, 1, 1, Contours.run_band160.pair⟩

def slab_band155 : Run :=
  ⟨⟨94, 99, 155, 160, 248⟩, Contours.run_band155.weights, 1, 1, Contours.run_band155.pair⟩

def slab_band150 : Run :=
  ⟨⟨94, 99, 60, 62, 93⟩, Contours.run_band150.weights, 1, 1, Contours.run_band150.pair⟩

def slab_band145 : Run :=
  ⟨⟨94, 99, 58, 60, 87⟩, Contours.run_band145.weights, 1, 1, Contours.run_band145.pair⟩

def slab_band140 : Run :=
  ⟨⟨94, 99, 140, 145, 203⟩, Contours.run_band140.weights, 1, 1, Contours.run_band140.pair⟩

def slab_band137 : Run :=
  ⟨⟨94, 99, 685, 700, 959⟩, Contours.run_band137.weights, 1, 1, Contours.run_band137.pair⟩

def runs : List Run := [slab_foam55, slab_tidal, slab_tidal55, slab_band160, slab_band155, slab_band150, slab_band145, slab_band140, slab_band137]

def slabs := runs.map Run.slab

set_option maxRecDepth 8192 in
theorem weights_check : runs.all allowed = true := by
  decide

set_option maxRecDepth 8192 in
theorem current_check :
    ∀ i : Fin 194, 2 ≤ i.val →
      Charts.sameRatio (cutoff i.val) (Charts.compose i.val (Contours.cutoff i.val) slabs) := by
  decide

end Coverage
