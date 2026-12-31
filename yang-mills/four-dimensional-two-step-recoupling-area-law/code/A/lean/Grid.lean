import Std
namespace YM
set_option maxHeartbeats 2000000
set_option maxRecDepth 8192
def cover (stop cap : Nat) : Nat → List (Nat × Nat × Nat) → Bool
  | start, [] => start == stop
  | start, (l,r,u) :: tail =>
    start == l && l < r && u ≤ cap && cover stop cap r tail

end YM
