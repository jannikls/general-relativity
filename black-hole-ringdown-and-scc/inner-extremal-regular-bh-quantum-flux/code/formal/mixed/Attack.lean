import Sign
set_option autoImplicit false
namespace Interior

theorem test_mixed_channel {p q t g X Y : ℝ} (hq : 0 < q) (ht : 0 < t)
    (hg : 0 ≤ g) (hX : 0 ≤ X) (hY : 0 ≤ Y) :
    0 < p^2*(g/q*X + Y/(q*t)) := by
  positivity

end Interior
