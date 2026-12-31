import Bands
open KN
-- Four deliberately false coefficients in the actual identities.
example (x y k b L : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x-y)*(2*k*x+b-2*L/(x+2)^2)-P k b L x =
    -P k b L y+(k+L/((x+2)^2*(y+2)))*(x-y)^2 := by
  rw [barrier_identity k b L hx hy]
  ring

example (r dr w v H P : ℝ) :
    2*(v+r*w)*(H-P*w+dr*w+r*v)-2*r*(v+r*w)^2+2*r*P*w^2+2*P*w*v =
    2*(v+r*w)*(H+dr*w) := by
  rw [wkb_energy]
  ring

example (u v p dp f df g dg ddg H : ℝ) :
    df*(v^2+p*u^2)+f*(2*v*(H-p*u)+dp*u^2+2*p*u*v)+dg*v*u+
    g*((H-p*u)*u+v^2)-ddg*u^2/2-dg*u*v =
    H*(2*f*v+g*u)+(df+g)*v^2+(f*dp+(df-g)*p-ddg)*u^2 := by
  rw [current_jet]
  ring

example (k b r x : ℝ) (hx : 0 < x) (hr : 0 < r) (h : k*r^3+b*r^2=4) :
    optical k b x - optical k b r = (x-r)^2*(k+4/(x*r^2)) := by
  rw [optical_remainder hx hr h]
  ring
