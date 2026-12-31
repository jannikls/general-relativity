import Mathlib
namespace Mutants
theorem cubic_comparison (u v b k : ℝ) : u*(v^3-b*v-2*k)-v*(u^3-b*u-2*k) = (v+u)*(u*v*(u+v)+2*k) := by ring
theorem horizon_evaluation (s D t : ℝ) : s^3-(1+D+s^2-t)*s-2*s^2 = s*(1+D+2*s-t) := by ring
theorem polar_difference (m a v : ℝ) : (m-a*v)^2-v*(m-a)^2 = (1+v)*(m^2-v*a^2) := by ring
theorem square_gap (m a : ℝ) : (m-a)^2-m^2/4 = 3*(m+2*a)^2/4+m*a-2*a^2 := by ring
theorem level_factor (k b x L : ℝ) : (x+2)*(k*x^2+(2*b-2*k)*x+4)-x*L = k*x^3-2*b*x^2+(4*b-4*k+4-L)*x+8 := by ring
theorem subextremal_spin (s a : ℝ) : (1+s)^2+a^2-2*a^2 = 1+a^2+2*s+s^2 := by ring
theorem flux_jet (u v r s p h k : ℝ) : (k-p*v)*u+s*r-(h-p*u)*v-r*s = k*u+h*v := by ring
theorem outgoing_right (u v w : ℝ) : (w*u)*u-(-w*v)*v = w*(u^2-v^2) := by ring
theorem outgoing_left (u v w : ℝ) : (-w*u)*u-(w*v)*v = w*(u^2+v^2) := by ring
theorem outgoing_current (u v w f : ℝ) : f*((w*u)^2+(w*v)^2+w^2*(u^2+v^2)) = 2*f*w^2*(u^2-v^2) := by ring
theorem two_end_flux (A B w : ℝ) : w*A-(-w*B) = w*(A-B) := by ring
theorem flux_cs (a b u v : ℝ) : (a^2+b^2)*(u^2+v^2)-(a*v-b*u)^2 = (a*u-b*v)^2 := by ring
theorem redshift_square (s x D : ℝ) : s^2*x^2+2*(1+D)*x+4-2*(1+D+2*s)*x = (s*x+2)^2 := by ring
theorem tau_derivative (p r dr : ℝ) : -(r-1)*p*(1-p)*(r-1)+p*dr+(p*(r-1))^2 = p*dr-(2*p^2-p)*(r-1)^2 := by ring
theorem concave_chord (a b c p : ℝ) : a+b*p-c*p^2-((1-p)*a+p*(a+b-c)) = c*p*(1+p) := by ring
theorem young_identity (c x y : ℝ) : c^2*x^2+y^2-2*c*x*y = (c*x+y)^2 := by ring
theorem lower_radial (k D x : ℝ) : k*x^2+2*(1+D)*x+4-2*(x+2) = k*x^2-2*D*x := by ring
theorem upper_radial (k D x : ℝ) : (x+2)^2-(k*x^2+2*(1+D)*x+4) = (1+k)*x^2+2*(1-D)*x := by ring
theorem compact_n (k D x : ℝ) : k*x^2+2*(1+D)*x+4-k*(x+2)^2 = 2*(1-D-2*k)*x+4*(1-k) := by ring
theorem compact_w (D x : ℝ) : D*x+2-D*(x+2) = 2*(1+D) := by ring
theorem compact_charge (D e w : ℝ) : w+D*(1-w)-(e-1+w) = D*(1+w)+1-e := by ring
theorem rho_upper (k D x : ℝ) : 2*(k*x^2+2*(1+D)*x+4)-(x+2)*(2*k*x+2*(1+D)) = 2*(1-D-2*k)*x+4*(1-D) := by ring
theorem rho_lower (k D x : ℝ) : (x+2)*(2*k*x+2*(1+D))-(k*x^2+2*(1+D)*x+4) = k*x^2-4*k*x+4*D := by ring
theorem rho_jet (a b : ℝ) : 4*a+b-(2*a+b)^2 = (2*a-b)*(1-(2*a+b))+2*a := by ring
theorem liouville_correction (z r dr : ℝ) : z*(1-z)/2+dr/4+(z/2+r/4)^2-r*(z/2+r/4)/2 = z*(2+z)/4+dr/4-r^2/16 := by ring
theorem log_gauge (w v t p r dr : ℝ) : t+r*v/2+(dr/4+r^2/16)*w-r/2*(v+r*w/4)+p*w = t-(p+dr/4-r^2/16)*w := by ring
theorem quadratic_split (k D x a m w : ℝ) : w^2*(k*x^2+2*(1+D)*x+4)-2*a*m*w*x = k*w^2*x^2-(2*(1+D)*w^2-2*a*m*w)*x+4*w^2 := by ring
theorem center_kinetic (z d F l w g : ℝ) : 2*(2*d*F+g*(2*z-1)*l*(1-w))-g*(2*z-1)^2*l*(1-w)/2 = 4*d*F-g*(2*z-1)*l*(1-w)*(2-(2*z-1)/2) := by ring
theorem drift_operator (A a da G Gp Gpp : ℝ) : (Gpp+a*Gp+da*G)+A*(Gp+a*G) = Gpp-(A+a)*Gp+(da+A*a)*G := by ring
theorem derivative_split (z c dz dc r f H : ℝ) : f*(r*z*c-(dz*c+z*dc))+H*z*c = (f*(r*z+dz)+H*z)*c-f*z*dc := by ring
theorem charge_split (Z F t g v w H b : ℝ) : (Z*F*t-g*Z^2*v/2+H)*b-Z*F*w = Z*((F*t+g*Z*v/2)*b-F*w)+H*b := by ring
theorem mixed_square (a b : ℝ) : a^2/2-2*a*b+2*b^2 = (a+2*b)^2/2 := by ring
theorem small_charge (D x : ℝ) : (D*x+2)^2-8*D*x = (D*x+2)^2 := by ring
theorem charge_repair (D e w : ℝ) : 4*(w+D*(1-w))/3-(e-1+w) = (4/3+e)*w+(4*D/3+1-e)*(1-w) := by ring
theorem log_turn_tangent (a b c x y : ℝ) : (x-y)*(2*a*x+b)-(a*x^2+b*x+c) = a*(x+y)^2-(a*y^2+b*y+c) := by ring
theorem reciprocal_tangent (x y : ℝ) : x*(x+2)*(y+2)-2*(x-y)*(y+2)-y*(x+2)^2 = 2*(x+y)^2 := by ring
theorem barrier_jet (F r : ℝ) : F*(1-r)+F*(-1/2+3*r/2)+F*r = F*(1/2-3*r/2) := by ring
theorem barrier_second (F r : ℝ) : F/8+27*F*r/8 = F*(1-27*r)/8 := by ring
theorem barrier_bulk (F r w p q e de : ℝ) : F*(1-r)*(w^2*q+de)-F*(w^2*p+e)-F*(1+27*r)/16 = F*(w^2*((1+r)*q-p)+(1-r)*de-e-(1+27*r)/16) := by ring
theorem energy_drift (v p dp f t : ℝ) : (t*p+f*dp)*v^2 = t*p*v^2-f*dp*v^2 := by ring
theorem mid_tail_kinetic (a F : ℝ) : -a*F+F = F*(1+a) := by ring
theorem mid_tail_drift (A B C a E dE : ℝ) : 2*A+B+dE-(1+a)*(A+B+C+E)-a^2/2 = (1+a)*A-a*B-(1+a)*C+dE-(1+a)*E-a^2/2 := by ring
theorem weak_energy_jet (P C v w F : ℝ) : 2*v*(F-P*w)+2*C*w*v = 2*F*v-2*(C-P)*w*v := by ring
theorem wkb_connection (r dr w v H P : ℝ) : H-P*w+dr*w+r*v-r*(v+r*w) = H+P*w+(dr-r^2)*w := by ring
theorem wkb_remainder (h k : ℝ) : (k-h^2)/4-(h/4)^2 = k/4+5*h^2/16 := by ring
theorem wkb_source (V H B : ℝ) : V^2+B^2*H^2-2*B*H*V = (V+B*H)^2 := by ring
theorem log_to_normal (a b c : ℝ) : 2*(a^2+(b*c)^2)-(a+b*c)^2 = (a+b*c)^2 := by ring
theorem trial_expansion (A m b c a d l t s w : ℝ) : A+m*(l*a*w+3*(a*w)^2/5)+b*(c+d*a*w)+t*a*w-s*w^2 = (A-b*c)+a*(m*l+b*d+t)*w+(3*m*a^2/5-s)*w^2 := by ring
end Mutants
