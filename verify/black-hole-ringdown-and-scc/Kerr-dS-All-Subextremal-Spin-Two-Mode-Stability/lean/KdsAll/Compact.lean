import KdsAll.Geometry
import KdsAll.RightBentPhase
import KdsAll.Angular

/-! Compactified coordinates, elimination of the real frequency and (10).
H is any positive common scale. This includes all three max charts. -/
noncomputable section
namespace KdsAll.Compact
open KdsAll.Geometry

def t (x c ω m : ℝ) := -B x c ω m / Q x c ω m
def Lw (x t : ℝ) := (1-t)/(1+x)
def Rw (x c t : ℝ) := t/(c+x)
def K (x c t : ℝ) := Lw x t * DPlus x c + Rw x c t * DMinus x c
def s (c : ℝ) := 1/c
def ds (x c : ℝ) := s c*d x c
def ns (x c : ℝ) := ds x c+1
def d₁ (x c : ℝ) := ds x c+s c
def dx (x c : ℝ) := ds x c+x*s c
def D (x c : ℝ) := 1-x*s c
def b (x c : ℝ) := 1+x*s c
def j (x c : ℝ) := d₁ x c * D x c
def w (x c : ℝ) := s c^2*W x c
def k (x c t H : ℝ) :=
  (1-t)*((1-x)/H*(1-s c)+2*(1+h x c)*(s c/H))/(1+x) +
    t/H*(ds x c+(2*h x c-x)*s c^2)/b x c
def v (x c t : ℝ) := t*s c/(ns x c*b x c) + (1-t)/(d₁ x c*(1+x))
def u (x c t H : ℝ) := t/H*D x c/b x c + (1-t)*((1-x)/H)/(1+x)
def O (x c t H : ℝ) := s c*((1-x)/H)*ns x c + dx x c*(1-s c)*(t/H)
def J (x c t H : ℝ) := h x c * (w x c*X x c)^2 / (k x c t H)^2
def C (x c t H : ℝ) := s c/H * ns x c * J x c t H * v x c t * u x c t H

variable {x c ω m H : ℝ} (p : Window x c ω m)
include p
set_option maxHeartbeats 1500000

theorem t_range : 0 < t x c ω m ∧ t x c ω m < 1 := by
  refine ⟨div_pos (neg_pos.mpr p.B_neg) p.Q_pos, ?_⟩
  rw [t, div_lt_iff₀ p.Q_pos]
  unfold Q
  linarith only [mul_pos (lt_trans zero_lt_one p.toTriangle.Z_gt) p.A_pos]

theorem ratio : o x c ω m = 1+δ x c*t x c ω m := by
  have := p.Q_pos
  unfold o t
  field_simp
  unfold Q Z
  ring

theorem eliminate :
    W x c*ω = (Lw x (t x c ω m)+Rw x c (t x c ω m))*N x c*Q x c ω m ∧
    2*W x c*(a x c*X x c*m) = K x c (t x c ω m)*N x c*Q x c ω m := by
  have q := p.toTriangle
  have := p.Q_pos
  have := q.c0
  have := q.d_pos
  have := q.x0
  have := q.N_pos
  have := sub_pos.mpr q.c1
  have := sub_pos.mpr (lt_trans q.x1 q.c1)
  have := sub_pos.mpr q.x1
  have l : Lw x (t x c ω m)*N x c*Q x c ω m =
      W x c*(DMinus x c*ω-2*(a x c*X x c*m))/((x+d x c)*(c-1)) := by
    have e : (1-t x c ω m)*Q x c ω m = Z x c*A x c ω m := by
      unfold t
      rw [sub_mul, div_mul_cancel₀ _ p.Q_pos.ne']
      unfold Q
      ring
    rw [Lw, div_mul_eq_mul_div, div_mul_eq_mul_div, mul_right_comm, e, q.Z_eq, A, ξ, ξ, q.res_A]
    field_simp
  have r : Rw x c (t x c ω m)*N x c*Q x c ω m =
      -W x c*(DPlus x c*ω-2*(a x c*X x c*m))/((x+d x c)*(c-1)) := by
    rw [Rw, div_mul_eq_mul_div, div_mul_eq_mul_div, mul_right_comm, t,
      div_mul_cancel₀ _ p.Q_pos.ne', B, ξ, ξ, q.res_B]
    unfold N
    field_simp
  constructor
  · rw [add_mul, add_mul, l, r]
    field_simp
    unfold DMinus DPlus d
    ring
  · rw [K, add_mul, add_mul, mul_right_comm _ (DPlus x c), mul_right_comm _ (DMinus x c),
      mul_right_comm _ (DPlus x c), mul_right_comm _ (DMinus x c), l, r]
    field_simp
    unfold DMinus DPlus d
    ring

theorem residues :
    ξ x c (-d x c) ω m = N x c*Q x c ω m/2 *
      (Lw x (t x c ω m)/(1+d x c) + Rw x c (t x c ω m)/(c+d x c)) ∧
    ξ x c x ω m = N x c*Q x c ω m/2 *
      (Lw x (t x c ω m)*(1-x)+Rw x c (t x c ω m)*(c-x))/((1-x)*(c-x)) := by
  have q := p.toTriangle
  have := q.c0
  have := q.d_pos
  have := q.x0
  have := q.W_pos
  have := sub_pos.mpr (lt_trans q.x1 q.c1)
  have := sub_pos.mpr q.x1
  obtain ⟨l,r⟩ := eliminate p
  have ew : ω = (Lw x (t x c ω m)+Rw x c (t x c ω m))*N x c*Q x c ω m/W x c :=
    (eq_div_iff q.W_pos.ne').mpr (by rw [mul_comm]; exact l)
  have ek : a x c*X x c*m = K x c (t x c ω m)*N x c*Q x c ω m/(2*W x c) :=
    (eq_div_iff (by positivity)).mpr (by rw [mul_comm]; exact r)
  constructor
  · conv_lhs => rw [ξ, res, D'_neg, ew, ek]
    field_simp
    unfold K DPlus DMinus d
    ring
  · conv_lhs => rw [ξ, res, D'_x, ew, ek]
    field_simp
    unfold K DPlus DMinus d
    ring

theorem normalization (hH : 0 < H) : 0 < k x c (t x c ω m) H ∧
    a x c*w x c*X x c/k x c (t x c ω m) H = s c*H*N x c*Q x c ω m/(2*m) := by
  have q := p.toTriangle
  have := q.c0
  have := q.x0
  have := p.prograde
  have ht := t_range p
  have hk : 0 < K x c (t x c ω m) := by
    have := q.DPlus_pos
    have := q.DMinus_pos
    have := ht.1
    have := sub_pos.mpr ht.2
    unfold K Lw Rw
    positivity
  have ke : k x c (t x c ω m) H = s c*K x c (t x c ω m)/H := by
    unfold k K ds b s Lw Rw DPlus DMinus d
    field_simp
    ring
  have sp : 0 < s c := by unfold s; positivity
  rw [ke, w]
  refine ⟨by positivity, ?_⟩
  field_simp
  linarith only [(eliminate p).2]

theorem J_eq (hH : 0 < H) : J x c (t x c ω m) H =
    (s c*H*N x c*Q x c ω m/(2*m))^2 := by
  rw [J, ← p.toTriangle.a_sq, ← mul_pow, ← div_pow,
    show a x c*(w x c*X x c) = a x c*w x c*X x c by ring, (normalization p hH).2]

theorem uv_eq (hH : 0 < H) :
    ξ x c (-d x c) ω m = N x c*Q x c ω m/2 * s c * v x c (t x c ω m) ∧
    ξ x c x ω m = N x c*Q x c ω m/2 * H*u x c (t x c ω m) H / ((1-x)*(c-x)) := by
  have q := p.toTriangle
  have := q.c0
  have := q.x0
  have := q.d_pos
  have := sub_pos.mpr (lt_trans q.x1 q.c1)
  have := sub_pos.mpr q.x1
  rw [(residues p).1, (residues p).2]
  constructor
  · unfold v ns d₁ ds b s Lw Rw
    field_simp
    ring
  · unfold u D b s Lw Rw
    field_simp
    ring

theorem C_eq (hH : 0 < H) : C x c (t x c ω m) H =
    s c^2 * N x c * (ξ x c x ω m * ξ x c (-d x c) ω m) * D x c / m^2 := by
  have q := p.toTriangle
  have := q.c0
  have := p.prograde
  have := sub_pos.mpr (lt_trans q.x1 q.c1)
  have := sub_pos.mpr q.x1
  rw [C, J_eq p hH, (uv_eq p hH).1, (uv_eq p hH).2]
  unfold N ns ds D s
  field_simp
  ring

theorem scales (hH : 0 < H) :
    j x c = s c^2*N x c*Z x c ∧ H*O x c (t x c ω m) H = s c^2*N x c*o x c ω m ∧
    dx x c*(1-s c) = s c^2*N x c*(Z x c-1) ∧
    s c*(1-x)*ns x c = s c^2*N x c := by
  have q := p.toTriangle
  have := q.c0
  have := q.N_pos
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [q.Z_eq]
    unfold j d₁ D ds s
    field_simp
    ring
  · rw [ratio p]
    unfold O ns dx ds δ
    field_simp
    unfold N s
    field_simp
    ring
  · unfold dx ds Z δ
    ring_nf
    field_simp
    unfold s
    field_simp
    ring
  · unfold ns ds s N
    field_simp
    ring

theorem ten (L : ℝ) (hH : 0 < H) :
    let T := t x c ω m
    let V := Right.V (U x c ω m) (n x c*L+Z x c+1)
    s c^2*N x c*(V (o x c ω m)-U x c ω m/(2*o x c ω m)-2*Z x c)/m^2 =
      w x c*(L/m^2)+2*d₁ x c*C x c T H/(H*O x c T H)-
      (dx x c*(1-s c)+3*(H*O x c T H))*(1/m)^2 ∧
    s c^2*N x c*V (Z x c)/m^2 = w x c*(L/m^2)+4*C x c T H/D x c-
      (2*j x c-s c*(1-x)*ns x c)*(1/m)^2 := by
  dsimp only
  have q := p.toTriangle
  have := q.N_pos
  have := p.prograde
  have := lt_trans zero_lt_one p.o_bounds.1
  have := lt_trans zero_lt_one q.Z_gt
  have : 0 < s c := div_pos zero_lt_one q.c0
  have hd : 0 < D x c := by
    unfold D s
    have := q.c0
    field_simp
    linarith [q.x1, q.c1]
  obtain ⟨hj,ho,hdx,hs⟩ := scales p hH
  rw [ho, hdx, hs, hj, C_eq p hH, mul_assoc (2 : ℝ) (d₁ x c), show d₁ x c * (s c ^ 2 * N x c *
      (ξ x c x ω m * ξ x c (-d x c) ω m) * D x c / m ^ 2) =
      s c ^ 2 * N x c * (ξ x c x ω m * ξ x c (-d x c) ω m) *
      (s c^2*N x c*Z x c) / m ^ 2 by rw [← hj, j]; ring]
  unfold Right.V U n w
  constructor <;> field_simp <;> ring

theorem gamma_eq (hH : 0 < H) :
    Right.gamma (U x c ω m) (Q x c ω m) =
      d₁ x c*ns x c*v x c (t x c ω m)*u x c (t x c ω m) H/(s c/H) := by
  have q := p.toTriangle
  have := q.c0
  have := q.N_pos
  have := p.Q_pos
  have := sub_pos.mpr (lt_trans q.x1 q.c1)
  have := sub_pos.mpr q.x1
  rw [Right.gamma, U, q.Z_eq, (uv_eq p hH).1, (uv_eq p hH).2]
  unfold d₁ ns ds N s
  field_simp
  ring

theorem bend_scale (L : ℝ) (hH : 0 < H) :
    let T := t x c ω m
    let V := Right.V (U x c ω m) (n x c*L+Z x c+1) (Z x c)
    21*(-(s c^2*N x c*V/m^2))*j x c/(160*J x c T H*(s c/H)^2*(1-T)) =
      21/20*Right.bmin (Z x c) (U x c ω m) (n x c*L+Z x c+1) (A x c ω m) (Q x c ω m) := by
  dsimp only
  have q := p.toTriangle
  have := q.N_pos
  have := p.prograde
  have := p.Q_pos
  have := p.A_pos
  have := lt_trans zero_lt_one q.Z_gt
  have : 0 < s c := div_pos zero_lt_one q.c0
  have h : 1-t x c ω m = Z x c*A x c ω m/Q x c ω m := by
    unfold t
    field_simp
    unfold Q
    ring
  rw [(scales p hH).1, J_eq p hH, h, Right.bmin]
  field_simp
  ring

theorem bend_test (hH : 0 < H) (B : ℝ)
    (ht : t x c ω m < 1/2) (hb : B < 1)
    (hs : B*(1+3*t x c ω m+2*(1/δ x c)) < 3*(1-t x c ω m))
    (hg : s c/H*(4*B+2*B^2)*(t x c ω m+1/δ x c) <
      d₁ x c*ns x c*v x c (t x c ω m)*u x c (t x c ω m) H) :
    Right.Seven (o x c ω m) (Z x c) (U x c ω m) (Q x c ω m) B := by
  have hd := p.toTriangle.δ_pos
  have ht1 := sub_pos.mpr (t_range p).2
  have sp : 0 < s c := div_pos zero_lt_one p.toTriangle.c0
  have e : Right.eta (o x c ω m) (Z x c) = t x c ω m/(1-t x c ω m) := by
    rw [Right.eta, ratio p, Z]
    have eq : 1+δ x c-(1+δ x c*t x c ω m) = δ x c*(1-t x c ω m) := by ring
    rw [eq]
    field_simp
    ring
  have i : Right.iota (o x c ω m) (Z x c) = 1/δ x c/(1-t x c ω m) := by
    rw [Right.iota, ratio p, Z]
    rw [show 1+δ x c-(1+δ x c*t x c ω m) = δ x c*(1-t x c ω m) by ring]
    field_simp
  refine ⟨?_, hb, ?_, ?_⟩
  · rw [e, div_lt_iff₀ ht1]
    linarith
  · rw [e, i]
    apply lt_of_mul_lt_mul_right _ ht1.le
    have eq : B*(1+4*(t x c ω m/(1-t x c ω m))+2*(1/δ x c/(1-t x c ω m)))*
        (1-t x c ω m) = B*(1+3*t x c ω m+2*(1/δ x c)) := by field_simp; ring
    rw [eq]
    exact hs
  · rw [e,i,gamma_eq p hH]
    have g' := hg
    field_simp at g' ⊢
    linarith only [g']

theorem scaled_residues (hH : 0 < H) :
    let T := t x c ω m
    let R := a x c*w x c*X x c/k x c T H
    Q x c ω m/m = 2*R/(H*(1-x)*ns x c) ∧
    ξ x c (-d x c) ω m/m = R*v x c T/H ∧
    ξ x c x ω m/m = R*u x c T H/((1-x)*D x c) := by
  dsimp only
  have q := p.toTriangle
  have := q.c0
  have := q.d_pos
  have := p.prograde
  have := sub_pos.mpr (lt_trans q.x1 q.c1)
  have := sub_pos.mpr q.x1
  rw [(normalization p hH).2, (uv_eq p hH).1, (uv_eq p hH).2]
  refine ⟨?_, ?_, ?_⟩
  · unfold ns ds s N
    field_simp
    ring
  · field_simp
  · unfold D s
    field_simp

theorem frequency (hH : 0 < H) :
    let T := t x c ω m
    a x c*ω/m = 2*h x c*X x c*(s c/H)/k x c T H *
      ((1-T)/(1+x)+T*s c/b x c) := by
  dsimp only
  have q := p.toTriangle
  have := q.c0
  have := q.x0
  have := q.W_pos
  have := p.prograde
  have sp : 0 < s c := by unfold s; positivity
  have e : t x c ω m*s c/b x c = Rw x c (t x c ω m) := by
    unfold b s Rw
    field_simp
  rw [e, ← Lw, ← q.a_sq]
  have hk := (normalization p hH).1
  have step : 2*a x c^2*X x c*(s c/H)/k x c (t x c ω m) H =
      a x c*N x c*Q x c ω m/(m*W x c) := by
    have eq := (normalization p hH).2
    unfold w at eq
    field_simp at eq ⊢
    linarith only [congrArg (fun z => z*a x c) eq]
  rw [step]
  field_simp
  linarith only [congrArg (fun z => z*a x c) (eliminate p).1]

theorem inverse_width (hH : 0 < H) :
    1/δ x c = s c*(1-x)*ns x c/(dx x c*(1-s c)) := by
  have q := p.toTriangle
  have := q.N_pos
  have := q.δ_pos
  have sp : 0 < s c := div_pos zero_lt_one q.c0
  rw [(scales p hH).2.2.1, (scales p hH).2.2.2, Z, add_sub_cancel_left]
  field_simp

omit p
def envelope (r α l : ℝ) :=
  1+l-(1+3*α)*l^2 + 9/10*α - 2*r - 8*r*l^2/(1+l) + 10*r^2/63

theorem normalized {m : ℝ} (hm : 2 ≤ m) (r α : ℝ) :
    (Charts.lower m (m*r) α+10*(m*r)^2/63)/m^2 = envelope r α (1/m) := by
  have mp : 0 < m := by linarith
  rw [Charts.lower, max_eq_left hm, min_eq_right hm, envelope]
  field_simp
  ring

theorem endpoints (r α : ℝ) (hr : r ≤ 1/2) (ha : 0 ≤ α) :
    Charts.lower 1 r α = 5-21/10*α-10*r/3 ∧
    envelope r α (1/2) = 5/4+3/20*α-10*r/3+10*r^2/63 ∧
    5/126 ≤ envelope r α 0 := by
  refine ⟨?_, ?_, ?_⟩
  · norm_num [Charts.lower]
    ring
  · unfold envelope
    ring
  · unfold envelope
    norm_num
    nlinarith [sq_nonneg (2*r-1)]

/-- Endpoint sufficiency for both scaled margins with nonnegative cost. -/
theorem endpoint_reduction {r α l W gain cost bound : ℝ} (hr : 0 ≤ r) (ha : 0 ≤ α)
    (hl : 0 ≤ l) (hl' : l ≤ 1/2) (hW : 0 ≤ W) (hc : 0 ≤ cost)
    (h0 : bound ≤ W*envelope r α 0 + gain)
    (h2 : bound ≤ W*envelope r α (1/2) + gain - cost*(1/2)^2) :
    bound ≤ W*envelope r α l + gain - cost*l^2 := by
  have hs : 0 ≤ 1-2*l := by linarith
  have he : (1-2*l)*envelope r α 0 + (2*l)*envelope r α (1/2) ≤ envelope r α l := by
    have h : 0 ≤ (1-2*l)*l*((1+3*α)*(1+l)+16*r/3) := by positivity
    unfold envelope
    field_simp
    linarith only [h]
  linarith only [mul_le_mul_of_nonneg_left h0 hs,
    mul_le_mul_of_nonneg_left h2 (show 0 ≤ 2*l by positivity),
    mul_le_mul_of_nonneg_left he hW, show 0 ≤ cost*l*(1-2*l) by positivity]

end KdsAll.Compact
