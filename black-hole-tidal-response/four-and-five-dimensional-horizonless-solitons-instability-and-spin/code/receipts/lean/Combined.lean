import Rods
import Shooting
import GRS
open Lean
partial def plain : Expr → Expr
  | .mdata _ e => plain e
  | .app f x => .app (plain f) (plain x)
  | .lam n t v b => .lam n (plain t) (plain v) b
  | .forallE n t v b => .forallE n (plain t) (plain v) b
  | .letE n t v b a => .letE n (plain t) (plain v) (plain b) a
  | .proj n i e => .proj n i (plain e)
  | e => e
set_option maxHeartbeats 10000000 in
run_cmd do
  let env ← getEnv
  let mut seen : Array (Name × Expr) := #[]
  let mut stripped : Array (Name × Expr) := #[]
  let mut count := 0
  for s in (← IO.FS.lines "names") do
    let n := s.toName
    let some (.thmInfo info) := env.find? n | throwError "missing {n}"
    let e := info.type
    let k := plain e
    if let some prev := seen.find? (fun p => Expr.eqv p.2 e) then
      IO.println s!"DUP {prev.1} {n}"
    else
      seen := seen.push (n,e)
    if let some prev := stripped.find? (fun p => Expr.eqv p.2 k) then
      IO.println s!"PLAIN_DUP {prev.1} {n}"
    else
      stripped := stripped.push (n,k)
    count := count + 1
    if count == 120 || count == 270 then
      IO.println s!"COUNTS {count} distinct {seen.size} stripped {stripped.size}"
#print axioms Neutral.one_end
#print axioms Neutral.surface_charge
#print axioms Neutral.spin_vanishes
#print axioms Neutral.momentum_vanishes
#print axioms Neutral.vacuum_trace
#print axioms Neutral.spin_ratio
#print axioms Neutral.no_spin_match
#print axioms Neutral.komar_axial_weight
#print axioms Neutral.komar_angular_integral
#print axioms Neutral.sourced_exception
#print axioms Neutral.norm_pos
#print axioms Neutral.norm_zero
#print axioms Neutral.trace_iso
#print axioms Neutral.norm_iso
#print axioms Neutral.row_center
#print axioms Neutral.centered_norm
#print axioms Neutral.alpha_split
#print axioms Neutral.scalar_floor
#print axioms Neutral.rigidity
#print axioms Neutral.sharp_data
#print axioms Neutral.finite_gap
#print axioms Neutral.never_silent
#print axioms Neutral.circle_only
#print axioms Neutral.two_circle_floor
#print axioms Neutral.scalar_norm_conversion
#print axioms Neutral.phase_coeff
#print axioms Neutral.phase_integration
#print axioms Neutral.dip_pos
#print axioms Neutral.dip_circle
#print axioms Neutral.dip_equal
#print axioms Neutral.dip_large
#print axioms Neutral.gw_ratio
#print axioms Neutral.gw_excess
#print axioms Neutral.gw_one
#print axioms Neutral.gw_two
#print axioms Neutral.gw_strict_1
#print axioms Neutral.first_order_error
#print axioms Neutral.share_pos
#print axioms Neutral.rod_trace
#print axioms Neutral.rod_norm
#print axioms Neutral.rod_alpha
#print axioms Neutral.share_min
#print axioms Neutral.rod_le
#print axioms Neutral.share_max
#print axioms Neutral.gap_sum
#print axioms Neutral.silent_iff
#print axioms Neutral.k_leading
#print axioms Neutral.radial_shift
#print axioms Neutral.acmc_coeff
#print axioms Neutral.acmc_base
#print axioms Neutral.rod_moment
#print axioms Neutral.sum_rule
#print axioms Neutral.full_chain
#print axioms Neutral.range_chain
#print axioms Neutral.no_oblate
#print axioms Neutral.binary_quad
#print axioms Neutral.binary_max
#print axioms Neutral.binary_extremum
#print axioms Neutral.flux_comparator
#print axioms Neutral.gap_product
#print axioms Neutral.strut_factor
#print axioms Neutral.base_to_balance
#print axioms Neutral.gap_formula
#print axioms Neutral.winding_floor
#print axioms Neutral.threshold_eq
#print axioms Neutral.unit_winding
#print axioms Neutral.neutral_winding
#print axioms Neutral.spin_implies_two
#print axioms Neutral.charged_spin
#print axioms Neutral.neutral_static
#print axioms Neutral.static_scalar
#print axioms Neutral.flux_dipole
#print axioms Neutral.p1_countercheck
#print axioms Neutral.star_family
#print axioms Neutral.charged_witness
#print axioms Bubble.trial_basis
#print axioms Bubble.trace_free
#print axioms Bubble.polar_regular
#print axioms Bubble.da
#print axioms Bubble.dv
#print axioms Bubble.db
#print axioms Bubble.transverse
#print axioms Bubble.norm_density
#print axioms Bubble.energy_density
#print axioms Bubble.polynomial_integral
#print axioms Bubble.simple_form
#print axioms Bubble.simple_norm
#print axioms Bubble.simple_ratio
#print axioms Bubble.trial_form
#print axioms Bubble.trial_norm
#print axioms Bubble.trial_ratio
#print axioms Bubble.better
#print axioms Bubble.negative
#print axioms Bubble.rate_strong
#print axioms Bubble.spectral_floor
#print axioms Bubble.efold
#print axioms Bubble.circle_radius
#print axioms Bubble.nominal_km
#print axioms Bubble.regular_change
#print axioms Bubble.zero_mode
#print axioms Bubble.only_node
#print axioms Bubble.bolt_slope
#print axioms Bubble.regular_leader
#print axioms Bubble.principal_pos
#print axioms Bubble.barrier_lo
#print axioms Bubble.barrier_hi
#print axioms Bubble.slope_contraction
#print axioms Bubble.riccati_diff
#print axioms Bubble.affine_sign
#print axioms Bubble.tail_special
#print axioms Shoot.bracket_size
#print axioms Shoot.bracket_order
#print axioms Shoot.bracket_round
#print axioms Shoot.bracket_scale
#print axioms Shoot.drag_range
#print axioms Shoot.pot_range
#print axioms Shoot.barriers
#print axioms Shoot.wr_sign
#print axioms Shoot.wr_affine
#print axioms Shoot.bracket_root
#print axioms MB.sin_prod
#print axioms MB.sin_prod_le
#print axioms MB.w_pair
#print axioms MB.pair_diff
#print axioms MB.pair_collapse
#print axioms MB.key_ineq
#print axioms MB.core
#print axioms MB.ceiling_reduced
#print axioms MB.spin_ceiling
#print axioms MB.ceiling_two
#print axioms MB.ceiling_antitone
#print axioms MB.equal_sharp
#print axioms MB.chi_cot
#print axioms MB.sin_four
#print axioms MB.kappa_orbit
#print axioms MB.kappa_one_ceiling
#print axioms MB.nut_identity
#print axioms MB.order_cos
#print axioms MB.outer_sector_singular
#print axioms MB.bps_poly
#print axioms MB.bps_trig
#print axioms MB.bps_product
#print axioms MB.bps_ceiling
#print axioms MB.bps_limit_value
#print axioms MB.witness_beats
#print axioms MB.witness_below
#print axioms MB.witness_chi
#print axioms MB.witness_moments
#print axioms MB.witness_W_pos
#print axioms MB.witness_no_ctc
#print axioms MB.observed_above
#print axioms MB.aligned_bound_lt_one
#print axioms MB.five_d_ratio
#print axioms MB.jmart_spin_sum
#print axioms MB.five_d_amgm
#print axioms MB.five_d_ceiling
#print axioms MB.jmart_overspins
#print axioms MB.supertube_unbounded
#print axioms Families.seed_product
#print axioms Families.seed_min
#print axioms Families.seed_root
#print axioms Families.seed_mass
#print axioms Families.boost_amgm
#print axioms Families.boost_small
#print axioms Families.boost_large
#print axioms Families.grs_mass
#print axioms Families.grs_spin
#print axioms Families.shear_det
#print axioms Families.shear_quadratic
#print axioms Families.time_shift
#print axioms Families.flow_lattice
#print axioms Families.radius_condition
#print axioms Families.mass_factor
#print axioms Families.smooth_sum
#print axioms Families.smooth_diff
#print axioms Families.mass_diff
#print axioms Families.spin_abs
#print axioms Families.spin_sign
#print axioms Families.boost_cs
#print axioms Families.triple_mean
#print axioms Families.boost_sum_bound
#print axioms Families.mp_antitone
#print axioms Families.absolute_ceiling
#print axioms Families.root_ratio
#print axioms Families.mp_limit
#print axioms Families.tube_unbounded
#print axioms Bubble.critical_sq
#print axioms Bubble.critical_eq
#print axioms Bubble.critical_box
#print axioms Bubble.critical_range
#print axioms Bubble.critical_decimal
#print axioms Bubble.critical_factor
#print axioms Bubble.critical_max
#print axioms Bubble.sum_cot
#print axioms Bubble.prod_cot
#print axioms Bubble.quadrupole
#print axioms Bubble.kerr_current
#print axioms Bubble.kerr_bound
#print axioms Bubble.kerr_equality
#print axioms Bubble.kerr_feasible
#print axioms Bubble.pair_gap
#print axioms Bubble.pair_required
#print axioms Bubble.outer_exclusion
#print axioms Bubble.cone_gap
#print axioms Bubble.good_cone
#print axioms Bubble.twist_factor
#print axioms Bubble.exterior
#print axioms Bubble.branch_positive
#print axioms Bubble.branch_mass
#print axioms Bubble.branch_dipole
#print axioms Bubble.branch_ratio
#print axioms Bubble.branch_strict
#print axioms Bubble.branch_limit
#print axioms Bubble.branch_sup
#print axioms Bubble.branch_regular
#print axioms Bubble.exact_charges
#print axioms Bubble.exact_kappa
#print axioms Bubble.exact_field
#print axioms Orbit.nut_zero
#print axioms Orbit.nut_sign
#print axioms Orbit.nut_pair
#print axioms Orbit.normalized_dipole
#print axioms Orbit.slack
#print axioms Orbit.dipole_gap
#print axioms Orbit.nut_lift
#print axioms Orbit.half_ratio
#print axioms Orbit.sector
#print axioms Orbit.angular_sector
#print axioms Orbit.field_spin
#print axioms Orbit.classified
#print axioms Lift.gh_discriminant
#print axioms Lift.gh_z
#print axioms Lift.gh_expansion
#print axioms Lift.bubble_residue
#print axioms Lift.bubble_distance
#print axioms Lift.physical_spin
#print axioms Lift.physical_distance
#print axioms Lift.bps_squares
#print axioms Lift.bps_nut
#print axioms Lift.bps_sector
#print axioms Lift.spin_from_pairing
#print axioms Lift.bps_strict
#print axioms Lift.physical_field
#print axioms Refine.winding_constraint
#print axioms Refine.winding_ratio
#print axioms Refine.winding_gap
#print axioms Refine.winding_lower
#print axioms Refine.winding_penalty
#print axioms Refine.cubic_amgm
#print axioms Refine.boost_product
#print axioms Refine.penalty_absorbed
#print axioms Refine.fixed_winding
#print axioms Refine.equal_boosts
#print axioms Refine.three_charge_subextremal
#print axioms Bridge.sos
#print axioms Bridge.nut_from_field
#print axioms Bridge.cot_pair
#print axioms Bridge.twist
#print axioms Bridge.signed_map
#print axioms Bridge.grs_angles
#print axioms Bridge.grs_e3
#print axioms Bridge.repeated_angles
#print axioms Bridge.field_to_ceiling
#print axioms Maps.running_data
#print axioms Maps.dyonic_data
#print axioms Fields.running_field
#print axioms Fields.dyonic_field
#print axioms GRS.auxiliary
#print axioms GRS.moments
#print axioms GRS.full_field
