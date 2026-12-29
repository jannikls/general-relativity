import KdsNonlinear
import Lean
open Lean
set_option maxHeartbeats 0

run_cmd do
  let env ← getEnv
  for (n, _) in env.constants do
    let some i := env.getModuleIdxFor? n | continue
    let m := env.header.moduleNames[i.toNat]!
    unless (`KdsAll).isPrefixOf m || (`GRLean).isPrefixOf m || (`KdsNonlinear).isPrefixOf m || (`KdsKernelSeal).isPrefixOf m do continue
    let ax ← collectAxioms n
    for a in ax do
      unless [`propext,`Classical.choice,`Quot.sound].contains a do
        throwError "unexpected axiom {a} in {n}"
    IO.println s!"{m}\t{n}\t{String.intercalate " " (ax.toList.map toString)}"
