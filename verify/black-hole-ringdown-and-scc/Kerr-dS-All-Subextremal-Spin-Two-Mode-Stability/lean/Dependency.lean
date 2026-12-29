import KdsNonlinear
import Lean
open Lean
set_option maxHeartbeats 0

-- Inspect the environment after importing the finished library.
run_cmd do
  let env ← getEnv
  let ours := fun (n : Name) => (`KdsAll).isPrefixOf n || (`GRLean).isPrefixOf n || (`KdsNonlinear).isPrefixOf n || (`KdsKernelSeal).isPrefixOf n
  let which := fun (n : Name) => (env.getModuleIdxFor? n).map (fun i => env.header.moduleNames[i.toNat]!)
  for mod in env.header.moduleNames do
    if ours mod then
      IO.println s!"module\t{mod}"
  for (n, ci) in env.constants do
    let some m := which n | continue
    unless ours m do continue
    let kind := match ci with
    | .axiomInfo _ => "axiom"
    | .thmInfo _ => "thm"
    | .defnInfo _ => "def"
    | .opaqueInfo _ => "opaque"
    | _ => "other"
    let refs := ci.getUsedConstantsAsSet.toList.filter (fun dep => ((which dep).map ours).getD false)
    IO.println s!"{kind}\t{m}\t{n}\t{String.intercalate " " (refs.map toString)}"
