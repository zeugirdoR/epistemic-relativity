import Lean
import InferenceGR
import ClockSynchronization

open Lean Core Meta

partial def treeSize (e : Expr) : Nat :=
  match e with
  | .app f a => 1 + treeSize f + treeSize a
  | .lam _ t b _ => 1 + treeSize t + treeSize b
  | .forallE _ t b _ => 1 + treeSize t + treeSize b
  | .letE _ t v b _ => 1 + treeSize t + treeSize v + treeSize b
  | .mdata _ b => treeSize b
  | .proj _ _ b => 1 + treeSize b
  | _ => 1

partial def collectSubtermCounts (e : Expr) : Std.HashMap Expr Nat :=
  let rec go (c : Expr) (m : Std.HashMap Expr Nat) : Std.HashMap Expr Nat :=
    let m := m.insert c ((m.getD c 0) + 1)
    match c with
    | .app f a => go a (go f m)
    | .lam _ t b _ => go b (go t m)
    | .forallE _ t b _ => go b (go t m)
    | .letE _ t v b _ => go b (go v (go t m))
    | .mdata _ b => go b m
    | .proj _ _ b => go b m
    | _ => m
  go e (Std.HashMap.emptyWithCapacity 256)

partial def replaceClosedFVarExpr (e : Expr) (target : Expr) (fvar : Expr) : Expr :=
  if e == target then
    fvar
  else
    match e with
    | .app f a => .app (replaceClosedFVarExpr f target fvar) (replaceClosedFVarExpr a target fvar)
    | .lam n t b bi => .lam n (replaceClosedFVarExpr t target fvar) (replaceClosedFVarExpr b target fvar) bi
    | .forallE n t b bi => .forallE n (replaceClosedFVarExpr t target fvar) (replaceClosedFVarExpr b target fvar) bi
    | .letE n t v b nd => .letE n (replaceClosedFVarExpr t target fvar) (replaceClosedFVarExpr v target fvar) (replaceClosedFVarExpr b target fvar) nd
    | .mdata md b => .mdata md (replaceClosedFVarExpr b target fvar)
    | .proj tn idx b => .proj tn idx (replaceClosedFVarExpr b target fvar)
    | _ => e

partial def mdlLetLoop (fuel : Nat) (body : Expr) : MetaM (Expr × Nat) := do
  if fuel == 0 then
    return (body, 0)
  let counts : Std.HashMap Expr Nat := collectSubtermCounts body
  let mut bestCand : Option (Expr × Expr × Int) := none
  for (sub, occ) in counts.toList do
    if occ >= 2 && !(Expr.hasLooseBVars sub) && !sub.isFVar && !sub.isConst && !sub.isSort && !sub.isLit then
      let sz := treeSize sub
      if sz >= 3 then
        let ty? ← try some <$> inferType sub catch _ => pure none
        if let some ty := ty? then
          if !ty.hasLooseBVars then
            let tySz := treeSize ty
            let netGain : Int := (Int.ofNat (occ * sz)) - (Int.ofNat (1 + tySz + sz + occ))
            if netGain >= 2 then
              match bestCand with
              | none => bestCand := some (sub, ty, netGain)
              | some (_, _, bestG) =>
                if netGain > bestG then
                  bestCand := some (sub, ty, netGain)
  match bestCand with
  | none => return (body, 0)
  | some (chosenSub, chosenTy, _) =>
    withLetDecl (`simmy_u) chosenTy chosenSub fun zFVar => do
      let replaced := replaceClosedFVarExpr body chosenSub zFVar
      let (innerCompressed, innerLets) ← mdlLetLoop (fuel - 1) replaced
      let letWrapped ← mkLetFVars #[zFVar] innerCompressed
      if treeSize letWrapped < treeSize body then
        return (letWrapped, innerLets + 1)
      else
        return (body, 0)

def compressAndVerifyKernel (idx : Nat) (tval : TheoremVal) : CoreM (Nat × Nat × Nat × Nat) := do
  let origTr := treeSize tval.value
  let ((compExpr, piSaved, numLets), _) ← (do
    lambdaTelescope tval.value fun xs body0 => do
      let counts0 : Std.HashMap Expr Nat := collectSubtermCounts body0
      let mut bestProofByProp : Std.HashMap Expr (Expr × Nat) := Std.HashMap.emptyWithCapacity 64
      let mut replacements : Array (Expr × Expr) := #[]
      for (sub, _) in counts0.toList do
        if !(Expr.hasLooseBVars sub) && treeSize sub >= 3 then
          let ty? ← try some <$> inferType sub catch _ => pure none
          if let some ty := ty? then
            if (← try isProp ty catch _ => pure false) then
              let sz := treeSize sub
              match bestProofByProp[ty]? with
              | none => bestProofByProp := bestProofByProp.insert ty (sub, sz)
              | some (prevBest, prevSz) =>
                if sz < prevSz then
                  replacements := replacements.push (prevBest, sub)
                  bestProofByProp := bestProofByProp.insert ty (sub, sz)
                else if sub != prevBest then
                  replacements := replacements.push (sub, prevBest)
      let mut body := body0
      let mut piS := 0
      for (oldS, newS) in replacements do
        let b0 := treeSize body
        let cand := replaceClosedFVarExpr body oldS newS
        if treeSize cand < b0 then
          body := cand
          piS := piS + (b0 - treeSize cand)
      let (letBody, nL) ← mdlLetLoop 32 body
      let finalProof ← mkLambdaFVars xs letBody
      return (finalProof, piS, nL)
  ).run {}
  let compTr := treeSize compExpr
  let chosen := if compTr < origTr then compExpr else tval.value
  let chosenTr := if compTr < origTr then compTr else origTr
  let decl := Declaration.thmDecl {
    name := Name.mkSimple s!"_simmy_verified_inference_gr_{idx}"
    levelParams := tval.levelParams
    type := tval.type
    value := chosen
  }
  addDecl decl
  let compDg := (collectSubtermCounts chosen).size
  return (chosenTr, compDg, piSaved, if compTr < origTr then numLets else 0)

unsafe def main : IO Unit := do
  initSearchPath (← findSysroot) ["experiments/inference_gr/lean"]
  enableInitializersExecution
  let env ← importModules #[{ module := `InferenceGR }, { module := `ClockSynchronization }] {}
  let mut curEnv := env
  let mut thmCount : Nat := 0
  let mut origTreeSum : Nat := 0
  let mut compTreeSum : Nat := 0
  let mut origDagSum : Nat := 0
  let mut compDagSum : Nat := 0
  let mut totalLets : Nat := 0
  let mut totalPi : Nat := 0
  let mut globalSharedDag : Std.HashMap Expr Nat := Std.HashMap.emptyWithCapacity 4096

  let names := env.constants.map₂.toList.map (·.1) ++ env.constants.map₁.toList.map (·.1)
  let mut seen : Std.HashSet Name := Std.HashSet.emptyWithCapacity 64
  for name in names do
    if !seen.contains name then
      seen := seen.insert name
      let ns := name.toString
      if ns.startsWith "InferenceGR." || ns.startsWith "ClockSynchronization." then
        if let some (.thmInfo tval) := env.find? name then
          thmCount := thmCount + 1
          let origTr := treeSize tval.value
          let origCounts := collectSubtermCounts tval.value
          let origDg := origCounts.size
          let ctxCore : Core.Context := { fileName := "<simmy_inference_gr>", fileMap := default, maxHeartbeats := 0 }
          let stCore  : Core.State   := { env := curEnv }
          let ((compTr, compDg, piS, nL), st') ← (compressAndVerifyKernel thmCount tval).toIO ctxCore stCore
          curEnv := st'.env
          if let some (.thmInfo cval) := curEnv.find? (Name.mkSimple s!"_simmy_verified_inference_gr_{thmCount}") then
            for (sub, c) in (collectSubtermCounts cval.value).toList do
              globalSharedDag := globalSharedDag.insert sub ((globalSharedDag.getD sub 0) + c)
          origTreeSum := origTreeSum + origTr
          compTreeSum := compTreeSum + compTr
          origDagSum := origDagSum + origDg
          compDagSum := compDagSum + compDg
          totalLets := totalLets + nL
          totalPi := totalPi + piS
          IO.println s!"THM\t{ns}\torig_tree={origTr}\tsimmy_tree={compTr}\torig_dag={origDg}\tsimmy_dag={compDg}\tlets={nL}\tpi_saved={piS}"

  IO.println s!"SIMMY_KERNEL_SUMMARY\ttheorems={thmCount}\torig_tree={origTreeSum}\tsimmy_let_tree={compTreeSum}\tper_thm_dag={origDagSum}\tsimmy_per_thm_dag={compDagSum}\tcross_thm_global_dag={globalSharedDag.size}\tlets_invented={totalLets}\tpi_saved={totalPi}"
