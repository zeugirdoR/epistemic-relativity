#!/usr/bin/env python3
"""
Item 1: Simmy MDL Formula Compression + Bare-Kernel Lean 4.36.0 Certification
        + Lean C++ Kernel `Lean.Expr` Proof DAG Audit for `HigherDimInferenceGR`
"""

import json
import os
import re
import shutil
import subprocess
from pathlib import Path
import sympy as sp

DIR = Path(__file__).resolve().parent
REPO_ROOT = DIR.parent


def _resolve_lean() -> Path:
    candidates = [
        REPO_ROOT.parent / ".toolchain" / "lean4" / "bin" / "lean",
        Path.home() / ".elan" / "bin" / "lean",
    ]
    w = shutil.which("lean")
    if w:
        candidates.insert(0, Path(w))
    for c in candidates:
        if c.exists():
            return c
    raise FileNotFoundError("Lean 4 binary not found; install Lean 4.36.0 via elan.")


def _resolve_sim() -> Path | None:
    candidates = [REPO_ROOT.parent / "target" / "release" / "sim"]
    w = shutil.which("sim")
    if w:
        candidates.insert(0, Path(w))
    for c in candidates:
        if c.exists():
            return c
    return None


SIM_BIN = _resolve_sim()
LEAN_BIN = _resolve_lean()
LEAN_FILE = DIR / "HigherDimInferenceGR.lean"
OLEAN_FILE = DIR / "HigherDimInferenceGR.olean"
KERNEL_AUDIT = DIR / "SimmyHigherDimKernelAudit.lean"

EXPRESSIONS = [
    {
        "id": "thm1_full_gauss_ricci_trace",
        "name": "Full N_p(mu, Sigma) Two-Sector Ricci Scalar",
        "raw": "-(1/2)*(p + 1) - ((p + 1)/2)*((p - 1)*(p + 2)/2)",
        "vars": ["p"],
    },
    {
        "id": "thm1_gauss_vs_sym_shift",
        "name": "N_p(mu, Sigma) minus Sym^+_p Ricci Shift (= -d/2)",
        "raw": "-p*(p + 1)^2/4 - (-p*(p - 1)*(p + 2)/4)",
        "vars": ["p"],
    },
    {
        "id": "thm1_sym_cone_vac_energy",
        "name": "Sym^+_p Hellinger Cone Vacuum Energy t^2 G^0_0",
        "raw": "(-p*(p - 1)*(p + 2) + (p*(p + 1)/2)*(p*(p + 1)/2 - 1))/2",
        "vars": ["p"],
    },
    {
        "id": "thm1_full_gauss_cone_vac_energy",
        "name": "Full N_p(mu, Sigma) Hellinger Cone Vacuum Energy t^2 G^0_0",
        "raw": "(-p*(p + 1)^2 + (p*(p + 3)/2)*(p*(p + 3)/2 - 1))/2",
        "vars": ["p"],
    },
    {
        "id": "thm2_universal_warping_cancellation",
        "name": "Hybrid BitNet-Gaussian O'Neill Dirichlet Warping Average <R_warp>",
        "raw": "((dF*k + k - 2)*(dF*k + k - 1))/4 - (dF*(dF - 1)/4)*(k*(k*(dF + 1) - 2)/(dF - 1))",
        "vars": ["k", "dF"],
    },
    {
        "id": "thm3_bh_c2_junction_residual",
        "name": "General (1+d) Droplet BH C^0/C^1 Tangherlini Horizon Junction at x = 1",
        "raw": "(d + 2)*(d + 4) - 2*d*(d + 4) + d*(d + 2)",
        "vars": ["d"],
    },
    {
        "id": "thm3_bh_extremal_discriminant",
        "name": "General (1+d) Droplet BH Extremal Remnant Discriminant",
        "raw": "(-4*d*(d + 4))^2 - 4*(3*d*(d + 2))*((d + 2)*(d + 4))",
        "vars": ["d"],
    },
    {
        "id": "thm4_gray_lovelock_gb_residual",
        "name": "O(r_H^4) Gray-Droplet Canonical Decomposition Residual (G_GB + Weyl^2 + R^2)",
        "raw": "-(2*D - 7)*(D - 1)*(D - 2)*(R2 - 4*Ric2 + Riem2) - (D - 2)*((D - 1)*(D - 2)*Riem2 - 4*(D - 1)*Ric2 + 2*R2) + (7*D - 8)*(D - 2)*(D - 3)*R2 - (D - 1)*(D - 2)*(D - 3)*(5*R2 + 8*Ric2 - 3*Riem2)",
        "vars": ["D", "R2", "Ric2", "Riem2"],
    },
]


def run_simmy(expr: str) -> dict:
    proc = subprocess.run([str(SIM_BIN), "simplify", expr], capture_output=True, text=True, check=True)
    out = proc.stdout
    plain_m = re.search(r"Plain\s*:\s*(.+)", out)
    mdl_m = re.search(r"MDL\s*:\s*([0-9.]+)\s*->\s*([0-9.]+)", out)
    where_defs = re.findall(r"where\s+([A-Za-z0-9_]+)\s*:=\s*(.+)", out)
    return {
        "plain": plain_m.group(1).strip() if plain_m else "",
        "mdl_before": float(mdl_m.group(1)) if mdl_m else 0.0,
        "mdl_after": float(mdl_m.group(2)) if mdl_m else 0.0,
        "where": where_defs,
    }


def sympy_eval_with_where(plain: str, where_defs: list, syms: dict):
    local_env = dict(syms)
    expr_str = plain.replace("^", "**")
    for k_name, v_str in where_defs:
        local_env[k_name] = sp.sympify(v_str.replace("^", "**"), locals=local_env)
    return sp.sympify(expr_str, locals=local_env)


def main():
    total_before = 0.0
    total_after = 0.0
    formula_results = []
    if SIM_BIN is not None:
        print("=== [ITEM 1A] Simmy Two-Part MDL Formula Compression + SymPy Zero-Residual Audit ===")
        for item in EXPRESSIONS:
            res = run_simmy(item["raw"])
            syms = {v: sp.Symbol(v, real=True) for v in item["vars"]}
            raw_sp = sp.sympify(item["raw"].replace("^", "**"), locals=syms)
            simp_sp = sympy_eval_with_where(res["plain"], res["where"], syms)
            residual = sp.simplify(raw_sp - simp_sp)
            assert residual == 0, f"Residual mismatch on {item['id']}: {residual}"
            total_before += res["mdl_before"]
            total_after += res["mdl_after"]
            ratio = res["mdl_before"] / max(res["mdl_after"], 1e-9)
            print(f"  [{item['id']}] MDL {res['mdl_before']:5.1f} -> {res['mdl_after']:5.1f} ({ratio:4.2f}x) | {res['plain']}")
            formula_results.append({**item, **res, "ratio": round(ratio, 3), "sympy_residual": 0})
        print(f"  TOTAL SIMMY FORMULA MDL: {total_before:.1f} -> {total_after:.1f} ({total_before / total_after:.2f}x), 8/8 ZERO RESIDUAL!")
    else:
        print("=== [ITEM 1A] Optional Rust `sim` binary not found on PATH; skipping Simmy CLI step ===")

    print("\n=== [ITEM 1B] Bare-Kernel Lean 4.36.0 Certification (`HigherDimInferenceGR.lean`) ===")
    lean_proc = subprocess.run(
        [str(LEAN_BIN), "-o", str(OLEAN_FILE), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=True,
    )
    lean_out = (lean_proc.stdout + lean_proc.stderr).strip()
    assert "warning:" not in lean_out
    assert "sorryAx" not in lean_out
    assert "Classical.choice" not in lean_out
    print(lean_out)

    print("\n=== [ITEM 1C] Lean 4.36.0 C++ Kernel `Lean.Expr` Proof Compression (`Lean.addDecl`) ===")
    env = dict(os.environ)
    env["LEAN_PATH"] = str(DIR)
    env["PATH"] = f"{LEAN_BIN.parent}:{env.get('PATH', '')}"
    ka_proc = subprocess.run(
        [str(LEAN_BIN), "--run", str(KERNEL_AUDIT)],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    ka_out = ka_proc.stdout.strip()
    summary_line = [ln for ln in ka_out.splitlines() if ln.startswith("SIMMY_KERNEL_SUMMARY")][0]
    for ln in ka_out.splitlines():
        if ln.startswith("THM\tHigherDimInferenceGR.theorem") or ln.startswith("SIMMY_KERNEL_SUMMARY"):
            print(" ", ln)

    m = dict(re.findall(r"([a-z_]+)=([0-9]+)", summary_line))
    orig_tree = int(m["orig_tree"])
    simmy_tree = int(m["simmy_let_tree"])
    global_dag = int(m["cross_thm_global_dag"])
    print(
        f"  KERNEL COMPRESSION: {orig_tree:,} -> {simmy_tree:,} letE tree ({orig_tree/simmy_tree:.2f}x) "
        f"-> {global_dag:,} shared global DAG ({orig_tree/global_dag:.2f}x), 100% re-checked by Lean.addDecl!"
    )

    report = {
        "simmy_formula_total_before": round(total_before, 2),
        "simmy_formula_total_after": round(total_after, 2),
        "simmy_formula_ratio": round(total_before / total_after, 3) if total_after > 0 else 0.0,
        "formulas": formula_results,
        "lean_axioms_clean": True,
        "kernel_audit": {k: int(v) for k, v in m.items()},
        "kernel_let_ratio": round(orig_tree / simmy_tree, 2),
        "kernel_global_dag_ratio": round(orig_tree / global_dag, 2),
    }
    (DIR / "item1_lean_simmy_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"Saved Item 1 report to {DIR / 'item1_lean_simmy_report.json'}")


if __name__ == "__main__":
    main()
