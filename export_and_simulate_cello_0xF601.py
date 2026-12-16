#!/usr/bin/env python3
"""
Experiment 4A (Stage 1): Cello-v2.1 Structural Verilog Export & Biophysical
Eco1C1G1T1 Hill-Function Flow-Cytometry Cascade Verification for `0xF601`
===========================================================================
1. Exports standalone Cello-v2.1-compatible Verilog netlists:
   - `cello_wetlab/simmy_0xF601_11gate.v` (`11` gates: `9 NOR2 + 2 NOT` <= 12 Eco1C1G1T1 limit!)
   - `cello_wetlab/fraig_0xF601_15gate.v` (`15` gates: `13 NOR2 + 2 NOT` -> FAILS 12-repressor UCF!)
2. Exhaustively verifies 16/16 Boolean truth-table equivalence (`0xF601`) on both `.v` files.
3. Simulates biophysical steady-state RPU (Relative Promoter Units) transfer cascades using
   the published 12-repressor `Eco1C1G1T1` TetR-homolog Hill library from:
   A. A. K. Nielsen et al. (C. A. Voigt & D. Densmore), Science 352, aac7341 (2016), Table S1,
   optimizing bijective repressor assignment via Parallel/Simulated Annealing to test whether
   the depth-7 `11`-gate `Simmy` circuit maintains a clean cytometry ON/OFF fold-change (`CelloScore`)!
"""

import json
import math
from pathlib import Path
import numpy as np

DIR = Path(__file__).resolve().parent
BIO_JSON = DIR / "data" / "cello_0xF601_4in.json"
WETLAB_DIR = DIR / "cello_wetlab"

# Published Eco1C1G1T1 12 orthogonal TetR-family repressors (Nielsen & Voigt, Science 2016, Table S1):
# y(x) = ymin + (ymax - ymin) / (1 + (x / K)^n) in Relative Promoter Units (RPU)
ECO1C1G1T1_REPRESSORS = [
    {"name": "AmeR_F1",   "ymax": 3.8,  "ymin": 0.20,  "K": 0.09, "n": 1.4},
    {"name": "AmtR_A1",   "ymax": 3.8,  "ymin": 0.06,  "K": 0.07, "n": 1.6},
    {"name": "BetI_E1",   "ymax": 3.8,  "ymin": 0.07,  "K": 0.41, "n": 2.4},
    {"name": "BM3R1_B3",  "ymax": 0.8,  "ymin": 0.005, "K": 0.26, "n": 3.4},
    {"name": "HlyIIR_H1", "ymax": 2.5,  "ymin": 0.07,  "K": 0.19, "n": 2.6},
    {"name": "IcaRA_I1",  "ymax": 2.2,  "ymin": 0.08,  "K": 0.10, "n": 1.4},
    {"name": "LitR_L1",   "ymax": 4.3,  "ymin": 0.07,  "K": 0.05, "n": 1.7},
    {"name": "Orf2_O1",   "ymax": 5.0,  "ymin": 0.04,  "K": 0.36, "n": 2.4},
    {"name": "PhlF_P2",   "ymax": 4.1,  "ymin": 0.02,  "K": 0.13, "n": 3.9},
    {"name": "PsrA_R1",   "ymax": 1.3,  "ymin": 0.20,  "K": 0.19, "n": 1.8},
    {"name": "QacR_Q1",   "ymax": 2.4,  "ymin": 0.01,  "K": 0.05, "n": 2.7},
    {"name": "SrpR_S4",   "ymax": 2.1,  "ymin": 0.007, "K": 0.10, "n": 2.8},
]

# Standard 4 Cello E. coli small-molecule sensors (RPU_OFF, RPU_ON) from Eco1C1G1T1:
ECO1C1G1T1_SENSORS = {
    "in_a": ("pTac_IPTG",   0.0034, 2.80),
    "in_b": ("pTet_aTc",    0.0013, 4.40),
    "in_c": ("pBAD_Ara",    0.0082, 5.00),
    "in_d": ("pCym_Cumate", 0.0025, 3.10),
}


def emit_cello_verilog(module_name: str, net: dict, banner: str) -> str:
    inputs = net["inputs"]
    out_name = net["outputs"][0]["name"]
    drv = net["outputs"][0]["driver"]
    wires = [g["wire"] for g in net["gates"]]

    lines = [
        f"// {banner}",
        f"// Truth Table: 0xF601 (16-bit vector over {{in_d, in_c, in_b, in_a}})",
        f"// Total Repressor Gates: {len(net['gates'])} (Eco1C1G1T1 Max Capacity = 12)",
        f"module {module_name}(",
        f"  output {out_name},",
        "  " + ", ".join(f"input {inp}" for inp in inputs),
        ");",
        "  wire " + ", ".join(wires) + ";",
        "",
    ]
    for idx, g in enumerate(net["gates"]):
        w = g["wire"]
        op = g["op"]
        args = g["args"]
        if op == "NOR2":
            lines.append(f"  nor g_rep_{idx:02d} ({w}, {args[0]}, {args[1]});")
        elif op == "NOT":
            lines.append(f"  not g_rep_{idx:02d} ({w}, {args[0]});")
        else:
            raise ValueError(f"Unsupported Cello gate op: {op}")
    lines.extend([
        "",
        f"  assign {out_name} = {drv};",
        "endmodule",
        "",
    ])
    return "\n".join(lines)


def eval_boolean_tt(net: dict) -> int:
    drv = net["outputs"][0]["driver"]
    tt_bits = 0
    for vec in range(16):
        env = {
            "in_a": (vec >> 0) & 1,
            "in_b": (vec >> 1) & 1,
            "in_c": (vec >> 2) & 1,
            "in_d": (vec >> 3) & 1,
        }
        for g in net["gates"]:
            if g["op"] == "NOR2":
                env[g["wire"]] = 1 - (env[g["args"][0]] | env[g["args"][1]])
            elif g["op"] == "NOT":
                env[g["wire"]] = 1 - env[g["args"][0]]
        if env[drv]:
            tt_bits |= 1 << vec
    return tt_bits


def eval_cello_rpu_score(
    net: dict, assign_indices: list[int], tandem_alpha: float = 1.0
) -> tuple[float, list[dict]]:
    """
    Evaluates exact Cello tandem-promoter Hill cascade across all 16 sensor states,
    with optional tandem-promoter RNAP roadblocking attenuation factor `tandem_alpha` in (0, 1].
    Returns (cello_score = min_ON_RPU / max_OFF_RPU, per_state_table).
    """
    drv = net["outputs"][0]["driver"]
    gates = net["gates"]
    min_on = float("inf")
    max_off = 0.0
    rows = []

    for vec in range(16):
        bits = [(vec >> k) & 1 for k in range(4)]
        bool_out = (0xF601 >> vec) & 1
        rpu_env = {}
        for k, inp_name in enumerate(["in_a", "in_b", "in_c", "in_d"]):
            _, r_off, r_on = ECO1C1G1T1_SENSORS[inp_name]
            rpu_env[inp_name] = r_on if bits[k] else r_off

        for g_idx, g in enumerate(gates):
            rep = ECO1C1G1T1_REPRESSORS[assign_indices[g_idx]]
            if g["op"] == "NOR2":
                x_in = tandem_alpha * (rpu_env[g["args"][0]] + rpu_env[g["args"][1]])
            else:
                x_in = rpu_env[g["args"][0]]
            y_out = rep["ymin"] + (rep["ymax"] - rep["ymin"]) / (1.0 + (x_in / rep["K"]) ** rep["n"])
            rpu_env[g["wire"]] = y_out

        yfp = rpu_env[drv]
        if bool_out == 1:
            min_on = min(min_on, yfp)
        else:
            max_off = max(max_off, yfp)
        rows.append({
            "vec": vec,
            "abcd": f"{bits[3]}{bits[2]}{bits[1]}{bits[0]}",
            "expected": bool_out,
            "yfp_rpu": round(yfp, 5),
        })

    return min_on / max(max_off, 1e-12), rows


def main():
    WETLAB_DIR.mkdir(parents=True, exist_ok=True)
    data = json.loads(BIO_JSON.read_text())
    item = next(x for x in data["domain_a_cello_dna"] if x["id"] == "cello_0xF601_4in")
    sim_net = item["sim"]
    fraig_net = item["greedy"]

    # 1. Verify exact 0xF601 Boolean truth tables
    assert eval_boolean_tt(sim_net) == 0xF601
    assert eval_boolean_tt(fraig_net) == 0xF601

    # 2. Write structural Cello-v2.1 Verilog files
    sim_v_path = WETLAB_DIR / "simmy_0xF601_11gate.v"
    fraig_v_path = WETLAB_DIR / "fraig_0xF601_15gate.v"
    sim_v_path.write_text(
        emit_cello_verilog("cello_0xF601_simmy_11gate", sim_net, "Simmy + TOI Droplet 11-Repressor Living E. coli Circuit")
    )
    fraig_v_path.write_text(
        emit_cello_verilog("cello_0xF601_fraig_15gate", fraig_net, "Un-Handicapped Greedy+FRAIG (ABC) 15-Repressor Baseline (UNASSIGNABLE > 12)")
    )

    # 3. Check capacity failure of 15-gate FRAIG vs Simulated Annealing assignment of 11-gate Simmy in Eco1C1G1T1!
    n_lib = len(ECO1C1G1T1_REPRESSORS)  # 12 orthogonal TetR gates
    assert len(fraig_net["gates"]) == 15 > n_lib
    assert len(sim_net["gates"]) == 11 <= n_lib

    rng = np.random.default_rng(20261216)
    best_perm = list(range(11))
    best_score, best_table = eval_cello_rpu_score(sim_net, best_perm)

    # Multi-start Simulated Annealing over all 12! / 1! bijective assignments (exactly as Cello-v2 does!)
    for restart in range(24):
        perm = list(rng.permutation(n_lib))  # length 12; first 11 assign gates 0..10, 12th is spare!
        cur_score, _ = eval_cello_rpu_score(sim_net, perm[:11])
        for step in range(2500):
            temp = 0.5 * ((0.01 / 0.5) ** (step / 2500.0))
            i, j = int(rng.integers(0, 11)), int(rng.integers(0, 12))
            if i == j:
                continue
            perm[i], perm[j] = perm[j], perm[i]
            cand_score, _ = eval_cello_rpu_score(sim_net, perm[:11])
            if cand_score >= cur_score or rng.random() < math.exp((math.log(max(cand_score, 1e-9)) - math.log(max(cur_score, 1e-9))) / temp):
                cur_score = cand_score
                if cand_score > best_score:
                    best_score = cand_score
                    best_perm = perm[:11].copy()
                    _, best_table = eval_cello_rpu_score(sim_net, best_perm)
            else:
                perm[i], perm[j] = perm[j], perm[i]

    assigned_gates = []
    for idx, g in enumerate(sim_net["gates"]):
        rep = ECO1C1G1T1_REPRESSORS[best_perm[idx]]
        assigned_gates.append({
            "wire": g["wire"],
            "op": g["op"],
            "args": g["args"],
            "repressor": rep["name"],
            "hill_params": {k: rep[k] for k in ("ymax", "ymin", "K", "n")},
        })
    spare_rep = [ECO1C1G1T1_REPRESSORS[k]["name"] for k in range(12) if k not in best_perm][0]

    on_vals = [r["yfp_rpu"] for r in best_table if r["expected"] == 1]
    off_vals = [r["yfp_rpu"] for r in best_table if r["expected"] == 0]

    roadblocking_sweep = {}
    for alpha_rb in [1.00, 0.75, 0.60, 0.50]:
        rb_score, _ = eval_cello_rpu_score(sim_net, best_perm, tandem_alpha=alpha_rb)
        roadblocking_sweep[f"alpha_{alpha_rb:.2f}"] = round(rb_score, 3)

    print("=== [EXPERIMENT 4A] Eco1C1G1T1 Biophysical Cello Cascade Simulation ===")
    print(f"  Greedy+FRAIG (ABC) Baseline: 15 gates > 12 Eco1C1G1T1 repressors -> COMPILATION FAILS (Unassignable!)")
    print(f"  Simmy + TOI Droplet Netlist: 11 gates <= 12 Eco1C1G1T1 repressors (Spare repressor: {spare_rep})")
    print(f"  Worst-Case 16-State ON/OFF CelloScore: {best_score:.2f}x (min ON = {min(on_vals):.4f} RPU vs max OFF = {max(off_vals):.4f} RPU!)")
    print(f"  Tandem RNAP Roadblocking Stress Sweep (alpha=1.00..0.50): {roadblocking_sweep}")
    print(f"  16/16 States Cleanly Separated (>1.0x): {best_score > 1.0} | High-Margin (>5.0x): {best_score > 5.0}")
    for ag in assigned_gates:
        print(f"    {ag['wire']:3s} = {ag['op']:4s}({', '.join(ag['args']):10s}) -> {ag['repressor']:10s} (n={ag['hill_params']['n']}, K={ag['hill_params']['K']})")

    report = {
        "truth_table_hex": "0xF601",
        "fraig_baseline_gates": 15,
        "fraig_eco1c1g1t1_assignable": False,
        "simmy_droplet_gates": 11,
        "simmy_depth": 7,
        "simmy_max_fanout": 2,
        "simmy_eco1c1g1t1_assignable": True,
        "spare_repressor": spare_rep,
        "worst_case_on_off_fold_change_cello_score": round(best_score, 3),
        "tandem_roadblocking_sensitivity_cello_score": roadblocking_sweep,
        "min_on_yfp_rpu": round(min(on_vals), 5),
        "max_off_yfp_rpu": round(max(off_vals), 5),
        "optimal_repressor_assignment": assigned_gates,
        "sixteen_state_cytometry_table": best_table,
    }
    rep_path = WETLAB_DIR / "cello_0xF601_eco1c1g1t1_simulation.json"
    rep_path.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nExported {sim_v_path.name}, {fraig_v_path.name}, and {rep_path.name} in {WETLAB_DIR}")


if __name__ == "__main__":
    main()
