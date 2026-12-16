# Technical Collaboration Brief: Breaking the 12-Repressor `Eco1C1G1T1` Single-Cell Barrier via Two-Part MDL `NOR2/NOT` Synthesis

**To:** Prof. Douglas Densmore (Boston University CIDAR / DAMP Lab — `dougd@bu.edu`) & Prof. Christopher A. Voigt (MIT Synthetic Biology Center — `cavoigt@gmail.com`)  
**From:** Carlos C. Rodríguez (Department of Mathematics and Statistics, University at Albany, SUNY — `carlos@math.albany.edu` / `crod569@gmail.com` · [`https://omega0.xyz`](https://omega0.xyz))  
**Open-Source `Simmy` Repository:** [`https://github.com/zeugirdoR/simplification`](https://github.com/zeugirdoR/simplification) (`experiments/verilog_bio_mcsp/` & `experiments/inference_gr/cello_wetlab/`)  
**Companion Theory Preprint:** [`arXiv:2603.13613`](https://arxiv.org/abs/2603.13613) ([`https://github.com/zeugirdoR/TOI-droplet`](https://github.com/zeugirdoR/TOI-droplet))  
**Subject:** Drop-in `Cello-v2.1` structural Verilog (`11` vs. `15` repressors on 4-input `0xF601`) for dry-lab UCF audit and 16-state *E. coli* flow-cytometry validation  

---

## 1. The Single-Strain Compilation Bottleneck in `Eco1C1G1T1`

In `Cello-v2.1`, compiling a 4-input Boolean specification into a single *Escherichia coli* strain (`Eco1C1G1T1`, Addgene Cello Gate Kit `#1000000097`; Nielsen et al., *Science* **352**, aac7341, 2016) imposes a hard **12-repressor biological orthogonality limit** (`AmeR`, `AmtR`, `BetI`, `BM3R1`, `HlyIIR`, `IcaRA`, `LitR`, `Orf2`, `PhlF`, `PsrA`, `QacR`, `SrpR`) alongside severe metabolic-toxicity and cascade-depth constraints.

Standard electronic design automation (EDA) DAG minimizers used upstream of genetic technology mapping (`ABC` / `Greedy + FRAIG` structural hashing and local cut rewriting) optimize literal counts locally without searching non-local shared multi-fanout `NOR2/NOT` sub-DAGs under global description-length penalties. Consequently, several 4-sensor truth tables compile to **13–15 `NOR2/NOT` gates**, failing single-strain `Eco1C1G1T1` compilation and forcing multi-strain intercellular quorum-sensing splits.

We developed **`Simmy`**, a Two-Part Minimum Description Length (MDL) structural DAG synthesizer that minimizes total circuit + residual description cost directly in the `Cello` `{NOR2, NOT}` basis (fan-in $\le 2$). Across a 5-circuit genetic logic benchmark suite, `Simmy` reduces total repressor count from `72` (`Greedy + FRAIG`) to **`56` gates (`-22.2%`)**; on the 10-input *E. coli lac*-operon + eukaryotic cell-cycle regulatory network, it compresses the circuit from **`24` to `12` `NOR/NOT` gates (`-50.0%`)** while preserving 100% of steady-state attractors and limit cycles across all $2^{10} = 1,024$ states.

---

## 2. Concrete Single-Cell Rescue Test Case: 4-Input Circuit `0xF601`

Consider the 16-bit 4-sensor Boolean specification **`0xF601`** over `{in_d, in_c, in_b, in_a}` (`pCym/Cumate`, `pBAD/Ara`, `pTet/aTc`, `pTac/IPTG`), which outputs `YFP = 1` on states `{0000, 1001, 1010, 1100, 1101, 1110, 1111}` and `YFP = 0` on the remaining 9 input combinations:

| Synthesizer | Structural Verilog File | `NOR2` | `NOT` | **Total Repressors** | Max Fanout | Depth | Single-Cell `Eco1C1G1T1` Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`ABC / Greedy + FRAIG`** | `fraig_0xF601_15gate.v` | `13` | `2` | **`15` (> 12 limit)** | `3` | `8` | **FAILS** (Unassignable in 12-TetR UCF) |
| **`Simmy` (Two-Part MDL)** | `simmy_0xF601_11gate.v` | `9` | `2` | **`11` ($\le$ 12 limit)** | `2` | `7` | **COMPILES** (1 spare repressor: `PsrA_R1`) |

Exact 16/16 Boolean equivalence (`0xF601`) is machine-certified on both structural `.v` netlists. Notice that `Simmy` simultaneously reduces repressor count (`15 -> 11`), maximum fanout (`3 -> 2`, lowering promoter load), and logic depth (`8 -> 7`).

---

## 3. Biophysical `Eco1C1G1T1` Hill Cascade & Roadblocking Simulation

Using the published `Eco1C1G1T1` Hill response parameters ($y(x) = y_{\min} + (y_{\max}-y_{\min})/[1 + (x/K)^n]$ in Relative Promoter Units, RPU; Nielsen et al., *Science* 2016, Table S1) and standard 4-inducer sensor RPUs (`pTac`: `0.0034 -> 2.80`, `pTet`: `0.0013 -> 4.40`, `pBAD`: `0.0082 -> 5.00`, `pCym`: `0.0025 -> 3.10`), simulated-annealing gate assignment places high-cooperativity Schmitt-trigger repressors (`BM3R1_B3` $n=3.4$, `PhlF_P2` $n=3.9$, `SrpR_S4` $n=2.8$) at deep internal restoration nodes:

```verilog
module cello_0xF601_simmy_11gate(output yfp_f601, input in_a, input in_b, input in_c, input in_d);
  wire g0, g1, g2, g3, g4, g5, g6, g7, g8, g9, g10;
  nor g_rep_00 (g0,  in_b, in_c); // BetI_E1   (ymax=3.8, ymin=0.070, K=0.41, n=2.4)
  nor g_rep_01 (g1,  in_a, g0);   // AmtR_A1   (ymax=3.8, ymin=0.060, K=0.07, n=1.6)
  nor g_rep_02 (g2,  in_a, g1);   // BM3R1_B3  (ymax=0.8, ymin=0.005, K=0.26, n=3.4)
  nor g_rep_03 (g3,  in_d, g2);   // QacR_Q1   (ymax=2.4, ymin=0.010, K=0.05, n=2.7)
  nor g_rep_04 (g4,  in_c, g0);   // IcaRA_I1  (ymax=2.2, ymin=0.080, K=0.10, n=1.4)
  not g_rep_05 (g5,  g4);         // LitR_L1   (ymax=4.3, ymin=0.070, K=0.05, n=1.7)
  nor g_rep_06 (g6,  g1,   g5);   // AmeR_F1   (ymax=3.8, ymin=0.200, K=0.09, n=1.4)
  nor g_rep_07 (g7,  g2,   g6);   // HlyIIR_H1 (ymax=2.5, ymin=0.070, K=0.19, n=2.6)
  not g_rep_08 (g8,  in_d);       // Orf2_O1   (ymax=5.0, ymin=0.040, K=0.36, n=2.4)
  nor g_rep_09 (g9,  g7,   g8);   // PhlF_P2   (ymax=4.1, ymin=0.020, K=0.13, n=3.9)
  nor g_rep_10 (g10, g3,   g9);   // SrpR_S4   (ymax=2.1, ymin=0.007, K=0.10, n=2.8)
  assign yfp_f601 = g10;          // Spare unused repressor: PsrA_R1 (lowest dynamic range, 6.5x)
endmodule
```

- **Predicted 16-State Flow-Cytometry Dynamic Range**:
  - **All 7 ON states** (`0000, 1001, 1010, 1100, 1101, 1110, 1111`): `YFP` spans **`1.9939 – 2.0225 RPU`** (worst ON = `1.9939 RPU` at `1001`).
  - **All 9 OFF states** (`0001..0111, 1000, 1011`): `YFP` spans **`0.0073 – 0.0090 RPU`** (worst OFF = `0.0090 RPU` at `1000`).
  - **Worst-Case ON/OFF Fold-Change (`CelloScore`)**: **`221.7x`** (`16/16` states cleanly separated by $> 2$ orders of magnitude; furthermore, `Simmy` leaves `PsrA_R1`—the leakiest `6.5x` gate in `Eco1C1G1T1`—completely unused!).
- **Tandem-Promoter RNAP Roadblocking Stress Sweep**: Replacing additive `NOR2` inputs $x_1 + x_2$ by attenuated tandem inputs $\alpha(x_1 + x_2)$ across $\alpha \in \{1.00, 0.75, 0.60, 0.50\}$ yields `CelloScore` = **`221.7x`, `242.0x`, `240.2x`, and `225.0x`**, confirming robustness against 50% tandem-promoter roadblocking.

---

## 4. Exact Collaboration Request: Two-Step Dry-Lab & Wet-Lab Validation

We are requesting a lightweight, two-stage collaborative test (with full open-source code available at [`https://github.com/zeugirdoR/simplification`](https://github.com/zeugirdoR/simplification)):

1. **Ask #1 — 30-Minute Production `Cello-v2.1` Dry-Lab Audit (`Eco1C1G1T1.UCF.json`)**:
   - Feed the two attached structural netlists (`simmy_0xF601_11gate.v` and `fraig_0xF601_15gate.v`) directly into production `Cello-v2.1` using the full experimental `Eco1C1G1T1.UCF.json` User Constraint File.
   - Verify whether `simmy_0xF601_11gate.v` passes `Cello-v2.1`'s full cytometry-histogram convolution, exact asymmetric tandem-promoter roadblocking lookup tables, and `OD600` cell-growth toxicity thresholds inside a single *E. coli* strain (where the 15-gate `ABC/FRAIG` baseline fails compilation).
2. **Ask #2 — Single-Plate (48-Well) *E. coli* Wet-Lab Build & Joint Application Note (if Ask #1 Passes)**:
   - Assemble the single-strain 11-repressor `0xF601` construct in *E. coli* NEB 10-beta from the stocked `Eco1C1G1T1` part library (Addgene `#1000000097`) via the DAMP Lab / MIT automated Golden Gate & flow-cytometry pipeline, assaying all $2^4 = 16$ `{IPTG, aTc, L-Ara, Cumate}` states in biological triplicate (`48` wells on one 96-well plate) to confirm $> 50\times$ worst-case ON/OFF YFP separation *in vivo*.
   - Co-author a concise joint synthetic-biology / EDA note (*ACS Synthetic Biology* or *Bioinformatics*) and, if useful to your teams, integrate `Simmy` ([`https://github.com/zeugirdoR/simplification`](https://github.com/zeugirdoR/simplification)) as an open-source Rust `{NOR2, NOT}` pre-mapping pass upstream of `Cello-v2.1`.
