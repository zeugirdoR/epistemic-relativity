#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== [1/5] Item 1: Bare-Kernel Lean 4.36.0 + Simmy MDL + C++ Kernel DAG Audit ==="
python3 "$DIR/run_item1_lean_simmy.py"

echo ""
echo "=== [2/5] Item 2: 5D (d=4) Dynamical Multivariate Gaussian Stress-Energy & 5-Polarization GW ==="
python3 "$DIR/item2_5d_gaussian_gw_sim.py"

echo ""
echo "=== [3/5] Item 3: 5D/6D/General-d Coupled Droplet-Gauss-Bonnet Black Hole Equations ==="
python3 "$DIR/item3_lovelock_gauss_bonnet_bh.py"

echo ""
echo "=== [4/5] Item 4: Exact Gregory-Laflamme ODE vs. Gaussian Black-String / Cigar Fission ==="
python3 "$DIR/item4_gregory_laflamme_vs_cigar_fission.py"

echo ""
echo "=== [5/5] Item 5: Blind Real-Data Validation (2021-2025 NYISO/ERCOT Grid & 17 US Equities) ==="
python3 "$DIR/item5_real_data_n_gt_3_gr.py"

echo ""
echo "ALL 5 HIGHER-DIMENSIONAL (d > 3) INFERENTIAL GR SUITES PASSED!"
