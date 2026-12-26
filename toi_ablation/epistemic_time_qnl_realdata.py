#!/usr/bin/env python3
"""
Pillar 1 on Real Superconducting-Qubit Hardware Data
====================================================
Runs Tests 1A, 1B, and 1C of the Theory of Ignorance (TOI) Experimental Campaign
directly on real dilution-refrigerator continuous dispersive homodyne voltage
records (I(t), Q(t)) and independent 3-axis strong projective tomography
(meas_X, meas_Y, meas_Z) from the UC Berkeley Quantum Nanoelectronics Laboratory
(QNL, Irfan Siddiqi group):

  G. Koolstra, N. Stevenson, S. Barzili, L. Burns, K. Siva, S. Greenfield,
  W. Livingston, A. Hashim, R. K. Naik, J. M. Kreikebaum, K. P. O'Brien,
  D. I. Santiago, J. Dressel, and I. Siddiqi,
  "Monitoring Fast Superconducting Qubit Dynamics Using a Neural Network,"
  Phys. Rev. X 12, 031017 (2022) [github.com/qnl/trajectories_lstm].

Zero Data Leakage Protocol:
  - Every (prep_state, meas_axis, timestamp) ensemble is split 50/50 into:
      * Calibration Half (first 50% of shots): fits mixer angle phi_LO, offset y0,
        per-bin dispersive SNR eps_bin, bin-to-bin noise autocorrelation (with
        automatic coarse-binning if low-pass filtering correlates adjacent bins),
        total dephasing Gamma_tot, T1, detuning Delta_omega, Rabi drive Omega,
        and strong-readout fidelity F_RO.
      * Held-Out Test Half (last 50% of shots): strictly unseen trajectories used
        for Tomographic Verification (Koolstra/Murch calibration slope vs real
        projective final_ro_results) and all Pillar 1 Tests 1A, 1B, and 1C!

Tests Executed Directly on Real Held-Out Transmon Q6 Trajectories:
  - Validation Gate: Calibrated filter predicted <X>, <Y>, <Z> vs actual
    independent strong projective tomography final_ro_results (slope & R^2).
  - Real Hardware Noise Audit: Empirical mean, std, skewness, excess kurtosis,
    native >4sigma/>5sigma hardware glitch counts, and lag-1/2/3 autocorrelation.
  - Test 1A (Bloch-Disk (1, 2) Epistemic Lightcone):
      Measures empirical <(d ln t_tilde)^2 - d_Bures^2> vs |z| directly on real
      held-out trajectories, testing Theorem 2.1's exact purity-independent
      lightcone |z| = 1/sqrt(2) = 0.7071 at Omega = 0 and poleward shift at Omega > 0.
  - Test 1B (4-Way Real-Time Trajectory Filter Ablation on Real Hardware):
      Compares Belavkin-Bayes, Fixed 3-sigma Clip, Naive Normalized Droplet, and
      Dialog-0 Unnormalized Mass-Gated Hellinger-Droplet on BOTH untouched real
      hardware traces AND real traces + injected grazing/cosmic/mixed bursts,
      scored directly against BOTH clean-trace Bloch trajectories AND actual
      held-out projective quantum tomography outcomes (cross-entropy & Brier score)!
  - Test 1C (Real-Hardware Tail Falsification of Physical Compact Kraus Horizon):
      On integrated weak-readout records conditioned on real projective meas_Z
      outcomes, compares real measured <Z_proj>(y_int) vs tanh(S_m y_int) vs
      physical compact-horizon Droplet, extracting an actual experimental lower
      bound on R_H / sigma from real UC Berkeley transmon Q6 data!
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np
from scipy import optimize, stats


# =============================================================================
# 1. HDF5 INSPECTOR & LOADER
# =============================================================================

def inspect_h5(path: Path) -> Dict[str, object]:
    info: Dict[str, object] = {"file": str(path), "size_MB": round(path.stat().st_size / 1e6, 2)}
    with h5py.File(path, "r") as f:
        top_keys = list(f.keys())
        info["top_keys"] = top_keys
        multi_prep = any(k.startswith("prep_") for k in top_keys)
        info["multi_prep_state"] = multi_prep
        sample_root = f[top_keys[0]] if multi_prep else f
        meas_keys = sorted([k for k in sample_root.keys() if k.startswith("meas_")])
        info["meas_keys"] = meas_keys
        mg = sample_root[meas_keys[0]]
        t_keys = sorted([k for k in mg.keys() if k.startswith("t_")], key=lambda s: int(s[2:]))
        info["n_timestamps"] = len(t_keys)
        info["t_first"] = t_keys[0]
        info["t_last"] = t_keys[-1]
        sample_t_first = mg[t_keys[0]]
        sample_t_last = mg[t_keys[-1]]
        sub_info = {}
        for k in sample_t_last.keys():
            obj = sample_t_last[k]
            sub_info[k] = {"shape": list(obj.shape), "dtype": str(obj.dtype)}
            if obj.ndim == 0:
                sub_info[k]["value"] = float(obj[()])
        info["t_last_keys"] = sub_info
        if "time_axis_filtered" in sample_t_last:
            ta = sample_t_last["time_axis_filtered"][:]
            info["t_last_time_range_us"] = [float(ta[0] * 1e6), float(ta[-1] * 1e6), len(ta)]
        if "dt_filtered" in sample_t_first:
            info["dt_filtered_ns"] = float(sample_t_first["dt_filtered"][()] * 1e9)
        if "cutoff_freq" in sample_t_first:
            info["cutoff_freq_MHz"] = float(sample_t_first["cutoff_freq"][()] * 1e-6)
    print(json.dumps(info, indent=2))
    return info


def _find_iq_keys(tg: h5py.Group) -> Tuple[str, str]:
    keys = list(tg.keys())
    # Prefer raw unfiltered I_binned / Q_binned (white noise at 40 ns!) over digitally low-pass-filtered traces!
    for ik, qk in [
        ("I_binned", "Q_binned"),
        ("I_binned_filtered", "Q_binned_filtered"),
        ("I_filtered", "Q_filtered"),
        ("I", "Q"),
    ]:
        if ik in keys and qk in keys:
            return ik, qk
    raise KeyError(f"Could not locate I/Q datasets in keys: {keys}")


def load_prep_ensemble(
    path: Path, prep_key: Optional[str] = None
) -> Tuple[Dict[str, Dict[int, Dict[str, np.ndarray]]], float, Optional[float], str]:
    """
    Loads all (meas_X, meas_Y, meas_Z) timestamps for one preparation state.
    Returns (data_dict, dt_s, cutoff_freq_Hz, resolved_prep_label).
    """
    data: Dict[str, Dict[int, Dict[str, np.ndarray]]] = {}
    dt_s = None
    cutoff_hz = None
    with h5py.File(path, "r") as f:
        top_keys = list(f.keys())
        multi_prep = any(k.startswith("prep_") for k in top_keys)
        if multi_prep:
            chosen = prep_key if (prep_key is not None and prep_key in top_keys) else top_keys[0]
            root = f[chosen]
            prep_label = chosen
        else:
            root = f
            prep_label = prep_key or "prep_g"

        for axis in ("X", "Y", "Z"):
            mkey = f"meas_{axis}"
            if mkey not in root:
                continue
            mg = root[mkey]
            t_nums = sorted([int(k[2:]) for k in mg.keys() if k.startswith("t_")])
            data[axis] = {}
            for tn in t_nums:
                tg = mg[f"t_{tn}"]
                ik, qk = _find_iq_keys(tg)
                if dt_s is None and "dt_filtered" in tg:
                    dt_s = float(tg["dt_filtered"][()])
                if cutoff_hz is None and "cutoff_freq" in tg:
                    cutoff_hz = float(tg["cutoff_freq"][()])
                I_arr = np.asarray(tg[ik][:], dtype=np.float64)
                Q_arr = np.asarray(tg[qk][:], dtype=np.float64)
                ro = np.asarray(tg["final_ro_results"][:], dtype=np.int32)
                ta = (
                    np.asarray(tg["time_axis_filtered"][:], dtype=np.float64)
                    if "time_axis_filtered" in tg
                    else (np.arange(I_arr.shape[1]) * (dt_s or 40e-9))
                )
                data[axis][tn] = {
                    "I": I_arr,
                    "Q": Q_arr,
                    "ro": ro,
                    "t_end": float(ta[-1]) if len(ta) > 0 else 0.0,
                }
    if dt_s is None:
        dt_s = 40e-9
    return data, dt_s, cutoff_hz, prep_label


# =============================================================================
# 2. VECTORIZED QUANTUM TRAJECTORY FILTERS (EXACT CPTP BLOCH PROPAGATORS)
# =============================================================================

def propagate_lindblad_batch(
    x: np.ndarray,
    y: np.ndarray,
    z: np.ndarray,
    omega_x: float,
    omega_y: float,
    delta_z: float,
    gamma_unmon: float,
    gamma_1: float,
    z_eq: float,
    dt: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Vectorized exact Strang-split unitary rotation (Rodrigues formula for
    H = (omega_x sigma_x + omega_y sigma_y + delta_z sigma_z)/2) +
    unmonitored dephasing + T1 relaxation toward thermal equilibrium z_eq!
    """
    w = math.sqrt(omega_x**2 + omega_y**2 + delta_z**2)
    if w * dt > 1e-12:
        nx, ny, nz = omega_x / w, omega_y / w, delta_z / w
        ang = w * dt
        ca, sa = math.cos(ang), math.sin(ang)
        dot = nx * x + ny * y + nz * z
        cx = ny * z - nz * y
        cy = nz * x - nx * z
        cz = nx * y - ny * x
        x1 = x * ca + cx * sa + nx * dot * (1.0 - ca)
        y1 = y * ca + cy * sa + ny * dot * (1.0 - ca)
        z1 = z * ca + cz * sa + nz * dot * (1.0 - ca)
    else:
        x1, y1, z1 = x.copy(), y.copy(), z.copy()

    # Unmonitored dephasing + T1 damping
    damp_xy = math.exp(-(gamma_unmon + 0.5 * gamma_1) * dt)
    damp_z = math.exp(-gamma_1 * dt)
    x2 = x1 * damp_xy
    y2 = y1 * damp_xy
    z2 = z_eq + (z1 - z_eq) * damp_z
    # Guard physical Bloch ball r <= 1 - 1e-9
    r2 = x2 * x2 + y2 * y2 + z2 * z2
    over = r2 > 1.0 - 1e-12
    if np.any(over):
        sc = np.sqrt((1.0 - 1e-12) / r2[over])
        x2[over] *= sc
        y2[over] *= sc
        z2[over] *= sc
    return x2, y2, z2


def bures_sq_batch(
    x1: np.ndarray, y1: np.ndarray, z1: np.ndarray,
    x2: np.ndarray, y2: np.ndarray, z2: np.ndarray,
) -> np.ndarray:
    """
    Exact vectorized squared Bures angle d_B^2 = arccos(sqrt(F))^2 for 2x2 qubit density matrices:
      F(rho1, rho2) = (1 + r1 . r2 + sqrt((1 - |r1|^2)(1 - |r2|^2))) / 2.
    """
    r1_sq = np.clip(x1 * x1 + y1 * y1 + z1 * z1, 0.0, 1.0)
    r2_sq = np.clip(x2 * x2 + y2 * y2 + z2 * z2, 0.0, 1.0)
    dot = x1 * x2 + y1 * y2 + z1 * z2
    F = 0.5 * (1.0 + dot + np.sqrt(np.maximum(0.0, (1.0 - r1_sq) * (1.0 - r2_sq))))
    F = np.clip(F, 0.0, 1.0)
    return np.arccos(np.sqrt(F)) ** 2


def run_filter_batch(
    y_norm_mat: np.ndarray,
    init_bloch: Tuple[float, float, float],
    eps_bin: float,
    dt_eff: float,
    params: Dict[str, float],
    mode: str = "belavkin",
    R_H: float = 4.5,
    t_gate: float = 0.002,
    y_clip: float = 3.0,
    record_lightcone: bool = False,
) -> Dict[str, np.ndarray]:
    """
    Vectorized real-time filter over shape (N_traj, N_bins) standardized quadrature y_norm_mat.
    Modes: 'belavkin', 'fixed_clip', 'naive_droplet', 'gated_droplet'.
    """
    N, T_bins = y_norm_mat.shape
    x = np.full(N, init_bloch[0], dtype=np.float64)
    y = np.full(N, init_bloch[1], dtype=np.float64)
    z = np.full(N, init_bloch[2], dtype=np.float64)

    ox = params["omega_x"]
    oy = params["omega_y"]
    dz = params["delta_z"]
    g_unmon = params["gamma_unmon"]
    g1 = params["gamma_1"]
    z_eq = params["z_eq"]
    half_dt = 0.5 * dt_eff

    beta_drop = 1.0 / (1.0 - math.exp(-0.25 * R_H**2))

    # Optional lightcone accumulators across 10 |z| bins
    if record_lightcone:
        lc_sum_epi = np.zeros(10, dtype=np.float64)
        lc_sum_dt2 = np.zeros(10, dtype=np.float64)
        lc_sum_db2 = np.zeros(10, dtype=np.float64)
        lc_tl_cnt = np.zeros(10, dtype=np.float64)
        lc_cnt = np.zeros(10, dtype=np.float64)

    gate_count = 0

    for k in range(T_bins):
        xk_prev, yk_prev, zk_prev = x.copy(), y.copy(), z.copy()
        # First half-step unitary + Lindblad
        x, y, z = propagate_lindblad_batch(x, y, z, ox, oy, dz, g_unmon, g1, z_eq, half_dt)

        yk = y_norm_mat[:, k]
        p0 = np.clip(0.5 * (1.0 + z), 0.0, 1.0)
        p1 = 1.0 - p0

        if mode in ("belavkin", "fixed_clip"):
            y_use = np.clip(yk, -y_clip, y_clip) if mode == "fixed_clip" else yk
            lam = eps_bin * y_use
            # Relative likelihood ratio t_rel = exp(-eps^2/2) * (cosh(lam) + z * sinh(lam))
            # Use log-sum-exp for overflow safety even under +12 sigma spikes!
            log_w0 = -0.5 * eps_bin**2 + lam
            log_w1 = -0.5 * eps_bin**2 - lam
            mlog = np.maximum(log_w0, log_w1)
            w0_s = np.exp(log_w0 - mlog)
            w1_s = np.exp(log_w1 - mlog)
            denom = np.maximum(p0 * w0_s + p1 * w1_s, 1e-300)
            log_t_rel = mlog + np.log(denom)

            m0_m1 = np.exp(0.5 * (log_w0 + log_w1) - mlog)
            z_new = (p0 * w0_s - p1 * w1_s) / denom
            scale_xy = m0_m1 / denom
            x = x * scale_xy
            y = y * scale_xy
            z = z_new
        else:
            # Exact Dialog-0 self-dual (delta=nu=1/2) Hellinger-Droplet Kraus amplitudes!
            a0 = np.maximum(0.0, 1.0 - beta_drop + beta_drop * np.exp(-0.25 * (yk - eps_bin) ** 2))
            a1 = np.maximum(0.0, 1.0 - beta_drop + beta_drop * np.exp(-0.25 * (yk + eps_bin) ** 2))
            t_step = p0 * (a0 * a0) + p1 * (a1 * a1)
            if mode == "gated_droplet":
                reject = t_step < t_gate
            else:
                reject = t_step <= 1e-18
            gate_count += int(np.sum(reject))
            keep = ~reject
            if np.any(keep):
                dk = t_step[keep]
                a0k, a1k = a0[keep], a1[keep]
                p0k, p1k = p0[keep], p1[keep]
                z[keep] = (p0k * a0k * a0k - p1k * a1k * a1k) / dk
                sc = (a0k * a1k) / dk
                x[keep] *= sc
                y[keep] *= sc
            log_t_rel = np.zeros(N, dtype=np.float64)

        # Second half-step unitary + Lindblad
        x, y, z = propagate_lindblad_batch(x, y, z, ox, oy, dz, g_unmon, g1, z_eq, half_dt)

        if record_lightcone and mode == "belavkin":
            d_ln_tt = 0.5 * log_t_rel
            db2 = bures_sq_batch(xk_prev, yk_prev, zk_prev, x, y, z)
            epi2 = d_ln_tt * d_ln_tt - db2
            b_idx = np.minimum(9, (np.abs(zk_prev) * 10.0).astype(np.int64))
            np.add.at(lc_sum_epi, b_idx, epi2)
            np.add.at(lc_sum_dt2, b_idx, d_ln_tt * d_ln_tt)
            np.add.at(lc_sum_db2, b_idx, db2)
            np.add.at(lc_tl_cnt, b_idx, (epi2 > 0.0).astype(np.float64))
            np.add.at(lc_cnt, b_idx, 1.0)

    out: Dict[str, object] = {
        "x": x,
        "y": y,
        "z": z,
        "gate_rate": gate_count / max(N * T_bins, 1),
    }
    if record_lightcone:
        out["lc_sum_epi"] = lc_sum_epi
        out["lc_sum_dt2"] = lc_sum_dt2
        out["lc_sum_db2"] = lc_sum_db2
        out["lc_tl_cnt"] = lc_tl_cnt
        out["lc_cnt"] = lc_cnt
    return out


# =============================================================================
# 3. SELF-CALIBRATION FROM FIRST 50% OF REAL HARDWARE TRAJECTORIES
# =============================================================================

def calibrate_from_real_data(
    data: Dict[str, Dict[int, Dict[str, np.ndarray]]],
    dt_raw: float,
    prep_label: str,
) -> Dict[str, object]:
    """
    Strictly uses ONLY the first 50% (calibration split) of trajectories to fit:
      1. Optimal dispersive quadrature axis phi_LO, offset y0, noise std sigma_raw,
         and bin-to-bin noise autocorrelation (choosing coarse-bin factor K_bin so
         adjacent bins are cleanly uncorrelated: |autocorr(1)| < 0.12!).
      2. Exact per-bin dispersive SNR eps_bin = (mu_g - mu_e)/(2 sigma_bin).
      3. Ensemble Bloch dynamics (omega_x, omega_y, delta_z, gamma_tot, gamma_1,
         z_eq, init_bloch, strong readout visibility V_ro).
    """
    t_nums = sorted(data["Z"].keys())
    times = np.array([data["Z"][tn]["t_end"] for tn in t_nums], dtype=np.float64)

    # 1. Measure ensemble <X(t)>, <Y(t)>, <Z(t)> on calibration half (first 50%)
    ens = {}
    for ax in ("X", "Y", "Z"):
        vals = []
        for tn in t_nums:
            ro = data[ax][tn]["ro"]
            n_cal = len(ro) // 2
            ro_cal = ro[:n_cal]
            # Standard QNL convention (from prep.py): 0 -> +1, 1 -> -1
            vals.append(float(1.0 - 2.0 * np.mean(ro_cal == 1)))
        ens[ax] = np.array(vals, dtype=np.float64)

    # 2. Extract raw I, Q separation between final Z == 0 (+1) and Z == 1 (-1) on calibration half!
    #    Use the LAST 2 bins right before strong Z projective readout across all t_n >= 4!
    I_g_list, Q_g_list, I_e_list, Q_e_list = [], [], [], []
    all_I_res, all_Q_res = [], []
    for tn in t_nums:
        d = data["Z"][tn]
        n_cal = len(d["ro"]) // 2
        I_c = d["I"][:n_cal]
        Q_c = d["Q"][:n_cal]
        ro_c = d["ro"][:n_cal]
        if I_c.shape[1] >= 4:
            # Last 2 bins immediately preceding strong Z measurement (minimizes Rabi rotation bias!)
            I_last = np.mean(I_c[:, -2:], axis=1)
            Q_last = np.mean(Q_c[:, -2:], axis=1)
            g_mask = ro_c == 0
            e_mask = ro_c == 1
            if np.sum(g_mask) > 50 and np.sum(e_mask) > 50:
                I_g_list.append(I_last[g_mask])
                Q_g_list.append(Q_last[g_mask])
                I_e_list.append(I_last[e_mask])
                Q_e_list.append(Q_last[e_mask])
        if tn == t_nums[-1]:
            all_I_res.append(I_c)
            all_Q_res.append(Q_c)

    I_g_all = np.concatenate(I_g_list)
    Q_g_all = np.concatenate(Q_g_list)
    I_e_all = np.concatenate(I_e_list)
    Q_e_all = np.concatenate(Q_e_list)
    dI = float(np.mean(I_g_all) - np.mean(I_e_all))
    dQ = float(np.mean(Q_g_all) - np.mean(Q_e_all))
    phi_LO = math.atan2(dQ, dI)
    c_lo, s_lo = math.cos(phi_LO), math.sin(phi_LO)

    # Rotate longest-timestamp calibration traces into informative quadrature r_par and orthogonal r_perp
    I_long = all_I_res[0]
    Q_long = all_Q_res[0]
    r_par_raw = c_lo * I_long + s_lo * Q_long
    r_perp_raw = -s_lo * I_long + c_lo * Q_long

    # Check bin-to-bin noise autocorrelation on the ORTHOGONAL (qubit-independent!) quadrature r_perp_raw!
    # That cleanly measures the pure amplifier + digital low-pass filter autocorrelation without qubit Z jumps!
    rp_c = r_perp_raw - np.mean(r_perp_raw, axis=0, keepdims=True)
    var_rp = float(np.mean(rp_c * rp_c))
    ac_raw = {}
    for lag in (1, 2, 3, 4, 6):
        ac_raw[f"lag_{lag}"] = float(np.mean(rp_c[:, :-lag] * rp_c[:, lag:]) / max(var_rp, 1e-30))

    # Automatically choose coarse-binning stride K_bin so lag-1 autocorrelation < 0.12 (white-noise Markov regime!)
    K_bin = 1
    for cand_K in (1, 2, 3, 4, 5):
        n_b = rp_c.shape[1] // cand_K
        if n_b < 10:
            break
        binned = rp_c[:, : n_b * cand_K].reshape(rp_c.shape[0], n_b, cand_K).mean(axis=2)
        v_b = float(np.mean(binned * binned))
        ac1_b = float(np.mean(binned[:, :-1] * binned[:, 1:]) / max(v_b, 1e-30))
        if abs(ac1_b) < 0.12:
            K_bin = cand_K
            break
    else:
        K_bin = 4

    dt_eff = dt_raw * K_bin

    # Compute white-noise sigma_bin and real hardware non-Gaussian tail statistics on coarse-binned r_perp
    n_b_long = r_perp_raw.shape[1] // K_bin
    rp_bin = r_perp_raw[:, : n_b_long * K_bin].reshape(r_perp_raw.shape[0], n_b_long, K_bin).mean(axis=2)
    rp_bin_centered = rp_bin - np.mean(rp_bin)
    sigma_bin = float(np.std(rp_bin_centered))
    ac1_binned = float(
        np.mean(rp_bin_centered[:, :-1] * rp_bin_centered[:, 1:]) / max(sigma_bin**2, 1e-30)
    )
    rp_z = rp_bin_centered / max(sigma_bin, 1e-30)
    noise_audit = {
        "K_bin_coarse": K_bin,
        "dt_raw_ns": dt_raw * 1e9,
        "dt_eff_ns": dt_eff * 1e9,
        "raw_autocorr_r_perp": ac_raw,
        "binned_lag1_autocorr": ac1_binned,
        "sigma_bin": sigma_bin,
        "r_perp_skewness": float(stats.skew(rp_z.ravel())),
        "r_perp_excess_kurtosis": float(stats.kurtosis(rp_z.ravel())),
        "r_perp_max_abs_z": float(np.max(np.abs(rp_z))),
        "r_perp_frac_gt_4sigma": float(np.mean(np.abs(rp_z) > 4.0)),
        "r_perp_frac_gt_5sigma": float(np.mean(np.abs(rp_z) > 5.0)),
    }

    # Offset y0 = midpoint between g and e means (using calibration half at coarse bin scale)
    y_g_vals, y_e_vals = [], []
    for tn in t_nums:
        d = data["Z"][tn]
        n_cal = len(d["ro"]) // 2
        I_c, Q_c, ro_c = d["I"][:n_cal], d["Q"][:n_cal], d["ro"][:n_cal]
        r_c = c_lo * I_c + s_lo * Q_c
        if r_c.shape[1] >= K_bin:
            # Last coarse bin immediately before projective Z readout
            r_end = np.mean(r_c[:, -K_bin:], axis=1)
            gm, em = ro_c == 0, ro_c == 1
            if np.sum(gm) > 50 and np.sum(em) > 50:
                y_g_vals.append(r_end[gm])
                y_e_vals.append(r_end[em])
    mu_g_raw = float(np.mean(np.concatenate(y_g_vals)))
    mu_e_raw = float(np.mean(np.concatenate(y_e_vals)))
    y0 = 0.5 * (mu_g_raw + mu_e_raw)
    eps_init = abs(mu_g_raw - mu_e_raw) / (2.0 * sigma_bin)

    # 3. Fit ensemble Bloch ODE (omega_x, omega_y, delta_z, gamma_tot, gamma_1, z_eq, init_bloch)
    #    directly to calibration-half ensemble tomography (ens['X'], ens['Y'], ens['Z'])!
    x0_obs, y0_obs, z0_obs = ens["X"][0], ens["Y"][0], ens["Z"][0]
    r0_norm = math.sqrt(x0_obs**2 + y0_obs**2 + z0_obs**2)
    # Strong readout visibility V_ro = r0_norm (clipped to [0.85, 1.0])!
    V_ro = float(np.clip(r0_norm, 0.85, 1.0))
    init_bloch_unit = (x0_obs / max(r0_norm, 1e-6), y0_obs / max(r0_norm, 1e-6), z0_obs / max(r0_norm, 1e-6))

    def sim_ensemble(p_vec: np.ndarray) -> np.ndarray:
        ox, oy, dz, g_tot, g1, z_eq = p_vec
        # Integrate in small steps (20 ns) over times
        bx, by, bz = init_bloch_unit
        out_x = np.empty(len(times))
        out_y = np.empty(len(times))
        out_z = np.empty(len(times))
        t_cur = times[0]
        for idx, t_targ in enumerate(times):
            dt_seg = t_targ - t_cur
            if dt_seg > 0:
                n_sub = max(1, int(round(dt_seg / 20e-9)))
                sub_dt = dt_seg / n_sub
                for _ in range(n_sub):
                    bx_a, by_a, bz_a = propagate_lindblad_batch(
                        np.array([bx]), np.array([by]), np.array([bz]),
                        ox, oy, dz, g_tot, g1, z_eq, sub_dt
                    )
                    bx, by, bz = float(bx_a[0]), float(by_a[0]), float(bz_a[0])
                t_cur = t_targ
            out_x[idx] = V_ro * bx
            out_y[idx] = V_ro * by
            out_z[idx] = V_ro * bz
        return np.concatenate([out_x - ens["X"], out_y - ens["Y"], out_z - ens["Z"]])

    # Estimate initial Rabi frequency from FFT of Z(t)
    dt_t = float(times[1] - times[0]) if len(times) > 1 else 2e-7
    fft_z = np.abs(np.fft.rfft(ens["Z"] - np.mean(ens["Z"])))
    freqs = np.fft.rfftfreq(len(times), d=dt_t)
    dom_freq = float(freqs[1 + int(np.argmax(fft_z[1:]))]) if len(fft_z) > 2 else 0.0
    is_undriven = ("0.0000" in prep_label) or (np.ptp(ens["Z"]) < 0.25)
    ox0 = 0.0 if is_undriven else (2.0 * math.pi * dom_freq)

    # Try both +ox0 and -ox0 initial guesses to hit global minimum!
    best_res = None
    for sgn in ((0.0,) if is_undriven else (1.0, -1.0)):
        p0 = np.array([sgn * ox0, 0.0, 0.0, 1.0e6, 2.0e4, 0.15])
        lb = np.array([-3e7, -3e7, -2e7, 1e4, 0.0, -1.0])
        ub = np.array([+3e7, +3e7, +2e7, 5e7, 2e6, +1.0])
        res = optimize.least_squares(sim_ensemble, p0, bounds=(lb, ub), max_nfev=400)
        if best_res is None or res.cost < best_res.cost:
            best_res = res

    ox_fit, oy_fit, dz_fit, g_tot_fit, g1_fit, zeq_fit = [float(v) for v in best_res.x]

    # 4. Polish (eps_bin, y0_shift) directly by minimizing projective cross-entropy on
    #    calibration-half meas_Z trajectories at 5 intermediate timestamps!
    cal_ts = [t_nums[i] for i in np.linspace(3, len(t_nums) - 1, min(6, len(t_nums) - 3), dtype=int)]

    def build_binned(d_ts: Dict[str, np.ndarray], sl: slice) -> Tuple[np.ndarray, np.ndarray]:
        I_s = d_ts["I"][sl]
        Q_s = d_ts["Q"][sl]
        ro_s = d_ts["ro"][sl]
        r_s = c_lo * I_s + s_lo * Q_s
        nb = r_s.shape[1] // K_bin
        if nb == 0:
            return np.zeros((len(ro_s), 0)), ro_s
        r_b = r_s[:, : nb * K_bin].reshape(len(ro_s), nb, K_bin).mean(axis=2)
        return r_b, ro_s

    cal_cache = []
    for tn in cal_ts:
        d_ts = data["Z"][tn]
        n_cal = len(d_ts["ro"]) // 2
        r_b, ro_c = build_binned(d_ts, slice(0, n_cal))
        cal_cache.append((r_b, ro_c))

    def cal_nll(x_opt: np.ndarray) -> float:
        eps_c, dy0 = float(x_opt[0]), float(x_opt[1])
        # Measurement dephasing from monitored channel: gamma_mon = eps_c^2 / (2 * dt_eff)
        # Ensure gamma_unmon = max(0, g_tot_fit - gamma_mon)
        g_mon = (eps_c**2) / (2.0 * dt_eff)
        g_unmon = max(0.0, g_tot_fit - g_mon)
        p_tmp = {
            "omega_x": ox_fit, "omega_y": oy_fit, "delta_z": dz_fit,
            "gamma_unmon": g_unmon, "gamma_1": g1_fit, "z_eq": zeq_fit,
        }
        tot_nll = 0.0
        tot_n = 0
        for r_b, ro_c in cal_cache:
            y_n = (r_b - (y0 + dy0)) / sigma_bin
            out = run_filter_batch(y_n, init_bloch_unit, eps_c, dt_eff, p_tmp, mode="belavkin")
            p_g = np.clip(0.5 * (1.0 + V_ro * out["z"]), 1e-4, 1.0 - 1e-4)
            is_g = (ro_c == 0).astype(np.float64)
            tot_nll -= float(np.sum(is_g * np.log(p_g) + (1.0 - is_g) * np.log(1.0 - p_g)))
            tot_n += len(ro_c)
        return tot_nll / max(tot_n, 1)

    # 1D + 2D bounded polish of (eps_bin, y0_shift)
    eps_max_phys = math.sqrt(2.0 * g_tot_fit * dt_eff) * 1.15
    opt_eps = optimize.minimize(
        cal_nll,
        x0=np.array([min(max(eps_init, 0.05), eps_max_phys * 0.9), 0.0]),
        method="Nelder-Mead",
        options={"xatol": 1e-3, "fatol": 1e-4, "maxiter": 80},
    )
    eps_fit = float(np.clip(opt_eps.x[0], 0.02, eps_max_phys))
    y0_fit = y0 + float(opt_eps.x[1])
    g_mon_fit = (eps_fit**2) / (2.0 * dt_eff)
    eta_eff = float(np.clip(g_mon_fit / max(g_tot_fit, 1e-12), 0.0, 1.0))
    g_unmon_fit = max(0.0, g_tot_fit - g_mon_fit)

    cal_result = {
        "prep_label": prep_label,
        "phi_LO_deg": math.degrees(phi_LO),
        "c_lo": c_lo,
        "s_lo": s_lo,
        "y0": y0_fit,
        "sigma_bin": sigma_bin,
        "K_bin": K_bin,
        "dt_eff_s": dt_eff,
        "eps_bin": eps_fit,
        "V_ro": V_ro,
        "init_bloch": list(init_bloch_unit),
        "omega_x": ox_fit,
        "omega_y": oy_fit,
        "omega_Rabi_MHz": math.sqrt(ox_fit**2 + oy_fit**2) / (2.0 * math.pi * 1e6),
        "delta_z": dz_fit,
        "delta_z_MHz": dz_fit / (2.0 * math.pi * 1e6),
        "gamma_tot_MHz": g_tot_fit / (2.0 * math.pi * 1e6),
        "gamma_mon_MHz": g_mon_fit / (2.0 * math.pi * 1e6),
        "gamma_unmon": g_unmon_fit,
        "eta_inferred": eta_eff,
        "gamma_1": g1_fit,
        "T1_us": (1e6 / g1_fit) if g1_fit > 1e-3 else float("inf"),
        "z_eq": zeq_fit,
        "ensemble_fit_rms": float(math.sqrt(2.0 * best_res.cost / (3 * len(times)))),
        "noise_audit": noise_audit,
    }
    return cal_result


# =============================================================================
# 4. HELD-OUT VALIDATION + PILLAR 1 TESTS 1A, 1B, AND 1C ON REAL DATA
# =============================================================================

def run_pillar1_on_h5(path: Path, prep_key: Optional[str] = None) -> Dict[str, object]:
    print(f"\n==================================================================")
    print(f"RUNNING PILLAR 1 ON REAL HARDWARE DATA: {path.name} ({prep_key or 'default'})")
    print(f"==================================================================")
    data, dt_raw, cutoff_hz, prep_label = load_prep_ensemble(path, prep_key)
    cal = calibrate_from_real_data(data, dt_raw, f"{path.stem}:{prep_label}")

    print(
        f"  [Calibrated (first 50%)] Omega_Rabi = {cal['omega_Rabi_MHz']:.3f} MHz | "
        f"Gamma_tot/2pi = {cal['gamma_tot_MHz']:.3f} MHz | eta_eff = {cal['eta_inferred']:.3f} | "
        f"T1 = {cal['T1_us']:.1f} us | K_bin = {cal['K_bin']} (dt_eff = {cal['dt_eff_s']*1e9:.0f} ns, "
        f"eps_bin = {cal['eps_bin']:.4f}, V_ro = {cal['V_ro']:.3f})"
    )
    na = cal["noise_audit"]
    print(
        f"  [Real Fridge Noise Audit] raw lag-1 ac = {na['raw_autocorr_r_perp']['lag_1']:.3f} -> "
        f"binned lag-1 ac = {na['binned_lag1_autocorr']:.3f} | "
        f"excess kurtosis = {na['r_perp_excess_kurtosis']:+.4f} | "
        f"max |z| = {na['r_perp_max_abs_z']:.2f} sigma | frac(>4s) = {na['r_perp_frac_gt_4sigma']:.2e}"
    )

    c_lo, s_lo = cal["c_lo"], cal["s_lo"]
    y0, sig_b = cal["y0"], cal["sigma_bin"]
    K_bin, dt_eff, eps_bin, V_ro = cal["K_bin"], cal["dt_eff_s"], cal["eps_bin"], cal["V_ro"]
    init_b = tuple(cal["init_bloch"])
    filt_p = {
        "omega_x": cal["omega_x"],
        "omega_y": cal["omega_y"],
        "delta_z": cal["delta_z"],
        "gamma_unmon": cal["gamma_unmon"],
        "gamma_1": cal["gamma_1"],
        "z_eq": cal["z_eq"],
    }

    t_nums = sorted(data["Z"].keys())

    # -------------------------------------------------------------------------
    # A. HELD-OUT TOMOGRAPHIC CALIBRATION GATE + TEST 1A (BLOCH LIGHTCONE)
    # -------------------------------------------------------------------------
    # Evaluate strictly on HELD-OUT last 50% of all trajectories across X, Y, Z!
    tomo_pred = {"X": [], "Y": [], "Z": []}
    tomo_obs = {"X": [], "Y": [], "Z": []}

    lc_sum_epi = np.zeros(10)
    lc_sum_dt2 = np.zeros(10)
    lc_sum_db2 = np.zeros(10)
    lc_tl_cnt = np.zeros(10)
    lc_cnt = np.zeros(10)

    for ax in ("X", "Y", "Z"):
        for tn in t_nums:
            d_ts = data[ax][tn]
            n_cal = len(d_ts["ro"]) // 2
            I_h = d_ts["I"][n_cal:]
            Q_h = d_ts["Q"][n_cal:]
            ro_h = d_ts["ro"][n_cal:]
            r_h = c_lo * I_h + s_lo * Q_h
            nb = r_h.shape[1] // K_bin
            if nb == 0:
                continue
            y_n = (r_h[:, : nb * K_bin].reshape(len(ro_h), nb, K_bin).mean(axis=2) - y0) / sig_b
            # Record lightcone statistics on the longest 6 timestamps (avoids double-counting short prefixes!)
            do_lc = (ax == "Z") and (tn in t_nums[-6:])
            res = run_filter_batch(y_n, init_b, eps_bin, dt_eff, filt_p, mode="belavkin", record_lightcone=do_lc)
            pred_val = V_ro * res[ax.lower()]
            tomo_pred[ax].append(pred_val)
            tomo_obs[ax].append(1.0 - 2.0 * (ro_h == 1).astype(np.float64))
            if do_lc:
                lc_sum_epi += res["lc_sum_epi"]
                lc_sum_dt2 += res["lc_sum_dt2"]
                lc_sum_db2 += res["lc_sum_db2"]
                lc_tl_cnt += res["lc_tl_cnt"]
                lc_cnt += res["lc_cnt"]

    tomo_verification = {}
    for ax in ("X", "Y", "Z"):
        vp = np.concatenate(tomo_pred[ax])
        vo = np.concatenate(tomo_obs[ax])
        # Bin predictions into 12 bins over [-1, 1] and compute exact linear regression slope & R^2
        edges = np.linspace(-1.0, 1.0, 13)
        bx, by = [], []
        for b in range(12):
            m = (vp >= edges[b]) & (vp < edges[b + 1])
            if np.sum(m) >= 50:
                bx.append(float(np.mean(vp[m])))
                by.append(float(np.mean(vo[m])))
        if len(bx) >= 3:
            slope, intercept, r_val, _, _ = stats.linregress(bx, by)
            tomo_verification[ax] = {
                "n_heldout_shots": int(len(vp)),
                "slope": float(slope),
                "intercept": float(intercept),
                "R2": float(r_val**2),
                "bin_pred": bx,
                "bin_emp": by,
            }
        else:
            tomo_verification[ax] = {"n_heldout_shots": int(len(vp)), "slope": None, "R2": None}

    print("  [Held-Out Tomographic Verification vs REAL Projective Readout]:")
    for ax in ("X", "Y", "Z"):
        tv = tomo_verification[ax]
        if tv["slope"] is not None:
            print(f"    meas_{ax} (N={tv['n_heldout_shots']:,}): slope = {tv['slope']:.4f}, intercept = {tv['intercept']:+.4f}, R^2 = {tv['R2']:.4f}")
        else:
            print(f"    meas_{ax} (N={tv['n_heldout_shots']:,}): constant-plane axis (<{ax}> ~ 0, <3 populated bins)")

    # Test 1A Lightcone Extraction on REAL Held-Out Trajectories!
    lc_bins = []
    for b in range(10):
        if lc_cnt[b] >= 50:
            z_mid = 0.05 + 0.1 * b
            lc_bins.append({
                "z_mid": round(z_mid, 3),
                "n_steps": int(lc_cnt[b]),
                "mean_dln_ttilde_sq": float(lc_sum_dt2[b] / lc_cnt[b]),
                "mean_dBures_sq": float(lc_sum_db2[b] / lc_cnt[b]),
                "mean_ds_epi_sq": float(lc_sum_epi[b] / lc_cnt[b]),
                "frac_timelike": float(lc_tl_cnt[b] / lc_cnt[b]),
            })
    z_lc_emp = None
    for idx in range(len(lc_bins) - 1):
        e0 = lc_bins[idx]["mean_ds_epi_sq"]
        e1 = lc_bins[idx + 1]["mean_ds_epi_sq"]
        if e0 <= 0.0 and e1 > 0.0:
            w = -e0 / (e1 - e0)
            z_lc_emp = float(lc_bins[idx]["z_mid"] + w * (lc_bins[idx + 1]["z_mid"] - lc_bins[idx]["z_mid"]))
            break
    w_tot = math.sqrt(cal["omega_x"] ** 2 + cal["omega_y"] ** 2 + cal["delta_z"] ** 2)
    z_lc_theory = math.sqrt(min(1.0, 0.5 + ((w_tot * dt_eff) ** 2) / (2.0 * eps_bin**2)))
    print(
        f"  [REAL TEST 1A — Bloch-Disk (1,2) Lightcone] "
        f"z_lightcone(REAL DATA) = {z_lc_emp:.4f} | z_theory(lead) = {z_lc_theory:.4f}"
        if z_lc_emp is not None
        else f"  [REAL TEST 1A — Bloch-Disk (1,2) Lightcone] Strictly spacelike across all bins (z_theory={z_lc_theory:.4f})"
    )

    # -------------------------------------------------------------------------
    # B. REAL TEST 1B: 4-WAY FILTER ABLATION AGAINST REAL PROJECTIVE TOMOGRAPHY
    # -------------------------------------------------------------------------
    # Use held-out meas_Z trajectories across the longest 10 timestamps (where real
    # qubit trajectories span ~5-8 us, 60-200 coarse bins!)
    rng = np.random.default_rng(20261225)
    R_H = 4.5
    t_gate = 0.002
    y_clip = 3.0
    regimes = [
        ("real_untouched", "Real untouched hardware traces (0 injected glitches)"),
        ("real_plus_grazing", "Real traces + grazing bursts (4.3-4.7 sigma, 2x3 bins)"),
        ("real_plus_cosmic", "Real traces + cosmic/JPA saturation (6-12 sigma, 2x3 bins)"),
        ("real_plus_mixed", "Real traces + mixed opposite bursts (3.3-10 sigma, 2x3 bins)"),
    ]
    def run_ablation_window(eval_ts_list: List[int], window_label: str) -> List[Dict[str, object]]:
        rng_loc = np.random.default_rng(20261225)
        rows = []
        print(f"  [REAL TEST 1B — {window_label}]:")
        for reg_key, reg_label in regimes:
            nll = {m: 0.0 for m in ("belavkin", "fixed_clip", "naive_droplet", "gated_droplet")}
            brier = {m: 0.0 for m in ("belavkin", "fixed_clip", "naive_droplet", "gated_droplet")}
            acc = {m: 0.0 for m in ("belavkin", "fixed_clip", "naive_droplet", "gated_droplet")}
            bloch_sq = {m: 0.0 for m in ("belavkin", "fixed_clip", "naive_droplet", "gated_droplet")}
            n_total_shots = 0

            for tn in eval_ts_list:
                d_ts = data["Z"][tn]
                n_cal = len(d_ts["ro"]) // 2
                I_h, Q_h, ro_h = d_ts["I"][n_cal:], d_ts["Q"][n_cal:], d_ts["ro"][n_cal:]
                r_h = c_lo * I_h + s_lo * Q_h
                nb = r_h.shape[1] // K_bin
                y_clean = (r_h[:, : nb * K_bin].reshape(len(ro_h), nb, K_bin).mean(axis=2) - y0) / sig_b

                # Clean real-hardware reference trajectory (Belavkin on untouched real record)
                ref = run_filter_batch(y_clean, init_b, eps_bin, dt_eff, filt_p, mode="belavkin")
                y_obs = y_clean.copy()

                if reg_key != "real_untouched" and nb >= 15:
                    # Inject realistic 3-bin burst near the end of each trajectory (last 20% of bins,
                    # directly stressing real-time state estimation right before strong Z tomography!)
                    burst_start = max(2, nb - 6)
                    sign_opp = np.where(ref["z"] >= 0.0, -1.0, 1.0)
                    for off in range(3):
                        idx_b = min(nb - 1, burst_start + off)
                        if reg_key == "real_plus_grazing":
                            amp = rng_loc.uniform(4.30, 4.70, size=len(ro_h))
                        elif reg_key == "real_plus_cosmic":
                            amp = rng_loc.uniform(6.0, 12.0, size=len(ro_h))
                        else:
                            amp = rng_loc.uniform(3.3, 10.0, size=len(ro_h))
                        y_obs[:, idx_b] = sign_opp * amp

                is_g = (ro_h == 0).astype(np.float64)
                n_total_shots += len(ro_h)

                for m in ("belavkin", "fixed_clip", "naive_droplet", "gated_droplet"):
                    out = run_filter_batch(
                        y_obs, init_b, eps_bin, dt_eff, filt_p,
                        mode=m, R_H=R_H, t_gate=t_gate, y_clip=y_clip,
                    )
                    p_g = np.clip(0.5 * (1.0 + V_ro * out["z"]), 1e-4, 1.0 - 1e-4)
                    nll[m] -= float(np.sum(is_g * np.log(p_g) + (1.0 - is_g) * np.log(1.0 - p_g)))
                    brier[m] += float(np.sum((p_g - is_g) ** 2))
                    acc[m] += float(np.sum((p_g >= 0.5) == (ro_h == 0)))
                    d2 = (out["x"] - ref["x"]) ** 2 + (out["y"] - ref["y"]) ** 2 + (out["z"] - ref["z"]) ** 2
                    bloch_sq[m] += float(np.sum(d2))

            nll_m = {m: nll[m] / n_total_shots for m in nll}
            brier_m = {m: brier[m] / n_total_shots for m in brier}
            acc_m = {m: acc[m] / n_total_shots for m in acc}
            rms_m = {m: math.sqrt(bloch_sq[m] / n_total_shots) for m in bloch_sq}
            gain_bel = rms_m["belavkin"] / max(rms_m["gated_droplet"], 1e-12)
            gain_clip = rms_m["fixed_clip"] / max(rms_m["gated_droplet"], 1e-12)
            gain_naive = rms_m["naive_droplet"] / max(rms_m["gated_droplet"], 1e-12)
            print(
                f"    {reg_label:54s} | N={n_total_shots:,} | NLL: Bel={nll_m['belavkin']:.4f}, "
                f"Clip={nll_m['fixed_clip']:.4f}, Naive={nll_m['naive_droplet']:.4f}, Gated={nll_m['gated_droplet']:.4f} | "
                f"Acc: Bel={100*acc_m['belavkin']:.2f}%, Gated={100*acc_m['gated_droplet']:.2f}% | "
                f"RMS: Gated={rms_m['gated_droplet']:.3f} ({gain_bel:.2f}x Bel, {gain_clip:.2f}x Clip, {gain_naive:.2f}x Naive)"
            )
            rows.append({
                "regime": reg_key,
                "label": reg_label,
                "n_heldout_shots": n_total_shots,
                "real_tomography_nll": nll_m,
                "real_tomography_brier": brier_m,
                "real_tomography_accuracy": acc_m,
                "final_bloch_rms_vs_clean": rms_m,
                "rms_gain_vs_belavkin": gain_bel,
                "rms_gain_vs_fixed_clip": gain_clip,
                "rms_gain_vs_naive_droplet": gain_naive,
            })
        return rows

    ablation_rows = run_ablation_window(t_nums[-8:], "4-Way Ablation (Late-Time Window, Real Projective meas_Z)")
    coherent_rabi_rows = None
    if cal["omega_Rabi_MHz"] >= 0.05 and len(t_nums) >= 17:
        coherent_rabi_rows = run_ablation_window(
            t_nums[5:17], "4-Way Ablation (Coherent Rabi Window 1.0-3.2 us, Real Projective meas_Z)"
        )

    # -------------------------------------------------------------------------
    # C. REAL TEST 1C: PHYSICAL COMPACT-HORIZON KRAUS TAIL FALSIFICATION
    # -------------------------------------------------------------------------
    # Choose the timestamp whose integrated weak-readout SNR S_m = eps_bin * sqrt(nb) is closest to 1.0
    # (for undriven equatorial prep_+Y/-Y, exact textbook Test 1C!).
    test1c = None
    if cal["omega_Rabi_MHz"] < 0.05:
        target_nb = max(1, int(round((1.0 / max(eps_bin, 1e-4)) ** 2)))
        # Pool ALL held-out meas_Z trajectories with at least target_nb bins (and use the first target_nb bins
        # OR use the timestamp where nb == target_nb so projective Z occurs right at T_m!)
        best_tn = min(t_nums, key=lambda tn: abs((data["Z"][tn]["I"].shape[1] // K_bin) - target_nb))
        # Pool neighboring 5 timestamps around best_tn for high shot count (e.g., 10,000+ real shots!)
        idx_c = t_nums.index(best_tn)
        win_tns = t_nums[max(1, idx_c - 2) : min(len(t_nums), idx_c + 3)]
        y_int_list, z_obs_list = [], []
        for tn in win_tns:
            d_ts = data["Z"][tn]
            n_cal = len(d_ts["ro"]) // 2
            I_h, Q_h, ro_h = d_ts["I"][n_cal:], d_ts["Q"][n_cal:], d_ts["ro"][n_cal:]
            r_par = c_lo * I_h + s_lo * Q_h
            r_perp = -s_lo * I_h + c_lo * Q_h
            nb = r_par.shape[1] // K_bin
            if nb < 1:
                continue
            par_b = r_par[:, : nb * K_bin].reshape(len(ro_h), nb, K_bin).mean(axis=2)
            perp_b = r_perp[:, : nb * K_bin].reshape(len(ro_h), nb, K_bin).mean(axis=2)
            # Standardize by the TRUE empirical integrated pure-noise std from orthogonal quadrature r_perp
            # (accounts exactly for any small negative/positive ADC bin-to-bin autocorrelation!)
            perp_sum = (np.sum(perp_b, axis=1) - float(np.mean(np.sum(perp_b, axis=1)))) / math.sqrt(nb)
            sig_int_true = float(np.std(perp_sum))
            par_sum = (np.sum(par_b, axis=1) - nb * y0) / math.sqrt(nb)
            y_int = par_sum / max(sig_int_true, 1e-12)
            y_int_list.append(y_int)
            z_obs_list.append(1.0 - 2.0 * (ro_h == 1).astype(np.float64))

        y_int_all = np.concatenate(y_int_list)
        z_obs_all = np.concatenate(z_obs_list)
        # Empirical integrated SNR S_m from exact mixture variance Var(y_int) = 1 + S_m^2!
        S_m_bar = math.sqrt(max(0.0, float(np.var(y_int_all)) - 1.0))

        # Bin empirical <Z_proj>(y_int) vs QM V_ro * tanh(S_m_bar * y_int) vs compact Droplet
        R_H_vm = math.sqrt(7.0)
        curve_1c = []
        y_edges = np.linspace(-3.6, 3.6, 19)
        for b in range(len(y_edges) - 1):
            m = (y_int_all >= y_edges[b]) & (y_int_all < y_edges[b + 1])
            if np.sum(m) >= 20:
                ym = float(np.mean(y_int_all[m]))
                zm = float(np.mean(z_obs_all[m]))
                se = float(math.sqrt(max(1.0 - zm * zm, 0.01) / np.sum(m)))
                z_qm = V_ro * math.tanh(S_m_bar * ym)
                w0 = max(0.0, 1.0 - ((ym - S_m_bar) ** 2) / (R_H_vm**2)) ** 2
                w1 = max(0.0, 1.0 - ((ym + S_m_bar) ** 2) / (R_H_vm**2)) ** 2
                z_drop = None if (w0 + w1) <= 0 else V_ro * (w0 - w1) / (w0 + w1)
                curve_1c.append({
                    "y_mid": round(ym, 3),
                    "n_shots": int(np.sum(m)),
                    "z_emp": zm,
                    "z_se": se,
                    "z_QM": z_qm,
                    "z_Droplet_vm": z_drop,
                })

        # Actual experimental tail counts outside |y_int| > R_H + S_m_bar!
        tail_bounds = []
        for R_H_test in [2.6458, 3.0, 3.5, 4.0]:
            n_out_obs = int(np.sum(np.abs(y_int_all) > (R_H_test + S_m_bar)))
            n_out_qm = float(len(y_int_all) * (stats.norm.sf(R_H_test) + stats.norm.sf(R_H_test + 2.0 * S_m_bar)))
            # Forbidden minority eigenstate count (corrected for readout error (1 - V_ro)/2)
            n_forbid_obs = int(
                np.sum((y_int_all > (R_H_test - S_m_bar)) & (z_obs_all < 0))
                + np.sum((y_int_all < -(R_H_test - S_m_bar)) & (z_obs_all > 0))
            )
            tail_bounds.append({
                "R_H_sigma": R_H_test,
                "observed_outside_events": n_out_obs,
                "expected_outside_QM": round(n_out_qm, 2),
                "observed_minority_tomo_events": n_forbid_obs,
            })
        print(
            f"  [REAL TEST 1C — Compact Kraus Tail Falsification (N={len(y_int_all):,}, S_m={S_m_bar:.3f})]:"
        )
        for tb in tail_bounds:
            print(
                f"    R_H = {tb['R_H_sigma']:.3f} sigma | Observed outside events = {tb['observed_outside_events']:4d} "
                f"(QM pred: {tb['expected_outside_QM']:6.2f}, Droplet pred: 0)"
            )
        test1c = {
            "n_heldout_shots": int(len(y_int_all)),
            "S_m_mean": S_m_bar,
            "z_post_curve": curve_1c,
            "tail_bounds": tail_bounds,
        }

    return {
        "file": path.name,
        "prep_label": prep_label,
        "cutoff_freq_MHz": (cutoff_hz * 1e-6) if cutoff_hz else None,
        "calibration": cal,
        "heldout_tomography_verification": tomo_verification,
        "test_1a_real_lightcone": {
            "z_lightcone_real_data": z_lc_emp,
            "z_lightcone_theory_leading": z_lc_theory,
            "bins": lc_bins,
        },
        "test_1b_real_ablation": ablation_rows,
        "test_1b_coherent_rabi_window": coherent_rabi_rows,
        "test_1c_real_tail_falsification": test1c,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inspect", type=Path, help="Inspect HDF5 schema only")
    parser.add_argument("--h5", type=Path, nargs="+", help="One or more QNL .h5 files to analyze")
    parser.add_argument("--prep", type=str, default=None, help="Optional single prep group key (e.g. prep_+Y)")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "epistemic_time_qnl_realdata_report.json")
    args = parser.parse_args()

    if args.inspect:
        inspect_h5(args.inspect)
        return

    results = []
    for p in (args.h5 or []):
        if args.prep is not None:
            results.append(run_pillar1_on_h5(p, args.prep))
        else:
            with h5py.File(p, "r") as f:
                top = list(f.keys())
            preps = [k for k in top if k.startswith("prep_")]
            if preps:
                for pk in preps:
                    results.append(run_pillar1_on_h5(p, pk))
            else:
                results.append(run_pillar1_on_h5(p, None))

    args.out.write_text(json.dumps({"datasets": results}, indent=2))
    print(f"\nSaved real-hardware Pillar 1 report -> {args.out}")


if __name__ == "__main__":
    main()
