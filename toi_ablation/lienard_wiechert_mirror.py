#!/usr/bin/env python3
"""
Exact Classical Lienard-Wiechert Radiation Solver for Collinear E_z || B_z
Static Electrostatic Mirrors (Hardware-Free Stage 1 Calculation for v5.1)
=========================================================================

Responds directly to Section 3 and Concerns 2.1-2.7 of the second-round
referee report (antrefv5.pdf / antrefv5.md, Claude, 20 December 2026):

1. Computes the exact relativistic Lienard-Wiechert far-field spectrum
   (Jackson Eq. 14.65 in cancellation-free proper-time four-velocity form)
   decomposed into exact azimuthal angular-momentum harmonics m in {-1, 0, +1}:
     - m =  0 : axisymmetric linearly polarized longitudinal bremsstrahlung (a_z)
     - m = -1 : co-rotating cyclotron dipole emission (J_z matching gyration)
     - m = +1 : counter-rotating emission (Unruh / Rindler up-transition channel)
2. Replaces the Gaussian-window proxy of v5.0 with actual hard-edged and
   smooth-fringe electrostatic mirror predictions P_c(x) over laboratory
   frequency (above the R_ap = 20 cm TE_11 cutoff f_c = 0.439 GHz) and polar
   angle, for both 10 MV (25 MV/m, L = 40 cm) and 15 MV (30 MV/m, L = 50 cm)
   design points.
3. Quantifies:
   - Forward/backward 1/gamma_0 edge-radiation cones (Concern 2.4 & 2.7.1)
   - Conducting HV-electrode image-dipole interference (Concern 2.1)
   - Right-handed dilution when B_z extends outside the electrostatic gap (Concern 2.7.2)
   - Exact coherent bunch form factor, turnaround space-charge charge cap,
     radiated energy per shot, receiver thermal noise, SNR, and polarimeter /
     m=0 isolation requirements (Concerns 2.6 & 2.7.3)
   - Exact relativistic Frenet-Serret curvature/torsion perturbation (kappa_2/kappa_1)
     from finite cyclotron gyration and E_z-B_z misalignment (Concern 2.7.4)
   - Standard Tandem/Pelletron 1.5 MV/m length-scale audit (Concern 2.3).

Outputs JSON report to toi_ablation/lienard_wiechert_mirror_report.json.
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import concurrent.futures
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import integrate

# Exact SI constants (CODATA 2018/2022)
C_LIGHT = 2.99792458e8
E_CHG = 1.602176634e-19
M_E = 9.1093837015e-31
HBAR = 1.054571817e-34
EPS0 = 8.8541878128e-12
KB = 1.380649e-23
ALPHA = E_CHG**2 / (4.0 * math.pi * EPS0 * HBAR * C_LIGHT)
MC2_EV = M_E * C_LIGHT**2 / E_CHG
P11_PRIME = 1.8411837813406593  # First zero of J_1'(x) for cylindrical TE_11 cutoff


def design_point_params(V_MV: float, E_MVm: float, R_ap_m: float = 0.20, E_perp_eV: float = 10.0) -> Dict[str, float]:
    """Compute exact kinematic & electromagnetic scales for a static mirror design point."""
    V = V_MV * 1e6
    E = E_MVm * 1e6
    L_gap = V / E
    a = E_CHG * E / M_E
    c2_a = C_LIGHT**2 / a
    f_unit_GHz = a / (2.0 * math.pi * C_LIGHT) / 1e9
    gamma0 = 1.0 + V / MC2_EV
    eta0 = math.acosh(gamma0)
    d_eta = 2.0 * eta0
    eta_gauss = d_eta / 3.6428
    beta_perp = math.sqrt(2.0 * E_perp_eV * E_CHG / (M_E * C_LIGHT**2))
    f_TE11_GHz = C_LIGHT * P11_PRIME / (2.0 * math.pi * R_ap_m) / 1e9
    # At x = 2
    B_z_x2_mT = (2.0 * E / (2.0 * math.pi * C_LIGHT)) * 1e3
    nu_c_x2_GHz = (E_CHG * (B_z_x2_mT * 1e-3) / (2.0 * math.pi * M_E)) / 1e9
    lam_c_x2_cm = (C_LIGHT / (nu_c_x2_GHz * 1e9)) * 100.0
    return {
        "V_MV": V_MV,
        "E_MVm": E_MVm,
        "L_gap_cm": L_gap * 100.0,
        "c2_a_cm": c2_a * 100.0,
        "a_m_s2": a,
        "f_unit_GHz": f_unit_GHz,
        "gamma0": gamma0,
        "eta0": eta0,
        "Delta_eta": d_eta,
        "eta_gauss_proxy": eta_gauss,
        "R_ap_cm": R_ap_m * 100.0,
        "R_ap_over_c2a": R_ap_m / (c2_a),
        "L_gap_over_lam_c_x2": (L_gap * 100.0) / lam_c_x2_cm,
        "R_ap_over_lam_c_x2": (R_ap_m * 100.0) / lam_c_x2_cm,
        "B_z_x2_mT": B_z_x2_mT,
        "nu_c_x2_GHz": nu_c_x2_GHz,
        "lam_c_x2_cm": lam_c_x2_cm,
        "lab_band_x2_min_GHz": nu_c_x2_GHz * math.exp(-eta0),
        "lab_band_x2_max_GHz": nu_c_x2_GHz * math.exp(+eta0),
        "f_TE11_GHz": f_TE11_GHz,
        "E_perp_eV": E_perp_eV,
        "beta_perp": beta_perp,
    }


def build_trajectory(
    x: float,
    eta0: float,
    bp: float,
    mode: str = "hard",
    fringe_w: float = 0.25,
    L_drift_units: float = 0.0,
    b_sign: float = +1.0,
    n_tau: int = 8001,
) -> Dict[str, np.ndarray]:
    """
    Exact relativistic Lorentz trajectory in collinear E_z || B_z in dimensionless
    units c = 1, a_E = e E_z / (m c) = 1 (length = c^2/a, time = c/a, ang freq = a/c).

    Electron enters along -z from z_entry = gp*cosh(eta0), turns around at z_turn = gp,
    and exits along +z back to z_entry.
    b_sign = +1 gives clockwise gyration in xy (m = -1 co-rotating); b_sign = -1 flips B_z -> -B_z.
    """
    gp = 1.0 / math.sqrt(1.0 - bp**2)
    wc = b_sign * x / (2.0 * math.pi)
    wc_abs = abs(wc)

    if mode == "hard":
        tau_core = np.linspace(-eta0, eta0, n_tau)
        if L_drift_units > 0.0:
            dtau_d = L_drift_units / (gp * math.sinh(eta0))
            n_d = max(401, int(n_tau * dtau_d / (2.0 * eta0)) + 1)
            tau_pre = np.linspace(-eta0 - dtau_d, -eta0, n_d)[:-1]
            tau_post = np.linspace(eta0, eta0 + dtau_d, n_d)[1:]
            tau = np.concatenate([tau_pre, tau_core, tau_post])
        else:
            tau = tau_core

        in_gap = (tau >= -eta0) & (tau <= eta0)
        pre = tau < -eta0
        post = tau > eta0

        u0 = np.empty_like(tau)
        uz = np.empty_like(tau)
        du0 = np.zeros_like(tau)
        duz = np.zeros_like(tau)
        t = np.empty_like(tau)
        z = np.empty_like(tau)

        u0[in_gap] = gp * np.cosh(tau[in_gap])
        uz[in_gap] = gp * np.sinh(tau[in_gap])
        du0[in_gap] = gp * np.sinh(tau[in_gap])
        duz[in_gap] = gp * np.cosh(tau[in_gap])
        t[in_gap] = gp * np.sinh(tau[in_gap])
        z[in_gap] = gp * np.cosh(tau[in_gap])

        u0_e = gp * math.cosh(eta0)
        uz_e = gp * math.sinh(eta0)
        t_e = gp * math.sinh(eta0)
        z_e = gp * math.cosh(eta0)
        if np.any(pre):
            dt_p = tau[pre] + eta0
            u0[pre] = u0_e
            uz[pre] = -uz_e
            t[pre] = -t_e + u0_e * dt_p
            z[pre] = z_e - uz_e * dt_p
        if np.any(post):
            dt_p = tau[post] - eta0
            u0[post] = u0_e
            uz[post] = +uz_e
            t[post] = t_e + u0_e * dt_p
            z[post] = z_e + uz_e * dt_p

        ux = gp * bp * np.cos(wc * tau)
        uy = -gp * bp * np.sin(wc * tau)
        dux = -gp * bp * wc * np.sin(wc * tau)
        duy = -gp * bp * wc * np.cos(wc * tau)
        if wc_abs > 0.0:
            xp = (gp * bp / wc) * np.sin(wc * tau)
            yp = (gp * bp / wc) * np.cos(wc * tau)
        else:
            xp = gp * bp * tau
            yp = np.zeros_like(tau)
    elif mode == "smooth":
        T_max = eta0 + 6.5 * fringe_w
        if n_tau % 2 == 0:
            n_tau += 1
        tau = np.linspace(-T_max, T_max, n_tau)
        dtau = tau[1] - tau[0]
        f = 0.5 * (np.tanh((tau + eta0) / fringe_w) - np.tanh((tau - eta0) / fringe_w))
        mid = n_tau // 2
        chi = np.zeros_like(tau)
        chi[mid + 1 :] = np.cumsum(0.5 * (f[mid:-1] + f[mid + 1 :])) * dtau
        chi[:mid] = -chi[mid + 1 :][::-1]

        u0 = gp * np.cosh(chi)
        uz = gp * np.sinh(chi)
        ux = gp * bp * np.cos(wc * chi)
        uy = -gp * bp * np.sin(wc * chi)
        du0 = f * uz
        duz = f * u0
        dux = f * wc * uy
        duy = -f * wc * ux

        def sym_int(v: np.ndarray, v0: float = 0.0) -> np.ndarray:
            out = np.zeros_like(v)
            out[mid] = v0
            out[mid + 1 :] = v0 + np.cumsum(0.5 * (v[mid:-1] + v[mid + 1 :])) * dtau
            rev = np.cumsum(0.5 * (v[mid:0:-1] + v[mid - 1 :: -1])) * dtau
            out[:mid] = v0 - rev[::-1]
            return out

        t = sym_int(u0, 0.0)
        z = sym_int(uz, gp)
        xp = sym_int(ux, 0.0)
        yp = sym_int(uy, gp * bp / wc if wc_abs > 0 else 0.0)
    else:
        raise ValueError(f"Unknown mode: {mode}")

    # Non-uniform trapezoidal weights
    dt = np.diff(tau)
    wts = np.zeros_like(tau)
    wts[0] = 0.5 * dt[0]
    wts[-1] = 0.5 * dt[-1]
    wts[1:-1] = 0.5 * (dt[:-1] + dt[1:])

    return {
        "tau": tau,
        "wts": wts,
        "t": t,
        "xp": xp,
        "yp": yp,
        "z": z,
        "u0": u0,
        "ux": ux,
        "uy": uy,
        "uz": uz,
        "du0": du0,
        "dux": dux,
        "duy": duy,
        "duz": duz,
        "gp": np.array(gp),
        "bp": np.array(bp),
        "eta0": np.array(eta0),
    }


def _eval_source_angle(
    u0: np.ndarray,
    ux: np.ndarray,
    uy: np.ndarray,
    uz: np.ndarray,
    du0: np.ndarray,
    dux: np.ndarray,
    duy: np.ndarray,
    duz: np.ndarray,
    t: np.ndarray,
    xp: np.ndarray,
    yp: np.ndarray,
    z: np.ndarray,
    q_sign: float,
    st: float,
    ct: float,
    ph: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cancellation-free Jackson (14.65) integrand in proper time tau."""
    cp, sp = math.cos(ph), math.sin(ph)
    nx, ny, nz = st * cp, st * sp, ct
    etx, ety, etz = ct * cp, ct * sp, -st
    epx, epy = -sp, cp

    nz_uz = nz * uz
    u0_m_nzuz = np.where(
        nz_uz >= 0.0,
        (1.0 + ux * ux + uy * uy + (st * st) * (uz * uz)) / (u0 + nz_uz),
        u0 - nz_uz,
    )
    ku = u0_m_nzuz - (nx * ux + ny * uy)

    nx_du_x = ny * duz - nz * duy
    nx_du_y = nz * dux - nx * duz
    nx_du_z = nx * duy - ny * dux

    nx_u_x = ny * uz - nz * uy
    nx_u_y = nz * ux - nx * uz
    nx_u_z = nx * uy - ny * ux

    u_du_x = uy * duz - uz * duy
    u_du_y = uz * dux - ux * duz
    u_du_z = ux * duy - uy * dux

    vx = u0 * nx_du_x - nx_u_x * du0 - u_du_x
    vy = u0 * nx_du_y - nx_u_y * du0 - u_du_y
    vz = u0 * nx_du_z - nx_u_z * du0 - u_du_z

    cx = ny * vz - nz * vy
    cy = nz * vx - nx * vz
    cz = nx * vy - ny * vx

    inv_ku2 = q_sign / (ku * ku)
    ft = (etx * cx + ety * cy + etz * cz) * inv_ku2
    fp = (epx * cx + epy * cy) * inv_ku2
    ret_t = (t - nz * z) - (nx * xp + ny * yp)
    return ft, fp, ret_t


def compute_Am_at_theta(
    traj: Dict[str, np.ndarray],
    w_arr: np.ndarray,
    theta: float,
    include_image: bool = False,
    d_plate: float = 0.25,
    n_phi: int = 6,
) -> Dict[int, np.ndarray]:
    """
    Compute azimuthal Fourier-mode squared amplitudes |A_m(w, theta)|^2 for m in {-1, 0, +1}.
    By Parseval in phi:
        d^2 N_m / (d(ln w) d(cos theta)) = (alpha / (2*pi)) * |A_m(w, theta)|^2
        d^2 E_m / (d w     d(cos theta)) = (alpha * hbar / (2*pi)) * |A_m(w, theta)|^2
    Note: n_phi = 6 aliases m = +-1 only with m = +-5 (O((w*r_c)^4) < 1e-9).
    """
    wts = traj["wts"]
    u0, ux, uy, uz = traj["u0"], traj["ux"], traj["uy"], traj["uz"]
    du0, dux, duy, duz = traj["du0"], traj["dux"], traj["duy"], traj["duz"]
    t, xp, yp, z = traj["t"], traj["xp"], traj["yp"], traj["z"]
    z_plate = float(traj["gp"]) - d_plate

    st, ct = math.sin(theta), math.cos(theta)
    phis = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    At_all = np.zeros((n_phi, len(w_arr)), dtype=np.complex128)
    Ap_all = np.zeros((n_phi, len(w_arr)), dtype=np.complex128)

    for k, ph in enumerate(phis):
        ft, fp, ret_t = _eval_source_angle(
            u0, ux, uy, uz, du0, dux, duy, duz, t, xp, yp, z, +1.0, st, ct, ph
        )
        E_mat = np.exp(1j * np.outer(w_arr, ret_t))
        At = E_mat @ (ft * wts)
        Ap = E_mat @ (fp * wts)
        if include_image:
            ft_i, fp_i, ret_ti = _eval_source_angle(
                u0, ux, uy, -uz, du0, dux, duy, -duz, t, xp, yp, 2.0 * z_plate - z, -1.0, st, ct, ph
            )
            Ei_mat = np.exp(1j * np.outer(w_arr, ret_ti))
            At += Ei_mat @ (ft_i * wts)
            Ap += Ei_mat @ (fp_i * wts)
        At_all[k] = At
        Ap_all[k] = Ap

    out = {}
    for m in (-1, 0, +1):
        efac = np.exp(-1j * m * phis)[:, None]
        At_m = np.mean(At_all * efac, axis=0)
        Ap_m = np.mean(Ap_all * efac, axis=0)
        out[m] = np.abs(At_m) ** 2 + np.abs(Ap_m) ** 2
    return out


def build_theta_quadrature(th_min_deg: float, th_max_deg: float, n_per_panel: int = 8) -> Tuple[np.ndarray, np.ndarray]:
    """Composite Gauss-Legendre quadrature in cos(theta), finely paneled near 1/gamma edge cones."""
    candidates = [2.5, 8.0, 20.0, 50.0, 90.0, 130.0, 160.0, 172.0, 177.5]
    edges = [th_min_deg] + [e for e in candidates if th_min_deg < e < th_max_deg] + [th_max_deg]
    xi, wi = np.polynomial.legendre.leggauss(n_per_panel)
    th_nodes = []
    c_wts = []
    for a_deg, b_deg in zip(edges[:-1], edges[1:]):
        ca, cb = math.cos(math.radians(b_deg)), math.cos(math.radians(a_deg))  # ca < cb
        c_pts = 0.5 * (cb - ca) * xi + 0.5 * (cb + ca)
        w_pts = 0.5 * (cb - ca) * wi
        th_nodes.append(np.arccos(np.clip(c_pts, -1.0, 1.0)))
        c_wts.append(w_pts)
    return np.concatenate(th_nodes), np.concatenate(c_wts)


def integrate_band(
    traj: Dict[str, np.ndarray],
    w_min: float,
    w_max: float,
    n_w: int,
    th_min_deg: float,
    th_max_deg: float,
    n_per_panel: int = 8,
    include_image: bool = False,
    d_plate: float = 0.25,
    n_phi: int = 6,
    sigma_t_dimless: float = 0.0,
    sigma_r_dimless: float = 0.0,
) -> Dict[str, float]:
    """
    Integrate single-electron (and optional coherent bunch form-factor weighted)
    photon counts N_m and dimensionless energies E_m (in units of hbar * a_E / c).
    """
    lnw = np.linspace(math.log(w_min), math.log(w_max), n_w)
    w_arr = np.exp(lnw)
    dlnw = lnw[1] - lnw[0]
    w_wts = np.ones_like(lnw) * dlnw
    w_wts[0] *= 0.5
    w_wts[-1] *= 0.5

    th_arr, c_wt_arr = build_theta_quadrature(th_min_deg, th_max_deg, n_per_panel=n_per_panel)

    N_tot = {-1: 0.0, 0: 0.0, +1: 0.0}
    E_tot = {-1: 0.0, 0: 0.0, +1: 0.0}
    N_coh = {-1: 0.0, 0: 0.0, +1: 0.0}
    E_coh = {-1: 0.0, 0: 0.0, +1: 0.0}
    use_coh = (sigma_t_dimless > 0.0) or (sigma_r_dimless > 0.0)

    pref = ALPHA / (2.0 * math.pi)
    for theta, cwt in zip(th_arr, c_wt_arr):
        Am = compute_Am_at_theta(traj, w_arr, float(theta), include_image=include_image, d_plate=d_plate, n_phi=n_phi)
        if use_coh:
            st = math.sin(float(theta))
            F2 = np.exp(-(w_arr * sigma_t_dimless) ** 2 - (w_arr * sigma_r_dimless * st) ** 2)
        for m in (-1, 0, +1):
            Am2 = Am[m]
            N_tot[m] += pref * cwt * float(np.sum(Am2 * w_wts))
            E_tot[m] += pref * cwt * float(np.sum((w_arr * Am2) * w_wts))
            if use_coh:
                N_coh[m] += pref * cwt * float(np.sum((F2 * Am2) * w_wts))
                E_coh[m] += pref * cwt * float(np.sum((F2 * w_arr * Am2) * w_wts))

    pc_N = (N_tot[-1] - N_tot[+1]) / (N_tot[-1] + N_tot[+1])
    pc_E = (E_tot[-1] - E_tot[+1]) / (E_tot[-1] + E_tot[+1])
    res = {
        "N_co": N_tot[-1],
        "N_ctr": N_tot[+1],
        "N_m0": N_tot[0],
        "E_co_dimless": E_tot[-1],
        "E_ctr_dimless": E_tot[+1],
        "E_m0_dimless": E_tot[0],
        "Pc_N": pc_N,
        "Pc_E": pc_E,
    }
    if use_coh:
        res.update(
            {
                "N_co_coh": N_coh[-1],
                "N_ctr_coh": N_coh[+1],
                "E_co_coh_dimless": E_coh[-1],
                "E_ctr_coh_dimless": E_coh[+1],
                "Pc_N_coh": (N_coh[-1] - N_coh[+1]) / (N_coh[-1] + N_coh[+1]),
                "Pc_E_coh": (E_coh[-1] - E_coh[+1]) / (E_coh[-1] + E_coh[+1]),
            }
        )
    return res


def _worker_x_point(args: Tuple) -> Dict:
    """Worker for parallel evaluation of one (mirror, x) operating point."""
    label, V_MV, E_MVm, x, n_tau, n_w, n_per_panel = args
    p = design_point_params(V_MV, E_MVm)
    eta0 = p["eta0"]
    bp = p["beta_perp"]
    f_unit = p["f_unit_GHz"]
    # Lab band: [0.50 GHz, 15.0 GHz] (strictly above R_ap=20 cm TE_11 cutoff 0.439 GHz)
    w_lo = 0.50 / f_unit
    w_hi = 15.0 / f_unit

    traj = build_trajectory(x=x, eta0=eta0, bp=bp, mode="hard", n_tau=n_tau)
    full_4pi = integrate_band(traj, w_lo, w_hi, n_w, 0.1, 179.9, n_per_panel=n_per_panel, include_image=False)
    wide = integrate_band(traj, w_lo, w_hi, n_w, 15.0, 165.0, n_per_panel=n_per_panel, include_image=False)
    fwd_free = integrate_band(traj, w_lo, w_hi, n_w, 15.0, 85.0, n_per_panel=n_per_panel, include_image=False)
    d_plate_05cm = 0.5 / p["c2_a_cm"]
    fwd_plate_05 = integrate_band(
        traj, w_lo, w_hi, n_w, 15.0, 85.0, n_per_panel=n_per_panel, include_image=True, d_plate=d_plate_05cm
    )

    # Also compute Gaussian-window proxy (for direct side-by-side comparison)
    eta_g = p["eta_gauss_proxy"]
    pc_g_qed, pc_g_a1 = gaussian_proxy_pc(x, eta_g)

    B_z_mT = (x * (E_MVm * 1e6) / (2.0 * math.pi * C_LIGHT)) * 1e3
    nu_c_GHz = (E_CHG * (B_z_mT * 1e-3) / (2.0 * math.pi * M_E)) / 1e9
    lam_c_cm = (C_LIGHT / (nu_c_GHz * 1e9)) * 100.0
    return {
        "mirror": label,
        "x": x,
        "B_z_mT": B_z_mT,
        "nu_c_GHz": nu_c_GHz,
        "lam_c_cm": lam_c_cm,
        "L_gap_over_lam_c": p["L_gap_cm"] / lam_c_cm,
        "lab_min_GHz": nu_c_GHz * math.exp(-eta0),
        "lab_max_GHz": nu_c_GHz * math.exp(+eta0),
        "Pc_stationary_tanh": math.tanh(0.5 * x),
        "Pc_stationary_A1": (1.0 - max(0.0, 1.0 - 0.5 * x) ** 2) / (1.0 + max(0.0, 1.0 - 0.5 * x) ** 2),
        "Pc_gauss_proxy_QED": pc_g_qed,
        "Pc_gauss_proxy_A1": pc_g_a1,
        "LW_4pi": full_4pi,
        "LW_wide_15_165": wide,
        "LW_fwd_15_85_free": fwd_free,
        "LW_fwd_15_85_plate_05cm": fwd_plate_05,
    }


def gaussian_proxy_pc(x: float, eta_g: float) -> Tuple[float, float]:
    """Exact evaluation of the v4.1/v5.0 Gaussian-switching proxy (for honest comparison)."""
    def w_em(u: float) -> float:
        return abs(u) ** 3 * (1.0 + (2.0 * math.pi / u) ** 2)

    def n_qed(u: float) -> float:
        return 1.0 / math.expm1(u) if u < 500.0 else 0.0

    def n_drop(u: float) -> float:
        return ((2.0 - u) ** 2) / (u * (4.0 - u)) if (0.0 < u < 2.0) else 0.0

    def integ(func, a, b):
        val, _ = integrate.quad(func, a, b, epsabs=1e-12, epsrel=1e-10, limit=300)
        return val

    def rates(n_fn, u_max):
        # Down rate: int_{-inf}^{inf} W(u) (1 + n(u)) exp(-eta^2 (u-x)^2 / (4 pi^2)) du
        # Using u > 0 for emission (1+n) and u < 0 -> v = -u > 0 for absorption n(v)
        g_pos = lambda u: w_em(u) * (1.0 + n_fn(u)) * math.exp(-((eta_g * (u - x)) ** 2) / (4.0 * math.pi**2))
        g_neg = lambda v: w_em(v) * n_fn(v) * math.exp(-((eta_g * (v + x)) ** 2) / (4.0 * math.pi**2))
        # Up rate: swap x -> -x
        u_pos = lambda u: w_em(u) * (1.0 + n_fn(u)) * math.exp(-((eta_g * (u + x)) ** 2) / (4.0 * math.pi**2))
        u_neg = lambda v: w_em(v) * n_fn(v) * math.exp(-((eta_g * (v - x)) ** 2) / (4.0 * math.pi**2))

        lo = 1e-6
        hi = max(x + 25.0 * (2.0 * math.pi / eta_g), 40.0)
        if u_max is None:
            G_dn = integ(g_pos, lo, hi) + integ(g_neg, lo, hi)
            G_up = integ(u_pos, lo, hi) + integ(u_neg, lo, hi)
        else:
            # For n_drop, 1 + n_drop splits cleanly at u = 2
            g_pos_1 = lambda u: w_em(u) * math.exp(-((eta_g * (u - x)) ** 2) / (4.0 * math.pi**2))
            u_pos_1 = lambda u: w_em(u) * math.exp(-((eta_g * (u + x)) ** 2) / (4.0 * math.pi**2))
            g_pos_n = lambda u: w_em(u) * n_fn(u) * math.exp(-((eta_g * (u - x)) ** 2) / (4.0 * math.pi**2))
            u_pos_n = lambda u: w_em(u) * n_fn(u) * math.exp(-((eta_g * (u + x)) ** 2) / (4.0 * math.pi**2))
            G_dn = integ(g_pos_1, lo, hi) + integ(g_pos_n, lo, u_max) + integ(g_neg, lo, u_max)
            G_up = integ(u_pos_1, lo, hi) + integ(u_pos_n, lo, u_max) + integ(u_neg, lo, u_max)
        return (G_dn - G_up) / (G_dn + G_up)

    return rates(n_qed, None), rates(n_drop, 2.0)


def frenet_serret_exact(E_MVm: float, x: float, E_perp_eV: float, tilt_deg: float = 0.0) -> Dict[str, float]:
    """
    Exact relativistic Frenet-Serret curvature kappa_1, torsion kappa_2, and Letaw invariant
    I_FS = kappa_1^2 - kappa_2^2 at the turning point (v_z = 0, v_x = beta_perp)
    for constant E = (0, 0, E_z) and B = B_0 (sin(tilt), 0, cos(tilt)).
    """
    E = E_MVm * 1e6
    B = x * E / (2.0 * math.pi * C_LIGHT)
    aE = E_CHG * E / (M_E * C_LIGHT**2)  # 1/m
    aB = E_CHG * B / (M_E * C_LIGHT)     # 1/m
    bp = math.sqrt(2.0 * E_perp_eV * E_CHG / (M_E * C_LIGHT**2))
    gp = 1.0 / math.sqrt(1.0 - bp**2)
    th = math.radians(tilt_deg)
    Bx, Bz = aB * math.sin(th), aB * math.cos(th)

    # Lorentz force operator F^mu_nu in (+, -, -, -) acting on u = (u0, ux, uy, uz):
    # du0/ds = aE * uz
    # dux/ds = Bz * uy
    # duy/ds = -Bz * ux + Bx * uz
    # duz/ds = aE * u0 - Bx * uy
    def F_op(v: np.ndarray) -> np.ndarray:
        return np.array([aE * v[3], Bz * v[2], -Bz * v[1] + Bx * v[3], aE * v[0] - Bx * v[2]])

    def mink_dot(a: np.ndarray, b: np.ndarray) -> float:
        return float(a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3])

    u = np.array([gp, gp * bp, 0.0, 0.0])
    a1 = F_op(u)
    a2 = F_op(a1)
    a3 = F_op(a2)
    k1_sq = -mink_dot(a1, a1)
    k1 = math.sqrt(max(0.0, k1_sq))
    # Frenet-Serret: e1 = a1 / k1; de1/ds = (a2 / k1) - (dk1/ds / k1) e1
    dk1_ds = -mink_dot(a1, a2) / k1
    e1 = a1 / k1
    de1_ds = a2 / k1 - (dk1_ds / k1) * e1
    # de1/ds = k1 * u + k2 * e2  =>  k2^2 = -(de1_ds - k1*u)^2
    perp2 = de1_ds - k1 * u
    k2_sq = max(0.0, -mink_dot(perp2, perp2))
    k2 = math.sqrt(k2_sq)
    # Third curvature kappa_3 (exact for constant F^mu_nu when dk1/ds = dk2/ds = 0; general local formula at tilt=0)
    if k2 > 1e-15:
        perp3 = (a3 / k1 - k1 * a1) / k2 + k2 * e1 if abs(dk1_ds) < 1e-12 else np.zeros(4)
        k3_sq = max(0.0, -mink_dot(perp3, perp3)) if abs(dk1_ds) < 1e-12 else float("nan")
        k3 = math.sqrt(k3_sq) if not math.isnan(k3_sq) else float("nan")
    else:
        k3_sq, k3 = 0.0, 0.0
    I_FS = k1_sq - k2_sq
    I_FS_4d = k1_sq - k2_sq - (k3_sq if not math.isnan(k3_sq) else 0.0)
    return {
        "x": x,
        "E_perp_eV": E_perp_eV,
        "tilt_deg": tilt_deg,
        "kappa1_over_aE": k1 / aE,
        "kappa2_over_kappa1": k2 / k1,
        "kappa3_over_kappa1": (k3 / k1) if not math.isnan(k3) else None,
        "I_FS_over_aE2": I_FS / (aE**2),
        "I_FS_4d_over_aE2": (I_FS_4d / (aE**2)) if not math.isnan(k3) else None,
    }


def run_self_validation() -> Dict[str, object]:
    """Run strict mathematical & physical self-validation checks on the solver."""
    checks = {}

    # 1. Exact Larmor SI normalization on pure nonrelativistic circular orbit (10 cycles)
    bp = 0.01
    gp = 1.0 / math.sqrt(1.0 - bp**2)
    T_half = 10.0 * math.pi
    tau = np.linspace(-T_half, T_half, 6001)
    dt = np.diff(tau)
    wts = np.zeros_like(tau)
    wts[0] = 0.5 * dt[0]
    wts[-1] = 0.5 * dt[-1]
    wts[1:-1] = 0.5 * (dt[:-1] + dt[1:])
    traj_larmor = {
        "tau": tau,
        "wts": wts,
        "t": gp * tau,
        "xp": gp * bp * np.sin(tau),
        "yp": gp * bp * np.cos(tau),
        "z": np.zeros_like(tau),
        "u0": np.full_like(tau, gp),
        "ux": gp * bp * np.cos(tau),
        "uy": -gp * bp * np.sin(tau),
        "uz": np.zeros_like(tau),
        "du0": np.zeros_like(tau),
        "dux": -gp * bp * np.sin(tau),
        "duy": -gp * bp * np.cos(tau),
        "duz": np.zeros_like(tau),
        "gp": np.array(gp),
        "bp": np.array(bp),
        "eta0": np.array(0.0),
    }
    res_l = integrate_band(traj_larmor, 0.2, 3.0, 260, 0.1, 179.9, n_per_panel=6, n_phi=4)
    N_exact = (2.0 / 3.0) * ALPHA * (bp**2) * (2.0 * T_half)
    rel_err_larmor = abs(res_l["N_co"] - N_exact) / N_exact
    checks["larmor_si_normalization"] = {
        "N_computed": float(res_l["N_co"]),
        "N_exact_Larmor": float(N_exact),
        "rel_error": float(rel_err_larmor),
        "passed": bool(rel_err_larmor < 0.01),
    }
    assert checks["larmor_si_normalization"]["passed"], f"Larmor check failed: {rel_err_larmor}"

    # 2. Exact Unruh-Maxwell stationary limit on long smooth hyperbola (eta0 = 8.0, theta = 90 deg)
    traj_long = build_trajectory(x=2.0, eta0=8.0, bp=1e-3, mode="smooth", fringe_w=0.6, n_tau=16001)
    Am_90 = compute_Am_at_theta(traj_long, np.array([1.0, 2.0]), math.pi / 2.0, n_phi=6)
    pc_90 = float((Am_90[-1][0] - Am_90[+1][0]) / (Am_90[-1][0] + Am_90[+1][0]))
    err_unruh = abs(pc_90 - math.tanh(1.0))
    checks["stationary_unruh_maxwell_tanh"] = {
        "Pc_computed": float(pc_90),
        "Pc_exact_tanh1": float(math.tanh(1.0)),
        "abs_error": float(err_unruh),
        "passed": bool(err_unruh < 5e-4),
    }
    assert checks["stationary_unruh_maxwell_tanh"]["passed"], f"Unruh-Maxwell check failed: {err_unruh}"

    # 3. Exact B_z -> -B_z helicity sign reversal
    tr_pos = build_trajectory(x=2.0, eta0=3.716, bp=0.00626, mode="hard", b_sign=+1.0, n_tau=4001)
    tr_neg = build_trajectory(x=2.0, eta0=3.716, bp=0.00626, mode="hard", b_sign=-1.0, n_tau=4001)
    Am_p = compute_Am_at_theta(tr_pos, np.array([1.0]), math.radians(45.0), n_phi=6)
    Am_n = compute_Am_at_theta(tr_neg, np.array([1.0]), math.radians(45.0), n_phi=6)
    pc_p = float((Am_p[-1][0] - Am_p[+1][0]) / (Am_p[-1][0] + Am_p[+1][0]))
    pc_n = float((Am_n[-1][0] - Am_n[+1][0]) / (Am_n[-1][0] + Am_n[+1][0]))
    err_flip = abs(pc_p + pc_n)
    checks["B_sign_reversal"] = {
        "Pc_posB": float(pc_p),
        "Pc_negB": float(pc_n),
        "sum_error": float(err_flip),
        "passed": bool(err_flip < 1e-12),
    }
    assert checks["B_sign_reversal"]["passed"]

    # 4. Exact n_phi = 6 vs n_phi = 12 and n_tau = 8001 vs 16001 convergence
    Am_6 = compute_Am_at_theta(tr_pos, np.array([1.0, 5.0]), math.radians(30.0), n_phi=6)
    Am_12 = compute_Am_at_theta(tr_pos, np.array([1.0, 5.0]), math.radians(30.0), n_phi=12)
    phi_diff = float(np.max(np.abs(Am_6[-1] - Am_12[-1]) / Am_12[-1]))
    tr_8k = build_trajectory(x=2.0, eta0=3.716, bp=0.00626, mode="hard", n_tau=8001)
    tr_16k = build_trajectory(x=2.0, eta0=3.716, bp=0.00626, mode="hard", n_tau=16001)
    Am_8k = compute_Am_at_theta(tr_8k, np.array([0.3, 1.0, 5.0]), math.radians(30.0), n_phi=6)
    Am_16k = compute_Am_at_theta(tr_16k, np.array([0.3, 1.0, 5.0]), math.radians(30.0), n_phi=6)
    tau_diff = float(np.max(np.abs(Am_8k[-1] - Am_16k[-1]) / Am_16k[-1]))
    checks["quadrature_convergence"] = {
        "n_phi_6_vs_12_rel_diff": float(phi_diff),
        "n_tau_8k_vs_16k_rel_diff": float(tau_diff),
        "passed": bool((phi_diff < 1e-8) and (tau_diff < 5e-4)),
    }
    assert checks["quadrature_convergence"]["passed"], f"Convergence failed: {phi_diff}, {tau_diff}"

    # 5. Exact conducting-plate tangential-field boundary condition at z = z_plate (theta = pi/2)
    # On the plane z = z_plate, real + image charge must satisfy E_phi = 0 identically (parallel to plane)!
    # Check at theta = pi/2 (grazing the plane z = z_plate): E_phi = fp must cancel to machine precision!
    z_pl = float(tr_pos["gp"]) - 0.25
    ft_r, fp_r, rt_r = _eval_source_angle(
        tr_pos["u0"], tr_pos["ux"], tr_pos["uy"], tr_pos["uz"],
        tr_pos["du0"], tr_pos["dux"], tr_pos["duy"], tr_pos["duz"],
        tr_pos["t"], tr_pos["xp"], tr_pos["yp"], tr_pos["z"], +1.0, 1.0, 0.0, 0.37
    )
    ft_i, fp_i, rt_i = _eval_source_angle(
        tr_pos["u0"], tr_pos["ux"], tr_pos["uy"], -tr_pos["uz"],
        tr_pos["du0"], tr_pos["dux"], tr_pos["duy"], -tr_pos["duz"],
        tr_pos["t"], tr_pos["xp"], tr_pos["yp"], 2.0 * z_pl - tr_pos["z"], -1.0, 1.0, 0.0, 0.37
    )
    bc_fp_err = float(np.max(np.abs(fp_r + fp_i)) / np.max(np.abs(fp_r)))
    bc_rt_err = float(np.max(np.abs(rt_r - rt_i)))
    checks["conducting_plate_image_BC"] = {
        "tangential_E_phi_cancel_err": float(bc_fp_err),
        "retarded_time_match_err": float(bc_rt_err),
        "passed": bool((bc_fp_err < 1e-13) and (bc_rt_err < 1e-13)),
    }
    assert checks["conducting_plate_image_BC"]["passed"]

    return checks


def _worker_sys_job(args: Tuple) -> Tuple[str, Dict[str, float]]:
    """Parallel worker for Section [5/6] systematics integrations."""
    tag, mode, fringe_w, L_drift_u, th_lo, th_hi, include_image, d_plate, eta0, bp, w_lo, w_hi = args
    tr = build_trajectory(x=2.0, eta0=eta0, bp=bp, mode=mode, fringe_w=fringe_w, L_drift_units=L_drift_u, n_tau=8001)
    res = integrate_band(tr, w_lo, w_hi, 70, th_lo, th_hi, n_per_panel=6, include_image=include_image, d_plate=d_plate)
    return tag, res


def main() -> None:
    t0 = time.time()
    print("=== [1/6] Running self-validation checks ===")
    checks = run_self_validation()
    for name, info in checks.items():
        print(f"  PASS {name}: {info}")

    print("\n=== [2/6] Computing mirror design points & realistic Tandem comparison ===")
    p10 = design_point_params(10.0, 25.0)
    p15 = design_point_params(15.0, 30.0)
    p_tandem = design_point_params(10.0, 1.5)
    print(f"  10 MV (25 MV/m): L={p10['L_gap_cm']:.1f} cm, c^2/a={p10['c2_a_cm']:.2f} cm, lam_c(x=2)={p10['lam_c_x2_cm']:.1f} cm, lab={p10['lab_band_x2_min_GHz']:.3f}-{p10['lab_band_x2_max_GHz']:.1f} GHz, TE11={p10['f_TE11_GHz']:.3f} GHz")
    print(f"  15 MV (30 MV/m): L={p15['L_gap_cm']:.1f} cm, c^2/a={p15['c2_a_cm']:.2f} cm, lam_c(x=2)={p15['lam_c_x2_cm']:.1f} cm, lab={p15['lab_band_x2_min_GHz']:.3f}-{p15['lab_band_x2_max_GHz']:.1f} GHz")
    print(f"  10 MV Tandem (1.5 MV/m): L={p_tandem['L_gap_cm']:.0f} cm, c^2/a={p_tandem['c2_a_cm']:.1f} cm, lam_c(x=2)={p_tandem['lam_c_x2_cm']:.0f} cm (boundary-dominated)")

    print("\n=== [3/6] Parallel x-sweep (exact Lienard-Wiechert for 10 MV & 15 MV mirrors) ===")
    x_grid = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]
    jobs = []
    for label, V_MV, E_MVm in [("10MV", 10.0, 25.0), ("15MV", 15.0, 30.0)]:
        for x in x_grid:
            jobs.append((label, V_MV, E_MVm, x, 8001, 70, 6))

    with concurrent.futures.ProcessPoolExecutor(max_workers=min(14, os.cpu_count() or 4)) as ex:
        sweep_results = list(ex.map(_worker_x_point, jobs))

    for row in sweep_results:
        if row["mirror"] == "10MV":
            print(
                f"  10MV x={row['x']:.1f} (B={row['B_z_mT']:5.2f}mT, lam_c={row['lam_c_cm']:5.1f}cm): "
                f"tanh={row['Pc_stationary_tanh']:.4f} | G-proxy={row['Pc_gauss_proxy_QED']:.4f} | "
                f"LW-4pi={row['LW_4pi']['Pc_N']:.4f} | LW-wide={row['LW_wide_15_165']['Pc_N']:.4f} | "
                f"LW-plate(0.5cm)={row['LW_fwd_15_85_plate_05cm']['Pc_N']:.4f}"
            )
    for row in sweep_results:
        if row["mirror"] == "15MV":
            print(
                f"  15MV x={row['x']:.1f} (B={row['B_z_mT']:5.2f}mT, lam_c={row['lam_c_cm']:5.1f}cm): "
                f"tanh={row['Pc_stationary_tanh']:.4f} | G-proxy={row['Pc_gauss_proxy_QED']:.4f} | "
                f"LW-4pi={row['LW_4pi']['Pc_N']:.4f} | LW-wide={row['LW_wide_15_165']['Pc_N']:.4f} | "
                f"LW-plate(0.5cm)={row['LW_fwd_15_85_plate_05cm']['Pc_N']:.4f}"
            )

    print("\n=== [4/6] Angular & Lab-Frequency Maps at 10 MV, x = 2.0 (Free vs. Conducting Plate) ===")
    traj_10_x2 = build_trajectory(x=2.0, eta0=p10["eta0"], bp=p10["beta_perp"], mode="hard", n_tau=10001)
    f_unit = p10["f_unit_GHz"]
    d_plate_05 = 0.5 / p10["c2_a_cm"]
    d_plate_10 = 10.0 / p10["c2_a_cm"]
    d_plate_20 = 20.0 / p10["c2_a_cm"]

    # Angular map integrated over f in [0.5, 15.0] GHz
    w_map = np.exp(np.linspace(math.log(0.50 / f_unit), math.log(15.0 / f_unit), 80))
    dlnw = math.log(15.0 / 0.50) / (len(w_map) - 1)
    w_wts = np.ones_like(w_map) * dlnw
    w_wts[0] *= 0.5
    w_wts[-1] *= 0.5

    theta_profile_deg = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 15.0, 20.0, 30.0, 45.0, 60.0, 75.0, 85.0, 90.0]
    angular_profile = []
    for th_deg in theta_profile_deg:
        th = math.radians(th_deg)
        Am_f = compute_Am_at_theta(traj_10_x2, w_map, th, include_image=False, n_phi=6)
        n_co = (ALPHA / (2.0 * math.pi)) * float(np.sum(Am_f[-1] * w_wts))
        n_ctr = (ALPHA / (2.0 * math.pi)) * float(np.sum(Am_f[+1] * w_wts))
        n_m0 = (ALPHA / (2.0 * math.pi)) * float(np.sum(Am_f[0] * w_wts))
        pc_f = (n_co - n_ctr) / (n_co + n_ctr)
        pc_p05 = None
        if th_deg < 89.0:
            Am_p = compute_Am_at_theta(traj_10_x2, w_map, th, include_image=True, d_plate=d_plate_05, n_phi=6)
            nco_p = (ALPHA / (2.0 * math.pi)) * float(np.sum(Am_p[-1] * w_wts))
            nctr_p = (ALPHA / (2.0 * math.pi)) * float(np.sum(Am_p[+1] * w_wts))
            pc_p05 = (nco_p - nctr_p) / (nco_p + nctr_p)
        angular_profile.append(
            {
                "theta_deg": th_deg,
                "dN_co_dcosth": n_co,
                "dN_ctr_dcosth": n_ctr,
                "dN_m0_dcosth": n_m0,
                "Pc_free": pc_f,
                "Pc_plate_05cm": pc_p05,
            }
        )
        print(f"  theta={th_deg:5.1f} deg: Pc_free={pc_f:+.4f}, Pc_plate(0.5cm)={pc_p05 if pc_p05 is not None else float('nan'):+.4f}, dN_co={n_co:.2e}, m0/co={n_m0/n_co:.1e}")

    # Lab-frequency spectrum at theta = 30 deg & 45 deg (Free vs Plate d=0.5 cm) across 0.1..35 GHz
    f_spec_GHz = np.array([0.15, 0.25, 0.40, 0.50, 0.743, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
    w_spec = f_spec_GHz / f_unit
    Am_30_f = compute_Am_at_theta(traj_10_x2, w_spec, math.radians(30.0), include_image=False, n_phi=6)
    Am_30_p = compute_Am_at_theta(traj_10_x2, w_spec, math.radians(30.0), include_image=True, d_plate=d_plate_05, n_phi=6)
    freq_profile = []
    for i, f_ghz in enumerate(f_spec_GHz):
        pc_f = float((Am_30_f[-1][i] - Am_30_f[+1][i]) / (Am_30_f[-1][i] + Am_30_f[+1][i]))
        pc_p = float((Am_30_p[-1][i] - Am_30_p[+1][i]) / (Am_30_p[-1][i] + Am_30_p[+1][i]))
        prat = float((Am_30_p[-1][i] + Am_30_p[+1][i]) / (Am_30_f[-1][i] + Am_30_f[+1][i]))
        freq_profile.append(
            {
                "f_GHz": float(f_ghz),
                "above_TE11": bool(f_ghz >= p10["f_TE11_GHz"]),
                "Pc_free_30deg": pc_f,
                "Pc_plate_05cm_30deg": pc_p,
                "power_ratio_plate_over_free": prat,
            }
        )
    print("  Freq profile at theta=30 deg (Free vs Plate d=0.5cm):")
    for row in freq_profile:
        print(f"    f={row['f_GHz']:5.2f} GHz (TE11={'OK' if row['above_TE11'] else 'NO'}): Pc_free={row['Pc_free_30deg']:+.4f}, Pc_plate={row['Pc_plate_05cm_30deg']:+.4f}, P_ratio={row['power_ratio_plate_over_free']:.2f}")

    print("\n=== [5/6] Quantifying Systematics: Fringe Smoothness, Plate Distance, B_z Drift Dilution, & Frenet-Serret ===")
    w_lo = 0.50 / f_unit
    w_hi = 15.0 / f_unit
    eta0_10 = p10["eta0"]
    bp_10 = p10["beta_perp"]
    c2a_10 = p10["c2_a_cm"]

    sys_jobs = [
        ("edge:hard_4pi", "hard", 0.25, 0.0, 0.1, 179.9, False, 0.25, eta0_10, bp_10, w_lo, w_hi),
        ("edge:smooth_4pi", "smooth", 0.25, 0.0, 0.1, 179.9, False, 0.25, eta0_10, bp_10, w_lo, w_hi),
        ("edge:hard_fwd_cone_0_10deg", "hard", 0.25, 0.0, 0.1, 10.0, False, 0.25, eta0_10, bp_10, w_lo, w_hi),
        ("edge:hard_wide_15_165deg", "hard", 0.25, 0.0, 15.0, 165.0, False, 0.25, eta0_10, bp_10, w_lo, w_hi),
        ("edge:smooth_wide_15_165deg", "smooth", 0.25, 0.0, 15.0, 165.0, False, 0.25, eta0_10, bp_10, w_lo, w_hi),
        ("plate:free_ref", "hard", 0.25, 0.0, 15.0, 85.0, False, 0.25, eta0_10, bp_10, w_lo, w_hi),
    ]
    for d_cm in [0.5, 2.0, 5.0, 10.0, 20.0]:
        sys_jobs.append((f"plate:d_{d_cm}cm", "hard", 0.25, 0.0, 15.0, 85.0, True, d_cm / c2a_10, eta0_10, bp_10, w_lo, w_hi))
    for L_d_cm in [0.0, 5.0, 15.0, 40.0, 100.0]:
        sys_jobs.append((f"drift4pi:L_drift_{int(L_d_cm)}cm", "hard", 0.25, L_d_cm / c2a_10, 0.1, 179.9, False, 0.25, eta0_10, bp_10, w_lo, w_hi))
        sys_jobs.append((f"driftwide:L_drift_{int(L_d_cm)}cm", "hard", 0.25, L_d_cm / c2a_10, 15.0, 165.0, False, 0.25, eta0_10, bp_10, w_lo, w_hi))

    with concurrent.futures.ProcessPoolExecutor(max_workers=min(16, os.cpu_count() or 4)) as ex:
        sys_res_dict = dict(ex.map(_worker_sys_job, sys_jobs))

    sys_edge = {k.split(":", 1)[1]: v for k, v in sys_res_dict.items() if k.startswith("edge:")}
    sys_plate = {k.split(":", 1)[1]: v for k, v in sys_res_dict.items() if k.startswith("plate:")}
    sys_drift = {}
    for L_d_cm in [0.0, 5.0, 15.0, 40.0, 100.0]:
        lbl = f"L_drift_{int(L_d_cm)}cm"
        sys_drift[lbl] = {"4pi": sys_res_dict[f"drift4pi:{lbl}"], "wide_15_165": sys_res_dict[f"driftwide:{lbl}"]}

    for k, v in sys_plate.items():
        print(f"  Plate {k:10s} [15..85 deg]: Pc(N)={v['Pc_N']:+.4f}, Pc(E)={v['Pc_E']:+.4f}, N_co={v['N_co']:.3e}")
    for L_d_cm in [0.0, 5.0, 15.0, 40.0, 100.0]:
        lbl = f"L_drift_{int(L_d_cm)}cm"
        r4 = sys_drift[lbl]["4pi"]
        rw = sys_drift[lbl]["wide_15_165"]
        print(f"  B_z drift L={L_d_cm:5.1f} cm/side: Pc(4pi)={r4['Pc_N']:+.4f}, Pc(wide)={rw['Pc_N']:+.4f}, N_co(4pi)={r4['N_co']:.3e}")

    fs_table = [
        frenet_serret_exact(25.0, 2.0, 10.0, 0.0),
        frenet_serret_exact(25.0, 4.0, 10.0, 0.0),
        frenet_serret_exact(25.0, 2.0, 10.0, 0.5),
        frenet_serret_exact(25.0, 2.0, 10.0, 2.0),
        frenet_serret_exact(25.0, 2.0, 100.0, 0.0),
    ]
    for fs in fs_table:
        print(f"  FS (x={fs['x']:.1f}, E_perp={fs['E_perp_eV']:5.1f} eV, tilt={fs['tilt_deg']:3.1f} deg): kappa2/kappa1={fs['kappa2_over_kappa1']:.5f}, I_FS/aE^2={fs['I_FS_over_aE2']:.6f}")

    print("\n=== [6/6] Exact Coherent Bunch Signal & Space-Charge Budget (10 MV, x=2.0, Wide [15..165 deg], 0.5-15 GHz) ===")
    tau_unit = C_LIGHT / p10["a_m_s2"]  # 68.18 ps
    len_unit = p10["c2_a_cm"] * 1e-2    # 2.044 cm
    E_unit_J = HBAR * p10["a_m_s2"] / C_LIGHT  # hbar * a / c
    E_z_SI = 25e6
    eta_det = 0.10
    T_sys = 100.0
    BT_modes = 10.0  # e.g., B = 5 GHz, gate T = 2 ns
    E_noise_J = KB * T_sys * BT_modes

    # Compute the (theta, w) spectrum ONCE on [15..165 deg], then integrate all 4 bunch profiles instantly!
    lnw_b = np.linspace(math.log(w_lo), math.log(w_hi), 70)
    w_b = np.exp(lnw_b)
    dlnw_b = lnw_b[1] - lnw_b[0]
    w_wts_b = np.ones_like(lnw_b) * dlnw_b
    w_wts_b[0] *= 0.5
    w_wts_b[-1] *= 0.5
    th_b, cwt_b = build_theta_quadrature(15.0, 165.0, n_per_panel=6)
    Am_grid_co = np.zeros((len(th_b), len(w_b)))
    Am_grid_ctr = np.zeros((len(th_b), len(w_b)))
    for it, th in enumerate(th_b):
        Am_t = compute_Am_at_theta(traj_10_x2, w_b, float(th), include_image=False, n_phi=6)
        Am_grid_co[it] = Am_t[-1]
        Am_grid_ctr[it] = Am_t[+1]

    pref = ALPHA / (2.0 * math.pi)
    N_co_1e = float(pref * np.sum(cwt_b[:, None] * Am_grid_co * w_wts_b[None, :]))
    N_ctr_1e = float(pref * np.sum(cwt_b[:, None] * Am_grid_ctr * w_wts_b[None, :]))
    E_co_1e_J = float(pref * np.sum(cwt_b[:, None] * (w_b[None, :] * Am_grid_co) * w_wts_b[None, :])) * E_unit_J
    E_ctr_1e_J = float(pref * np.sum(cwt_b[:, None] * (w_b[None, :] * Am_grid_ctr) * w_wts_b[None, :])) * E_unit_J

    signal_budget = []
    sin_th_b = np.sin(th_b)[:, None]
    for sigma_t_ps, sigma_r_mm in [(5.0, 2.0), (10.0, 3.0), (15.0, 5.0), (50.0, 10.0)]:
        st_s = sigma_t_ps * 1e-12
        sr_m = sigma_r_mm * 1e-3
        F2 = np.exp(-((w_b[None, :] * (st_s / tau_unit)) ** 2) - ((w_b[None, :] * (sr_m / len_unit) * sin_th_b) ** 2))
        N_co_coh = float(pref * np.sum(cwt_b[:, None] * (F2 * Am_grid_co) * w_wts_b[None, :]))
        N_ctr_coh = float(pref * np.sum(cwt_b[:, None] * (F2 * Am_grid_ctr) * w_wts_b[None, :]))
        E_co_coh_d = float(pref * np.sum(cwt_b[:, None] * (F2 * w_b[None, :] * Am_grid_co) * w_wts_b[None, :]))
        E_ctr_coh_d = float(pref * np.sum(cwt_b[:, None] * (F2 * w_b[None, :] * Am_grid_ctr) * w_wts_b[None, :]))
        Pc_E_coh = (E_co_coh_d - E_ctr_coh_d) / (E_co_coh_d + E_ctr_coh_d)
        N_safe = (5e-4 * E_z_SI) * (4.0 * math.pi * EPS0 * sr_m**2) / E_CHG
        Q_safe_pC = N_safe * E_CHG * 1e12
        E_co_shot_J = eta_det * (N_safe**2) * (E_co_coh_d * E_unit_J)
        E_ctr_shot_J = eta_det * (N_safe**2) * (E_ctr_coh_d * E_unit_J)
        snr_ctr_1shot = E_ctr_shot_J / E_noise_J
        dz_in_mm = C_LIGHT * st_s * 1e3
        dz_turn_m = (C_LIGHT**2 / p10["a_m_s2"]) * (math.sqrt(1.0 + (p10["a_m_s2"] * st_s / C_LIGHT) ** 2) - 1.0)
        dz_turn_mm = dz_turn_m * 1e3
        V_sc_V = (N_safe * E_CHG) / (4.0 * math.pi * EPS0 * sr_m)
        V_eff_m3 = ((2.0 * math.pi) ** 1.5) * (sr_m**2) * max(dz_turn_m, 1e-5)
        wp_sq = (N_safe / V_eff_m3) * (E_CHG**2) / (EPS0 * M_E)
        wc_x2 = 2.0 * math.pi * p10["nu_c_x2_GHz"] * 1e9
        wc_x05 = 0.25 * wc_x2
        brillouin_x2 = wp_sq / (0.5 * wc_x2**2)
        brillouin_x05 = wp_sq / (0.5 * wc_x05**2)
        row = {
            "sigma_t_ps": sigma_t_ps,
            "sigma_r_mm": sigma_r_mm,
            "dz_in_mm": dz_in_mm,
            "dz_turn_mm": dz_turn_mm,
            "N_safe": N_safe,
            "Q_safe_pC": Q_safe_pC,
            "V_sc_static_V": V_sc_V,
            "brillouin_ratio_x2": brillouin_x2,
            "brillouin_ratio_x05": brillouin_x05,
            "N_co_1e": N_co_1e,
            "N_ctr_1e": N_ctr_1e,
            "N_co_coh_1e_eff": N_co_coh,
            "N_ctr_coh_1e_eff": N_ctr_coh,
            "Pc_E_coh": Pc_E_coh,
            "E_co_1e_J": E_co_1e_J,
            "E_ctr_1e_J": E_ctr_1e_J,
            "E_co_shot_J_eta01": E_co_shot_J,
            "E_ctr_shot_J_eta01": E_ctr_shot_J,
            "E_noise_J_100K_BT10": E_noise_J,
            "SNR_ctr_1shot": snr_ctr_1shot,
        }
        signal_budget.append(row)
        print(
            f"  sigma_t={sigma_t_ps:4.1f}ps, sigma_r={sigma_r_mm:4.1f}mm (Q_safe={Q_safe_pC:6.2f}pC, V_sc={V_sc_V:5.1f}V, "
            f"Bril@x2={brillouin_x2:.2f}, @x0.5={brillouin_x05:.1f}): "
            f"Pc_E_coh={Pc_E_coh:.4f}, E_ctr_shot={E_ctr_shot_J:.2e} J, SNR_1shot={snr_ctr_1shot:.1e}"
        )

    report = {
        "runtime_sec": round(time.time() - t0, 2),
        "self_validation": checks,
        "design_points": {"10MV": p10, "15MV": p15, "10MV_tandem_1p5MVm": p_tandem},
        "x_sweep_0p5_to_15GHz": sweep_results,
        "angular_profile_10MV_x2": angular_profile,
        "freq_profile_10MV_x2_30deg": freq_profile,
        "systematics": {
            "edge_radiation": sys_edge,
            "conducting_plate_distance": sys_plate,
            "Bz_drift_dilution": sys_drift,
            "frenet_serret_perturbation": fs_table,
        },
        "signal_budget_10MV_x2_wide": signal_budget,
    }

    out_path = Path(__file__).with_name("lienard_wiechert_mirror_report.json")
    out_path.write_text(json.dumps(report, indent=2))
    print(f"\nSaved full Stage-1 Lienard-Wiechert report to {out_path} in {report['runtime_sec']} s.")


if __name__ == "__main__":
    main()
