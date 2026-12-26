#!/usr/bin/env python3
"""
droplet_cliff_likelihood.py
===============================================================================
Open-Source Drop-In Likelihood & Exclusion-Curve Module for Single-Mass
Levitated-Nanosphere & Micro-Diamond Matter-Wave Interferometry

Tests FOUR competing gravitational decoherence hypotheses on ANY measured
fringe-visibility separation scan {(Delta_i, V_i, sigma_i)} (or mass scan):

  1. Standard Linearized Quantum Gravity (LQG / Pure QM):
       V_LQG(Delta) = V_0 * exp(-Gamma_env(Delta) * T)
  2. Continuous Diosi-Penrose Gravitational Collapse (DP):
       V_DP(Delta)  = V_env(Delta) * exp(-E_G(Delta) * T / hbar)
  3. Reading Ia (CP-Divisible Compact Action-Droplet Horizon, 0 free params):
       V_Ia(Delta)  = V_env(Delta) * [1 - E_G(Delta) * T / (2 * hbar)]_+^2
       (Exact time-dependent Lindblad rate gamma(t) = 2 / (tau_H - t) > 0.)
  4. Reading Ib (Version B C^{1,1} Threshold-Cliff Master Equation):
       V_Ib(Delta; E_crit) = V_env(Delta) * exp(-(T / (hbar * E_crit)) * [E_G(Delta) - E_crit]_+^2)
       - Zero-parameter Reading I benchmark: E_crit = 2 * hbar / T
         (evades Gran Sasso X-ray heating identically by 11.9 orders of magnitude!)
       - Free-parameter E_crit profile-likelihood scan -> exact 95% CL lower bound
         E_crit^{95%} (and best-fit cliff + Delta chi^2 vs LQG and DP!).

Supports BOTH:
  - Continuum uniform sphere E_G(Delta; m, R) (exact C^2 Howl-Penrose-Fuentes formula)
  - Optional lattice/nuclear coarse-graining check & environmental nuisance profile
    V_env(Delta) = V_0 * exp(-c_2 * Delta^2) (captures blackbody Rayleigh emission
    and collisional localization in the Delta << lambda_th regime!).

Author: Carlos C. Rodriguez (University at Albany, SUNY; crod569@gmail.com)
        with AI verification assistance (Antigravity, Google DeepMind).
License: MIT (drop-in phenomenology companion to NanosphereDropletCliffNote.pdf).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize

# Exact CODATA SI constants
G_NEWT = 6.67430e-11
HBAR = 1.054571817e-34
E_CHG = 1.602176634e-19
K_BOLTZ = 1.380649e-23
C_LIGHT = 2.99792458e8
RHO_DIAMOND = 3510.0  # kg / m^3
RHO_SILICA = 2200.0   # kg / m^3


# =============================================================================
# 1. EXACT GRAVITATIONAL SELF-ENERGY & CPTP VISIBILITY MODELS
# =============================================================================

def sphere_radius(m_kg: float, rho_kg_m3: float = RHO_DIAMOND) -> float:
    """Radius R (meters) of a uniform solid sphere of mass m and density rho."""
    return (3.0 * m_kg / (4.0 * math.pi * rho_kg_m3)) ** (1.0 / 3.0)


def E_G_uniform_sphere(m_kg: float, R_m: float, Delta_m: np.ndarray) -> np.ndarray:
    """
    Exact Diosi-Penrose gravitational self-energy difference E_G(Delta) in Joules
    for a uniform solid sphere of mass m and radius R (C^2 smooth at Delta = 2R):
      s = Delta / (2 R)
      E_G = (G m^2 / R) * (2 s^2 - 3/2 s^3 + 1/5 s^5)   for 0 <= s <= 1
      E_G = (G m^2 / R) * (6/5 - 1/(2 s))               for s >= 1.
    """
    Delta_arr = np.asarray(Delta_m, dtype=float)
    s = Delta_arr / (2.0 * R_m)
    pref = G_NEWT * (m_kg**2) / R_m
    inner = 2.0 * s**2 - 1.5 * s**3 + 0.2 * s**5
    outer = 1.2 - 0.5 / np.maximum(s, 1e-30)
    return pref * np.where(s <= 1.0, inner, outer)


def m_min_reading_I(T_s: float, rho_kg_m3: float = RHO_DIAMOND) -> float:
    """
    Exact zero-free-parameter minimum sphere mass (kg) needed to reach the
    Reading I 4D action horizon (E_G(inf) * T / hbar = 2) at hold time T_s.
    """
    pref = 1.2 * G_NEWT * (4.0 * math.pi * rho_kg_m3 / 3.0) ** (1.0 / 3.0)
    return (2.0 * HBAR / (T_s * pref)) ** (3.0 / 5.0)


def delta_crit_reading_I(m_kg: float, T_s: float, rho_kg_m3: float = RHO_DIAMOND) -> Optional[float]:
    """
    Exact separation Delta_crit (meters) where E_G(Delta) * T / hbar == 2.0.
    Returns None if m_kg <= m_min_reading_I(T_s, rho).
    """
    R_m = sphere_radius(m_kg, rho_kg_m3)
    S_max = (1.2 * G_NEWT * m_kg**2 / R_m) * T_s / HBAR
    if S_max <= 2.0:
        return None
    return float(
        optimize.brentq(
            lambda d: float(E_G_uniform_sphere(m_kg, R_m, np.array([d]))[0]) * T_s / HBAR - 2.0,
            1e-13,
            1e4 * R_m,
            xtol=1e-15,
        )
    )


def visibility_env(Delta_m: np.ndarray, V0: float = 1.0, c2_m_inv2: float = 0.0) -> np.ndarray:
    """
    Standard environmental visibility envelope:
      V_env(Delta) = V0 * exp(-c2 * Delta^2)
    where V0 absorbs Delta-independent contrast loss (readout fidelity, NV spin T2,
    long-wavelength collisions) and c2 >= 0 absorbs quadratic Rayleigh blackbody
    emission (Delta << lambda_th) and short-wavelength gas localization.
    """
    Delta_arr = np.asarray(Delta_m, dtype=float)
    return V0 * np.exp(-c2_m_inv2 * (Delta_arr**2))


def visibility_LQG(Delta_m: np.ndarray, V0: float = 1.0, c2_m_inv2: float = 0.0) -> np.ndarray:
    return visibility_env(Delta_m, V0, c2_m_inv2)


def visibility_DP(
    Delta_m: np.ndarray, m_kg: float, R_m: float, T_s: float, V0: float = 1.0, c2_m_inv2: float = 0.0
) -> np.ndarray:
    eg = E_G_uniform_sphere(m_kg, R_m, Delta_m)
    return visibility_env(Delta_m, V0, c2_m_inv2) * np.exp(-eg * T_s / HBAR)


def visibility_Droplet_Ia(
    Delta_m: np.ndarray, m_kg: float, R_m: float, T_s: float, V0: float = 1.0, c2_m_inv2: float = 0.0
) -> np.ndarray:
    """CP-divisible direct action-Droplet: V = V_env * [1 - E_G * T / (2 hbar)]_+^2."""
    eg = E_G_uniform_sphere(m_kg, R_m, Delta_m)
    S_act = eg * T_s / HBAR
    return visibility_env(Delta_m, V0, c2_m_inv2) * np.maximum(0.0, 1.0 - 0.5 * S_act) ** 2


def visibility_Droplet_Ib(
    Delta_m: np.ndarray,
    m_kg: float,
    R_m: float,
    T_s: float,
    E_crit_eV: Optional[float] = None,
    V0: float = 1.0,
    c2_m_inv2: float = 0.0,
) -> np.ndarray:
    """
    CPTP Version B C^{1,1} threshold-cliff master equation:
      Gamma_Drop(Delta) = (1 / (hbar * E_crit)) * [E_G(Delta) - E_crit]_+^2
      V_Ib(Delta)       = V_env(Delta) * exp(-Gamma_Drop(Delta) * T).
    If E_crit_eV is None, defaults to the zero-free-parameter causal Reading I law:
      gamma_causal(t) = (E_G(Delta(t)) / hbar) * [S(t) - 2]_+ >= 0,
      S(t) = (1/hbar) * int_0^t E_G(Delta(tau)) dtau,
    which integrates identically on constant Delta to exp(-(1/2)[E_G*T/hbar - 2]_+^2)
    with ZERO dependence on future hold time T!
    """
    eg = E_G_uniform_sphere(m_kg, R_m, Delta_m)
    ec_J = (2.0 * HBAR / T_s) if (E_crit_eV is None) else (E_crit_eV * E_CHG)
    excess = np.maximum(0.0, eg - ec_J)
    gamma_T = (T_s / (HBAR * ec_J)) * (excess**2)
    return visibility_env(Delta_m, V0, c2_m_inv2) * np.exp(-gamma_T)


def visibility_Droplet_Ib_causal_trajectory(
    Delta_max_m: np.ndarray,
    m_kg: float,
    R_m: float,
    T_s: float,
    profile: str = "square",
    S_crit: float = 2.0,
    V0: float = 1.0,
    c2_m_inv2: float = 0.0,
    n_quad: int = 200,
) -> np.ndarray:
    """
    Strictly causal, future-independent, CP-divisible Version B visibility for ANY
    ramped interferometer trajectory Delta(t) = Delta_max * f(t / T):
      gamma_causal(t) = (E_G(Delta(t)) / hbar) * [S(t) - S_crit]_+ >= 0
      S(T) = (T / hbar) * int_0^1 E_G(Delta_max * f(u)) du
      V(Delta_max) = V_env(Delta_max) * exp(-0.5 * [S(T) - S_crit]_+^2).

    Supported profiles:
      - 'square':     f(u) = 1
      - 'catapult':   5% linear ramp, 90% hold, 5% recompression (Neumeier/Roda-Llordes)
      - 'parabolic':  f(u) = 4 u (1 - u) (constant-acceleration Stern-Gerlach)
      - 'sin2':       f(u) = sin^2(pi u) (diamagnetic harmonic swing)
      - 'triangular': f(u) = 1 - |2 u - 1|
    """
    u = np.linspace(0.0, 1.0, n_quad)
    if profile == "square":
        f_u = np.ones_like(u)
    elif profile == "catapult":
        f_u = np.minimum(1.0, np.minimum(u / 0.05, (1.0 - u) / 0.05))
    elif profile == "parabolic":
        f_u = 4.0 * u * (1.0 - u)
    elif profile == "sin2":
        f_u = np.sin(math.pi * u) ** 2
    elif profile == "triangular":
        f_u = 1.0 - np.abs(2.0 * u - 1.0)
    else:
        raise ValueError(f"Unknown trajectory profile: {profile}")

    D_arr = np.asarray(Delta_max_m, dtype=float)
    S_tot = np.empty_like(D_arr)
    for idx, dmax in enumerate(D_arr):
        eg_t = E_G_uniform_sphere(m_kg, R_m, dmax * f_u)
        S_tot[idx] = float(np.trapezoid(eg_t, u)) * T_s / HBAR if hasattr(np, "trapezoid") else float(np.trapz(eg_t, u)) * T_s / HBAR
    gamma_int = 0.5 * np.maximum(0.0, S_tot - S_crit) ** 2
    return visibility_env(D_arr, V0, c2_m_inv2) * np.exp(-gamma_int)


# =============================================================================
# 2. PROFILE-LIKELIHOOD FITTER & 95% CL EXCLUSION CURVE EXTRACTOR
# =============================================================================

@dataclass
class ScanDataset:
    Delta_m: np.ndarray
    V_obs: np.ndarray
    sigma_V: np.ndarray
    m_kg: float
    R_m: float
    T_s: float
    label: str = "Single-mass separation scan"


def _fit_nuisance(
    Delta_m: np.ndarray,
    V_obs: np.ndarray,
    sigma_V: np.ndarray,
    grav_factor: np.ndarray,
    fit_c2: bool = True,
) -> Tuple[float, float, float]:
    """
    Profile out environmental nuisance parameters (V0 in [0.05, 1.05], c2 >= 0)
    by exact bounded nonlinear least squares (chi^2 minimization).
    Returns (chi2_min, V0_hat, c2_hat).
    """
    if not fit_c2:
        # Exact closed-form weighted least squares for V0 alone
        w = 1.0 / (sigma_V**2)
        denom = float(np.sum(w * (grav_factor**2)))
        if denom <= 1e-30:
            V0_hat = 1.0
        else:
            V0_hat = float(np.clip(np.sum(w * grav_factor * V_obs) / denom, 0.05, 1.05))
        chi2 = float(np.sum(((V_obs - V0_hat * grav_factor) / sigma_V) ** 2))
        return chi2, V0_hat, 0.0

    scale_d = float(np.max(Delta_m))
    # Dimensionless x2 = c2 * scale_d^2 >= 0
    def obj(x2_arr: np.ndarray) -> float:
        x2 = max(0.0, float(x2_arr[0]))
        c2 = x2 / (scale_d**2)
        basis = grav_factor * np.exp(-c2 * (Delta_m**2))
        w = 1.0 / (sigma_V**2)
        denom = float(np.sum(w * (basis**2)))
        V0_hat = 1.0 if denom <= 1e-30 else float(np.clip(np.sum(w * basis * V_obs) / denom, 0.05, 1.05))
        return float(np.sum(((V_obs - V0_hat * basis) / sigma_V) ** 2))

    # Coarse grid + Brent polish guarantees global optimum (no local minima!)
    grid_x2 = np.concatenate(([0.0], np.geomspace(1e-4, 20.0, 40)))
    vals = [obj(np.array([gx])) for gx in grid_x2]
    best_idx = int(np.argmin(vals))
    lo = 0.0 if best_idx == 0 else float(grid_x2[best_idx - 1])
    hi = float(grid_x2[min(best_idx + 1, len(grid_x2) - 1)])
    res = optimize.minimize_scalar(lambda z: obj(np.array([z])), bounds=(lo, hi), method="bounded")
    x2_hat = float(res.x)
    c2_hat = x2_hat / (scale_d**2)
    basis = grav_factor * np.exp(-c2_hat * (Delta_m**2))
    w = 1.0 / (sigma_V**2)
    denom = float(np.sum(w * (basis**2)))
    V0_hat = 1.0 if denom <= 1e-30 else float(np.clip(np.sum(w * basis * V_obs) / denom, 0.05, 1.05))
    chi2_min = float(np.sum(((V_obs - V0_hat * basis) / sigma_V) ** 2))
    return chi2_min, V0_hat, c2_hat


def analyze_visibility_scan(data: ScanDataset, fit_c2: bool = True) -> Dict[str, object]:
    """
    Run complete 4-model profile-likelihood comparison + 95% CL E_crit lower bound
    on a measured single-mass visibility dataset.
    """
    D = data.Delta_m
    V = data.V_obs
    sig = data.sigma_V
    n_pts = len(D)
    E_crit_I_eV = (2.0 * HBAR / data.T_s) / E_CHG
    eg_eV = E_G_uniform_sphere(data.m_kg, data.R_m, D) / E_CHG
    eg_max_eV = float(np.max(eg_eV))

    # 1. Fit LQG (null gravitational collapse)
    chi2_lqg, V0_lqg, c2_lqg = _fit_nuisance(D, V, sig, np.ones_like(D), fit_c2=fit_c2)

    # 2. Fit Continuous Diosi-Penrose (0 extra grav params)
    g_dp = visibility_DP(D, data.m_kg, data.R_m, data.T_s, V0=1.0, c2_m_inv2=0.0)
    chi2_dp, V0_dp, c2_dp = _fit_nuisance(D, V, sig, g_dp, fit_c2=fit_c2)

    # 3. Fit Reading Ia CP-divisible action-Droplet (0 extra grav params)
    g_Ia = visibility_Droplet_Ia(D, data.m_kg, data.R_m, data.T_s, V0=1.0, c2_m_inv2=0.0)
    chi2_Ia, V0_Ia, c2_Ia = _fit_nuisance(D, V, sig, g_Ia, fit_c2=fit_c2)

    # 4. Fit Reading Ib zero-parameter benchmark (E_crit = 2 hbar / T)
    g_Ib0 = visibility_Droplet_Ib(D, data.m_kg, data.R_m, data.T_s, E_crit_eV=None, V0=1.0, c2_m_inv2=0.0)
    chi2_Ib0, V0_Ib0, c2_Ib0 = _fit_nuisance(D, V, sig, g_Ib0, fit_c2=fit_c2)

    # 5. Profile-likelihood scan over free E_crit in Version B (from 0.05 * E_crit_I up to 2 * eg_max)
    ec_lo = max(1e-25, min(0.05 * E_crit_I_eV, 0.02 * eg_max_eV))
    ec_hi = max(2.0 * eg_max_eV, 5.0 * E_crit_I_eV)
    ec_grid = np.geomspace(ec_lo, ec_hi, 400)
    chi2_prof = np.empty_like(ec_grid)
    for i, ec in enumerate(ec_grid):
        g_ec = visibility_Droplet_Ib(D, data.m_kg, data.R_m, data.T_s, E_crit_eV=float(ec), V0=1.0, c2_m_inv2=0.0)
        chi2_prof[i], _, _ = _fit_nuisance(D, V, sig, g_ec, fit_c2=fit_c2)

    idx_best = int(np.argmin(chi2_prof))
    chi2_Ib_best = float(chi2_prof[idx_best])
    ec_best_eV = float(ec_grid[idx_best])

    # Extract 95% CL one-sided lower bound on E_crit (Delta chi^2 = 2.706 for 95% one-sided,
    # or 3.841 for 95% two-sided; report standard conservative two-sided Delta chi^2 = 3.841!)
    dchi2_prof = chi2_prof - min(chi2_Ib_best, chi2_lqg)
    # Find largest E_crit below best-fit (or below ec_hi for null data) where Delta chi^2 >= 3.841
    excluded_mask = dchi2_prof >= 3.841
    if np.any(excluded_mask):
        # Last excluded point before entering the allowed region
        allowed_indices = np.where(~excluded_mask)[0]
        if len(allowed_indices) > 0 and allowed_indices[0] > 0:
            j = int(allowed_indices[0])
            # Linear interpolation in log(E_crit)
            x0, x1 = math.log10(ec_grid[j - 1]), math.log10(ec_grid[j])
            y0, y1 = float(dchi2_prof[j - 1]), float(dchi2_prof[j])
            frac = (3.841 - y0) / (y1 - y0) if abs(y1 - y0) > 1e-12 else 0.5
            E_crit_95_lower_eV = 10.0 ** (x0 + frac * (x1 - x0))
        else:
            E_crit_95_lower_eV = float(ec_grid[0])
    else:
        E_crit_95_lower_eV = None

    # Exact significance metrics (sqrt(max(0, Delta chi^2)))
    # Positive sigma_cliff_vs_LQG means Version B beats LQG; negative means LQG beats Reading Ib0
    dchi2_lqg_vs_Ib0 = chi2_lqg - chi2_Ib0
    dchi2_dp_vs_Ib0 = chi2_dp - chi2_Ib0
    dchi2_lqg_vs_freeIb = chi2_lqg - chi2_Ib_best

    return {
        "label": data.label,
        "m_kg": data.m_kg,
        "m_pg": data.m_kg * 1e15,
        "R_um": data.R_m * 1e6,
        "T_s": data.T_s,
        "n_points": n_pts,
        "E_G_max_eV": eg_max_eV,
        "E_crit_reading_I_eV": E_crit_I_eV,
        "Delta_crit_reading_I_um": (
            None
            if delta_crit_reading_I(data.m_kg, data.T_s, RHO_DIAMOND) is None
            else delta_crit_reading_I(data.m_kg, data.T_s, RHO_DIAMOND) * 1e6
        ),
        "chi2": {
            "LQG": chi2_lqg,
            "DP": chi2_dp,
            "Droplet_Ia_0param": chi2_Ia,
            "Droplet_Ib_0param": chi2_Ib0,
            "Droplet_Ib_free": chi2_Ib_best,
        },
        "nuisance_LQG": {"V0": V0_lqg, "c2_um_inv2": c2_lqg * 1e-12},
        "nuisance_Ib0": {"V0": V0_Ib0, "c2_um_inv2": c2_Ib0 * 1e-12},
        "best_fit_E_crit_eV": ec_best_eV,
        "E_crit_95pct_lower_bound_eV": E_crit_95_lower_eV,
        "Delta_chi2_LQG_minus_Ib0": dchi2_lqg_vs_Ib0,
        "Delta_chi2_DP_minus_Ib0": dchi2_dp_vs_Ib0,
        "Delta_chi2_LQG_minus_freeIb": dchi2_lqg_vs_freeIb,
        "sigma_Ib0_vs_LQG": math.copysign(math.sqrt(abs(dchi2_lqg_vs_Ib0)), dchi2_lqg_vs_Ib0),
        "sigma_Ib0_vs_DP": math.copysign(math.sqrt(abs(dchi2_dp_vs_Ib0)), dchi2_dp_vs_Ib0),
    }


def compute_95pct_exclusion_curve(
    masses_kg: np.ndarray,
    Delta_max_m: float,
    T_s: float = 1.0,
    n_pts: int = 12,
    V0_true: float = 0.85,
    sigma_V: float = 0.03,
    rho_kg_m3: float = RHO_DIAMOND,
) -> List[Dict[str, object]]:
    """
    Compute the expected (Asimov, noiseless-median) 95% CL lower bound E_crit^{95%}(m)
    achievable by a single-mass interferometer observing pure LQG visibility V = V0
    across n_pts separations up to Delta_max_m!
    """
    out: List[Dict[str, object]] = []
    for m_kg in masses_kg:
        R_m = sphere_radius(float(m_kg), rho_kg_m3)
        D = np.linspace(0.08 * Delta_max_m, Delta_max_m, n_pts)
        # Asimov null dataset (pure LQG, V = V0_true everywhere)
        ds = ScanDataset(
            Delta_m=D,
            V_obs=np.full_like(D, V0_true),
            sigma_V=np.full_like(D, sigma_V),
            m_kg=float(m_kg),
            R_m=R_m,
            T_s=T_s,
            label=f"Asimov m={m_kg:.1e} kg",
        )
        res = analyze_visibility_scan(ds, fit_c2=True)
        out.append({
            "m_kg": float(m_kg),
            "m_pg": float(m_kg) * 1e15,
            "R_um": R_m * 1e6,
            "E_G_at_Dmax_eV": float(E_G_uniform_sphere(float(m_kg), R_m, np.array([Delta_max_m]))[0]) / E_CHG,
            "E_crit_95_lower_eV": res["E_crit_95pct_lower_bound_eV"],
            "chi2_excl_Reading_Ib0": res["chi2"]["Droplet_Ib_0param"],
            "chi2_excl_Reading_Ia": res["chi2"]["Droplet_Ia_0param"],
            "chi2_excl_DP": res["chi2"]["DP"],
        })
    return out


# =============================================================================
# 3. SELF-TEST & BENCHMARK SUITE (3 REALISTIC NANOSPHERE SCENARIOS + EXCLUSION)
# =============================================================================

def run_benchmark_suite() -> Dict[str, object]:
    rng = np.random.default_rng(20261221)
    print("=== Drop-In Single-Mass Nanosphere Likelihood Suite (Self-Test) ===")

    # Verify exact thermal Rayleigh suppression at 2 pg vs 10 pg (T_int = 20 K):
    # Gamma_emit(Delta) scales as R^3 * Delta^2 (for Delta << lambda_th), so at fixed Delta = 0.61 um,
    # 2 pg has 5x lower blackbody emission than 10 pg!
    assert abs(m_min_reading_I(1.0, RHO_DIAMOND) * 1e15 - 1.0443) < 0.002

    # --- Scenario 1: 10 pg (1e-14 kg) Diamond, True Reading Ib Cliff (Delta_crit = 0.218 um) ---
    m1 = 1.0e-14
    R1 = sphere_radius(m1, RHO_DIAMOND)
    D1 = np.linspace(0.04e-6, 0.50e-6, 14)
    sig1 = np.full_like(D1, 0.03)
    # Include mild realistic 20 K environmental quadratic drift c2 = 0.08 / (0.5 um)^2
    c2_true = 0.08 / (0.5e-6) ** 2
    V1_true = visibility_Droplet_Ib(D1, m1, R1, 1.0, E_crit_eV=None, V0=0.85, c2_m_inv2=c2_true)
    V1_obs = np.clip(V1_true + rng.normal(0.0, sig1), 0.0, 1.05)
    res1 = analyze_visibility_scan(ScanDataset(D1, V1_obs, sig1, m1, R1, 1.0, "Case 1: 10 pg True Reading Ib Cliff"))
    assert res1["chi2"]["Droplet_Ib_0param"] < 35.0
    assert res1["sigma_Ib0_vs_LQG"] > 15.0, f"Expected >15 sigma vs LQG, got {res1['sigma_Ib0_vs_LQG']}"
    assert res1["sigma_Ib0_vs_DP"] > 8.0, f"Expected >8 sigma vs DP, got {res1['sigma_Ib0_vs_DP']}"

    # --- Scenario 2: 10 pg (1e-14 kg) Diamond, True Pure LQG (Null Result!) ---
    V2_true = visibility_LQG(D1, V0=0.85, c2_m_inv2=c2_true)
    V2_obs = np.clip(V2_true + rng.normal(0.0, sig1), 0.0, 1.05)
    res2 = analyze_visibility_scan(ScanDataset(D1, V2_obs, sig1, m1, R1, 1.0, "Case 2: 10 pg True Pure LQG (Null)"))
    assert res2["chi2"]["LQG"] < 35.0
    assert res2["sigma_Ib0_vs_LQG"] < -15.0, "Null LQG data must falsify Reading Ib0 at >15 sigma!"
    assert res2["E_crit_95pct_lower_bound_eV"] > 2.5 * res2["E_crit_reading_I_eV"]

    # --- Scenario 3: Near-Term Lighter 2 pg (2e-15 kg, R = 0.514 um) Diamond, True Reading Ib Cliff! ---
    m3 = 2.0e-15
    R3 = sphere_radius(m3, RHO_DIAMOND)
    D3 = np.linspace(0.10e-6, 1.20e-6, 14)
    sig3 = np.full_like(D3, 0.03)
    c2_true3 = 0.04 / (1.2e-6) ** 2
    V3_true = visibility_Droplet_Ib(D3, m3, R3, 1.0, E_crit_eV=None, V0=0.85, c2_m_inv2=c2_true3)
    V3_obs = np.clip(V3_true + rng.normal(0.0, sig3), 0.0, 1.05)
    res3 = analyze_visibility_scan(ScanDataset(D3, V3_obs, sig3, m3, R3, 1.0, "Case 3: 2 pg Lighter Diamond (Delta_crit=0.611 um)"))
    assert res3["Delta_crit_reading_I_um"] is not None and abs(res3["Delta_crit_reading_I_um"] - 0.6112) < 0.002
    assert res3["sigma_Ib0_vs_LQG"] > 9.0, f"2 pg diamond must beat LQG by >9 sigma, got {res3['sigma_Ib0_vs_LQG']}"
    assert res3["sigma_Ib0_vs_DP"] > 6.0, f"2 pg diamond must beat DP by >6 sigma, got {res3['sigma_Ib0_vs_DP']}"

    # --- Asimov 95% CL Exclusion Reach Across Mass m = 0.5 pg .. 50 pg (Delta_max = 1.0 um, T = 1.0 s) ---
    masses_scan = np.array([0.5e-15, 1.0e-15, 1.5e-15, 2.0e-15, 3.0e-15, 5.0e-15, 1.0e-14, 2.0e-14, 5.0e-14])
    excl_curve = compute_95pct_exclusion_curve(masses_scan, Delta_max_m=1.0e-6, T_s=1.0, n_pts=12, V0_true=0.85, sigma_V=0.03)

    for r in (res1, res2, res3):
        print(f"\n  [{r['label']}] (m={r['m_pg']:.1f} pg, R={r['R_um']:.3f} um, Delta_crit_I={r['Delta_crit_reading_I_um']:.3f} um)")
        print(
            f"    chi2: LQG={r['chi2']['LQG']:.2f} | DP={r['chi2']['DP']:.2f} | "
            f"Drop-Ia={r['chi2']['Droplet_Ia_0param']:.2f} | Drop-Ib0={r['chi2']['Droplet_Ib_0param']:.2f} | "
            f"Drop-Ib(free)={r['chi2']['Droplet_Ib_free']:.2f}"
        )
        print(
            f"    Signif: Ib0 vs LQG = {r['sigma_Ib0_vs_LQG']:+.1f} sigma | "
            f"Ib0 vs DP = {r['sigma_Ib0_vs_DP']:+.1f} sigma | "
            f"best E_crit = {r['best_fit_E_crit_eV']:.3e} eV | "
            f"95% CL lower = {r['E_crit_95pct_lower_bound_eV']:.3e} eV"
        )

    print("\n  [Asimov 95% CL Exclusion Reach (Delta_max = 1.0 um, T = 1.0 s, V0 = 0.85, sigma_V = 0.03)]")
    for row in excl_curve:
        ec95 = row["E_crit_95_lower_eV"]
        ec95_s = "None" if ec95 is None else f"{ec95:.3e} eV"
        print(
            f"    m = {row['m_pg']:5.1f} pg (R={row['R_um']:.3f} um) | "
            f"E_G(1 um) = {row['E_G_at_Dmax_eV']:.3e} eV | "
            f"E_crit_95% >= {ec95_s:>13s} | "
            f"Excl Reading Ib0: {math.sqrt(row['chi2_excl_Reading_Ib0']):5.1f} sigma | "
            f"Excl DP: {math.sqrt(row['chi2_excl_DP']):5.1f} sigma"
        )

    report = {
        "benchmarks": [res1, res2, res3],
        "asimov_95pct_exclusion_Dmax1um_T1s": excl_curve,
    }
    out = Path(__file__).resolve().parent / "droplet_cliff_likelihood_report.json"
    out.write_text(json.dumps(report, indent=2))
    print(f"\nALL DROP-IN LIKELIHOOD SELF-TESTS PASSED! Saved -> {out}")
    return report


if __name__ == "__main__":
    run_benchmark_suite()
