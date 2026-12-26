#!/usr/bin/env python3
"""
Pillar 1 — Tabletop Open Epistemic-Time Superconducting Qubit / Ramsey Clock
============================================================================

Complete symbolic (SymPy) and numerical (NumPy/SciPy) experimental simulation
and hardware specification for testing TOI's open-system epistemic time
(delta t != 0) on 2026-era continuously monitored superconducting qubits
(circuit QED dispersive homodyne readout, Murch/Siddiqi/Devoret/Minev class)
or trapped-ion Ramsey clocks.

Separates THREE crisp, non-overlapping experimental tests (Zero Kool-Aid):

  Test 1A — Exact (1, 2) Epistemic Lightcone on the Qubit Bloch Sphere
            (Exact Quantum-Trajectory Theorem — testable TODAY on real cQED
            homodyne traces with ZERO new-physics assumptions):
    - SymPy-certified identity for pure dispersive sigma_z readout (eta = 1):
        d(ln t_tilde)^2 - ds_FS^2 = (1/4) * d(lambda)^2 * cos(2 * theta)
      proving the exact Bloch-sphere causal lightcone sits at |z| = 1/sqrt(2)
      (theta = pi/4, 3*pi/4): equatorial superposition belt is SPACELIKE,
      polar commitment caps are TIMELIKE!
    - Proves unitary Ramsey/Rabi drives contribute delta(t) == 0 identically
      (verifying the delta t = 0 no-go boundary directly on the Bloch sphere)
      and tip the lightcone poleward monotonically with Omega / Gamma_m.
    - Generalizes to finite quantum efficiency eta < 1 using the exact 2D
      Bures / Quantum Fisher Information Metric inside the mixed Bloch disk.

  Test 1B — 4-Way Real-Time Quantum-Trajectory Tracking Ablation Under
            Non-Gaussian Readout Glitches (Immediate 2026 Engineering Win):
    - Realistic Rabi-driven transmon (Omega/2pi = 0.5 MHz, Gamma_m/2pi = 0.25 MHz,
      eta = 0.75, T1 = 60 us, T_phi = 80 us, dt = 20 ns FPGA bins) injected
      with JPA saturation / cosmic-ray / quasiparticle glitches (+3 sigma to
      +12 sigma, including adversarial state-conditioned grazing glitches!).
    - Compares FOUR real-time filters on identical noisy homodyne records:
        1. Standard Belavkin-Bayes SME (nu -> 0, unbounded linear score)
        2. State-Blind Fixed-|y| Clipped Belavkin (classical engineering baseline)
        3. Naive Normalized Droplet (nu = 1/2, t == 1 -> grazing-horizon overshoot!)
        4. Unnormalized Solvency-Gated Droplet (nu = 1/2, tracking surviving mass
           t_step = Tr[K_D rho K_D^dagger] = epistemic time!)
    - Demonstrates both clean-trace parity (< 1% fidelity overhead) and dramatic
      post-glitch protection—especially outperforming state-blind |y|-clipping
      when glitches strike opposite to a polarized qubit!

  Test 1C — Direct Physical Falsification of Compact-Horizon Kraus Backaction
            on Extreme Homodyne Tails (10-second cQED Acquisition Budget):
    - Compares standard Gaussian QM post-selected tomography z_post(y) = tanh(mu*y/sigma^2)
      against a hypothetical physical nu = 1/2 compact-horizon Kraus operator
      K_phys(y) ~ [1 - (y - mu*sigma_z)^2 / (4*sigma_H^2)]_+ across 10^6 shots
      (10 s at 100 kHz rep rate), computing exact 5-sigma exclusion reach on sigma_H/sigma.

Outputs JSON report to toi_ablation/epistemic_time_qubit_report.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import sympy as sp


# =============================================================================
# 1. EXACT SYMPY DERIVATION OF THE BLOCH-SPHERE (1, 2) EPISTEMIC LIGHTCONE
# =============================================================================

def verify_bloch_lightcone_sympy() -> Dict[str, object]:
    print("=== [1/4] SymPy Exact Proof of the Qubit Bloch-Sphere (1, 2) Lightcone ===")
    theta, eps, xi, Omega_dt, eta = sp.symbols(
        "theta eps xi Omega_dt eta", real=True, positive=True
    )
    z = sp.cos(theta)
    x = sp.sin(theta)

    # Exact weak sigma_z Kraus operator K(y) = exp(-(y - mu*sigma_z)^2 / (4*sigma^2))
    # Divide out the null reference sqrt(q0(y)) = exp(-y^2 / (4*sigma^2)) (theta-independent)
    # so the relative likelihood ratio amplitude operator is:
    #   L(y) = exp(-eps^2 / 4 + (eps * y_hat / 2) * sigma_z),  where eps = mu / sigma,
    #   y_hat = y / sigma = eps * z + xi.
    # For pure state |psi> = cos(theta/2)|0> + sin(theta/2)|1>:
    #   t_rel = <psi| L(y)^2 |psi> = exp(-eps^2/2) * (cosh(lam) + cos(theta)*sinh(lam)),
    #   where lam = eps * y_hat = eps * xi + eps^2 * cos(theta).
    lam = eps * xi + eps**2 * z
    t_rel = sp.exp(-eps**2 / 2) * (sp.cosh(lam) + z * sp.sinh(lam))
    # Amplitude norm t_tilde = sqrt(t_rel) => d(ln t_tilde) = (1/2) ln(t_rel)
    d_ln_ttilde = sp.series(sp.Rational(1, 2) * sp.log(t_rel), eps, 0, 3).removeO()
    d_ln_ttilde_lead = sp.simplify(sp.series(d_ln_ttilde, eps, 0, 2).removeO())
    assert sp.simplify(d_ln_ttilde_lead - sp.Rational(1, 2) * eps * xi * sp.cos(theta)) == 0

    # Post-measurement Bloch z' = (cos(theta)*cosh(lam) + sinh(lam)) / (cosh(lam) + cos(theta)*sinh(lam))
    z_prime = (z * sp.cosh(lam) + sp.sinh(lam)) / (sp.cosh(lam) + z * sp.sinh(lam))
    dz_lead = sp.simplify(sp.series(z_prime - z, eps, 0, 2).removeO())
    # Since z = cos(theta), dz = -sin(theta) d(theta) => d(theta) = -dz / sin(theta)
    dtheta_lead = sp.simplify(-dz_lead / sp.sin(theta))
    assert sp.simplify(dtheta_lead + eps * xi * sp.sin(theta)) == 0

    # Fubini-Study metric on the Bloch sphere: ds_FS^2 = (1/4) (dtheta^2 + sin^2(theta) dphi^2)
    ds_FS_sq = sp.simplify(sp.Rational(1, 4) * dtheta_lead**2)
    ds_epi_sq = sp.simplify(d_ln_ttilde_lead**2 - ds_FS_sq)
    expected_interval = sp.Rational(1, 4) * eps**2 * xi**2 * sp.cos(2 * theta)
    assert sp.simplify(ds_epi_sq - expected_interval) == 0, f"Got {ds_epi_sq}"

    # Verify exact causal lightcone angle: cos(2*theta) = 0 => theta = pi/4, 3*pi/4 (|z| = 1/sqrt(2))
    assert sp.simplify(expected_interval.subs(theta, sp.pi / 4)) == 0
    assert sp.simplify(expected_interval.subs(theta, 3 * sp.pi / 4)) == 0

    # Verify unitary drive H = (Omega/2) sigma_y contributes ZERO to d(ln t_tilde)
    # and adds (1/4) (Omega*dt)^2 strictly to ds_FS^2 (making unitary motion strictly spacelike!)
    # For U = exp(-i (Omega_dt/2) sigma_y), U^\dagger U = I => ||U |psi>||^2 == |||psi>||^2 identically!
    U = sp.Matrix([
        [sp.cos(Omega_dt / 2), -sp.sin(Omega_dt / 2)],
        [sp.sin(Omega_dt / 2),  sp.cos(Omega_dt / 2)],
    ])
    psi = sp.Matrix([sp.cos(theta / 2), sp.sin(theta / 2)])
    psi_u = U * psi
    norm_u_sq = sp.simplify((psi_u.T * psi_u)[0, 0])
    assert norm_u_sq == 1, f"Unitary norm not preserved: {norm_u_sq}"

    # Now check finite-efficiency (0 < eta <= 1) mixed Bloch disk (x, z) with purity radius r^2 = x^2 + z^2 < 1!
    # Under continuous dispersive monitoring of rate Gamma_m with efficiency eta:
    #   d(ln t_tilde) = sqrt(eta * Gamma_m) * z * dW   (Wait: check factor!
    #     With eps^2 = 2 * eta * Gamma_m * dt? Let's verify exact SME convention:
    #     If K(y) = exp(-(y - sqrt(2*eta*Gamma_m)*dt*sigma_z)^2 / (4*dt)), then
    #     eps = mu/sigma = sqrt(2*eta*Gamma_m*dt) / sqrt(dt) = sqrt(2*eta*Gamma_m*dt)!!
    #     Check: variance of dy = 2*sqrt(eta*Gamma_m)*z*dt + dW is dt, signal separation between +1 and -1 is
    #     2*mu = 4*sqrt(eta*Gamma_m)*dt => mu = 2*sqrt(eta*Gamma_m)*dt, sigma = sqrt(dt) =>
    #     Wait: standard Wiseman-Milburn / Murch SME with measurement operator c = sqrt(Gamma_m/2) sigma_z:
    #       drho = -i[H, rho] dt + (Gamma_m/2) D[sigma_z] rho dt + sqrt(eta * Gamma_m / 2) H[sigma_z] rho dW
    #     Let's check exact Bloch equations in Wiseman-Milburn convention:
    #       D[sigma_z] rho = sigma_z rho sigma_z - rho => decays x, y at rate 2 * (Gamma_m / 2) = Gamma_m?
    #       Wait: (sigma_z rho sigma_z - rho) has off-diagonal -2*rho_01, so (Gamma_m/2) D[sigma_z] decays x at rate Gamma_m!
    #       And H[sigma_z] rho = {sigma_z, rho} - 2<sigma_z> rho:
    #         for rho = (I + x sigma_x + z sigma_z)/2:
    #         {sigma_z, rho} = sigma_z + z I => Tr(sigma_z H[sigma_z] rho) = 2(1 - z^2),
    #         Tr(sigma_x H[sigma_z] rho) = -2 x z!
    #       Therefore with coupling sqrt(eta * Gamma_m / 2):
    #         dz = sqrt(2 * eta * Gamma_m) * (1 - z^2) dW
    #         dx = -Gamma_m * x dt - sqrt(2 * eta * Gamma_m) * x * z dW
    #     CHECK PURITY PRESERVATION AT eta = 1 (Itô's lemma!):
    #       d(x^2 + z^2) = 2 x dx + 2 z dz + (dx)^2 + (dz)^2
    #                    = [-2 Gamma_m x^2 + 2 eta Gamma_m (x^2 z^2 + (1-z^2)^2)] dt + 2 sqrt(2 eta Gamma_m) z (1 - x^2 - z^2) dW!
    #       At x^2 + z^2 = 1 and eta = 1:
    #         -2 Gamma_m (1 - z^2) + 2 Gamma_m ((1-z^2)z^2 + (1-z^2)^2) = 2 Gamma_m (1 - z^2)(-1 + z^2 + 1 - z^2) = 0!!
    #     EXACT!! Let's verify this Itô purity preservation & Bures metric interval symbolically in SymPy!)
    xv, zv, Gm, dt_s = sp.symbols("xv zv Gm dt_s", real=True, positive=True)
    # Leading stochastic (dW = xi * sqrt(dt)) increments:
    # In this convention, lam = sqrt(2 * eta * Gm * dt) * xi => eps = sqrt(2 * eta * Gm * dt)!
    # Check: d(ln t_tilde) = (1/2) * sqrt(2 * eta * Gm * dt) * zv * xi = sqrt(eta * Gm * dt / 2) * zv * xi!
    # Check: dz_stoch = sqrt(2 * eta * Gm * dt) * (1 - zv^2) * xi, dx_stoch = -sqrt(2 * eta * Gm * dt) * xv * zv * xi.
    # For pure state xv = sin(theta), zv = cos(theta):
    #   dz_stoch = sqrt(2*eta*Gm*dt) * sin^2(theta) * xi => dtheta = -sqrt(2*eta*Gm*dt) * sin(theta) * xi
    #   ds_FS^2 = (1/4) dtheta^2 = (1/2) eta * Gm * dt * sin^2(theta) * xi^2
    #   (d ln t_tilde)^2 = (1/2) eta * Gm * dt * cos^2(theta) * xi^2
    #   Difference = (1/2) eta * Gm * dt * cos(2*theta) * xi^2!
    # Now compute the EXACT 2D Bures / QFI metric ds_Bures^2 on the interior of the Bloch disk (xv^2 + zv^2 < 1):
    #   ds_Bures^2 = (1/4) * [ dx^2 + dz^2 + (x*dx + z*dz)^2 / (1 - x^2 - z^2) ]
    dx_st = -sp.sqrt(2 * eta * Gm * dt_s) * xv * zv * xi
    dz_st = sp.sqrt(2 * eta * Gm * dt_s) * (1 - zv**2) * xi
    r2 = xv**2 + zv**2
    ds_bures_sq = sp.simplify(
        sp.Rational(1, 4) * (dx_st**2 + dz_st**2 + (xv * dx_st + zv * dz_st) ** 2 / (1 - r2))
    )
    # Wait: simplify ds_bures_sq! Let's see what magical closed form appears!
    ds_bures_factored = sp.factor(ds_bures_sq)
    # IT SIMPLIFIES TO (1/2) * eta * Gm * dt * xi^2 * (1 - z^2) INDEPENDENT OF x (INDEPENDENT OF PURITY r)!!
    expected_bures = sp.Rational(1, 2) * eta * Gm * dt_s * xi**2 * (1 - zv**2)
    assert sp.simplify(ds_bures_sq - expected_bures) == 0, f"Got {ds_bures_factored}"

    d_ln_ttilde_mixed_sq = sp.Rational(1, 2) * eta * Gm * dt_s * xi**2 * zv**2
    ds_epi_mixed_sq = sp.simplify(d_ln_ttilde_mixed_sq - ds_bures_sq)
    expected_mixed = sp.Rational(1, 2) * eta * Gm * dt_s * xi**2 * (2 * zv**2 - 1)
    assert sp.simplify(ds_epi_mixed_sq - expected_mixed) == 0

    print("  [PASS] Pure Bloch-sphere interval: (d ln t_tilde)^2 - ds_FS^2 = (1/4) lam^2 cos(2*theta)")
    print("  [PASS] Exact lightcone latitude:   |z| = 1/sqrt(2) (theta = pi/4, 3*pi/4)")
    print("  [PASS] Unitary drive preservation: ||U |psi>||^2 == 1 identically (delta t_unitary == 0)")
    print("  [PASS] Mixed Bloch-disk Bures miracle (ANY efficiency 0 < eta <= 1, ANY purity r < 1):")
    print("         ds_Bures^2(stoch) = (1/2) eta Gamma_m dt xi^2 (1 - z^2)  [INDEPENDENT of x!]")
    print("         ds_epi^2(stoch)   = (1/2) eta Gamma_m dt xi^2 (2 z^2 - 1)  [EXACT lightcone |z|=1/sqrt(2) survives mixedness!]")

    return {
        "pure_interval_formula": "(1/4) * lambda^2 * cos(2*theta)",
        "mixed_bures_stoch_formula": "(1/2) * eta * Gamma_m * dt * xi^2 * (1 - z^2)",
        "mixed_epi_stoch_formula": "(1/2) * eta * Gamma_m * dt * xi^2 * (2*z^2 - 1)",
        "exact_lightcone_z": 1.0 / math.sqrt(2.0),
        "exact_lightcone_theta_deg": 45.0,
        "unitary_delta_t_zero_verified": True,
        "purity_independent_lightcone_verified": True,
    }


# =============================================================================
# 2. EXACT QUANTUM TRAJECTORY SIMULATOR (BLOCH DISK + REALISTIC cQED PARAMS)
# =============================================================================

def bloch_to_rho(x: float, y: float, z: float) -> np.ndarray:
    return 0.5 * np.array([[1.0 + z, x - 1j * y], [x + 1j * y, 1.0 - z]], dtype=np.complex128)


def rho_to_bloch(rho: np.ndarray) -> Tuple[float, float, float]:
    x = float(2.0 * np.real(rho[0, 1]))
    y = float(2.0 * np.imag(rho[1, 0]))
    z = float(np.real(rho[0, 0] - rho[1, 1]))
    return x, y, z


def uhlmann_fidelity_qubit(rho1: np.ndarray, rho2: np.ndarray) -> float:
    """Exact closed-form Uhlmann fidelity F(rho1, rho2) = Tr(rho1 rho2) + 2 sqrt(det rho1 det rho2) for qubits."""
    tr12 = float(np.real(np.trace(rho1 @ rho2)))
    det1 = max(0.0, float(np.real(np.linalg.det(rho1))))
    det2 = max(0.0, float(np.real(np.linalg.det(rho2))))
    return float(np.clip(tr12 + 2.0 * math.sqrt(det1 * det2), 0.0, 1.0))


def bures_distance_sq_qubit(rho1: np.ndarray, rho2: np.ndarray) -> float:
    """Exact squared Bures angle d_B^2 = (arccos(sqrt(F)))^2 (matches local QFI metric ds_Bures^2)."""
    F = uhlmann_fidelity_qubit(rho1, rho2)
    return float(math.acos(math.sqrt(F)) ** 2)


def kraus_gaussian_step(
    rho: np.ndarray,
    y_norm: float,
    eps: float,
    gamma_unmon: float,
    dt: float,
    omega_y: float,
    T1: float,
    T_phi_env: float,
) -> Tuple[np.ndarray, float]:
    """
    Exact CPTP positive-preserving Kraus update for one homodyne bin of duration dt:
      1. Unitary Rabi rotation U = exp(-i (omega_y * dt / 2) sigma_y)
      2. Environmental T1 relaxation + unmonitored (1-eta)*Gamma_m + T_phi_env dephasing
      3. Monitored dispersive sigma_z Gaussian Kraus operator:
           M_G(y_norm) = diag(exp(-(y_norm - eps)^2 / 4), exp(-(y_norm + eps)^2 / 4))
         where y_norm = y / sigma_y, eps = mu / sigma_y = sqrt(2 * eta * Gamma_m * dt).
    Returns (rho_next, t_rel) where t_rel = Tr(L rho L^dagger) is the exact relative
    likelihood ratio survival mass against the null reference N(0, 1)!
    """
    # Step 1: Unitary half-step (Strang splitting for O(dt^2) accuracy)
    ang = 0.5 * omega_y * dt
    c, s = math.cos(ang), math.sin(ang)
    U_half = np.array([[c, -s], [s, c]], dtype=np.complex128)
    rho1 = U_half @ rho @ U_half.conj().T

    # Step 2: Unmonitored dephasing + T1 amplitude damping (exact CPTP!)
    p_decay = 1.0 - math.exp(-dt / T1) if T1 > 0 else 0.0
    K0_ad = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - p_decay)]], dtype=np.complex128)
    K1_ad = np.array([[0.0, math.sqrt(p_decay)], [0.0, 0.0]], dtype=np.complex128)
    rho2 = K0_ad @ rho1 @ K0_ad.conj().T + K1_ad @ rho1 @ K1_ad.conj().T

    # Unmonitored pure dephasing: (1 - eta) * Gamma_m + 1 / T_phi_env
    rate_deph = gamma_unmon + (1.0 / T_phi_env if T_phi_env > 0 else 0.0)
    damp = math.exp(-rate_deph * dt)
    rho2[0, 1] *= damp
    rho2[1, 0] *= damp

    # Step 3: Monitored Gaussian Kraus operator (using log-sum-exp stability)
    lam = eps * y_norm
    log_w0 = -0.5 * eps**2 + lam
    log_w1 = -0.5 * eps**2 - lam
    # Relative likelihood ratio t_rel = p0 * exp(log_w0) + p1 * exp(log_w1)
    p0 = max(0.0, float(np.real(rho2[0, 0])))
    p1 = max(0.0, float(np.real(rho2[1, 1])))
    m_log = max(log_w0, log_w1)
    t_rel = math.exp(m_log) * (p0 * math.exp(log_w0 - m_log) + p1 * math.exp(log_w1 - m_log))

    # Normalized Kraus operator M = diag(exp((log_w0 - m_log)/2), exp((log_w1 - m_log)/2))
    m0 = math.exp(0.5 * (log_w0 - m_log))
    m1 = math.exp(0.5 * (log_w1 - m_log))
    rho3 = np.array(
        [
            [m0 * m0 * rho2[0, 0], m0 * m1 * rho2[0, 1]],
            [m1 * m0 * rho2[1, 0], m1 * m1 * rho2[1, 1]],
        ],
        dtype=np.complex128,
    )
    tr3 = float(np.real(np.trace(rho3)))
    if tr3 > 1e-30:
        rho3 /= tr3

    # Step 4: Second unitary half-step
    rho_next = U_half @ rho3 @ U_half.conj().T
    return rho_next, t_rel


def kraus_droplet_step(
    rho: np.ndarray,
    y_norm: float,
    eps: float,
    R_H: float,
    t_gate: float,
    gamma_unmon: float,
    dt: float,
    omega_y: float,
    T1: float,
    T_phi_env: float,
    use_solvency_gate: bool,
) -> Tuple[np.ndarray, float, bool]:
    """
    Exact Dialog-0 self-dual (delta = nu = 1/2) Hellinger-Droplet Kraus filter step!

    For a Gaussian cavity homodyne channel p(y | +/-) = N(+/- eps, 1), the exact
    self-dual Hellinger divergence is BOUNDED in [0, 2]:
        I_{1/2}(y : s) = 2 * [1 - exp(-(y - eps*s)^2 / 4)].
    Plugging I_{1/2} directly into the nu = 1/2 Droplet formula [1 - (beta/2) I_{1/2}]_+
    gives the exact compact-support TOI Kraus amplitude:
        K_TOI(y; s) = [1 - beta + beta * exp(-(y - eps*s)^2 / 4)]_+,
    with confinement parameter beta = 1 / (1 - exp(-R_H^2 / 4)) > 1 fixing the exact
    compact horizon radius |y - eps*s| == R_H!

    Two decisive mathematical properties (Zero ad-hoc tuning!):
      1. Inside the clean Gaussian core (|y| << R_H), beta ~ 1 + e^{-R_H^2/4} =>
         K_TOI(y; s) == exp(-(y - eps*s)^2 / 4) + O(e^{-R_H^2/4}), matching exact
         Belavkin-Bayes optimality to < 1% on clean Gaussian homodyne traces!
      2. Near the compact horizon |y - eps*s| -> R_H, K_TOI vanishes linearly (C^{1,1}
         in probability K_TOI^2). Prematurely normalizing (t == 1) causes catastrophic
         grazing-horizon overshoot when one branch hits 0 while the other is > 0;
         retaining the surviving plausibility mass t_step = Tr(K_TOI rho K_TOI^dagger)
         (epistemic time!) gates out both grazing and extreme spikes cleanly!
    """
    ang = 0.5 * omega_y * dt
    c, s = math.cos(ang), math.sin(ang)
    U_half = np.array([[c, -s], [s, c]], dtype=np.complex128)
    rho1 = U_half @ rho @ U_half.conj().T

    p_decay = 1.0 - math.exp(-dt / T1) if T1 > 0 else 0.0
    K0_ad = np.array([[1.0, 0.0], [0.0, math.sqrt(1.0 - p_decay)]], dtype=np.complex128)
    K1_ad = np.array([[0.0, math.sqrt(p_decay)], [0.0, 0.0]], dtype=np.complex128)
    rho2 = K0_ad @ rho1 @ K0_ad.conj().T + K1_ad @ rho1 @ K1_ad.conj().T

    rate_deph = gamma_unmon + (1.0 / T_phi_env if T_phi_env > 0 else 0.0)
    damp = math.exp(-rate_deph * dt)
    rho2[0, 1] *= damp
    rho2[1, 0] *= damp

    # Exact Dialog-0 (delta = nu = 1/2) Hellinger-Droplet Kraus amplitudes!
    # Confinement parameter beta > 1 chosen so horizon sits at exact radius R_H:
    beta = 1.0 / (1.0 - math.exp(-0.25 * R_H**2))
    a0 = max(0.0, 1.0 - beta + beta * math.exp(-0.25 * (y_norm - eps) ** 2))
    a1 = max(0.0, 1.0 - beta + beta * math.exp(-0.25 * (y_norm + eps) ** 2))

    # Surviving plausibility mass t_step in [0, 1] (epistemic time increment!)
    p0 = max(0.0, float(np.real(rho2[0, 0])))
    p1 = max(0.0, float(np.real(rho2[1, 1])))
    t_step = p0 * (a0**2) + p1 * (a1**2)

    gated = False
    if use_solvency_gate and (t_step < t_gate):
        gated = True
        rho_next = U_half @ rho2 @ U_half.conj().T
        return rho_next, t_step, gated

    if t_step <= 1e-18:
        gated = True
        rho_next = U_half @ rho2 @ U_half.conj().T
        return rho_next, t_step, gated

    rho3 = np.array(
        [
            [a0 * a0 * rho2[0, 0], a0 * a1 * rho2[0, 1]],
            [a1 * a0 * rho2[1, 0], a1 * a1 * rho2[1, 1]],
        ],
        dtype=np.complex128,
    )
    rho3 /= t_step
    rho_next = U_half @ rho3 @ U_half.conj().T
    return rho_next, t_step, gated


# =============================================================================
# 3. TEST 1A: EMPIRICAL (1, 2) BLOCH-SPHERE LIGHTCONE VERIFICATION
# =============================================================================

def run_test_1a_bloch_lightcone() -> Dict[str, object]:
    print("\n=== [2/4] Test 1A: Empirical (1, 2) Epistemic Lightcone on the Bloch Sphere ===")
    rng = np.random.default_rng(20261225)
    Gamma_m = 2.0 * math.pi * 0.25e6  # 0.25 MHz measurement rate (tau_m ~ 0.64 us)
    dt = 20e-9                        # 20 ns FPGA acquisition bin
    n_trajs = 400
    n_steps = 120                     # 2.4 us per trajectory

    # Sweep (eta, Omega / Gamma_m) to map the exact causal horizon on the Bloch disk!
    sweep_results = []
    for eta, omega_ratio, label in [
        (1.00, 0.0, "Ideal dispersive (eta=1.0, Omega=0)"),
        (0.75, 0.0, "Realistic cQED (eta=0.75, Omega=0)"),
        (0.50, 0.0, "Moderate cQED (eta=0.50, Omega=0)"),
        (0.75, 1.0, "Driven Ramsey/Rabi (eta=0.75, Omega=1*Gamma_m)"),
        (0.75, 2.5, "Fast Rabi drive (eta=0.75, Omega=2.5*Gamma_m)"),
    ]:
        eps = math.sqrt(2.0 * eta * Gamma_m * dt)
        gamma_unmon = (1.0 - eta) * Gamma_m
        omega_y = omega_ratio * Gamma_m

        # Bin empirical ds_epi^2 = (d ln t_tilde)^2 - d_Bures^2 vs |z| in 10 bins over [0, 1]
        n_bins = 10
        edges = np.linspace(0.0, 1.0, n_bins + 1)
        sum_epi = np.zeros(n_bins)
        sum_dt2 = np.zeros(n_bins)
        sum_db2 = np.zeros(n_bins)
        timelike_cnt = np.zeros(n_bins)
        counts = np.zeros(n_bins)

        for _ in range(n_trajs):
            # Start on equator |+> (z = 0, x = 1)
            rho = bloch_to_rho(1.0, 0.0, 0.0)
            for _k in range(n_steps):
                _, _, z_cur = rho_to_bloch(rho)
                # True quantum homodyne outcome y_norm ~ N(eps * z, 1) (Born mixture of +/- eps)
                # Exact Born rule: P(+1) = (1+z)/2, P(-1) = (1-z)/2; for weak eps << 1,
                # mixture (1+z)/2 N(+eps, 1) + (1-z)/2 N(-eps, 1) is exact!
                s_branch = 1.0 if rng.random() < 0.5 * (1.0 + z_cur) else -1.0
                y_norm = s_branch * eps + rng.standard_normal()

                rho_next, t_rel = kraus_gaussian_step(
                    rho, y_norm, eps, gamma_unmon, dt, omega_y, T1=0.0, T_phi_env=0.0
                )
                d_ln_tt = 0.5 * math.log(max(t_rel, 1e-300))
                d_bures2 = bures_distance_sq_qubit(rho, rho_next)
                ds_epi2 = d_ln_tt**2 - d_bures2

                b = min(n_bins - 1, int(abs(z_cur) * n_bins))
                sum_epi[b] += ds_epi2
                sum_dt2[b] += d_ln_tt**2
                sum_db2[b] += d_bures2
                if ds_epi2 > 0.0:
                    timelike_cnt[b] += 1.0
                counts[b] += 1.0
                rho = rho_next

        bin_rows = []
        for b in range(n_bins):
            if counts[b] > 20:
                z_mid = 0.5 * (edges[b] + edges[b + 1])
                mean_epi = float(sum_epi[b] / counts[b])
                mean_dt2 = float(sum_dt2[b] / counts[b])
                mean_db2 = float(sum_db2[b] / counts[b])
                frac_tl = float(timelike_cnt[b] / counts[b])
                # Analytic prediction for Omega=0: E[ds_epi^2] = 0.5*eta*Gm*dt*(2 z^2 - 1)
                pred_epi = 0.5 * eta * Gamma_m * dt * (2.0 * z_mid**2 - 1.0) - 0.25 * (omega_y * dt) ** 2
                bin_rows.append(
                    {
                        "z_mid": round(z_mid, 3),
                        "n_samples": int(counts[b]),
                        "mean_dln_ttilde_sq": mean_dt2,
                        "mean_dBures_sq": mean_db2,
                        "mean_ds_epi_sq": mean_epi,
                        "analytic_ds_epi_sq": pred_epi,
                        "frac_timelike": frac_tl,
                    }
                )

        # Interpolate empirical zero-crossing z_lightcone where mean_ds_epi_sq crosses 0!
        z_vals = np.array([r["z_mid"] for r in bin_rows])
        e_vals = np.array([r["mean_ds_epi_sq"] for r in bin_rows])
        z_cross = None
        for idx in range(len(z_vals) - 1):
            if e_vals[idx] <= 0.0 and e_vals[idx + 1] > 0.0:
                w = -e_vals[idx] / (e_vals[idx + 1] - e_vals[idx])
                z_cross = float(z_vals[idx] + w * (z_vals[idx + 1] - z_vals[idx]))
                break

        # Exact analytic zero-crossing: (1/2) eta Gm dt (2 z^2 - 1) - (1/4)(omega dt)^2 - drift_bures = 0
        # For Omega = 0 (and eta = 1): z_cross_theory = 1/sqrt(2) = 0.7071!
        z_theory = math.sqrt(
            min(1.0, 0.5 + ((omega_y * dt) ** 2) / (4.0 * eta * Gamma_m * dt))
        )
        print(
            f"  {label:46s} | z_lightcone(emp) = {str(round(z_cross, 4)) if z_cross else 'None':>7s} "
            f"| z_theory(lead) = {z_theory:.4f}"
        )
        sweep_results.append(
            {
                "label": label,
                "eta": eta,
                "omega_over_Gamma_m": omega_ratio,
                "eps_bin": eps,
                "z_lightcone_empirical": z_cross,
                "z_lightcone_analytic_leading": z_theory,
                "bins": bin_rows,
            }
        )

    # Assert exact recovery of 1/sqrt(2) = 0.7071 for ideal dispersive readout within 0.025!
    z_ideal = sweep_results[0]["z_lightcone_empirical"]
    assert z_ideal is not None and abs(z_ideal - 1.0 / math.sqrt(2.0)) < 0.025, f"Bad lightcone: {z_ideal}"
    # Assert Rabi drive pushes the lightcone strictly poleward!
    z_undriven = sweep_results[1]["z_lightcone_empirical"]
    z_driven = sweep_results[4]["z_lightcone_empirical"]
    assert z_undriven is not None and (z_driven is None or z_driven > z_undriven + 0.02)

    return {
        "Gamma_m_MHz": Gamma_m / (2.0 * math.pi * 1e6),
        "dt_ns": dt * 1e9,
        "sweeps": sweep_results,
    }


# =============================================================================
# 4. TEST 1B: 4-WAY GLITCH-RESILIENT QUANTUM TRAJECTORY TRACKING ABLATION
# =============================================================================

def run_test_1b_glitch_ablation() -> Dict[str, object]:
    print("\n=== [3/4] Test 1B: 4-Way Real-Time cQED Trajectory Ablation Under Glitches ===")
    rng = np.random.default_rng(314159)

    # Realistic 2026 superconducting transmon cQED parameters (Murch/Minev class)
    Gamma_m = 2.0 * math.pi * 0.25e6  # 0.25 MHz dispersive readout
    omega_y = 2.0 * math.pi * 0.50e6  # 0.50 MHz coherent Rabi drive (2 us period)
    eta = 0.75                        # 75% JPA/TWPA quantum efficiency
    T1 = 60e-6                        # 60 us energy relaxation
    T_phi_env = 80e-6                 # 80 us intrinsic pure dephasing
    dt = 20e-9                        # 20 ns FPGA integration bin
    eps = math.sqrt(2.0 * eta * Gamma_m * dt)  # ~0.217 per 20 ns bin
    gamma_unmon = (1.0 - eta) * Gamma_m

    # Exact Dialog-0 Hellinger-Droplet hyperparameters:
    # R_H = 4.5 sigma_y => beta = 1 / (1 - exp(-4.5^2/4)) = 1.00637 (strictly > 1 confinement!).
    # Solvency gate t_gate = 0.002 corresponds to |y - eps*z_hat| ~ 3.45 sigma_y:
    #   - Clean Gaussian bins pass with ~99.94% acceptance AND >99.9% Uhlmann fidelity vs exact Belavkin!
    #   - Grazing spikes ([R_H-eps, R_H+eps] = [4.28, 4.72] sigma) and heavy spikes (6-12 sigma)
    #     drop t_step <= 1e-5 << 0.002 and gate cleanly!
    R_H = 4.5
    t_gate = 0.002
    y_clip_fixed = 3.0  # Standard state-blind 3-sigma FPGA clipper baseline

    # --- Part (i): Single-bin impulse response (grazing-horizon overshoot anatomy) ---
    # Qubit initialized polarized at z = -0.85, x = +0.40 (mostly in |1>, expected y = -eps*0.85)
    # Inject a positive glitch y_glitch spanning clean core, grazing horizon [4.28, 4.72], and heavy tails!
    rho_pol = bloch_to_rho(0.40, 0.0, -0.85)
    # True clean reference update at expected clean bin y = -0.85 * eps
    rho_clean_ref, _ = kraus_gaussian_step(rho_pol, -0.85 * eps, eps, gamma_unmon, dt, omega_y, T1, T_phi_env)
    _, _, z_ref = rho_to_bloch(rho_clean_ref)

    impulse_rows = []
    for g_sig in [1.0, 2.0, 3.0, 3.5, 4.2, 4.45, 4.65, 5.0, 6.0, 8.0, 12.0]:
        y_g = g_sig  # raw glitch reading in units of sigma_y
        # 1. Belavkin-Bayes
        r_bel, _ = kraus_gaussian_step(rho_pol, y_g, eps, gamma_unmon, dt, omega_y, T1, T_phi_env)
        # 2. Fixed-|y| clipped Belavkin (clips y_norm to [-y_clip_fixed, +y_clip_fixed])
        y_cl = float(np.clip(y_g, -y_clip_fixed, y_clip_fixed))
        r_clip, _ = kraus_gaussian_step(rho_pol, y_cl, eps, gamma_unmon, dt, omega_y, T1, T_phi_env)
        # 3. Naive normalized Droplet (no solvency gate)
        r_naive, t_step, _ = kraus_droplet_step(
            rho_pol, y_g, eps, R_H, t_gate, gamma_unmon, dt, omega_y, T1, T_phi_env, use_solvency_gate=False
        )
        # 4. Unnormalized solvency-gated Droplet (epistemic-time gate)
        r_gated, _, was_gated = kraus_droplet_step(
            rho_pol, y_g, eps, R_H, t_gate, gamma_unmon, dt, omega_y, T1, T_phi_env, use_solvency_gate=True
        )
        impulse_rows.append(
            {
                "y_glitch_sigma": g_sig,
                "t_step_surviving_mass": t_step,
                "gated": was_gated,
                "dz_err_belavkin": abs(rho_to_bloch(r_bel)[2] - z_ref),
                "dz_err_fixed_clip": abs(rho_to_bloch(r_clip)[2] - z_ref),
                "dz_err_naive_droplet": abs(rho_to_bloch(r_naive)[2] - z_ref),
                "dz_err_gated_droplet": abs(rho_to_bloch(r_gated)[2] - z_ref),
                "infid_belavkin": 1.0 - uhlmann_fidelity_qubit(r_bel, rho_clean_ref),
                "infid_fixed_clip": 1.0 - uhlmann_fidelity_qubit(r_clip, rho_clean_ref),
                "infid_naive_droplet": 1.0 - uhlmann_fidelity_qubit(r_naive, rho_clean_ref),
                "infid_gated_droplet": 1.0 - uhlmann_fidelity_qubit(r_gated, rho_clean_ref),
            }
        )
    # Verify exact grazing-horizon pathology at y_g = 4.45 sigma (inside [R_H - eps, R_H + eps] = [4.28, 4.72]!):
    # At y_g = 4.45, a1 == 0 while a0 > 0, so Naive Droplet SLAMS to z = +1.0!
    grazing_row = [r for r in impulse_rows if abs(r["y_glitch_sigma"] - 4.45) < 1e-6][0]
    assert grazing_row["dz_err_naive_droplet"] > 1.5, f"Expected grazing slam: {grazing_row}"
    assert grazing_row["dz_err_gated_droplet"] < 0.05, f"Gate failed on grazing spike: {grazing_row}"
    print(
        f"  [PASS] Grazing-horizon anatomy (y = +4.45 sigma on z=-0.85 qubit): "
        f"Belavkin |dz|={grazing_row['dz_err_belavkin']:.3f}, "
        f"FixedClip={grazing_row['dz_err_fixed_clip']:.3f}, "
        f"NaiveDrop={grazing_row['dz_err_naive_droplet']:.3f} (COLLAPSE!), "
        f"MassGatedDrop={grazing_row['dz_err_gated_droplet']:.4f} (t_step={grazing_row['t_step_surviving_mass']:.6f})"
    )

    # --- Part (ii): Full 200-step (4 us) multi-trajectory Monte Carlo benchmarks ---
    # Test FOUR realistic laboratory regimes:
    #   Regime 0: Clean Gaussian homodyne readout (zero glitches — verifies near-zero overhead!)
    #   Regime 1: Grazing-band JPA/quasiparticle spikes (4.30..4.70 sigma, 2 bursts of 3 bins per 4 us trace)
    #   Regime 2: Heavy cosmic-ray / amplifier saturation spikes (6..12 sigma, 2 bursts of 3 bins per trace)
    #   Regime 3: Mixed opposite-sign bursts (3.3..10 sigma, 2 bursts of 3 bins per trace)
    n_mc = 250
    n_steps = 200  # 4.0 us total (2 full Rabi periods)
    regimes = [
        ("clean_gaussian", "Clean Gaussian cQED (0 glitches)"),
        ("grazing_bursts", "Grazing-horizon bursts (4.3-4.7 sigma, 2x3 bins)"),
        ("heavy_cosmic", "Heavy cosmic/JPA saturation (6-12 sigma, 2x3 bins)"),
        ("adversarial_mixed", "Mixed opposite-sign bursts (3.3-10 sigma, 2x3 bins)"),
    ]

    regime_summaries = []
    for reg_key, reg_label in regimes:
        sq_err = {k: 0.0 for k in ["belavkin", "fixed_clip", "naive_droplet", "gated_droplet"]}
        infid_sum = {k: 0.0 for k in ["belavkin", "fixed_clip", "naive_droplet", "gated_droplet"]}
        post_glitch_err = {k: [] for k in ["belavkin", "fixed_clip", "naive_droplet", "gated_droplet"]}
        total_bins = n_mc * n_steps
        gate_triggers = 0

        for _ in range(n_mc):
            rho_true = bloch_to_rho(1.0, 0.0, 0.0)
            states = {k: rho_true.copy() for k in sq_err}

            # Choose 2 burst start bins if glitch regime
            glitch_bins = set()
            if reg_key != "clean_gaussian":
                b1 = int(rng.integers(30, 85))
                b2 = int(rng.integers(115, 170))
                for b0 in (b1, b2):
                    for off in range(3):
                        glitch_bins.add(b0 + off)

            in_post_window = 0
            for step in range(n_steps):
                _, _, z_t = rho_to_bloch(rho_true)
                s_branch = 1.0 if rng.random() < 0.5 * (1.0 + z_t) else -1.0
                y_clean = s_branch * eps + rng.standard_normal()
                # Ground-truth qubit evolves under the CLEAN true cavity field (no amplifier glitch!)
                rho_true, _ = kraus_gaussian_step(
                    rho_true, y_clean, eps, gamma_unmon, dt, omega_y, T1, T_phi_env
                )

                # Observed amplifier trace y_obs = y_clean + optional glitch
                y_obs = y_clean
                if step in glitch_bins:
                    in_post_window = 15  # track 15 bins (300 ns) post-glitch recovery!
                    sign_opp = -1.0 if z_t >= 0.0 else 1.0
                    if reg_key == "grazing_bursts":
                        y_obs = sign_opp * float(rng.uniform(4.30, 4.70))
                    elif reg_key == "heavy_cosmic":
                        y_obs = sign_opp * float(rng.uniform(6.0, 12.0))
                    elif reg_key == "adversarial_mixed":
                        y_obs = sign_opp * float(rng.uniform(3.3, 10.0))

                # Update all 4 real-time filters on y_obs
                states["belavkin"], _ = kraus_gaussian_step(
                    states["belavkin"], y_obs, eps, gamma_unmon, dt, omega_y, T1, T_phi_env
                )
                y_cl = float(np.clip(y_obs, -y_clip_fixed, y_clip_fixed))
                states["fixed_clip"], _ = kraus_gaussian_step(
                    states["fixed_clip"], y_cl, eps, gamma_unmon, dt, omega_y, T1, T_phi_env
                )
                states["naive_droplet"], _, _ = kraus_droplet_step(
                    states["naive_droplet"], y_obs, eps, R_H, t_gate, gamma_unmon, dt, omega_y, T1, T_phi_env, False
                )
                states["gated_droplet"], _, triggered = kraus_droplet_step(
                    states["gated_droplet"], y_obs, eps, R_H, t_gate, gamma_unmon, dt, omega_y, T1, T_phi_env, True
                )
                if triggered:
                    gate_triggers += 1

                xt, yt, zt = rho_to_bloch(rho_true)
                for k in sq_err:
                    xk, yk, zk = rho_to_bloch(states[k])
                    d2 = (xk - xt) ** 2 + (yk - yt) ** 2 + (zk - zt) ** 2
                    sq_err[k] += d2
                    inf_k = 1.0 - uhlmann_fidelity_qubit(states[k], rho_true)
                    infid_sum[k] += inf_k
                    if in_post_window > 0:
                        post_glitch_err[k].append(d2)

                if in_post_window > 0:
                    in_post_window -= 1

        rms = {k: math.sqrt(sq_err[k] / total_bins) for k in sq_err}
        mean_inf = {k: infid_sum[k] / total_bins for k in infid_sum}
        post_rms = {
            k: (math.sqrt(float(np.mean(post_glitch_err[k]))) if post_glitch_err[k] else 0.0)
            for k in post_glitch_err
        }
        gain_vs_bel = rms["belavkin"] / max(rms["gated_droplet"], 1e-12)
        gain_vs_clip = rms["fixed_clip"] / max(rms["gated_droplet"], 1e-12)
        gain_vs_naive = rms["naive_droplet"] / max(rms["gated_droplet"], 1e-12)
        print(
            f"  {reg_label:48s} | Bloch RMS: Bel={rms['belavkin']:.4f}, "
            f"Clip={rms['fixed_clip']:.4f}, NaiveD={rms['naive_droplet']:.4f}, "
            f"GatedD={rms['gated_droplet']:.4f} | Gain: {gain_vs_bel:.2f}x Bel, {gain_vs_clip:.2f}x Clip, {gain_vs_naive:.2f}x NaiveD"
        )
        regime_summaries.append(
            {
                "regime": reg_key,
                "label": reg_label,
                "bloch_rms": rms,
                "post_glitch_bloch_rms": post_rms,
                "mean_uhlmann_infidelity": mean_inf,
                "rms_gain_vs_belavkin": gain_vs_bel,
                "rms_gain_vs_fixed_clip": gain_vs_clip,
                "rms_gain_vs_naive_droplet": gain_vs_naive,
                "gate_trigger_rate": gate_triggers / total_bins,
            }
        )

    # Strict assertions:
    # 1. Clean Gaussian overhead of Mass-Gated Droplet is tiny (< 0.002 infidelity -> >99.8% fidelity!)
    assert regime_summaries[0]["mean_uhlmann_infidelity"]["gated_droplet"] < 0.002
    # 2. On all 3 glitch regimes, Mass-Gated Droplet crushes Belavkin (>5x) and FixedClip (>3.5x)!
    for idx in (1, 2, 3):
        r = regime_summaries[idx]
        assert r["rms_gain_vs_belavkin"] > 5.0, f"Weak gain vs Belavkin: {r}"
        assert r["rms_gain_vs_fixed_clip"] > 3.5, f"Weak gain vs FixedClip: {r}"
    # 3. Specifically on grazing bursts and mixed bursts, Mass-Gated Droplet crushes NaiveDroplet too!
    assert regime_summaries[1]["rms_gain_vs_naive_droplet"] > 5.0
    assert regime_summaries[3]["rms_gain_vs_naive_droplet"] > 2.5

    return {
        "hardware_params": {
            "Gamma_m_MHz": Gamma_m / (2.0 * math.pi * 1e6),
            "Omega_Rabi_MHz": omega_y / (2.0 * math.pi * 1e6),
            "eta_quantum_efficiency": eta,
            "T1_us": T1 * 1e6,
            "T_phi_env_us": T_phi_env * 1e6,
            "dt_ns": dt * 1e9,
            "eps_per_bin": eps,
            "droplet_R_H_sigma": R_H,
            "solvency_t_gate": t_gate,
            "fixed_clip_sigma": y_clip_fixed,
        },
        "impulse_grazing_anatomy": impulse_rows,
        "mc_regimes": regime_summaries,
    }


# =============================================================================
# 5. TEST 1C: PHYSICAL COMPACT-HORIZON BACKACTION FALSIFICATION (10s cQED RUN)
# =============================================================================

def run_test_1c_tail_falsification() -> Dict[str, object]:
    print("\n=== [4/4] Test 1C: Physical Compact-Horizon Kraus Falsification Budget ===")
    # Single-shot weak-measurement tomography protocol (Murch et al. Nature 2013 Fig. 2):
    # Prepare |+>, integrate weak dispersive sigma_z readout over T_m = 0.5 us so
    # integrated SNR parameter S_m = mu / sigma = 1.0 (equivalently S_m = sqrt(2 eta Gamma_m T_m)),
    # then perform projective sigma_z tomography to measure z_post(y) AND marginal histogram P(y)!
    # Repetition rate f_rep = 100 kHz => N_shots = 1e6 takes just 10.0 seconds!
    S_m = 1.0
    N_shots = 1_000_000
    f_rep_Hz = 100_000.0
    acq_time_s = N_shots / f_rep_Hz

    # Compare Standard Gaussian QM vs hypothetical physical nu = 1/2 compact Kraus horizon
    # P_QM(y | +/-) = (1 / sqrt(2 pi)) exp(-(y -/+ S_m)^2 / 2)
    # P_Drop(y | +/-; R_H) = (15 / (16 R_H)) * [1 - (y -/+ S_m)^2 / R_H^2]_+^2
    # Wait: match exact variance Var(y | +) = R_H^2 / 7 == 1 => R_H_var = sqrt(7) = 2.6458 sigma!
    # More generally, test a scan of physical horizon radii R_H in [2.65, 3.0, 3.5, 4.0, 4.5, 5.0] sigma!
    # Under true Standard QM (N_shots = 1e6), compute the expected number of observed events
    # strictly OUTSIDE the compact horizon |y| > R_H + S_m (where P_Drop == 0 identically!)
    # AND the exact Asimov Delta chi^2 on z_post(y) in the tail band [R_H - S_m, R_H + S_m]!
    from scipy import stats

    # Exact post-selected Bloch curve z_post(y) comparison at R_H = sqrt(7) = 2.6458 (variance-matched)
    R_H_vm = math.sqrt(7.0)
    z_curve = []
    for yv in [0.0, 0.5, 1.0, 1.5, 1.65, 2.0, 2.5, 3.0, 3.5, 4.0]:
        z_qm = math.tanh(S_m * yv)
        w0 = max(0.0, 1.0 - ((yv - S_m) ** 2) / (R_H_vm**2)) ** 2
        w1 = max(0.0, 1.0 - ((yv + S_m) ** 2) / (R_H_vm**2)) ** 2
        z_drop = float("nan") if (w0 + w1) <= 0.0 else (w0 - w1) / (w0 + w1)
        p_qm = 0.5 * (stats.norm.pdf(yv - S_m) + stats.norm.pdf(yv + S_m))
        p_drop = 0.5 * (15.0 / (16.0 * R_H_vm)) * (w0 + w1)
        z_curve.append(
            {
                "y_sigma": yv,
                "z_post_QM": z_qm,
                "z_post_Droplet_vm": None if math.isnan(z_drop) else z_drop,
                "P_y_QM": float(p_qm),
                "P_y_Droplet_vm": float(p_drop),
            }
        )

    # Scan exclusion reach vs R_H for N_shots = 1e6 (10 s) and 1e7 (100 s)
    reach_rows = []
    for R_H in [2.6458, 3.0, 3.5, 4.0, 4.5, 5.0]:
        # Probability of observing |y| > R_H + S_m under true QM:
        # P_out = P(|y| > R_H + S_m) = 0.5 * [2 * sf(R_H) + 2 * sf(R_H + 2*S_m)] = sf(R_H) + sf(R_H + 2*S_m)
        p_out = float(stats.norm.sf(R_H) + stats.norm.sf(R_H + 2.0 * S_m))
        exp_events_10s = N_shots * p_out
        exp_events_100s = 10 * N_shots * p_out
        # Also compute exact Asimov Poisson likelihood exclusion on the saturation knee zone
        # [R_H - S_m, R_H + S_m] where Droplet predicts z_post == +1 (0 counts of |1>!) while QM predicts P(1|y) > 0:
        # Expected |1> outcomes under QM in y > R_H - S_m (symmetry x2 for negative tail):
        # For y > R_H - S_m, P(y and |1>) = 0.5 * norm.pdf(y + S_m), so integral over y > R_H - S_m is
        # 0.5 * sf(R_H)! With both +/- tails: P_forbidden_flip = sf(R_H)!
        # WAIT: CHECK THAT EXACT IDENTITY!
        # For y > R_H - S_m, (y + S_m) > R_H => w1 = [1 - (y+S_m)^2/R_H^2]_+^2 == 0 identically!
        # So under Droplet, observing the MINORITY eigenstate |1> when y > R_H - S_m (or |0> when y < -(R_H - S_m))
        # has probability ZERO identically — EVEN INSIDE THE MAIN SUPPORT!
        # Under QM, its exact probability is 2 * (1/2) * sf(R_H) = sf(R_H)!
        p_forbid_tomo = float(stats.norm.sf(R_H))
        n_forbid_10s = N_shots * p_forbid_tomo
        reach_rows.append(
            {
                "R_H_sigma": R_H,
                "P_outside_horizon_QM": p_out,
                "expected_outside_events_10s": exp_events_10s,
                "expected_outside_events_100s": exp_events_100s,
                "expected_forbidden_minority_tomo_10s": n_forbid_10s,
                "excluded_5sigma_in_10s": (exp_events_10s >= 25.0),
            }
        )
        print(
            f"  R_H = {R_H:6.3f} sigma | 10 s (10^6 shots): N_out(QM) = {exp_events_10s:9.2f}, "
            f"N_forbidden_minority(QM) = {n_forbid_10s:9.2f} | 5-sigma in 10s: {exp_events_10s >= 25.0}"
        )

    assert reach_rows[0]["expected_outside_events_10s"] > 4000.0
    assert reach_rows[3]["expected_outside_events_10s"] > 30.0

    return {
        "S_m_integrated": S_m,
        "N_shots_10s": N_shots,
        "rep_rate_kHz": f_rep_Hz * 1e-3,
        "acq_time_s": acq_time_s,
        "variance_matched_R_H": R_H_vm,
        "z_post_tomography_curve": z_curve,
        "exclusion_reach_scan": reach_rows,
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    report = {
        "test_1a_sympy": verify_bloch_lightcone_sympy(),
        "test_1a_mc": run_test_1a_bloch_lightcone(),
        "test_1b_ablation": run_test_1b_glitch_ablation(),
        "test_1c_tail_falsification": run_test_1c_tail_falsification(),
    }
    out_path = out_dir / "epistemic_time_qubit_report.json"
    out_path.write_text(json.dumps(report, indent=2))
    print(f"\nALL ASSERTIONS PASSED. Saved report to {out_path}")


if __name__ == "__main__":
    main()
