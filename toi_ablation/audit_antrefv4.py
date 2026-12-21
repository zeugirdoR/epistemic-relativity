#!/usr/bin/env python3
"""
Verification & Facility-Proxy Audit Script Responding to Referee Reports
antrefv4.pdf (19 Dec 2026) and antrefv5.pdf (20 Dec 2026).

Checks with strict programmatic assertions (every check can fail):
  1. Exact Rindler stress-energy mismatch integral int_0^inf u^3 (n_Drop - n_QED) du
     and exact Larmor u -> 0 Laurent series (1/u - 3/4 + u/16 vs 1/u - 1/2 + u/12).
  2. Exact COBE/FIRAS CMB frequency range x = h*nu / (k_B T_CMB) in [1.20, 11.25].
  3. Idealized static mirror kinematic parameters (10 MV / 25 MV/m, 15 MV / 30 MV/m)
     vs realistic 1.5 MV/m Tandem column (boundary-dominated).
  4. Gaussian-switching proxy P_c(x, eta) (for historical comparison with v5.0 Table 1)
     AND direct on-axis cos^2-ramped finite-mirror integral (Section 4b, P_c = 0.4094
     at x = 2, omega*c/a = 1 — explicitly demonstrating why the Gaussian proxy is NOT
     the mirror prediction and motivating the full solver lienard_wiechert_mirror.py).
  5. Direct 4D Minkowski Frenet-Serret curvature/torsion computation (kappa_1, kappa_2,
     kappa_3) from the Lorentz force matrix F^mu_nu and 4-velocity u^mu: verifies
     kappa_1^2 - kappa_2^2 - kappa_3^2 = (e/mc^2)^2 (E^2 - c^2 B^2),
     kappa_1 * kappa_3 = (e/mc^2)^2 c E B, velocity independence for pure E and pure B,
     and the order-one third curvature kappa_3 / kappa_1 = x / (2*pi) as v_perp -> 0.
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy import integrate
import sympy as sp

c = 2.99792458e8
e_chg = 1.602176634e-19
m_e = 9.1093837015e-31
hbar = 1.054571817e-34
h_planck = 2 * np.pi * hbar
k_B = 1.380649e-23
mc2_MeV = m_e * c**2 / (1e6 * e_chg)  # 0.51099895 MeV

print("=" * 76)
print("1. RINDLER STRESS-ENERGY MISMATCH & LARMOR LIMIT CHECK (WITH ASSERTS)")
print("=" * 76)
u_sym = sp.Symbol("u", positive=True)
I_drop_exact = sp.simplify(sp.integrate(u_sym**2 * (2 - u_sym)**2 / (4 - u_sym), (u_sym, 0, 2)))
I_planck_exact = sp.pi**4 / 15
I_diff_val = float(I_drop_exact - I_planck_exact)
ratio_planck = float(I_drop_exact / I_planck_exact)

assert sp.simplify(I_drop_exact - (64 * sp.log(2) - 44)) == 0
assert abs(float(I_drop_exact) - (64.0 * math.log(2.0) - 44.0)) < 1e-12
assert abs(float(I_drop_exact) - 0.36141956) < 1e-6
assert abs(I_diff_val - (-6.13251985)) < 1e-6
assert abs(ratio_planck - 0.0556549) < 1e-5

print(f"  Exact int_0^2 u^3 n_Drop(u) du = {I_drop_exact} = {float(I_drop_exact):.8f}")
print(f"  Exact int_0^inf u^3 n_QED(u) du = pi^4/15 = {float(I_planck_exact):.8f}")
print(f"  Mismatch int u^3 (n_Drop - n_QED) du = {I_diff_val:.8f} (94.43% deficit)")
print(f"  Droplet integral is {100.0 * ratio_planck:.2f}% of Planck energy density.")

# Larmor u -> 0 Laurent expansion (checked symbolically term-by-term!)
nD_series = sp.series((2 - u_sym)**2 / (u_sym * (4 - u_sym)), u_sym, 0, 2)
nQ_series = sp.series(1 / (sp.exp(u_sym) - 1), u_sym, 0, 2)
nD_poly = nD_series.removeO()
nQ_poly = nQ_series.removeO()

assert sp.simplify(nD_poly - (1 / u_sym - sp.Rational(3, 4) + u_sym / 16)) == 0
assert sp.simplify(nQ_poly - (1 / u_sym - sp.Rational(1, 2) + u_sym / 12)) == 0
assert sp.simplify(sp.limit(u_sym * (nD_poly - nQ_poly), u_sym, 0)) == 0
assert sp.simplify(sp.limit(nD_poly - nQ_poly, u_sym, 0) - sp.Rational(-1, 4)) == 0

print(f"  Larmor u->0 expansion: n_Drop = {nD_series}")
print(f"                         n_QED  = {nQ_series}")
print("  -> PASS: Exact match at leading 1/u Larmor pole; departs at O(1) constant (-3/4 vs -1/2, diff = -1/4).")

print("\n" + "=" * 76)
print("2. COBE/FIRAS CMB WIEN TAIL RANGE CHECK")
print("=" * 76)
T_cmb = 2.7255  # Fixsen 2009 K
# FIRAS covered 2.27 to 21.3 cm^-1 (68.05 GHz to 638.56 GHz)
nu_min_ghz = 2.27 * 100.0 * c / 1e9
nu_max_ghz = 21.3 * 100.0 * c / 1e9
x_firas_min = h_planck * (nu_min_ghz * 1e9) / (k_B * T_cmb)
x_firas_max = h_planck * (nu_max_ghz * 1e9) / (k_B * T_cmb)
assert abs(x_firas_min - 1.20) < 0.01
assert abs(x_firas_max - 11.25) < 0.02
print(f"  COBE/FIRAS (2.27 - 21.3 cm^-1 = {nu_min_ghz:.1f}-{nu_max_ghz:.1f} GHz, T_CMB={T_cmb} K):")
print(f"  Dimensionless x = h*nu / (k_B T_CMB) spans [{x_firas_min:.2f}, {x_firas_max:.2f}] (PASS).")
print("  Note: < 50 ppm residual is relative to peak brightness (~0.3% of local brightness at x = 11).")

print("\n" + "=" * 76)
print("3. IDEALIZED STATIC-MIRROR DESIGN POINTS VS REALISTIC 1.5 MV/m TANDEM")
print("=" * 76)
platforms = [
    ("10 MV Idealized Design Point (E = 25 MV/m, L = 40 cm)", 10.0, 25e6, True),
    ("15 MV Idealized Design Point (E = 30 MV/m, L = 50 cm)", 15.0, 30e6, True),
    ("10 MV Realistic Tandem Column (E = 1.5 MV/m, L = 667 cm)", 10.0, 1.5e6, True),
]
for name, V_MV, E_Vm, is_mirror in platforms:
    gamma_max = 1.0 + V_MV / mc2_MeV
    eta_one = float(np.arccosh(gamma_max))
    d_eta = 2.0 * eta_one if is_mirror else eta_one
    eta_G = d_eta / 3.642773
    a_val = e_chg * E_Vm / m_e
    c2_over_a = c**2 / a_val
    L_gap = (V_MV * 1e6) / E_Vm
    B_x2 = E_Vm / (np.pi * c)
    nu_c_GHz = (e_chg * B_x2 / (2 * np.pi * m_e)) / 1e9
    lam_c_cm = (c / (nu_c_GHz * 1e9)) * 100.0
    print(f"  * {name}:")
    print(
        f"      Delta_eta = {d_eta:.2f} (heuristic Gauss eta = {eta_G:.2f}), L_gap = {L_gap*100:.1f} cm, "
        f"c^2/a = {c2_over_a*100:.2f} cm, lam_c(x=2) = {lam_c_cm:.1f} cm, L/lam_c = {L_gap*100/lam_c_cm:.2f}"
    )

print("\n" + "=" * 76)
print("4. GAUSSIAN PROXY (HISTORICAL v5.0) VS DIRECT ON-AXIS FINITE MIRROR (4b)")
print("=" * 76)

def nQ(u):
    return 1.0 / np.expm1(u)

def nD(u):
    return np.where(u < 2.0, (2.0 - u)**2 / (u * (4.0 - u)), 0.0)

def em_rates_gauss(x, eta, n_fn):
    s = eta / (2.0 * np.pi)
    up = lambda u: (u**3 + 4 * np.pi**2 * u) * (
        n_fn(u) * np.exp(-((u - x) ** 2) * s * s) + (1.0 + n_fn(u)) * np.exp(-((u + x) ** 2) * s * s)
    )
    dn = lambda u: (u**3 + 4 * np.pi**2 * u) * (
        (1.0 + n_fn(u)) * np.exp(-((u - x) ** 2) * s * s) + n_fn(u) * np.exp(-((u + x) ** 2) * s * s)
    )
    kw = dict(points=[2.0, x], limit=400, epsabs=0, epsrel=1e-11)
    pref = s / (np.sqrt(np.pi) * x**3)
    gu = pref * integrate.quad(up, 1e-12, 60.0, **kw)[0]
    gd = pref * integrate.quad(dn, 1e-12, 60.0, **kw)[0]
    return gu, gd

x_grid = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0]
eta_half_10MV = float(np.arccosh(1.0 + 10.0 / mc2_MeV))  # 3.7164 => Delta_eta = 7.4328
eta_half_15MV = float(np.arccosh(1.0 + 15.0 / mc2_MeV))  # 4.1059 => Delta_eta = 8.2118
eta_10MV = 2.0 * eta_half_10MV / 3.642773  # 2.0404
eta_15MV = 2.0 * eta_half_15MV / 3.642773  # 2.2543
assert abs(2.0 * eta_half_10MV - 7.4328) < 1e-3
assert abs(eta_10MV - 2.0404) < 1e-3
assert abs(2.0 * eta_half_15MV - 8.2118) < 1e-3
assert abs(eta_15MV - 2.2543) < 1e-3

print(f"\n  [4a] Heuristic Gaussian-Window Proxy — 10 MV (Delta_eta={2*eta_half_10MV:.2f}, eta={eta_10MV:.2f}):")
print(f"  {'x':>4s} | {'B_z (mT)':>8s} | {'nu_c (GHz)':>10s} | {'P_c QED':>8s} | {'P_c A1':>8s} | {'Delta P_c':>9s}")
fac_10MV_rows = []
for xv in x_grid:
    gu_q, gd_q = em_rates_gauss(xv, eta_10MV, nQ)
    gu_d, gd_d = em_rates_gauss(xv, eta_10MV, nD)
    Pq = (gd_q - gu_q) / (gd_q + gu_q)
    Pd = (gd_d - gu_d) / (gd_d + gu_d)
    Pq_st = math.tanh(xv / 2.0)
    Rd_st = max(0.0, 1.0 - xv / 2.0) ** 2
    Pd_st = (1.0 - Rd_st) / (1.0 + Rd_st)
    Bz_mT = (xv * 25e6 / (2 * np.pi * c)) * 1e3
    nuc_GHz = (e_chg * (Bz_mT * 1e-3) / (2 * np.pi * m_e)) / 1e9
    fac_10MV_rows.append({
        "x": xv, "B_mT": round(Bz_mT, 2), "nu_c_GHz": round(nuc_GHz, 3),
        "Pc_QED": round(Pq, 4), "Pc_A1": round(Pd, 4), "delta_Pc": round(Pd - Pq, 4),
        "Pc_stat_QED": round(Pq_st, 4), "Pc_stat_A1": round(Pd_st, 4),
    })
    print(f"  {xv:4.1f} | {Bz_mT:8.2f} | {nuc_GHz:10.3f} | {Pq:8.4f} | {Pd:8.4f} | {Pd-Pq:+9.4f}")

assert abs(fac_10MV_rows[3]["Pc_QED"] - 0.7026) < 2e-4
assert abs(fac_10MV_rows[3]["Pc_A1"] - 0.7740) < 2e-4

print("\n  [4b] Direct On-Axis cos^2-Ramped Velocity-Form Integral (10 MV, Delta_eta = 7.43, omega*c/a = 1.0):")
print("       NOTE: Discrepancy with [4a] (0.4094 vs 0.7026 at x=2) proves the Gaussian proxy")
print("       is NOT the mirror prediction; full-angle/boundary calculation is in lienard_wiechert_mirror.py.")

def lw_helicity_finite_mirror(x, eta_max, omega_lab_over_a_over_c=1.0, theta=0.0):
    nu = x / (2.0 * np.pi)
    u_grid = np.linspace(-eta_max, eta_max, 120001)
    du = u_grid[1] - u_grid[0]
    ramp = 0.15 * eta_max
    W = np.ones_like(u_grid)
    edge = np.abs(u_grid) > (eta_max - ramp)
    W[edge] = np.cos(0.5 * np.pi * (np.abs(u_grid[edge]) - (eta_max - ramp)) / ramp) ** 2
    s = omega_lab_over_a_over_c
    phase = s * (np.sinh(u_grid) - np.cos(theta) * np.cosh(u_grid))
    exp_ph = W * np.exp(1j * phase)
    I_plus = np.sum(exp_ph * np.exp(+1j * nu * u_grid)) * du
    I_minus = np.sum(exp_ph * np.exp(-1j * nu * u_grid)) * du
    c_th = np.cos(theta)
    A_pos = 0.5 * ((1.0 + c_th) * I_plus + (1.0 - c_th) * I_minus)
    A_neg = 0.5 * ((1.0 + c_th) * I_minus + (1.0 - c_th) * I_plus)
    p_pos = float(np.abs(A_pos) ** 2)
    p_neg = float(np.abs(A_neg) ** 2)
    P_c = (max(p_pos, p_neg) - min(p_pos, p_neg)) / (p_pos + p_neg + 1e-30)
    R_lw = min(p_pos, p_neg) / (max(p_pos, p_neg) + 1e-30)
    return P_c, R_lw

lw_rows = []
for xv in [1.0, 1.5, 2.0, 2.5, 3.0]:
    pc0, r0 = lw_helicity_finite_mirror(xv, eta_half_10MV, omega_lab_over_a_over_c=1.0, theta=0.0)
    pc_off, _ = lw_helicity_finite_mirror(xv, eta_half_10MV, omega_lab_over_a_over_c=1.0, theta=0.02)
    pc_ideal = math.tanh(xv / 2.0)
    lw_rows.append({"x": xv, "LW_theta0_Pc": round(pc0, 4), "LW_theta20mrad_Pc": round(pc_off, 4), "tanh_half_x": round(pc_ideal, 4)})
    print(f"    x = {xv:3.1f}: LW_cos2(theta=0) P_c = {pc0:.4f} | LW_cos2(20 mrad) = {pc_off:.4f} | tanh(x/2) = {pc_ideal:.4f}")
assert abs(lw_rows[2]["LW_theta0_Pc"] - 0.4094) < 2e-4

print("\n" + "=" * 76)
print("5. EXACT 4D MINKOWSKI FRENET-SERRET CURVATURES (kappa_1, kappa_2, kappa_3)")
print("   COMPUTED DIRECTLY FROM LORENTZ FORCE MATRIX F^mu_nu AND u^mu")
print("=" * 76)
# Symbolic proof directly from F^mu_nu u_nu in (+, -, -, -) signature!
E_s, B_s, w_s = sp.symbols("E B w", positive=True)
g_mat = sp.diag(1, -1, -1, -1)

def mdot_sym(a, b):
    return sp.simplify((a.T * g_mat * b)[0, 0])

F_mat = sp.Matrix([
    [0, 0, 0, E_s],
    [0, 0, B_s, 0],
    [0, -B_s, 0, 0],
    [E_s, 0, 0, 0],
])
u_vec = sp.Matrix([sp.sqrt(1 + w_s**2), w_s, 0, 0])
d1 = F_mat * u_vec
d2 = F_mat * d1
d3 = F_mat * d2

k1_sq_sym = sp.simplify(-mdot_sym(d1, d1))
k1_sym = sp.sqrt(k1_sq_sym)
v2 = d2 / k1_sym - k1_sym * u_vec
k2_sq_sym = sp.simplify(-mdot_sym(v2, v2))
k2_sym = sp.sqrt(k2_sq_sym)
e1 = d1 / k1_sym
v3 = (d3 / k1_sym - k1_sym * d1) / k2_sym + k2_sym * e1
k3_sq_sym = sp.simplify(-mdot_sym(v3, v3))

inv1_sym = sp.simplify(k1_sq_sym - k2_sq_sym - k3_sq_sym)
inv2_sq_sym = sp.simplify(k1_sq_sym * k3_sq_sym)
assert sp.simplify(inv1_sym - (E_s**2 - B_s**2)) == 0
assert sp.simplify(inv2_sq_sym - (E_s * B_s)**2) == 0

# Check w -> 0+ limit of kappa_2/kappa_1 and kappa_3/kappa_1:
k2_over_k1_lim = sp.limit(sp.sqrt(k2_sq_sym / k1_sq_sym), w_s, 0, "+")
k3_over_k1_lim = sp.limit(sp.sqrt(k3_sq_sym / k1_sq_sym), w_s, 0, "+")
assert k2_over_k1_lim == 0
assert sp.simplify(k3_over_k1_lim - B_s / E_s) == 0

# Pure E (B -> 0) and pure B (E -> 0) velocity independence of I_FS = k1^2 - k2^2:
I_FS_pureE = sp.simplify((k1_sq_sym - k2_sq_sym).subs(B_s, 0))
I_FS_pureB = sp.simplify((k1_sq_sym - k2_sq_sym).subs(E_s, 0))
assert sp.simplify(I_FS_pureE - E_s**2) == 0
assert sp.simplify(I_FS_pureB + B_s**2) == 0

print(f"  PASS symbolic 4D FS invariant 1: k1^2 - k2^2 - k3^2 = {inv1_sym} (exact E^2 - B^2)")
print(f"  PASS symbolic 4D FS invariant 2: (k1*k3)^2 = {inv2_sq_sym} (exact (E*B)^2)")
print(f"  PASS pure-E I_FS = {I_FS_pureE}, pure-B I_FS = {I_FS_pureB} (strictly w-independent!)")
print(f"  PASS w -> 0+ limits: k2/k1 -> {k2_over_k1_lim}, k3/k1 -> {k3_over_k1_lim} = x/(2*pi) != 0!")

fs_rows = []
for xv in (0.5, 2.0, 4.0):
    B_val = xv / (2.0 * math.pi)
    w_val = math.sqrt(2.0 * 10.0 / 510998.95)  # 10 eV transverse energy
    k1_v = float(sp.N(sp.sqrt(k1_sq_sym.subs({E_s: 1.0, B_s: B_val, w_s: w_val}))))
    k2_v = float(sp.N(sp.sqrt(k2_sq_sym.subs({E_s: 1.0, B_s: B_val, w_s: w_val}))))
    k3_v = float(sp.N(sp.sqrt(k3_sq_sym.subs({E_s: 1.0, B_s: B_val, w_s: w_val}))))
    assert abs((k1_v**2 - k2_v**2 - k3_v**2) - (1.0 - B_val**2)) < 1e-12
    assert abs(k1_v * k3_v - B_val) < 1e-12
    fs_rows.append({"x": xv, "E_perp_eV": 10.0, "k2_over_k1": round(k2_v / k1_v, 6), "k3_over_k1": round(k3_v / k1_v, 6)})
    print(f"    x={xv:.1f}, E_perp=10 eV: k2/k1={k2_v/k1_v:.5f}, k3/k1={k3_v/k1_v:.5f} (x/2pi={B_val:.5f})")

out = {
    "stress_mismatch_exact_expr": str(I_drop_exact),
    "stress_mismatch_val": I_diff_val,
    "droplet_fraction_of_planck": ratio_planck,
    "larmor_drop_series": str(nD_poly),
    "larmor_qed_series": str(nQ_poly),
    "firas_x_range": [round(x_firas_min, 3), round(x_firas_max, 3)],
    "facility_10MV_gauss_proxy": fac_10MV_rows,
    "lw_finite_mirror_10MV_cos2_onaxis": lw_rows,
    "frenet_serret_4d_exact": fs_rows,
}
out_path = Path(__file__).resolve().parent / "antrefv4_audit_report.json"
out_path.write_text(json.dumps(out, indent=2) + "\n")
print(f"\nALL ASSERTIONS PASSED. Saved updated audit report -> {out_path}")
