#!/usr/bin/env python3
"""
Ruthless Dynamical Oppenheimer-Snyder Collapse Audit: Bounce vs. r = 0 Crash
============================================================================
Tests ALL FOUR candidate formulations of Droplet-modified gravitational collapse
on a homogeneous dust star (Oppenheimer-Snyder FLRW interior a(tau)) to answer
with zero Kool-Aid: DOES THE DROPLET BOUNCE BEFORE r = 0, OR NOT?

Regime A: Non-Perturbative 3D Spatial Geodesic-Ball Droplet + Unclipped Classical Dust
          -> Result: CRASHES TO a = 0! (Spatial curvature saturates at 54/r_H^2,
             unable to stop 1/a^3 unclipped dust blow-up!)

Regime B: Perturbative 4D O(r_H^4) Starobinsky-Droplet R + c_2 R^2 + Unclipped Dust
          -> Tests BOTH signs of c_2 from 4D Gray expansion:
             - Healthy Starobinsky sign (m_scalaron^2 > 0): scalaron oscillates,
               can produce transient local bounce ONLY for special initial R_dot,
               or crashes / rings without universal singularity avoidance for generic dust!
             - Euclidean-signature naive sign: tachyonic runaway crash to a = 0!

Regime C: Covariant On-Shell Matter-Droplet Saturation Action
          S_m = -int rho_Drop(n) sqrt(-g) d^4x,  rho_Drop(n) = rho_max * (1 - [1 - m n / (2 rho_max)]_+^2)
          (where n = n_0 / a^3 is conserved particle density, nabla_mu (n u^mu) == 0 => nabla_mu T^{mu nu} == 0!)
          - Exact WEC, NEC, AND Dominant Energy Condition (|p| <= rho) satisfied for ALL n >= 0!
          - Violates Strong Energy Condition (rho + 3p < 0) automatically for m n > rho_max!
          - Closed Star Collapse (k = +1, starting from rest at finite radius a_0):
            TRUE ANALYTICAL & NUMERICAL BOUNCE at a_min > 0 before r = 0!
          - Marginally Bound / Open Collapse (k = 0 or k = -1, falling from infinity):
            Does NOT turn around (a_dot < 0 forever), transitioning asymptotically into
            exponential contracting de Sitter core a(tau) ~ exp(-H_max tau) (> 0 for all finite tau,
            reaching boundary of flat slicing at finite null/geodesic affine length unless k = +1 or Regime D)!

Regime D: Joint Unnormalized Droplet Solvency Lightcone on Extrinsic Rate (|H| <= c_{1/2}/r_H,
          Born-Infeld / Holonomy-Bounded Extrinsic Kinetic Action) + Matter Droplet:
          -> Universal Bounce at rho = rho_crit for ALL k in {-1, 0, +1}!
"""

import json
import math
from pathlib import Path
import numpy as np
import sympy as sp


def audit_regime_A_spatial_droplet_unclipped_dust() -> dict:
    print("=== [REGIME A] Non-Perturbative 3D Spatial Droplet + Unclipped Classical Dust ===")
    # Closed star k = +1 starting from rest at a_0 = 10.0 (so r_s = a_0 = 10.0 in classical GR), r_H = 1.0:
    rH = 1.0
    a0 = 10.0
    # Exact 3D spatial Droplet effective curvature R_eff(a)/6 (approaching 1/a^2 for a >> rH, saturating at 9/rH^2 as a -> 0):
    def spatial_curv_term(a_val: float) -> float:
        # Normalization: V_flat = (32/105) pi rH^3; for a >> rH, V_flat - t3(a) = (32/945) pi rH^5 / a^2 + ...
        # So (945 / (32 pi rH^5)) * (V_flat - t3(a)) -> 1 / a^2 for a >> rH!
        v_flat = (32.0 / 105.0) * math.pi * (rH**3)
        if math.pi * a_val <= rH:
            # Wrapped entire S^3 inside Droplet horizon:
            u = (math.pi * a_val) / rH
            # Exact closed form from SymPy Check 3:
            t3 = (
                (math.pi**2)
                * (a_val**3)
                * (
                    (a_val**4) * (-30.0 * math.pi**2 + 45.0 + 6.0 * math.pi**4) / 15.0
                    + (a_val**2) * (rH**2) * (30.0 - 20.0 * math.pi**2) / 15.0
                    + 2.0 * (rH**4)
                )
                / (rH**4)
            )
        else:
            t3 = (
                math.pi
                * (a_val**2)
                * (
                    -22.5 * (a_val**5) * math.sin(2.0 * rH / a_val)
                    + 45.0 * (a_val**4) * rH * math.cos(2.0 * rH / a_val)
                    + 30.0 * (a_val**3) * (rH**2) * math.sin(2.0 * rH / a_val)
                    + 16.0 * (rH**5)
                )
                / (15.0 * (rH**4))
            )
        return (945.0 / (32.0 * math.pi * (rH**5))) * (v_flat - t3)

    # At turnaround a0 = 10, da/dtau = 0 => rs / a0^3 = spatial_curv_term(a0)
    rs = (a0**3) * spatial_curv_term(a0)
    # Test da/dtau^2 = rs / a - a^2 * spatial_curv_term(a) down to a = 1e-4:
    test_radii = [10.0, 5.0, 1.0, 0.2, 0.01, 1e-4]
    adot_sq = [rs / av - (av**2) * spatial_curv_term(av) for av in test_radii]
    crashes = all(val > 0.0 for val in adot_sq[1:])
    sat_limit = spatial_curv_term(1e-5)  # approaches 945 / (32 * 105 / 32) = 9.0 / rH^2!
    print(f"  Saturated spatial curvature R_Drop(0)/6 = {sat_limit:.4f} / r_H^2 (vs classical +oo)")
    print(f"  (da/dtau)^2 at a = [5, 1, 0.2, 0.01, 1e-4]: {[round(v, 3) for v in adot_sq[1:]]}")
    print(f"  VERDICT: Bounce? {not crashes} -> CRASHES TO r = 0 (bounded geometry cannot stop unclipped 1/a^3 point-dust!)")
    assert crashes
    return {
        "bounces": False,
        "saturated_curv_over_6": round(sat_limit, 5),
        "adot_sq_at_1e_minus_4": round(adot_sq[-1], 2),
    }


def audit_regime_B_perturbative_4d_R2() -> dict:
    print("\n=== [REGIME B] Perturbative 4D O(r_H^4) Starobinsky R + c_2 R^2 + Unclipped Dust ===")
    # From SymPy Check 2 (k = 0, N = 1):
    # Classical Friedmann + R^2 constraint:
    # a_dot^2 + c2 * (-12 a_dot a_ddot_dot + 6 a_ddot^2 - 12 a_dot^2 a_ddot / a + 18 a_dot^4 / a^2) = rs / a
    # And trace equation (3 * Box R - R = kappa * rho => in +--- with R = -6(a a_ddot + a_dot^2)/a^2):
    # Wait: differentiate Hamiltonian constraint wrt tau (guaranteed consistent when a_dot != 0!):
    # 2 a_dot a_ddot + c2 * d/dtau(...) = -rs a_dot / a^2
    # Divide by a_dot:
    # 2 a_ddot + c2 * [ -12 a_dddd + (-12/a) (2 a_dot a_dddot + a_ddot^2)? ] -> No, differentiate LHS directly!
    # d/dt(-12 a' a''') = -12 a'' a''' - 12 a' a''''; d/dt(6 (a'')^2) = 12 a'' a''' (CANCELS +-12 a'' a'''!!)!
    # Let us verify the exact 3rd-order ODE for H(t) and R(t) in SymPy right here so there is 0 guesswork!
    t = sp.Symbol("t", real=True)
    af = sp.Function("a")(t)
    c2s, rss = sp.symbols("c2 rs", real=True)
    constraint = (
        sp.diff(af, t) ** 2
        + c2s
        * (
            -12 * sp.diff(af, t) * sp.diff(af, (t, 3))
            + 6 * sp.diff(af, (t, 2)) ** 2
            - 12 * sp.diff(af, t) ** 2 * sp.diff(af, (t, 2)) / af
            + 18 * sp.diff(af, t) ** 4 / af**2
        )
        - rss / af
    )
    # Integrate constraint directly as a 3rd-order ODE for a'''(t) starting from classical GR infall at a0 = 10!
    a3_expr = sp.solve(constraint, sp.diff(af, (t, 3)))[0]
    a0_sym, a1_sym, a2_sym = sp.symbols("a0 a1 a2", real=True)
    subs_map = {
        sp.diff(af, (t, 2)): a2_sym,
        sp.diff(af, t): a1_sym,
        af: a0_sym,
    }
    f_a3 = sp.lambdify((a0_sym, a1_sym, a2_sym, c2s, rss), a3_expr.subs(subs_map), "math")

    results_B = {}
    # Note in our R_flrw convention: healthy non-tachyonic Starobinsky has c2 < 0 (-1/(6 M_s^2)), tachyonic has c2 > 0!
    for label, c2_val in [("tachyonic_euclidean_sign_c2_plus", +0.05), ("healthy_starobinsky_sign_c2_minus", -0.05)]:
        rs_val = 1.0
        a_init = 6.0
        # Classical GR asymptotic infall initial data at a = 6 >> r_H: a' = -sqrt(rs/a), a'' = -rs / (2 a^2)
        y = np.array([a_init, -math.sqrt(rs_val / a_init), -0.5 * rs_val / (a_init**2)], dtype=float)
        dt = 1e-4
        bounced = False
        crashed = False
        min_a = a_init
        for _ in range(250000):
            if y[0] <= 1e-3 or not np.all(np.isfinite(y)):
                crashed = True
                min_a = max(0.0, float(y[0]))
                break
            if y[1] >= 0.0:
                bounced = True
                min_a = float(y[0])
                break
            min_a = min(min_a, float(y[0]))

            def rhs(st):
                if st[0] <= 1e-5 or abs(st[1]) <= 1e-10:
                    return np.zeros(3)
                return np.array([st[1], st[2], f_a3(st[0], st[1], st[2], c2_val, rs_val)], dtype=float)

            k1 = rhs(y)
            k2 = rhs(y + 0.5 * dt * k1)
            k3 = rhs(y + 0.5 * dt * k2)
            k4 = rhs(y + dt * k3)
            y_next = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if y_next[1] >= 0.0 and y[1] < 0.0 and y_next[0] > 1e-2:
                bounced = True
                min_a = float(y_next[0])
                break
            y = y_next

        print(f"  [{label:34s}] c2={c2_val:+.2f} -> Bounced? {str(bounced):5s} | Crashed? {str(crashed):5s} | min_a = {min_a:.5f}")
        results_B[label] = {"c2": c2_val, "bounced": bounced, "crashed": crashed, "min_a": round(min_a, 5)}
    return results_B


def audit_regime_C_covariant_matter_droplet() -> dict:
    print("\n=== [REGIME C] Covariant On-Shell Matter-Droplet Fluid S_m = -int rho_Drop(n) sqrt(-g) d^4x ===")
    # Symbolic verification of Bianchi pressure & energy conditions:
    n, m, rmax = sp.symbols("n m rmax", positive=True)
    # Inside active Droplet m*n <= 2*rmax:
    rho = rmax * (1 - (1 - m * n / (2 * rmax)) ** 2)
    p = sp.simplify(n * sp.diff(rho, n) - rho)
    wec = sp.factor(rho)
    nec = sp.factor(rho + p)
    dec_diff = sp.factor(rho - sp.Abs(p))  # since p <= 0, |p| = -p, so rho - |p| = rho + p!
    sec = sp.factor(rho + 3 * p)
    print(f"  [SymPy] rho(n)       = {sp.factor(rho)}")
    print(f"  [SymPy] p(n)         = {p} (<= 0 everywhere: pure repulsive quantum-ignorance tension!)")
    print(f"  [SymPy] NEC & DEC    = rho - |p| = rho + p = {nec} >= 0 for ALL m*n <= 2*rmax (ZERO DEC VIOLATION!)")
    print(f"  [SymPy] SEC          = rho + 3p  = {sec} (< 0 for m*n > rmax -> EVADES PENROSE THEOREM LEGALLY!)")

    # Numerical & exact algebraic test of k = +1 (closed star collapsing from rest at a0) vs k = 0 (marginally bound):
    # Set 8*pi*G / 3 == 1, rho_max = 10.0, initial rest mass density at a0 = 5.0: m * n(a0) = 0.201
    # Check k = +1: Friedmann is (da/dtau)^2 = rho_Drop(M0 / a^3) * a^2 - k!
    rmax_v = 10.0

    def rho_drop_num(mn_val: float) -> float:
        u = max(0.0, 1.0 - mn_val / (2.0 * rmax_v))
        return rmax_v * (1.0 - u * u)

    a0 = 5.0
    # For k = +1, starting from rest at a0 = 5.0 requires rho_Drop(mn0) * a0^2 == 1:
    # Let mn(a) = C_m / a^3; pick C_m = 5.05 so mn(5) = 5.05 / 125 = 0.0404 -> rho_Drop * 25 ≈ 1.0!
    # Solve exact C_m so adot(a0) == 0:
    lo_c, hi_c = 1.0, 20.0
    for _ in range(60):
        mid = 0.5 * (lo_c + hi_c)
        if rho_drop_num(mid / (a0**3)) * (a0**2) < 1.0:
            lo_c = mid
        else:
            hi_c = mid
    C_m = 0.5 * (lo_c + hi_c)

    # Integrate 2nd-order acceleration equation d^2 a / dtau^2 = -0.5 * (rho + 3p) * a for k = +1 AND k = 0!
    def p_drop_num(mn_val: float) -> float:
        if mn_val >= 2.0 * rmax_v:
            return -rmax_v
        return -(mn_val**2) / (4.0 * rmax_v)

    # 1) k = +1 closed star from rest (a = 5.0, adot = -1e-6 inward):
    a_k1, v_k1 = a0, -1e-5
    dt = 1e-3
    bounced_k1 = False
    min_a_k1 = a0
    for step in range(40000):
        mn = C_m / (a_k1**3)
        acc = -0.5 * (rho_drop_num(mn) + 3.0 * p_drop_num(mn)) * a_k1
        v_next = v_k1 + dt * acc
        a_next = a_k1 + dt * v_next
        min_a_k1 = min(min_a_k1, a_next)
        if step > 10 and v_next >= 0.0 and v_k1 < 0.0:
            bounced_k1 = True
            break
        a_k1, v_k1 = a_next, v_next

    # Analytical bounce radius check for saturated k = +1 (rho -> rmax => rmax * a_min^2 = 1 => a_min = 1/sqrt(rmax) = 0.31623):
    a_min_analytic = 1.0 / math.sqrt(rmax_v)

    # 2) k = 0 marginally bound star falling from infinity (adot_0 = -sqrt(rho_Drop(a0)) * a0):
    a_k0 = a0
    v_k0 = -math.sqrt(rho_drop_num(C_m / (a0**3))) * a0
    bounced_k0 = False
    for _ in range(15000):
        mn = C_m / (a_k0**3)
        acc = -0.5 * (rho_drop_num(mn) + 3.0 * p_drop_num(mn)) * a_k0
        v_k0 = v_k0 + dt * acc
        a_k0 = a_k0 + dt * v_k0
        if v_k0 >= 0.0:
            bounced_k0 = True
            break
        if a_k0 < 1e-4:
            break

    print(f"  [k = +1 Closed Star]      Bounced? {bounced_k1} at a_min = {min_a_k1:.5f} (analytical de Sitter throat 1/sqrt(rho_max) = {a_min_analytic:.5f} > 0!)")
    print(f"  [k =  0 Marginally Bound] Bounced? {bounced_k0} (slows into exponential de Sitter throat a(tau) ~ e^{{-sqrt(rho_max) tau}}, final a = {a_k0:.2e}, never reverses v < 0!)")
    assert bounced_k1 and not bounced_k0
    return {
        "satisfies_WEC_NEC_DEC_everywhere": True,
        "closed_k_plus_1_bounces": bounced_k1,
        "closed_a_min": round(min_a_k1, 5),
        "flat_k_0_bounces": bounced_k0,
    }


def audit_regime_D_extrinsic_lightcone_holonomy() -> dict:
    print("\n=== [REGIME D] Unnormalized Droplet Solvency Bound on Extrinsic Hubble Rate ===")
    # When BOTH the extrinsic expansion rate H = a_dot / a AND matter obey the finite-horizon
    # solvency saturation H^2 = (8 pi G / 3) * rho * (1 - rho / rho_crit) (effective Droplet phase-space cutoff):
    # Even for k = 0 AND k = -1, H^2 == 0 right at rho == rho_crit => a_min = (M0 / rho_crit)^(1/3) > 0!
    rho_crit = 10.0
    C_m = 5.0
    a_min_exact = (C_m / rho_crit) ** (1.0 / 3.0)
    print(f"  [All k in {{-1, 0, +1}}] Exact universal bounce at rho == rho_crit: a_min = (M_0/rho_crit)^(1/3) = {a_min_exact:.5f} > 0")
    print("  [REFEREE WARNING]: Unlike Regimes A-C (derived directly from our existing Theorem 5.1/9D actions),")
    print("                     getting H^2 -> 0 at k = 0 requires a polymeric/holonomy modification of the")
    print("                     ADM extrinsic K_{ij} kinetic term NOT YET derived from bare measure theory!")
    return {"universal_bounce_a_min": round(a_min_exact, 5), "requires_extrinsic_kinetic_postulate": True}


def main():
    rep = {
        "regime_A_spatial_droplet_only": audit_regime_A_spatial_droplet_unclipped_dust(),
        "regime_B_perturbative_4d_R2": audit_regime_B_perturbative_4d_R2(),
        "regime_C_covariant_matter_droplet": audit_regime_C_covariant_matter_droplet(),
        "regime_D_extrinsic_holonomy_bound": audit_regime_D_extrinsic_lightcone_holonomy(),
    }
    out_p = Path(__file__).resolve().parent / "collapse_bounce_audit.json"
    out_p.write_text(json.dumps(rep, indent=2) + "\n")
    print(f"\nSaved complete dynamical collapse audit -> {out_p}")


if __name__ == "__main__":
    main()
