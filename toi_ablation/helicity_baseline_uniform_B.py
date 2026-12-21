"""Maxwell baseline for the helicity test when B is uniform well beyond the gap.

Charge in E(z) || B along z.  B uniform everywhere (free gyration before and after
the gap), E a mirror field with a smooth tanh edge of width d.  On-axis classical
(Lienard-Wiechert) amplitudes for the two circular polarisations:

    A_sg(s) = integral du exp(i*sg*nu*u + i*s*phi(u)),   dphi/du = exp(-eta),
    deta/du = g(z),  dz/du = sinh(eta)

Units c = a0 = 1 with a0 = e*E0/m; u = proper time; nu = x/(2*pi), x = 2*pi*c*B/E0;
s = omega/a0; f/f_c = s/nu.  sg = -1 is the cyclotron sense.

Compares the computed Pc with tanh(x/2) (ideal Maxwell/KMS) and with the droplet
detailed-balance ratio R_A = [1 - x/2]_+^2 applied locally (a postulate: A1 gives
no field equation from which a finite-apparatus value could be derived).

Also: the effect of ending the uniform-B region a distance D after the gap
(Pc_terminated), and the line-of-sight helicity off axis to first order in the
transverse velocity (Pc_off_axis); and the wide-angle ratio of photons counted by
rotation sense about the beam axis (Pc_rotation_sense_wide, run with --wide; slow).
Reported in paper/antrefv5_full.md, Appendix D.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

MC2 = 0.51099895  # MeV


def trajectory(V_MV, d, N=1_000_001):
    eta0 = np.arccosh(1 + V_MV/MC2)
    g = lambda z: 0.5*(1 - np.tanh(z/d))          # field on for z < 0
    z0 = 12*d
    ev = lambda u, y: y[1] - z0*(1 + 1e-12)
    ev.direction, ev.terminal = 1, True
    rhs = lambda u, y: [g(y[1]), np.sinh(y[0]), np.exp(-y[0])]
    sol = solve_ivp(rhs, [0, 1e4], [-eta0, z0, 0.0], method="DOP853",
                    rtol=1e-12, atol=1e-13, events=ev, dense_output=True)
    u = np.linspace(0, sol.t[-1], N)
    eta, z, phi = sol.sol(u)
    return u, eta, phi


def Pc_on_axis(u, eta, phi, x, f_over_fc):
    nu = x/(2*np.pi); s = f_over_fc*nu
    du = u[1] - u[0]; w = np.ones_like(u); w[0] = w[-1] = 0.5
    I2 = []
    for sg in (-1, +1):
        ph = sg*nu*u + s*phi
        I = np.sum(w*np.exp(1j*ph))*du
        r0 = sg*nu + s*np.exp(-eta[0]); r1 = sg*nu + s*np.exp(-eta[-1])
        I += np.exp(1j*ph[0])/(1j*r0) - np.exp(1j*ph[-1])/(1j*r1)   # free-gyration tails
        I2.append(abs(I)**2)
    return (I2[0] - I2[1])/(I2[0] + I2[1])


def Pc_droplet_local(x):
    R = max(0.0, 1 - x/2)**2
    return (1 - R)/(1 + R)



UNIT_M = MC2/25.0   # c^2/a0 in metres at E0 = 25 MV/m


def Pc_terminated(u, eta, phi, x, f_over_fc, D_m, mode, LB_m=None):
    """On-axis Pc when the outgoing free gyration ends a distance D_m after the gap.
    mode: 'infinite' (uniform B for ever), 'dump' (charge removed at D),
          'B_edge' (B ends abruptly at D, straight flight after),
          'taper'  (B falls as a tanh of width LB_m centred at D; v_perp ~ sqrt(B))."""
    nu = x/(2*np.pi); s = f_over_fc*nu
    du = u[1] - u[0]; w = np.ones_like(u); w[0] = w[-1] = 0.5
    rate1 = s*np.exp(-eta[-1]); sh1 = np.sinh(eta[-1]); D = D_m/UNIT_M; T = D/sh1
    I2 = []
    for sg in (-1, +1):
        ph = sg*nu*u + s*phi
        I = np.sum(w*np.exp(1j*ph))*du + np.exp(1j*ph[0])/(1j*(sg*nu + s*np.exp(-eta[0])))
        r1 = sg*nu + rate1; e1 = np.exp(1j*ph[-1])
        if mode == "infinite":
            I += -e1/(1j*r1)
        elif mode == "dump":
            I += e1*(np.exp(1j*r1*T) - 1)/(1j*r1)
        elif mode == "B_edge":
            I += e1*(np.exp(1j*r1*T) - 1)/(1j*r1) - e1*np.exp(1j*r1*T)/(1j*rate1)
        elif mode == "taper":
            LB = LB_m/UNIT_M; t = np.linspace(0, (D + 14*LB)/sh1, 2_000_001); dt = t[1] - t[0]
            b = 0.5*(1 - np.tanh((sh1*t - D)/LB))
            psi = nu*np.concatenate(([0.0], np.cumsum(0.5*(b[1:] + b[:-1])*dt)))
            ww = np.ones_like(t); ww[0] = ww[-1] = 0.5
            I += e1*np.sum(ww*np.sqrt(b)*np.exp(1j*(sg*psi + rate1*t)))*dt
        I2.append(abs(I)**2)
    return (I2[0] - I2[1])/(I2[0] + I2[1])


def Pc_off_axis(u, eta, x, f_over_fc, theta):
    """Line-of-sight helicity at polar angle theta, gyration part only, first order
    in v_perp, uniform B everywhere.  Reduces to Pc_on_axis at theta = 0."""
    nu = x/(2*np.pi); s = f_over_fc*nu
    du = u[1] - u[0]; w = np.ones_like(u); w[0] = w[-1] = 0.5
    sh, ch = np.sinh(eta), np.cosh(eta); c = np.cos(theta); q = (s/nu)*np.sin(theta)**2
    rate = s*(ch - c*sh)                      # d/du of omega*(t - z cos theta)
    Phi = np.concatenate(([0.0], np.cumsum(0.5*(rate[1:] + rate[:-1])*du)))
    J = {}
    for sg in (+1, -1):
        E = w*np.exp(1j*(sg*nu*u + Phi)); r0, r1 = sg*nu + rate[0], sg*nu + rate[-1]
        e0, e1 = np.exp(1j*sg*nu*u[0]), np.exp(1j*(sg*nu*u[-1] + Phi[-1]))
        J[sg, 0] = np.sum(E)*du + e0/(1j*r0) - e1/(1j*r1)
        J[sg, 1] = np.sum(E*sh)*du + sh[0]*e0/(1j*r0) - sh[-1]*e1/(1j*r1)
    amp = {pm: 0.5*(c + pm)*J[+1, 0] + 0.5*q*J[+1, 1] + 0.5*(c - pm)*J[-1, 0] - 0.5*q*J[-1, 1]
           for pm in (+1, -1)}
    Icyc, Iwr = abs(amp[-1])**2, abs(amp[+1])**2
    return (Icyc - Iwr)/(Icyc + Iwr)


def Pc_rotation_sense_wide(V_MV, x, d, th1_deg, th2_deg, f_lo_GHz, f_hi_GHz, nth=24, nf=160):
    """(N_cyc - N_wrong)/(N_cyc + N_wrong), photons counted by rotation sense about the
    beam axis (azimuthal harmonic of the field), integrated over polar angle and a lab
    band.  First order in v_perp, uniform B everywhere, free space, E0 = 25 MV/m.
    Keep the coasting cyclotron line f = f_c/(gamma0 - cos(theta) sinh(eta0)) out of the band."""
    u, eta, phi = trajectory(V_MV, d, N=600_001)
    nu = x/(2*np.pi); fc = 0.7426*(x/2.0)                       # GHz
    rs = np.exp(np.linspace(np.log(f_lo_GHz/fc), np.log(f_hi_GHz/fc), nf)); dlr = np.log(rs[1]/rs[0])
    xg, wg = np.polynomial.legendre.leggauss(nth)
    c1, c2 = np.cos(np.radians(th2_deg)), np.cos(np.radians(th1_deg))
    du = u[1] - u[0]; w = np.ones_like(u); w[0] = w[-1] = 0.5; sh, ch = np.sinh(eta), np.cosh(eta)
    N = np.zeros(2)
    for c, wq in zip(0.5*(c2 - c1)*xg + 0.5*(c2 + c1), wg):
        for r in rs:
            s = r*nu; q = (s/nu)*(1 - c*c); rate = s*(ch - c*sh)
            Phi = np.concatenate(([0.0], np.cumsum(0.5*(rate[1:] + rate[:-1])*du)))
            for k, sg in enumerate((-1, +1)):
                E = w*np.exp(1j*(sg*nu*u + Phi)); r0, r1 = sg*nu + rate[0], sg*nu + rate[-1]
                e0, e1 = np.exp(1j*sg*nu*u[0]), np.exp(1j*(sg*nu*u[-1] + Phi[-1]))
                J1 = np.sum(E)*du + e0/(1j*r0) - e1/(1j*r1)
                Js = np.sum(E*sh)*du + sh[0]*e0/(1j*r0) - sh[-1]*e1/(1j*r1)
                N[k] += wq*r*dlr*s*(abs(0.5*(c*J1 + sg*q*Js))**2 + abs(0.5*J1)**2)
    return (N[0] - N[1])/(N[0] + N[1])


if __name__ == "__main__":
    band = [0.3, 0.5, 0.7, 1, 1.5, 2, 3]
    print("Edge-shape dependence, x = 2, band 0.3..3 f_c (tanh(1) = 0.7616)")
    for V in (10, 25):
        for d in (0.05, 2, 5, 10):
            t = trajectory(V, d); p = [Pc_on_axis(*t, 2.0, r) for r in band]
            print(f"  V={V:>2} MV  edge d={d:<5} Pc = {min(p):.3f} .. {max(p):.3f}")
    print("\nx-scan, edge d=5: Maxwell computed (band min..max) | tanh(x/2) | droplet-local | gap")
    for V in (10, 25):
        t = trajectory(V, 5)
        for x in (0.5, 1.0, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0):
            p = [Pc_on_axis(*t, x, r) for r in band]
            print(f"  V={V:>2} MV x={x:<4}  {min(p):.3f}..{max(p):.3f} | {np.tanh(x/2):.3f}"
                  f" | {Pc_droplet_local(x):.3f} | {Pc_droplet_local(x) - max(p):+.3f}")
    print("\nVoltage dependence, x = 2, edge d=2")
    for V in (1, 2, 3, 5, 10, 25):
        t = trajectory(V, 2); p = [Pc_on_axis(*t, 2.0, r) for r in band]
        print(f"  V={V:>2} MV  Pc = {min(p):.3f} .. {max(p):.3f}")

    t = trajectory(10, 2, N=2_000_001)
    print("\nOutgoing gyration ended a distance D after the gap, 10 MV, x = 2")
    Ds = (2, 5, 10, 20, 50, 100, 200, 400)
    for r in (1, 3):
        print(f"  f/f_c = {r}: uniform B for ever -> {Pc_terminated(*t, 2.0, r, 1, 'infinite'):.3f}")
        print("    D (m)        " + "".join(f"{D:>8}" for D in Ds))
        print("    beam dumped  " + "".join(f"{Pc_terminated(*t, 2.0, r, D, 'dump'):8.3f}" for D in Ds))
        print("    B hard edge  " + "".join(f"{Pc_terminated(*t, 2.0, r, D, 'B_edge'):8.3f}" for D in Ds))
        print("    B taper 20 m " + "".join(f"{Pc_terminated(*t, 2.0, r, D, 'taper', 20):8.3f}" for D in Ds))
    print("\nOff-axis line-of-sight helicity, 10 MV, x = 2, edge d=2")
    for r in (0.5, 1, 3):
        print(f"  f/f_c = {r}: " + "  ".join(f"{a} deg: {Pc_off_axis(t[0], t[1], 2.0, r, np.radians(a)):.3f}"
                                              for a in (0, 1, 2, 5, 10, 20)))

    if "--wide" in sys.argv:
        print("\nWide-angle rotation-sense ratio, 10 MV, 0.5-15 GHz (slow)")
        for d, x, a1, a2 in ((0.05, 1.0, 25, 155), (0.05, 2.0, 25, 155), (5, 1.0, 25, 155), (5, 2.0, 25, 155),
                             (2, 1.5, 30, 150), (2, 2.0, 30, 150), (2, 3.0, 30, 150)):
            print(f"  edge d={d:<4} x={x}  [{a1},{a2}] deg: {Pc_rotation_sense_wide(10, x, d, a1, a2, 0.5, 15.0):.4f}"
                  f"   tanh(x/2) = {np.tanh(x/2):.4f}", flush=True)
