# Referee Report (Second Round)

**Manuscript:** *Testing Classical Maxwell / KMS Helicity Detailed Balance Against a Compact-Horizon Occupation Kernel (Version A1) in Collinear E_z ∥ B_z Fields*, Version 5.0 (20 December 2026)  
**Author:** C. C. Rodríguez  
**Source reviewed:** `zeugirdoR/epistemic-relativity@e067a3c`  
`paper/epistemic_time_ramsey_proposal_v5_0.tex`, `paper/response_to_antrefv4.md`,  
`toi_ablation/audit_antrefv4.py`, `toi_ablation/antrefv4_audit_report.json`  
**Previous report:** `paper/antrefv4.md` (19 December 2026), cited below as R1  
**Referee:** Claude (Anthropic), 20 December 2026  
**Addendum:** Appendix D, added 22 December 2026 (a termination-proof Maxwell baseline and the sharpest available test)  
**Recommendation:** Major revision. The author accepted every point of R1 and the manuscript is much improved. Three problems remain. (1) Version A1, with the commitments now stated for it, already implies the Maxwell result for the proposed measurement, so there is nothing left for the apparatus to decide. (2) Table 1 is not the Maxwell prediction for the mirror; a direct integration gives values from 0.04 to 0.77 at x = 2 depending on how the trajectory ends, and the author's own audit file contains one of these values without reporting it. (3) The mirror is neither free space nor an existing facility. I recommend closing A1 on paper and, if an experiment is still wanted, recasting it as described in Section 4.

---

## 1. Summary of the revision

Version 5.0 replaces the single-quantum counting protocol of v4.1 with the helicity test proposed in R1, Section 4. The hypothesis, now called Version A1, applies the droplet kernel n_Drop to every level of the Landau ladder and predicts a degree of circular polarisation P_c = 1 for x = 2πcB_z/E_z ≥ 2, against tanh(x/2) for Maxwell electrodynamics. The wakefield stage is replaced by a 10–15 MV electrostatic mirror with E_z = 25–30 MV/m, a 20 cm bore, and polarimetry at 0.2–1.8 GHz. Finite-duration predictions (Table 1, Figure 1) are obtained from the Gaussian-switched rate integrals of v4.1 with an "equivalent Gaussian width" η = Δη/3.6428, giving a contrast of 7–8 polarisation points. The author assigns more than 99.9% prior weight to Maxwell and states that a Maxwell result closes Version A.

## 2. Disposition of the R1 requests

| R1 request | Status | Comment |
|---|---|---|
| 1. Say which assumption is abandoned; give the lab-frame prediction | Partly | Assumption (a) is named and P_c = 1 is given. The choice is not sufficient (3.1). |
| 2. Full ladder, or justify an n = 0 restriction | Resolved | Ladder form adopted; the n = 0 escape (A2) is declined. |
| 3. General Frenet–Serret response; continuity at I_FS = 0 | Open, acknowledged | Flagged as an obstruction. The test worldline itself lies outside the stated sector (3.5). |
| 4. Realisable trajectory | Partly | Static mirror is kinematically sound. It is not an existing facility (3.3). |
| 5. Boundaries | Not resolved | The criterion R_ap ≫ c²/a is the wrong one, and the electrodes are not addressed (3.3). The error originates in R1; see Appendix C. |
| 6. Why Gibbs states are untouched | Open, acknowledged | Stated candidly as unmotivated. |
| 7. P_c(x) for a concrete facility | Not resolved | Table 1 is a surrogate model, not the mirror (3.2). |
| 8. Citations, Lean wording, authorship, scope | Resolved | New citation problems in 3.7. |

I reproduced Table 1 to every quoted digit, the integral ∫₀² u³ n_Drop du = 64 ln 2 − 44 = 0.361420, the Laurent expansion n_Drop = 1/u − 3/4 + u/16 + …, the FIRAS range x ∈ [1.20, 11.25], and the rapidity spans 7.43 and 8.21. Sole authorship with an AI-assistance note, the retitling, the "exempted, not explained" wording for storage rings, and the added B_z → −B_z reversal check are all improvements.

## 3. Major concerns

### 3.1 A1 as stated already implies the Maxwell result

The manuscript defines A1 by three commitments: the lab field is in the Minkowski vacuum ("does not assert that the Minkowski vacuum is replaced by a different global quantum state"), the coupling is linear, and the field commutator is unchanged. Under those three commitments the proposed observable has the Maxwell value, whatever n(u) is.

The argument is short. With linear coupling the Heisenberg field is A = A_in + A_ret[J] exactly. A_ret is built from the retarded Green function, which is the commutator. For n ≫ 1 and a bunch gyrating in phase, J is a classical current, so the radiated field is a classical field fixed by the commutator alone. A heterodyne receiver measures that field. Its two circular components on axis are the amplitudes A± of the manuscript's own box in Section 3, with |A₋|²/|A₊|² = e⁻ˣ. No occupation kernel enters. The same holds for incoherent emission: with the lab modes initially empty, the number of photons emitted into a lab mode is fixed by the source correlator and the mode function.

So the value P_c = 1 is not derived from A1's postulates. It is obtained by taking the comoving rates with n_Drop and then counting one lab photon of the wrong rotation sense per up-transition. That bookkeeping (Unruh–Wald) is a theorem about the Minkowski vacuum with Planckian Rindler occupation. Used with a different kernel, the lab description and the comoving description of the same events disagree.

Abandoning assumption (a) of R1 does not remove the disagreement. Counted events are not observer-dependent: by J_z conservation each wrong-sense photon registered by a lab antenna corresponds to one upward step of the electron, and the electron's final level can be read out in the lab. There is one number N₋, and Maxwell's equations in the lab frame fix it.

The author therefore has two consistent positions.

- **(i) Keep the three commitments.** Then A1 makes no prediction different from Maxwell for any classical source, and the ladder form is withdrawn on paper. No apparatus is needed.
- **(ii) Keep P_c = 1.** Then A1 modifies the lab-frame field equation: the far field of a prescribed current J is not the retarded Maxwell solution, at the 7–24 point level, at GHz frequencies and MV/m fields. Because Maxwell's equations are linear in the source, any source with the same J radiates the same field, whatever force moves the charges. The manuscript must then state the modified lab-frame law and explain why it has not been seen in radio-frequency practice.

R1 (Section 4.5) said that Version A is excluded if Maxwell's equations hold. The point here is stronger: A1's own commitments entail that they hold for this measurement. The prior of "> 99.9%" understates this.

### 3.2 Table 1 is not the Maxwell prediction for the mirror

Table 1 and Figure 1 are computed from Eqs. 6–7 of v4.1. Those integrals describe a dipole whose coupling is switched on and off with a Gaussian envelope on an eternal hyperbola, summed over all emission directions and all lab frequencies. The mirror is a different system: the charge exists before and after the gap, the acceleration has hard edges, and a receiver sees one direction and one band. The substitution η = Δη/3.6428 has no derivation.

I integrated the on-axis Liénard–Wiechert amplitudes directly for the 10 MV mirror (Δη = 7.43), with the same phase factor as the manuscript's box and three ways of ending the trajectory (Appendix A.1). Values are the Maxwell P_c at lab frequency f = f_c unless stated.

| Model of the same 10 MV mirror | x = 1 | x = 2 | x = 3 |
|---|---|---|---|
| Stationary limit, tanh(x/2) | 0.462 | 0.762 | 0.905 |
| Table 1, Maxwell column (Gaussian surrogate) | 0.410 | 0.703 | 0.864 |
| Table 1, A1 column | 0.467 | 0.774 | 0.920 |
| Direct: uniform B_z everywhere, E_z in the gap only | 0.484 | 0.758 | 0.896 |
| Direct: same, range over f/f_c = 0.1 to 3 | 0.42–0.54 | 0.71–0.78 | 0.87–0.90 |
| Direct: B_z confined to the gap (hard edge) | 0.014 | 0.040 | 0.066 |
| Direct: amplitude window with 15% cos² ramps | 0.246 | 0.445 | 0.579 |
| Author's audit, section 4b (ωc/a = 1) | 0.216 | 0.409 | 0.567 |

Three things follow.

1. **The Maxwell prediction depends on the termination far more than the two hypotheses are claimed to differ.** At x = 2 it ranges from 0.04 to 0.77. The quoted contrast is 0.07.
2. **With uniform B_z extending beyond the gap, Maxwell lands on the A1 column of Table 1.** At x = 2 the direct value is 0.758; Table 1 gives 0.703 for Maxwell and 0.774 for A1. At x = 1 the direct Maxwell value (0.484) is above the tabulated A1 value (0.467). The decision rule in Section 5 refers to a pre-published as-built Maxwell curve, not to Table 1, so the rule itself is safe. But then Table 1, Figure 1 and the "7–8 point contrast" say nothing about the facility.
3. **The author's audit already contains the discrepancy.** Section 4b of `audit_antrefv4.py` performs a direct integration for the 10 MV mirror and stores P_c = 0.4094 at x = 2 in `antrefv4_audit_report.json`, against 0.7026 in Table 1. I reproduce its five values exactly. Neither the manuscript nor the response mentions them.

The physical reason is the forward formation length. For a detector on the beam axis the phase ω(t − z/c) freezes as the electron leaves at γ₀ = 20.6. It advances by one radian over 2γ₀²c/ω, about 54 m at f_c for x = 2. Whatever the charge does over tens of metres after the gap adds coherently to what it did inside. If the gyration simply continues, the result stays near tanh(x/2). If the rotation stops at the gap exit, the stopping radiates equally into both senses with an amplitude of order exp(η₀) ≈ 40 times the signal, and the polarisation is lost.

For A1 the situation is worse. The manuscript restricts A1 to the stationary free-space hyperbola, so A1 has no prediction for any of these geometries. Its column in Table 1 is a definition by substitution, not a consequence of a stated law.

### 3.3 The mirror is not free space and not an existing facility

**Boundaries.** The manuscript takes R_ap/(c²/a) ≈ 10–12 as establishing free space. The radiation being measured has comoving wavelength λ_c = (4π²/x)·c²/a, about 20 c²/a at x = 2. Every length in the apparatus is a fixed multiple of c²/a, so the following ratios do not depend on E_z.

| Quantity (10 MV, 25 MV/m) | x = 0.5 | x = 1 | x = 2 | x = 4 |
|---|---|---|---|---|
| f_c (GHz) | 0.186 | 0.372 | 0.743 | 1.486 |
| λ_c (cm) | 161 | 81 | 40 | 20 |
| Gap L / λ_c | 0.25 | 0.50 | 0.99 | 1.98 |
| Bore radius R_ap / λ_c | 0.12 | 0.25 | 0.50 | 0.99 |

In general L/λ_c = (eV/m_e c²)·x/4π², which is 0.50x at 10 MV and 0.74x at 15 MV.

- For x ≤ 1 at 10 MV the electrodes are at most half a wavelength apart in the turnaround frame. A dipole parallel to two conducting plates closer than λ/2 has no propagating mode to radiate into. Emission near the turning point is inhibited, not weakly perturbed.
- If the bore wall is conducting, its lowest cutoff (TE₁₁, 0.44 GHz for a 20 cm radius) lies above f_c for x ≤ 1, and only two or three modes propagate at x = 2.
- An electron injected at kinetic energy eV into a gap of potential V turns exactly at the far electrode. Holding the electrode a distance d from the turning point costs a potential E_z·d. For d = λ_c/2 at x = 2 that is 5 MV, so a 10 MeV turnaround needs a 15 MV gap.

The experiment is therefore Maxwell with boundaries at every tabulated x. This is acceptable for a classical measurement, but the manuscript's phrases "true free-space aperture" and "cleanly entering the free-space regime" are not supported, and A1 is not defined with boundaries.

**Existence.** The table caption reads "concrete existing-facility predictions" and the text says "existing 10–15 MV Tandem / Pelletron accelerator class". Tandems reach those terminal voltages for ions along a graded column in pressurised gas, at roughly 2 MV/m. The proposal needs 25–30 MV/m DC across a single 40–50 cm vacuum gap with a 40 cm clear bore. DC electron guns hold about 10 MV/m at 0.5 MV across gaps of about 7 cm, and DC breakdown voltage grows more slowly than the gap. I know of no DC structure near the proposed one. At a column-like 2 MV/m the same physics needs a 5 m gap, λ_c = 5 m and f_c = 60 MHz at x = 2. The facility should be described as a design estimate.

### 3.4 The observable is not yet specified

1. **Frequency.** The ν_c column and the "0.2–1.8 GHz" band are comoving frequencies. On axis the lab spectrum is Doppler-spread over f_c·exp(∓η₀), which is 18 MHz to 30 GHz at x = 2 for the 10 MV mirror. The measured band has to be chosen, and P_c depends on it (table in 3.2).
2. **Direction.** The ladder ratio N₋/N₊ counts photons by rotation sense about the beam axis over all directions. A polarimeter measures helicity along its line of sight. The two agree only on axis. The acceptance cone must be stated and the prediction computed for it.
3. **Radiation from the longitudinal acceleration.** The turnaround itself radiates about (2α/π)(Δη − 1) ≈ 0.03 photons per electron per e-fold of frequency. From Eq. (4) of the manuscript, with the factor noted in minor point 5, I estimate the gyration signal at N₊ ≈ 6 × 10⁻⁷ to 6 × 10⁻⁶ per electron at x = 2 for 1–10 eV transverse energy, and N₋ about seven times smaller. The longitudinal radiation is therefore about four orders of magnitude stronger, is equally coherent, and is linearly polarised. It vanishes exactly on axis and is orthogonal to the signal by azimuthal symmetry, so it sets the alignment and mode-purity requirement of the receiver. The manuscript does not mention it.
4. **Signal level and coherence.** No yield is quoted. With my estimate, 10⁸ electrons radiating incoherently give about 10² photons of 3 μeV per pass, below k_BT of a single room-temperature receiver mode. Coherence is therefore required, and the manuscript needs a coherence budget: bunch length against the lab wavelength, energy spread against turning depth, and gyrophase spread.
5. **Space charge.** For 10⁸ electrons the Brillouin limit ω_p² < ω_c²/2 requires a bunch radius above about 5 mm at x = 0.5 and 2 mm at x = 2. At 5 mm the space-charge potential is about 29 V, larger than the 1–10 eV coherent kick.

### 3.5 The test worldline lies outside the sector to which A1 is restricted

The manuscript restricts A1 "strictly to the straight-line κ₂ = κ₃ = 0 free-space sector". The classical charge whose radiation is measured does not follow such a worldline. For a charge in collinear fields I find (Appendix A.2), with w = v⊥/c,

- κ₁² − κ₂² − κ₃² = (e/mc²)²(E² − c²B²) and κ₁κ₃ = (e/mc²)²·cEB, exactly;
- κ₃ ≈ (x/2π)·κ₁, which is 0.08 to 0.64 of κ₁ across the scan;
- κ₂ ≈ w·(1 + c²B²/E²)·κ₁, which is 2 × 10⁻³ to 9 × 10⁻³ of κ₁ for 1–10 eV.

The straight hyperbola is the guiding-centre worldline, with the gyration treated as an internal degree of freedom. That is a reasonable model for w ≪ 1, but for n ≫ 1 the split has no invariant meaning: there is one classical worldline, and it has κ₂ ≠ 0 and κ₃ of order κ₁. The manuscript should state that A1 is applied to the guiding centre and that its response is assumed continuous in w at w = 0. That assumption sits beside the discontinuity at I_FS = 0, which the manuscript already concedes.

### 3.6 The verification claims are overstated

The response says every calculation in R1 was "independently verified" by `audit_antrefv4.py`. The numbers in the manuscript are correct. The script does not support the wording.

1. Success messages are hard-coded and print whatever is computed. One reads "Exact match at 1/u AND −1/2; first difference is at O(u)", directly under a computed series showing −3/4. The manuscript has the correct value.
2. The I_FS identity "verified in SymPy" is `simplify(cosh² − sinh²)` applied to curvature expressions typed in by hand. Nothing about Frenet–Serret curvatures is computed.
3. Code comments give Δη = 7.39 and η = 2.03 where the code computes 7.43 and 2.04.
4. The one genuinely independent check in the script, the direct integration of section 4b, contradicts Table 1 and is not reported (3.2).

"Checked against the referee's values" would be accurate. A check that can only pass is not a check.

### 3.7 Prior work is missing

1. **The classical route to the Unruh bath has a literature.** Higuchi, Matsas and Sudarsky (Phys. Rev. D 46, 3450, 1992) showed that bremsstrahlung encodes the Unruh bath. Cozzella, Landulfo, Matsas and Vanzella (Phys. Rev. Lett. 118, 161102, 2017; arXiv:1701.03446) proposed observing the Unruh effect in the classical radiation of an accelerated circulating charge. Version 5.0 presents the classical-limit test as originating in R1. R1 did not cite these papers and should have (Appendix C). The manuscript must cite them and say what, if anything, its helicity observable adds to theirs.
2. **Results are invoked by name without a reference:** Unruh–Wald (Phys. Rev. D 29, 1047, 1984) and Bisognano–Wichmann (J. Math. Phys. 16, 985, 1975).
3. **Six of the ten bibliography entries are never cited in the text:** the referee report, Letaw, Boyer, Bell–Leinaas, Danielson et al., and FIRAS.

### 3.8 The conclusions go beyond the test

1. "Confirming Maxwell … falsifies modular-scale Version A in full." The test bears on A1. The n = 0 form A2 is withdrawn by the author's choice, on good grounds, but is not tested. The text should say so.
2. The closing paragraph lists "regular black-hole core ringdown echoes", "m₂/m₀ = √10" and "gravitational superposition fission" as the programme to which the result redirects. None is defined or supported in this manuscript. They belong in a separate outlook, without numbers.

## 4. Suggested path

**Step 1. Close A1 on paper.** A two-page note suffices: the definition of A1, the argument of 3.1, and the conclusion that the ladder form either coincides with Maxwell for classical sources or requires a modified lab-frame field equation that the author does not propose. This needs no hardware and is a cleaner result than a null measurement would be.

**Step 2. If an experiment is still wanted, change its purpose.** The helicity ratio |A₋|²/|A₊|² = e⁻ˣ in ordinary classical radiation is a signature of the Unruh bath of the kind Cozzella et al. proposed, and to my knowledge it has not been measured. That is worth a proposal on its own merits, with A1 mentioned as a retired foil. The paper is then the Stage 0 computation:

- a fully specified geometry, with electrodes, bore, solenoid extent and beam transport to the dump;
- the Maxwell field at the receiver, by direct integration or a particle-in-cell code, as a function of lab frequency and acceptance angle;
- the longitudinal-acceleration background and the receiver mode purity needed to reject it;
- a yield, a coherence budget and a space-charge budget.

One result from 3.2 is useful for the design. With B_z uniform well beyond the gap on the detector side, and the band chosen below f_c, a hard-edged E_z costs almost nothing: at f/f_c = 0.3 and x = 2 I obtain P_c = 0.766 (10 MV) and 0.762 (15 MV), against the ideal 0.762. The price is solenoid length. After the gap the electron advances γ₀β₀λ_c ≈ 8 m per gyration, and the field must stay uniform over several gyrations or end adiabatically. *[Superseded 22 December: this understates the requirement, and an adiabatic ending does not help. See Appendix D.3.]*

**Step 3. Keep the calibrations.** The B_z → −B_z reversal is already in the decision rule. Add a run with E_z = 0, where the bunch drifts through B_z and emits pure cyclotron radiation with P_c = 1 under any hypothesis. This measures polarimeter cross-talk in place.

## 5. Minor points

1. **Sign.** "−dR/dx|ₓ₌₀ = −1" should read dR/dx|ₓ₌₀ = −1.
2. **"Zero free parameters."** The slope condition is a normalisation of temperature. It makes R_A agree with e⁻ˣ to first order by construction. The cutoff at x = 2 then rests on two choices, ν = 1/2 and that normalisation, and the text should say so.
3. **"5.57% of Planck."** The droplet integral is 5.57% of the Planck value; the deficit is 94.4%. The sentence reads as if the deficit were 5.57%.
4. **Landau number.** With ħω_c = 0.8–7 μeV, transverse energies of 1–10 eV give n ≈ 10⁵–10⁷, not 10⁴–10⁶.
5. **Γ₀.** Eq. (4) uses the inertial Γ₀ and omits the factor (1 + 4π²/x²) of the manuscript's own Eq. (3). It cancels in the ratio and matters for yields (a factor 10.9 at x = 2).
6. **Peak contrast.** The text gives "+7.15 to +8.08"; the figure gives +7.20. The 10 MV peak is 7.20 at x = 1.82; 7.15 is the value at x = 2.
7. **Table 1 columns.** B_z and ν_c are for the 10 MV case only. At 15 MV they are 1.2 times larger (31.9 mT and 0.892 GHz at x = 2). The ranges "6.6–63.7 mT" and "0.2–1.8 GHz" mix the two.
8. **"R_ap ≥ 10 c²/a."** The 10 MV value is 9.8.
9. **Self-containment.** The central formulas appear only as "Eqs. (6)–(7) of v4.1", and "Theorem 1" is not restated. Reproduce both.
10. **FIRAS.** The 50 ppm figure is relative to the peak brightness. At x = 11 that is about 0.3% of the local brightness. The conclusion is unaffected.
11. **Lean.** The phrase "algebraic upper-bound identities machine-checked in Lean 4" is attached to the finite-duration rates without saying what is checked. Nothing in v5.0 depends on it; I would remove it.
12. **Wording.** "Exact facility curves", "cleanly", "decisively" and the exclamation mark in the Section 3 box overstate a surrogate calculation.

## 6. Requests to the author

1. Choose between positions (i) and (ii) of 3.1. If (ii), state the lab-frame field equation.
2. Withdraw Table 1 and Figure 1 as facility predictions, or replace them with a direct Maxwell calculation for a specified geometry, band and acceptance. Report the section 4b values of the audit.
3. State what A1 predicts with boundaries and for non-uniform acceleration, or state that it predicts nothing there.
4. Replace the c²/a criterion with ratios to λ_c, include the electrodes, and place the turning point with respect to the far electrode.
5. Describe the mirror as a design estimate and justify the DC gradient, or rescale to a gradient that has been demonstrated.
6. Specify the lab band and the acceptance cone. Treat the longitudinal-acceleration radiation. Give a yield, a coherence budget and a space-charge budget.
7. State that A1 is applied to the guiding-centre worldline and that continuity in v⊥ is assumed.
8. Cite Higuchi–Matsas–Sudarsky, Cozzella et al., Unruh–Wald and Bisognano–Wichmann; remove or cite the unused references.
9. Limit the conclusion to A1 and remove the Version B list.

## 7. Assessment

The revision is an honest response. The author accepted the classical-limit argument, declined the n = 0 escape, and wrote down a prior that few authors would. What remains is that the experiment has lost its question. The hypothesis, as now defined, agrees with Maxwell for the proposed measurement, and the tabulated predictions describe neither the apparatus nor a consequence of the hypothesis. The useful outcomes are a short note retiring the ladder form and, separately, a properly computed proposal to measure the e⁻ˣ helicity ratio as a classical signature of the Unruh bath.

---

## Appendix A. Reproduction scripts

Python 3 with NumPy. Table 1 reproduces with script A.1 of R1 at η = 2.0404 and 2.2542.

**A.1 Direct on-axis amplitudes for the mirror (Section 3.2)**

```python
import numpy as np
mc2 = 0.51099895                                   # MeV

def Pc(x, f_over_fc, V_MV, case, N=2_000_001):
    """On-axis degree of circular polarisation, units c/a = 1, u = a*tau/c."""
    nu = x/(2*np.pi); s = f_over_fc*nu             # s = omega*c/a
    eta0 = np.arccosh(1 + V_MV/mc2); y1, Y = np.exp(-eta0), np.exp(eta0)
    u = np.linspace(-eta0, eta0, N); du = u[1] - u[0]
    w = np.ones(N); w[0] = w[-1] = 0.5
    if case == "window":                           # author's audit 4b: cos^2 ramp, 15% each end
        r = 0.15*eta0; e = np.abs(u) > eta0 - r
        w[e] *= np.cos(0.5*np.pi*(np.abs(u[e]) - (eta0 - r))/r)**2
    ph = w*np.exp(-1j*s*np.exp(-u))                # exp(i*omega*(t - z/c)) on the hyperbola
    A = []
    for sg in (-1, +1):                            # sg = -1: cyclotron sense (A+)
        I = np.sum(ph*np.exp(1j*sg*nu*u))*du
        e1 = np.exp(-1j*sg*nu*eta0 - 1j*s*Y); e2 = np.exp(1j*sg*nu*eta0 - 1j*s*y1)
        if case == "B_everywhere":                 # free gyration before and after the gap
            I += e1/(1j*(s*Y + sg*nu)) - e2/(1j*(s*y1 + sg*nu))
        if case == "B_gap_only":                   # constant transverse velocity outside the gap
            I += e1/(1j*s*Y) - e2/(1j*s*y1)
        A.append(abs(I)**2)
    return (A[0] - A[1])/(A[0] + A[1])

for V in (10, 15):
    for x in (1.0, 2.0, 3.0):
        print(f"V={V} MV x={x}  tanh(x/2)={np.tanh(x/2):.3f}")
        for case in ("B_everywhere", "B_gap_only", "window"):
            print(f"   {case:13s}", "  ".join(f"{Pc(x, r, V, case):.3f}" for r in (0.1, 0.3, 1.0, 3.0)))
# author's own setting (omega*c/a = 1), i.e. f/fc = 2*pi/x
print("audit 4b:", [round(Pc(x, 2*np.pi/x, 10, "window"), 4) for x in (1.0, 1.5, 2.0, 2.5, 3.0)])
```

Output for 10 MV, columns f/f_c = 0.1, 0.3, 1, 3:

```
V=10 MV x=1.0  tanh(x/2)=0.462
   B_everywhere  0.538  0.422  0.484  0.541
   B_gap_only    0.002  0.006  0.014  0.027
   window        0.057  0.165  0.246  0.221
V=10 MV x=2.0  tanh(x/2)=0.762
   B_everywhere  0.709  0.766  0.758  0.775
   B_gap_only    0.007  0.018  0.040  0.073
   window        0.233  0.505  0.445  0.410
V=10 MV x=3.0  tanh(x/2)=0.905
   B_everywhere  0.870  0.901  0.896  0.895
   B_gap_only    0.010  0.027  0.066  0.124
   window        0.507  0.617  0.579  0.559
audit 4b: [0.2156, 0.3163, 0.4094, 0.4933, 0.5673]
```

The free-flight terms are the closed-form integrals of the same integrand over the straight sections before and after the gap, where t − z/c is linear in proper time. The last line equals the `lw_finite_mirror_10MV` entries of `antrefv4_audit_report.json`.

**A.2 Frenet–Serret invariants of the gyrating charge (Section 3.5)**

```python
import numpy as np
g = np.diag([1., -1, -1, -1]); dot = lambda a, b: a @ g @ b      # units e/m = c = 1

def curvatures(E, B, w):
    F = np.zeros((4, 4)); F[0, 3] = F[3, 0] = E; F[1, 2] = B; F[2, 1] = -B
    u = np.array([np.sqrt(1 + w*w), w, 0, 0.]); d1 = F @ u; d2 = F @ d1; d3 = F @ d2
    k1 = np.sqrt(-dot(d1, d1)); v = d2/k1 - k1*u
    k2 = np.sqrt(-dot(v, v)); e1, e2 = d1/k1, v/k2
    v3 = (d3/k1 - k1*d1)/k2 + k2*e1
    return k1, k2, np.sqrt(-dot(v3, v3))

for x in (0.5, 2.0, 4.0):
    for w in (2e-3, 6.3e-3):
        k1, k2, k3 = curvatures(1.0, x/(2*np.pi), w)
        print(x, w, k2/k1, k3/k1, k1*k1 - k2*k2 - k3*k3, k1*k3)
```

Output: κ₂/κ₁ = 2.0 × 10⁻³ to 8.9 × 10⁻³; κ₃/κ₁ = 0.0796, 0.318, 0.637; the two invariants equal E² − B² and EB to six digits.

## Appendix B. What was and was not checked

- **Checked by computation:** Table 1 at both voltages and the peak contrasts; the integral 64 ln 2 − 44 and the Laurent series; the FIRAS range; the rapidity spans; the on-axis amplitudes for three terminations (A.1); the author's audit section 4b; the Frenet–Serret invariants (A.2); the ratios L/λ_c and R_ap/λ_c; waveguide cutoffs; the Doppler band; the Brillouin radii.
- **Checked by lookup:** the existence and bibliographic details of Cozzella et al. (arXiv:1701.03446); DC photogun gradients of about 10 MV/m at 0.5 MV.
- **Argued, not computed:** Section 3.1 (it rests on the standard result that a classical current displaces the field by the retarded solution); the inhibition of emission between plates closer than λ/2; the statement that longitudinal-acceleration radiation is orthogonal to the signal by azimuthal symmetry; the formation-length explanation in 3.2.
- **Estimated to order of magnitude:** the gyration yield N₊; the longitudinal photon number, from the low-frequency bremsstrahlung formula; the incoherent signal level; the space-charge potential.
- **From memory, unverified:** tandem column gradients of about 2 MV/m; the sublinear scaling of DC breakdown voltage with gap; the exact field configuration used by Cozzella et al.; that the e⁻ˣ helicity ratio has not been measured.
- **Not examined:** the Lean files; the other additions in commit `e067a3c`; the full-angle radiation with boundaries, which is the Stage 0 calculation requested in Section 4.

## Appendix C. Corrections to the first report

1. **Finite-span values (R1, 4.3 and 4.6).** R1 tabulated P_c for finite rapidity span using the Gaussian-switched integrals and suggested static mirrors on that basis. Section 3.2 above shows that those integrals do not describe a mirror. The surrogate in v5.0 Table 1 follows R1's lead, and the R1 statement that contrast "falls to about 4 points at Δη₉₉ ≈ 5.5" should be disregarded as a facility estimate.
2. **Aperture criterion (R1, 3.4 and 4.6).** R1 asked for clear aperture much larger than c²/a. That is necessary, not sufficient. The relevant scale for the radiated field is λ_c ≈ 20 c²/a at x = 2, and R1 did not consider the electrodes that a static mirror requires.
3. **Prior work (R1, Section 4).** R1 presented the classical-limit argument without citing Higuchi–Matsas–Sudarsky or Cozzella et al.
4. **Landau number (R1, 4.4).** "n is 10⁴–10⁶ for eV-scale transverse energy" holds for fields near 0.1 T, not for the 40 T of v4.1, where n is of order 10²–10³.

## Appendix D. Addendum of 22 December 2026: the sharpest available test

After the report was delivered the author asked whether any configuration exists in which the standard prediction is sharp and the droplet's is clearly different. This appendix gives the computation. It does not review Version 5.1 or `response_to_antrefv5.md` (commits `cb30505`, `d8dae23`), apart from the one spot check in D.4. The script is `toi_ablation/helicity_baseline_uniform_B.py`. Lengths d are in units of c²/a ≈ 2.04 cm.

### D.1 On axis, with uniform B_z beyond the gap, the Maxwell value does not depend on the field edge

I repeated the direct integration of A.1 with the charge gyrating freely before and after the gap, and with E_z(z) given a smooth tanh edge of width d in place of a hard edge. The trajectory is integrated numerically; the free-gyration sections are closed-form. Values are the on-axis Maxwell P_c at x = 2, as a range over f/f_c = 0.3 to 3.

| Edge width d | 0.05 (1 mm) | 2 (4 cm) | 5 (10 cm) | 10 (20 cm) |
|---|---|---|---|---|
| 10 MV | 0.756–0.775 | 0.757–0.775 | 0.758–0.776 | 0.767–0.787 |
| 25 MV | 0.758–0.760 | 0.758–0.760 | 0.758–0.760 | 0.758–0.760 |

The ideal value is tanh(1) = 0.762. At 10 MV the widest edge reduces the field at the turning point by 2%, which accounts for the last column. The voltage sets how clean the band is. For d = 2 the range at x = 2 is 0.84–0.97 at 1 MV, 0.72–0.85 at 3 MV, 0.72–0.81 at 5 MV, 0.757–0.775 at 10 MV and 0.758–0.760 at 25 MV. About 10 MV is the minimum.

### D.2 The droplet value in the same configuration

A1 gives no field equation, so it has no derived value for a finite apparatus (3.2, last paragraph). The sharpest statement it can make is a postulate: the droplet ratio R_A = [1 − x/2]²₊ holds locally, so that no wrong-sense photon is emitted once x ≥ 2. I use that here. Maxwell ranges are for edge width d = 5 and f/f_c = 0.3 to 3.

| x | Maxwell, 10 MV | Maxwell, 25 MV | tanh(x/2) | Droplet, local rule | Gap (25 MV) |
|---|---|---|---|---|---|
| 0.5 | 0.24–0.37 | 0.23–0.29 | 0.245 | 0.280 | none |
| 1.0 | 0.43–0.54 | 0.46–0.49 | 0.462 | 0.600 | +0.11 |
| 1.5 | 0.62–0.68 | 0.63–0.65 | 0.635 | 0.882 | +0.24 |
| 1.75 | 0.70–0.73 | 0.70–0.71 | 0.704 | 0.969 | +0.26 |
| 2.0 | 0.76–0.78 | 0.758–0.760 | 0.762 | 1.000 | +0.24 |
| 2.5 | 0.84–0.85 | 0.84–0.85 | 0.848 | 1.000 | +0.15 |
| 3.0 | 0.90–0.90 | 0.90–0.90 | 0.905 | 1.000 | +0.10 |
| 4.0 | 0.95–0.96 | 0.96–0.96 | 0.964 | 1.000 | +0.04 |

The gap is 0.24 at x = 2, against the 0.07 of Table 1. A scan of B_z at fixed E_z from x = 1.5 to 3 separates the two curves by their shape: tanh(x/2) is smooth, the droplet curve reaches 1 at x = 2 and stays there. Below x ≈ 1 the two cannot be told apart.

This is the clearest statement of what would falsify Maxwell electrodynamics here: a rotation-sense polarisation above about 0.9 at x = 2, in a geometry for which the as-built Maxwell value has been computed to be 0.76. It does not change Section 3.1. The 0.76 is an integral of Maxwell's equations for a prescribed current. The 1.00 follows from no stated law, and the commitments of A1 as written in v5.0 give 0.76. For the droplet to predict 1.00 the author must state which lab-frame equation changes.

### D.3 The on-axis version cannot be built at a reasonable length

The clean on-axis value is the contribution of the gap and its two junctions with the free gyration. Whatever ends the outgoing gyration radiates into the same forward direction, and on axis it cannot be separated from the gap. Maxwell P_c at x = 2, 10 MV, when the outgoing gyration ends a distance D after the gap:

| f = f_c (uniform B for ever: 0.758) | D = 2 m | 10 m | 50 m | 100 m | 400 m |
|---|---|---|---|---|---|
| Beam removed at D | 0.47 | 0.46 | −0.16 | −0.68 | 0.55 |
| B_z ends abruptly at D | 0.10 | 0.10 | 0.04 | 0.02 | 0.07 |
| B_z tapers to zero over 20 m at D | 0.41 | 0.58 | 0.43 | 0.43 | 0.74 |

| f = 3 f_c (uniform B for ever: 0.775) | D = 2 m | 10 m | 50 m | 100 m | 400 m |
|---|---|---|---|---|---|
| Beam removed at D | 0.50 | 0.41 | 0.26 | 0.78 | 0.43 |
| B_z ends abruptly at D | 0.28 | 0.24 | 0.12 | 0.21 | 0.00 |
| B_z tapers to zero over 20 m at D | 0.84 | 0.95 | 0.97 | 0.90 | 0.89 |

1. **The termination term does not decay with distance.** Its amplitude is comparable to the signal at any D. With the beam removed near D = 100 m, the value at f = f_c swings between −0.78 and +0.94 as D changes by one gyration pitch (8.3 m).
2. **It can be removed only in time.** The termination radiation arrives later than the gap radiation by D/(2γ₀²c). One period of delay at 3 f_c needs D = 2γ₀²c/f ≈ 114 m. A clean gate needs several periods, so several hundred metres of uniform field with nothing in the beam path.
3. **An adiabatic ending does not help.** As B_z falls, the Doppler-shifted cyclotron frequency of the coasting electron sweeps down through the observed band and radiates there in the cyclotron sense. The taper rows show the result.
4. **The acceptance is narrow.** To first order in v⊥, the line-of-sight helicity at x = 2, 10 MV is 0.758, 0.761, 0.768, 0.818, 0.927 at 0°, 1°, 2°, 5°, 10° for f = f_c, and then changes sign by 20°. Finite acceptance raises the value towards the droplet's.

Two statements in Section 4, Step 2 are therefore corrected. "Uniform over several gyrations" understates the requirement by more than an order of magnitude, and "or end adiabatically" is wrong. The on-axis extended-solenoid option is a clean limit, not a design.

### D.4 At wide angles the rotation-sense ratio is clean without the long solenoid

The ladder ratio counts photons by rotation sense about the beam axis, which away from the axis is the azimuthal harmonic of the field, not the line-of-sight helicity (3.4, point 2). Termination radiation from the coasting beam is confined to a cone of order 1/γ₀ about the axis. I integrated the two rotation-sense photon numbers over polar angle and over the lab band 0.5–15 GHz, with the first-order amplitude of D.3 and uniform B_z everywhere, for the 10 MV mirror.

| x | Polar range | Edge width d | Rotation-sense P_c | tanh(x/2) |
|---|---|---|---|---|
| 1.0 | 25°–155° | 0.05 | 0.4613 | 0.4621 |
| 1.0 | 25°–155° | 5 | 0.4615 | 0.4621 |
| 1.5 | 30°–150° | 2 | 0.6345 | 0.6351 |
| 2.0 | 25°–155° | 0.05 | 0.7609 | 0.7616 |
| 2.0 | 25°–155° | 5 | 0.7611 | 0.7616 |
| 2.0 | 30°–150° | 2 | 0.7611 | 0.7616 |
| 3.0 | 30°–150° | 2 | 0.9049 | 0.9051 |

These agree with tanh(x/2) to about 0.001 and do not depend on the field edge. Version 5.1 reports 0.7593 to 0.7596 at x = 2 for 15°–165° from its own solver, with B_z confined to the gap or extended by up to 1 m. The two calculations are independent and use different treatments of the field outside the gap. I take this as support for the wide-angle readout of v5.1 as the practical form of the test, and as a check on my off-axis formula. The angular range has to keep the coasting cyclotron line, at f = f_c/(γ₀ − cos θ · sinh η₀), out of the band; at x = 3 the range 25°–155° does not, and gives 0.920 in place of 0.905.

The same table as D.2 then applies with the Maxwell column replaced by tanh(x/2) ± 0.003: Maxwell 0.76, droplet local rule 1.00 at x = 2.

### D.5 What remains between this and a decisive test

1. **Boundaries.** All of the above is free space. The gap is one comoving wavelength long at x = 2 (3.3). Version 5.1 reports that a conducting plate 0.5 cm behind the turning point raises the 15°–85° value by 4.4 points, towards the droplet's. The as-built value needs the full boundary calculation.
2. **The axisymmetric background.** Radiation from the longitudinal acceleration is about 10⁴ times stronger than the signal (3.4, point 3). It carries no rotation sense, so it is removed by the azimuthal decomposition, to the accuracy of the receiver array.
3. **The apparatus.** A 25 MV/m field over 40 cm at 10 MV has not been built (3.3), and D.1 shows that lower voltages do not give a clean band on axis. I did not repeat the voltage scan at wide angles.
4. **The hypothesis.** D.2: the droplet value is a postulate until a lab-frame law is stated.

### D.6 What was and was not checked in this appendix

- **Checked by computation:** D.1 and D.2 (converged to 10⁻¹⁰ between 10⁶ and 4 × 10⁶ grid points; the hard-edge limit reproduces the "B_everywhere" row of A.1); the termination tables of D.3; the off-axis values; the wide-angle integrals of D.4 on a grid of 20–24 angles by 120–160 frequencies, which undersamples the interference fringes at the top of the band; the agreement between different grids and ranges suggests an accuracy of about 0.001.
- **Argued, not computed:** the time-gating length in D.3; the statement that termination radiation is confined to the 1/γ₀ cone.
- **Not independently checked:** the first-order off-axis amplitude. It reduces to the on-axis result at θ = 0 and reproduces tanh(x/2) at wide angles, which is evidence but not a proof.
- **Not examined:** Version 5.1 and its solver, beyond comparing the one number in D.4; boundaries; the taper model in D.3 assumes v⊥ ∝ √B_z and ignores the change in pitch.

