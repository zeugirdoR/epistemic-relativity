# Referee Report

**Manuscript:** *Testing Standard KMS Quantum Field Theory Against Epistemic Time on Local Rindler Horizons*, Version 4.1 (18 December 2026)
**Authors:** C. C. Rodríguez & Antigravity
**Source reviewed:** `zeugirdoR/epistemic-relativity@46e11f5`, `paper/epistemic_time_ramsey_proposal_v4_1.pdf`, plus `lean/LocalRindlerHorizon.lean` and the portal omega0.xyz
**Referee:** Claude (Anthropic), 19 December 2026
**Recommendation:** Major revision. The numerics are correct; the hypothesis under test is not yet well posed, and the proposed apparatus has a kinematic error. A cheaper and sharper test exists and is described in Section 4.

---

## 1. Summary of the submission

The manuscript proposes to discriminate standard QFT from "Version A" of epistemic time by measuring the detailed-balance ratio R = Γ↑/Γ↓ of a two-level detector on a uniformly accelerated worldline, as a function of x = 2πcω₀/a.

- Standard QFT (Bisognano–Wichmann, KMS): R = e⁻ˣ, occupation n_QED(u) = 1/(eᵘ − 1).
- Version A: R = [1 − x/2]²₊, occupation n_Drop(u) = (2 − u)²/(u(4 − u)) for 0 < u < 2 and zero otherwise.

The detector is the n = 0 ↔ 1 Landau transition of an electron in collinear E_z ∥ B_z inside a hollow-channel plasma wakefield, giving x = 2πcB_z/E_z. Finite-duration rates are computed with Gaussian switching (Eqs. 6–7), a closed-form leakage bound is given (Eq. 8), and a 5σ event budget is derived. Quoted yields are 0.14–1.42 QED events per 100 pC bunch.

## 2. What is sound

1. **The finite-duration numerics reproduce.** I evaluated Eqs. 6–7 independently by adaptive quadrature. At (x = 3, η = 5) I obtain R_QED = 0.0535574 and R_TOI = 0.00401153; at (x = 3, η = 8), 0.0512543 and 0.000351611; at (x = 2.5, η = 5), 0.0872739 and 0.0154973. These agree with the manuscript to every quoted digit.
2. **The symmetric beam energy is arithmetically right.** m c²·cosh(9.105) = 2.300 GeV for a total rapidity of 18.21 on a hyperbola that passes through rest. (Whether that hyperbola can be realised is a separate matter; see 3.3.)
3. **Earlier protocols were correctly retired.** Dropping the v1–v2 Ramsey and state-speed protocols on affine-evolution and no-signaling grounds is the right call and is clearly explained.
4. **The stated prior is candid.** Assigning 97–99% to standard QED is appropriate and should stay.
5. **Separating η from the true 99% rapidity span** (Δη₉₉ = 3.6428 η) removes a real ambiguity in the earlier drafts.

## 3. Major concerns

### 3.1 Eq. 4 and Eq. 5 are mutually inconsistent

The first line of Eq. 4 gives the comoving correlator as proportional to sinh⁻⁴(a(τ − i0⁺)/2c). The Fourier transform of that function is Planckian with n = 1/(eᵘ − 1); there is no freedom left. The manuscript then states that "fixing the commutator" leaves n(u) as a free phenomenological kernel and substitutes n_Drop.

This is correct as a statement about the commutator alone, but not once the correlator itself has been written down. The Minkowski vacuum Wightman function is a function of the invariant interval between two spacetime points. Its restriction to a hyperbola is therefore fixed by inertial physics (spontaneous emission, Lamb shift, Casimir), and so is its Fourier transform.

To obtain n_Drop the authors must give up one of the following, and the manuscript should say which:

- (a) the field correlator is a function of pairs of spacetime points, independent of who is looking;
- (b) the state is the Poincaré-invariant vacuum;
- (c) the detector couples linearly to the field at its location.

### 3.2 No single state realises Version A

The ratio e⁻ˣ is the mode-by-mode Bogoliubov ratio |β/α|² of a Minkowski plane wave sampled along a hyperbola. This is a property of Lorentz transformations and Fourier analysis, and holds for classical waves. The vacuum up-rate is Σ|β_k|² and the down-rate Σ|α_k|², each mode weighted by its zero-point "+1".

Reducing the up-rate below the vacuum value requires a state that is not the Minkowski vacuum. A state with n ≡ 0 for u > 2 is Rindler-vacuum-like for those modes. Relative to the vacuum its Rindler-frame energy density is negative and scales as ξ⁻⁴ toward the horizon: I find ∫₀^∞ u³(n_Drop − n_QED) du = −6.13, against the Planck value π⁴/15 = 6.49. Because the horizon belongs to a particular worldline, a different state would be needed for every detector. Version A is therefore not a modification of the quantum state. It is an observer-dependent rule, and it must then say what inertial observers record for the same events.

### 3.3 The 2.30 GeV symmetric trajectory cannot be realised in a wakefield

Table 2 assumes a "symmetric decelerate-and-reaccelerate stage": the electron enters at rapidity −9.1, comes to rest, and leaves at +9.1 under a force of constant direction. That requires the field to be quasi-static in the frame in which the electron turns around.

Plasma wakes have phase velocity ≈ c. An electron near rest in the lab sees the wake phase reverse in roughly λ_p/2c, which is of order c/a at these gradients. Total rapidity change is frame-invariant, so in any co-moving (v_φ ≈ c) structure Δη = 18.21 costs an energy ratio of order e¹⁸·², about 20.7 TeV starting from rest. In a static field it is a 4.6 GV potential drop over 15 cm.

Unless the authors can exhibit a field configuration I have missed, the yields in Table 2 refer to a geometry that does not exist. I have read only the abstract of Ref. [15] (Danielson, Engelhardt & Winslow); the authors should state explicitly which trajectory and which rapidity span that proposal uses.

### 3.4 The hollow channel is not free Minkowski vacuum at the relevant wavelength

The accelerating field cannot exceed the wavebreaking field m c ω_p/e, so c²/a = m c²/(eE) ≥ c/ω_p, which is about the channel radius. The comoving cyclotron wavelength is (4π²/x)·c²/a, roughly 16 c²/a at x = 2.5. The transverse extent of the relevant Rindler modes is of order c²/a and is boost-invariant. The plasma wall therefore sits within about one transverse coherence length of the modes that produce the signal, and boundary corrections to the response are of order one. The free-space correlator of Eq. 4 does not apply.

This also bears on the claim of a "strictly local, pointwise" law. Detector rates in standard QED depend on boundaries (the Purcell effect). A law depending only on κ₁(τ) and κ₂(τ) either contradicts cavity QED or is restricted to free space; the manuscript should say which.

### 3.5 The storage-ring exemption is post hoc and leaves the theory undefined off the hyperbola

Sokolov–Ternov polarisation sits at x = πg ≈ 6.29 > 2. A naive application of Version A would forbid the upward flips that set the 92.4% limit. Theorem 1 exempts rings through I_FS = κ₁² − κ₂² < 0.

Two problems follow.

1. **No prediction for κ₂ ≠ 0.** The manuscript gives the response only for κ₂ = 0. For 0 < κ₂ < κ₁ (Letaw's catenary class) nothing is specified. Every real beam has κ₂ ≠ 0 from transverse momentum, off-axis fields, and the cyclotron motion of the n = 1 state itself.
2. **A discontinuity.** As I_FS → 0⁺, T_loc → 0, x → ∞ and Version A gives exactly zero excitation. Standard QED is continuous across I_FS = 0, with a finite non-thermal rate. For a charge driven by a constant field, I_FS is proportional to the field invariant E² − c²B² and is independent of the particle's velocity (this follows for the κ₃ = 0 classes; I have not checked the general case). An ultra-relativistic electron in an electric bend and one in a magnetic bend are physically indistinguishable to order 1/γ², yet Version A treats them oppositely.

The authors should state the Version A response for general (κ₁, κ₂, κ₃) and show it is continuous, or adopt the discontinuity as a prediction.

### 3.6 Why only Rindler horizons?

The droplet replaces the Gibbs weight e⁻ˣ by [1 − x/2]²₊. By the Bisognano–Wichmann theorem, wedge thermality is the same KMS property as ordinary thermal equilibrium. If the replacement were general it would truncate the Wien tail of every blackbody at x = 2. COBE/FIRAS agrees with the Planck form well beyond that, and analogue-horizon experiments have measured the exponential |β/α|² directly. (Both statements are from memory; I have not re-checked the ranges.) A principled reason is needed for applying the droplet to modular weights on Rindler wedges and nowhere else.

### 3.7 Injection and readout are unsolved

- **Cooling.** τ_cool = 1.63 ms at 40 T means the electron must sit in the field for milliseconds before acceleration, i.e. be trapped. Adiabatic entry into a rising B increases p⊥² in proportion to B.
- **Readout.** Quantum-non-demolition detection of a single cyclotron quantum exists only for one electron at a time in a Penning trap. No method is offered for finding 0.14 excited electrons among 6 × 10⁸ at GeV energies. Detection would have to go through the emitted photon, against classical cyclotron emission from any electron not in n = 0.

The manuscript lists these as engineering deliverables. I regard them as open feasibility questions.

### 3.8 The title overstates the scope

Nothing in the protocol tests general relativity. By the authors' own account TOI reproduces the Einstein–Hilbert action, so it offers no GR discriminator here. The experiment tests one phenomenological detailed-balance kernel. The title and abstract should say so.

## 4. A more definite test: helicity of radiation from hot electrons

### 4.1 The argument

Landau levels form a harmonic ladder, not a two-level system. Under the manuscript's own secular Lindblad model with linear dipole coupling, the rates out of level n are

- up (n → n+1): (n + 1)·Γ₀·n(x)
- down (n → n−1): n·Γ₀·(1 + n(x))

The factors (n + 1) and n are detector matrix elements. The field enters only through n(x), which is the same for every level.

The E ∥ B configuration is axially symmetric, so J_z is conserved. A down-transition emits a lab photon rotating in the cyclotron sense (N₊). An up-transition raises the electron's angular momentum and emits a lab photon of the opposite sense (N₋); this is the Unruh–Wald correspondence between Rindler absorption and Minkowski emission. Rotation sense about the beam axis is invariant under boosts along that axis.

Hence, for any n,

- N₋/N₊ = R(x)·(1 + 1/n)

and for n ≫ 1 the degree of circular polarisation P_c = (N₊ − N₋)/(N₊ + N₋) is

- **Standard QED:** P_c = tanh(x/2) = tanh(πcB/E)
- **Version A:** P_c = (1 − R_A)/(1 + R_A), equal to 1 exactly for cB/E ≥ 1/π

### 4.2 The standard side is classical electrodynamics

For n ≫ 1 the electron is a classical gyrating charge and the radiation is given by Liénard–Wiechert fields. On axis, the amplitude into a mode of lab frequency ω reduces, with y = e^(−aτ/c), ν = x/2π and s = ωc/a, to

- A± = ∫₀^∞ W(y)·y^(∓iν)·e^(isy) dy

whose ideal value is Γ(1 ∓ iν)(−is)^(−1±iν), giving |A₋|²/|A₊|² = e^(−2πν) = e⁻ˣ. I checked this numerically with a smooth turn-on W: the ratio equals e⁻ˣ to five digits for x = 1, 2, 3, 4 (Appendix A).

The formula P_c = tanh(πcB/E) is therefore a consequence of Maxwell's equations and the Lorentz force. It has the right limits: P_c → 1 as E → 0 (pure cyclotron emission) and P_c → 0 as E → ∞ (no time to define a rotation sense).

### 4.3 Predicted separation

Finite-duration values use the manuscript's Eqs. 6–7 unchanged.

| x | η (Δη₉₉) | P_c, QED | P_c, Version A | Difference |
|---|---|---|---|---|
| 1.0 | stationary | 0.462 | 0.600 | +0.138 |
| 2.0 | stationary | 0.762 | 1.000 | +0.238 |
| 3.0 | stationary | 0.905 | 1.000 | +0.095 |
| 2.5 | 10 (36.4) | 0.846 | 0.997 | +0.151 |
| 2.5 | 5 (18.2) | 0.840 | 0.970 | +0.130 |
| 2.5 | 3 (10.9) | 0.824 | 0.918 | +0.094 |
| 2.5 | 2 (7.3) | 0.795 | 0.859 | +0.064 |
| 2.5 | 1.5 (5.5) | 0.758 | 0.802 | +0.044 |
| 1.5 | 2 (7.3) | 0.572 | 0.640 | +0.068 |

### 4.4 Why this is more definite than the v4.1 protocol

- **Signal.** Rates scale with n, which is 10⁴–10⁶ for eV-scale transverse energy, and with N² if the bunch gyrates coherently (common transverse kick, bunch shorter than the emitted wavelength). The v4.1 yield is about 10⁻¹⁰ per electron.
- **No ground-state preparation and no single-quantum readout.** Concern 3.7 disappears.
- **A polarisation measurement, not a rare-event count.** The discriminant is a 5–15 point difference in P_c, measured at several x by varying B alone.
- **Scale freedom.** Only cB/E enters x. E = 100 MV/m with B = 0.13 T gives x = 2.5 just as 30 GV/m with 40 T does.
- **The standard prediction can be computed exactly beforehand** for the actual a(τ), finite span and conducting boundaries, by direct integration or a particle-in-cell code.

### 4.5 The dilemma this poses for Version A

If the authors accept that Maxwell's equations govern radiation from gyrating charges at MV/m–GV/m fields and GHz–THz frequencies, then Version A, as a bath kernel acting on the Landau ladder, is already excluded without an experiment.

The only escape is a rule that the droplet kernel applies at n = 0 and the Planck kernel at n ≥ 1. That is not a single-kernel CPTP Lindblad model. It breaks linear coupling and the Einstein A/B relation between spontaneous and stimulated rates in the accelerated frame. If the authors wish to take that route, that rule is the hypothesis and should be stated, motivated from TOI, and given its own falsifier.

### 4.6 What the new test does not fix

- **Rapidity span.** Resolving the spectral shape needs proper time of several c/a. Contrast falls to about 4 points at Δη₉₉ ≈ 5.5. This is intrinsic to any linear-acceleration test.
- **Free-space geometry.** Clear aperture much larger than c²/a is still required for the result to bear on the free-space claim (3.4). With boundaries the test becomes Maxwell-with-boundaries against whatever Version A prescribes there, which the authors must supply.
- **Achievable platforms.** A static mirror of potential V gives Δη = 2·acosh(1 + eV/mc²): 6.1 at 5 MV and 9.2 at 25 MV. Single-sided acceleration from rest in a photoinjector gives about 3 at 5 MeV. Neither reaches η = 5; both reach the 4–9 point regime of the table.

### 4.7 Suggested decision rule

Pre-register, for the as-built a(τ) and geometry, the two curves P_c(x) at five or more values of x between 0.5 and 4, obtained by varying B at fixed E. Publish the Maxwell simulation first. Version A is rejected if the measured curve agrees with the Maxwell curve within the stated uncertainty and differs from the Version A curve by more than 5σ at two or more x; standard electrodynamics is rejected under the mirror-image condition, replicated at a second (E, B) pair with the same x.

## 5. Minor points

1. **Reference [1] is miscited.** arXiv:2603.13613 resolves to "Robust Sequential Tracking via Bounded Information Geometry and Non-Parametric Field Actions" (C. C. Rodriguez), not "Spacetime from Ignorance". The portal attaches the same identifier to three different works.
2. **"Lean 4 certified bounds" overstates what is certified.** Theorems L1–L3 are integer algebraic identities and sign conditions. They do not certify that TOI implies n_Drop, the horizon law, or the quadrature. I suggest "algebraic identities machine-checked in Lean 4".
3. **"Zero free parameters."** The cutoff at x = 2 follows from ν = 1/2 and the identification of βD with x. The derivation of that identification should appear in the paper, not only by citation.
4. **Authorship and labels.** An AI tool is listed as co-author with a corporate affiliation, and the running footer reads "Garching–Albany Design Draft" and "Collaboration Specification". arXiv and most journals do not accept AI systems as authors, and the labels imply an institutional collaboration. Both should be corrected or substantiated.
5. **The Larmor limit is preserved and worth stating.** n_Drop(u) → 1/u as u → 0, the same as Planck, so the zero-energy Rindler-photon account of bremsstrahlung is unchanged at leading order.
6. **"Explaining" Sokolov–Ternov.** Theorem 1 does not explain the ring data; it exempts rings from the hypothesis. The wording should reflect that.
7. **Event budget versus beam time.** Figure 1b minimises the number of clean events, not integration time. Rates rise steeply toward small x, so the time-optimal operating point may differ.
8. **Portal (omega0.xyz).** The horizon proposal appears beside Koide azimuths, battery-arbitrage Sharpe ratios and a synthetic-biology result, each with headline numbers. For a physics audience I would give the experimental programme its own page with one claim and one falsifier.

## 6. Requests to the authors

1. State which of (a)–(c) in 3.1 is abandoned, and give the lab-frame (inertial-observer) prediction for the emitted photons.
2. Give the Version A rates for the full Landau ladder, or state the n = 0 restriction and its justification (4.5).
3. Specify the response for general Frenet–Serret invariants and address continuity at I_FS = 0 (3.5).
4. Replace the symmetric-trajectory assumption with a realisable field configuration and recompute Table 2 (3.3).
5. Treat the channel boundary in the correlator, or choose a geometry with aperture ≫ c²/a (3.4).
6. Explain why ordinary Gibbs states are untouched (3.6).
7. Compute P_c(x) for one concrete, existing facility, under both hypotheses (4.3, 4.7).
8. Correct Ref. [1] and the certification and authorship language (Section 5).

## 7. Assessment

The submission is careful numerical work built on a hypothesis that has not been made consistent with the theory it borrows from. The central difficulty is that the KMS ratio is not an independent input to QFT that can be swapped out; it is fixed by Lorentz covariance and linear coupling, and it survives into the classical limit as a statement about the polarisation of radiation. That same fact supplies a much stronger test than the one proposed. I recommend the authors either accept the classical-limit result as a falsification of Version A as written, or reformulate the hypothesis so that it survives that limit and then design the experiment around the reformulated claim.

---

## Appendix A. Reproduction scripts

Python 3 with NumPy and SciPy.

**A.1 Finite-duration rates (manuscript Eqs. 6–7) and P_c**

```python
import numpy as np
from scipy import integrate
pi = np.pi
nQ = lambda u: 1/np.expm1(u)
nD = lambda u: np.where(u < 2, (2-u)**2/(u*(4-u)), 0.0)

def rates(x, eta, n):
    s = eta/(2*pi)
    up = lambda u: (u**3 + 4*pi**2*u)*(n(u)*np.exp(-(u-x)**2*s*s)
                                      + (1+n(u))*np.exp(-(u+x)**2*s*s))
    dn = lambda u: (u**3 + 4*pi**2*u)*((1+n(u))*np.exp(-(u-x)**2*s*s)
                                      + n(u)*np.exp(-(u+x)**2*s*s))
    kw = dict(points=[2.0, x], limit=400, epsabs=0, epsrel=1e-11)
    c = s/(np.sqrt(pi)*x**3)
    return c*integrate.quad(up, 1e-12, 60, **kw)[0], c*integrate.quad(dn, 1e-12, 60, **kw)[0]

for x, eta in [(3, 5), (3, 8), (2.5, 5), (2.5, 10), (2.5, 2), (2.5, 1.5)]:
    Rq = np.divide(*rates(x, eta, nQ)); Rt = np.divide(*rates(x, eta, nD))
    print(x, eta, Rq, Rt, (1-Rq)/(1+Rq), (1-Rt)/(1+Rt))
```

**A.2 On-axis classical helicity ratio**

```python
import numpy as np
def ratio(x, Y):
    nu = x/(2*np.pi); s = nu
    y = np.arange(0.5e-4, 6*Y, 1e-4)
    base = np.exp(-(y/Y)**2)*np.exp(1j*s*y)
    a = abs(np.sum(base*y**(-1j*nu)))**2
    b = abs(np.sum(base*y**(+1j*nu)))**2
    return min(a, b)/max(a, b)

for x in [1.0, 2.0, 3.0, 4.0]:
    print(x, np.exp(-x), ratio(x, 100), ratio(x, 400))
```

Output of A.2: 0.36788, 0.13533, 0.04979, 0.01832, against e⁻ˣ = 0.36788, 0.13534, 0.04979, 0.01832.

## Appendix B. What was and was not checked

- **Checked by computation:** Eqs. 6–7 at the points listed; the on-axis helicity ratio; the stress-mismatch integral; the two beam energies in 3.3; the P_c table.
- **Checked by lookup:** the arXiv record for 2603.13613; the abstract of arXiv:2607.17744; the theorem statements in `LocalRindlerHorizon.lean`.
- **Argued, not computed:** the full-angle Liénard–Wiechert radiation for a finite trajectory with boundaries (only the on-axis ideal case was integrated); the wake-phase argument in 3.3; the wavebreaking bound in 3.4; the field-invariant form of I_FS in 3.5.
- **From memory, unverified:** the FIRAS spectral range and the analogue-horizon measurements in 3.6; platform parameters in 4.6.
