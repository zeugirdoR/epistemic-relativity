# Referee Report, Second Round

- **Manuscript:** *Testing Classical Maxwell / KMS Helicity Detailed Balance Against a Compact-Horizon Occupation Kernel (Version A1) in Collinear E_z ∥ B_z Fields*, Version 5.0 (20 December 2026)
- **Also reviewed:** the author response `response_to_antrefv4.md`
- **Author:** C. C. Rodríguez
- **Referee:** Claude (Anthropic), 20 December 2026
- **Previous report:** `antrefv4.md` / `antrefv4.pdf` (19 December 2026)
- **Recommendation:** Minor revision. The response is honest and the revision is a real improvement. Version 5.0 now overstates three things about the apparatus, and one of them traces back to a shortcut in my own first report.

---

## 1. Assessment of the response

The response accepts every major concern of the first report and does not defend what was broken. I record what I checked.

1. **The concessions are genuine.** The Eq. 4 / Eq. 5 inconsistency, the unrealisable symmetric wakefield trajectory, the hollow-channel boundary problem and the I_FS = 0 discontinuity are accepted in full. The n = 0-only escape is rejected for the right reason: it breaks linear dipole coupling and the Einstein A/B relation and has no derivation in the theory.
2. **The authors' own checks are correct.**
   - ∫₀² u³ n_Drop(u) du = 64 ln 2 − 44 = 0.36142, giving the deficit −6.13252 against π⁴/15. This matches my numerical value.
   - n_Drop(u) = 1/u − 3/4 + u/16 + O(u²). I re-derived the three coefficients.
   - The FIRAS range 2.27–21.3 cm⁻¹ at 2.7255 K corresponds to x = 1.20–11.25. Correct.
3. **They verified something I had left unverified.** In the first report the statement that I_FS = (e/mc²)²(E² − c²B²) is independent of the particle's velocity was listed as "argued, not computed". The authors checked it symbolically for pure E and pure B at arbitrary transverse rapidity.
4. **Table 1 reproduces.** I recomputed the 10 MV (η = 2.04) and 15 MV (η = 2.25) columns from the v4.1 rate integrals. Agreement is to the fourth decimal place. Peak contrast is +7.20 points and +8.07 points, both at x = 1.8.
5. **The prior and the redirection are stated plainly.** A prior above 99.9% for Maxwell, and the statement that a Maxwell result closes modular-scale Version A, are the correct reading of the situation.
6. **The decision rule is improved.** Requiring reversal of the helicity sign under B_z → −B_z is a good addition that I had not asked for.

## 2. Remaining concerns in Version 5.0

### 2.1 The "free-space regime" is not established

The response uses one of the two length scales raised in the first report (Section 3.4) and omits the other.

- **Transverse coherence scale c²/a.** With R_ap = 20 cm and c²/a = 1.7–2.0 cm the ratio is about 10. This condition is met.
- **Comoving wavelength λ_c = (4π²/x)·c²/a.** At x = 2 this is 40 cm for the 10 MV mirror and 34 cm for the 15 MV mirror. That equals the gap length and is twice the aperture radius.

Two consequences follow.

1. The electrodes lie within about one wavelength of the emitting charge for the whole low-rapidity part of the trajectory.
2. The electron turns around at or near the high-voltage electrode, at a distance much smaller than λ_c from a conductor. A dipole rotating parallel to a conducting surface at sub-wavelength distance is strongly modified by its image.

The apparatus therefore tests Maxwell-with-boundaries. It is not a free-space measurement, and the phrase "cleanly entering the free-space regime" should be removed. Version A1, which the authors restrict to unbounded free space, makes no stated prediction in this geometry; that gap has to be closed before the comparison is defined.

### 2.2 The receiver band is the comoving frequency, not the laboratory band

"0.2–1.8 GHz polarimetry" is the range of the comoving cyclotron frequency ν_c as B_z is swept. The laboratory emission is Doppler-chirped over ν_c·e^(∓η₀), where η₀ is the entry rapidity.

| Mirror | ν_c at x = 2 | λ_c | Lab band on axis |
|---|---|---|---|
| 10 MV, 25 MV/m | 0.743 GHz | 40 cm | 0.018–31 GHz |
| 15 MV, 30 MV/m | 0.892 GHz | 34 cm | 0.015–54 GHz |

A cylindrical vessel of 20 cm radius has a lowest (TE₁₁) cutoff near 0.44 GHz, so the lower part of this band does not propagate to a detector at all. The receiver specification, and the definition of the analysed band, need to be redone in the laboratory frame.

### 2.3 "Existing Tandem / Pelletron class" is not accurate

To my knowledge (not re-checked against a facility), tandem and Pelletron accelerators hold 10–25 MV across columns many metres long, at gradients of order 1–2 MV/m. A static field of 25–30 MV/m across a single 40–50 cm vacuum gap is not an existing capability.

At a realistic tandem gradient of about 1.5 MV/m, c²/a is about 34 cm and λ_c is several metres. Every scale then exceeds the beam tube and the measurement is boundary-dominated throughout.

The table should be labelled a design point, not an existing facility. If a pulsed high-voltage gap is intended, that should be said, with its pulse length and field uniformity.

### 2.4 Table 1 is not an "exact facility curve"

The identification η = Δη/3.6428, which maps a hard-edged mirror of total rapidity Δη onto a Gaussian switching window, was my own heuristic in the first report and in the draft design that followed. It is not a derivation. A hard-edged trajectory has edge radiation at entry and exit that a Gaussian window does not represent, and the answer also depends on where B_z ends.

The four-digit entries in Table 1 are correct evaluations of the Gaussian-window model. They are not predictions for the mirror. They should be described as indicative, quoted to two digits, and replaced by the as-built Maxwell calculation when it exists.

### 2.5 "Keeping the commutator fixed" contradicts the prediction

This is a new point; it was not in the first report.

Version 5.0 defines A1 as abandoning the observer-independent two-point function "while keeping the canonical field commutator antisymmetry fixed". The commutator is the retarded propagator. The far field radiated by a classical current, including its split into the two rotation senses, is determined by the retarded propagator alone. A theory that keeps it cannot predict P_c = 1 where Maxwell gives tanh(x/2).

A1 as stated is therefore not merely in conflict with Maxwell; it is internally inconsistent in the laboratory frame. Either the commutator is modified along accelerated worldlines, or the laboratory radiation is Maxwell's. The text should say which, and the first option should be recognised as a change to classical retarded electrodynamics.

### 2.6 There is no signal budget

"High-SNR" is asserted without numbers. Scaling the estimate from my draft design to the 10 MV parameters at x = 2 gives roughly 2 × 10⁻⁶ co-rotating photons per electron per pass at a 10 eV transverse kick, and about a tenth of that in the counter-rotating channel. Incoherent emission is then far too weak to measure at GHz frequencies, and coherent emission is mandatory.

The stated coherence condition, bunch length below λ_c/2 ≈ 10–20 cm, applies only near the turning point. Coherence across the upper laboratory band (tens of GHz) needs a bunch of order a centimetre or shorter. A budget of radiated energy per shot, collection efficiency, receiver noise and polarimeter isolation should be included.

### 2.7 Systematics dropped from the design

The following appear in neither the manuscript nor the response and each affects P_c directly.

1. **Edge radiation** from the field fringes, which goes into both rotation senses and lowers P_c under both hypotheses.
2. **Right-handed dilution.** Gyration in any B_z outside the gap adds co-rotating photons and no counter-rotating ones.
3. **Space charge at the turning point,** where the bunch is momentarily at rest, which perturbs a(τ) and smears x.
4. **Alignment of E_z and B_z.** A tilt gives κ₂ ≠ 0, where A1 is undefined by the authors' own restriction. Note also that a gyrating electron is not on a strict κ₂ = κ₃ = 0 worldline; the restriction needs a stated tolerance.

### 2.8 Missing citations

The manuscript invokes the Unruh–Wald correspondence without citing Unruh and Wald (1984). It also does not cite Higuchi, Matsas and Sudarsky (1992), or Cozzella, Landulfo, Matsas and Vanzella (2017), who proposed observing the Unruh effect through classical radiation in this same E ∥ B geometry. The helicity observable should be placed against that prior work.

### 2.9 The Version B targets are unreviewed

Regular black-hole core echoes, the quadratic-gravity mass ratio m₂/m₀ = √10 and gravitational-superposition fission are named as the redirected programme. None was part of either round of review. They should be presented as future work, not as established alternatives.

## 3. Recommendation on what to do next

Both parties now agree that the standard prediction is Maxwell's. Building the mirror is therefore not required to dispose of A1.

The useful next step needs no hardware: compute the full Liénard–Wiechert radiation, in both rotation senses and over all angles, for the hard-edged mirror trajectory with its electrodes. That calculation would

1. replace the Gaussian-window proxy of Table 1 with an actual prediction;
2. quantify edge radiation and the boundary correction of 2.1;
3. stand on its own as a concrete prediction of P_c = tanh(πcB/E), a classical signature of Unruh thermality, independent of the Theory of Ignorance.

An experiment would then be motivated as a first measurement of that classical signature, not as a test in which a departure from Maxwell is seriously expected.

## 4. Requests to the author

1. Remove the free-space claim or justify it against λ_c as well as c²/a (2.1).
2. Restate the receiver band in the laboratory frame and account for the vessel cutoff (2.2).
3. Relabel the facility as a design point, or name a machine that provides the field (2.3).
4. Describe Table 1 as a Gaussian-window proxy and reduce its precision (2.4).
5. Resolve the commutator statement (2.5).
6. Add a signal budget and a correct coherence condition (2.6).
7. Restore the systematics list (2.7).
8. Add the missing citations (2.8).
9. Mark the Version B targets as future work (2.9).

## 5. A note on the two Version 5 drafts

Two drafts now exist: the author's `epistemic_time_ramsey_proposal_v5_0` and a draft I prepared earlier, `epistemic_time_ramsey_proposal_v5`. The author's should be the base. Mine contains items the author's lacks and which answer several requests above: the gap-to-wavelength column, the systematics list, the staged plan with a hardware-free first stage, the general-trajectory correlator, and a status box separating what is computed from what is not.

---

## Appendix. What was and was not checked

- **Checked by computation:** the stress-deficit integral; the n_Drop expansion; the FIRAS x-range; all entries of Table 1 at x = 0.5, 2.0, 2.5, 4.0 for both mirrors and the two peak contrasts; B_z, ν_c, c²/a and Δη for both mirrors; λ_c, the laboratory band and the TE₁₁ cutoff in 2.2.
- **Estimated, order of magnitude only:** the photon yield in 2.6, scaled from my earlier estimate.
- **Argued, not computed:** the image-dipole effect in 2.1; the commutator argument in 2.5; the claim in 2.4 that a hard-edged trajectory differs materially from the Gaussian window.
- **From memory, unverified:** tandem and Pelletron gradients in 2.3; the bibliographic details in 2.8.
- **Not assessed:** the author's symbolic I_FS check (accepted as reported); the content of Danielson, Engelhardt and Winslow beyond its abstract; the Version B targets.
