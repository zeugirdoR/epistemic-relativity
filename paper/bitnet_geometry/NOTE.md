# Checks of the bitnet volumes and curvatures (2004 paper and arXiv:2603.10054v1)

Everything here starts from the Fisher metric gⱼⱼ = πⱼ/(θⱼ(1−θⱼ)); no formula of either paper is used in the checks.

## One formula for all nets where no parent has parents
Let mᵢ = Σ over children j of i of 2^(|pa(j)|−1), and vᵢ = ρᵢ(1−ρᵢ). In angles θ = sin²φ the metric is flat in the parents, and every child coin is a fibre whose length is a product of sines and cosines. This gives
- R = Σᵢ [ mᵢ² + mᵢ/2 − mᵢ(mᵢ−1)/(4vᵢ) ]
- volume density of vᵢ ∝ vᵢ^((mᵢ−1)/2), so ⟨1/vᵢ⟩ = 4mᵢ/(mᵢ−1) for mᵢ ≥ 2
- **⟨R⟩ = ½ Σ mᵢ + #{i : mᵢ = 1}**, always a half-integer, loops included.

## Consequences
| Statement in 2603.10054v1 | Check |
|---|---|
| Vol(line) = Vol(star) = π¹⁺²ⁿ (Thm 1.2, 3.2) | Not so. The density has factors √πⱼ < 1. Three nodes: 38.2525 = π⁵/8, not π⁵ = 306. The 2004 star formula π²ⁿB(n−1) is right |
| Line and star have equal volume | Only up to 3 nodes, where they are the same model. Four nodes: line 151.2055, star 160.2315 |
| ⟨R⟩(star) = (2n−1)/2 | Simulation 1.506 ± 0.003 (4 nodes), 1.998 ± 0.004 (5 nodes): the 2004 value (number of children)/2 |
| a₅ = 1008, ⟨R⟩ = −272, sign inversion | a₅ = 1320, ⟨R⟩ = 40 (simulation 39.97 ± 0.05). a_n = n(4ⁿ⁻¹ + 2ⁿ⁻²), ⟨R⟩ = n·2ⁿ⁻² for n ≥ 2. No sign change |
| ⟨R⟩(D₄) = 36/5, loops break quantization | The weight is (v₁v₂)^(3/2), not 5/2. ⟨R⟩ = 4 (simulation 4.005 ± 0.006). R(D₄) itself, eq. 8, is right |
| Trees are quantized (Thm 4.3) | The line of 4 nodes gives 0.734 ± 0.007, and 0.745 ± 0.005 from an equivalent net with other arrows: not a half-integer |

So the 2004 conjecture holds when no parent has parents and for complete nets, and fails in general: the net 1,2→3; 1,2,3→4 has ⟨R⟩ = 1014/25 exactly.

2004 paper: the line formula 4(π/2)³ⁿ⁻⁴ is the first term of an exact spectral series (`line_spectrum.py`) and a lower bound, exact for n ≤ 3. In the upper bound (35) the inclusion should read pa(i) ⊂ pa(j).

The Gaussian curvatures of 2603.10054 are right (`gaussian_curvature.py`), but not every Gaussian net is a Lie group with invariant metric. The evidence expansion (13) has two wrong signs and an extra term (`evidence_expansion.py`).

## Files
- `paper_v2/quantization_v2.tex`, `.pdf`: draft of the corrected paper
- `lean/BitnetVolume.lean`: machine-checked proof of the lower bound. To check it: install elan, then in `lean/` run `lake exe cache get` and `lake build`
- `transitive_formulas.py`, `average_curvature.py`, `pointwise_curvature.py`, `line_curvature.py`, `line4_curvature.py`, `volumes_and_bounds.py`, `line_volumes.py`: numerical checks
