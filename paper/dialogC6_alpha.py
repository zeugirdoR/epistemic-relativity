"""Dialog C6, Exchange 4: a formula for the fine-structure constant from the areas of positive spheres of radius 2?

A_n = area of the positive part of the sphere of radius 2 in R^n = Fisher volume of the simplex of n outcomes
    = pi^(n/2) / Gamma(n/2)            (A_1 = 1, A_2 = pi, A_3 = 2 pi, A_4 = pi^2, ...)

Search (a fixed grammar, chosen before looking at the results):
  F1  (p/q) A_n^e                    2 <= n <= 16, e in {+-1, +-2, +-1/2, +-1/4}, 1 <= p, q <= 100 coprime
  F2  (p/q) A_m^a A_n^b              2 <= m < n <= 16, a, b as above, p/q as above            (Wyler's type)
  F3  c1 A_i + c2 A_j + c3 A_k       1 <= i < j < k <= 16, c in {+-1, ..., +-12}
Scoring as in chain_theory/scripts/audit_chain_theory_mdl_and_masses.py: the measured value carries
log2(200 / (2 sigma)) bits in (0, 200); a formula picked from a box of N formulas costs log2 N bits.
Decoys: the same search for 2000 random targets in (100, 200) with the same sigma (the look-elsewhere effect).
Simmy (zeugirdoR/simplification, at $SIMMY_ROOT or ~/antigravity/simplification) then simplifies the best candidates.
Run: python3 dialogC6_alpha.py   (NumPy, SciPy; about 30 s)
"""
import json, math, os, sys
from math import gcd
from pathlib import Path
import numpy as np
from scipy.special import gammaln

T, SIG = 137.035999177, 2.1e-8                      # CODATA 2022, alpha^-1
DATA_BITS = math.log2(200 / (2 * SIG))
N = np.arange(1, 17); A = np.exp(N / 2 * math.log(math.pi) - gammaln(N / 2))
E = [1, -1, 2, -2, 0.5, -0.5, 0.25, -0.25]
PQ = np.array([(p, q) for p in range(1, 101) for q in range(1, 101) if gcd(p, q) == 1]); C = PQ[:, 0] / PQ[:, 1]
fr = lambda e: {1: "", -1: "^-1", 2: "^2", -2: "^-2", .5: "^(1/2)", -.5: "^(-1/2)", .25: "^(1/4)", -.25: "^(-1/4)"}[e]

def family1():
    S = [(n, e) for n in range(2, 17) for e in E]; B = np.array([A[n - 1] ** e for n, e in S])
    return (B[:, None] * C[None, :]).ravel(), lambda k: (lambda s, c: f"({PQ[c][0]}/{PQ[c][1]}) A{S[s][0]}{fr(S[s][1])}")(*divmod(k, len(C)))

def family2():
    S = [(m, n, a, b) for m in range(2, 17) for n in range(m + 1, 17) for a in E for b in E]
    B = np.array([A[m - 1] ** a * A[n - 1] ** b for m, n, a, b in S])
    return (B[:, None] * C[None, :]).ravel(), lambda k: (lambda s, c: f"({PQ[c][0]}/{PQ[c][1]}) A{S[s][0]}{fr(S[s][2])} A{S[s][1]}{fr(S[s][3])}")(*divmod(k, len(C)))

def family3():
    cs = np.array([c for c in range(-12, 13) if c]); trip = [(i, j, k) for i in range(16) for j in range(i + 1, 16) for k in range(j + 1, 16)]
    g = np.stack(np.meshgrid(cs, cs, cs, indexing="ij"), -1).reshape(-1, 3)
    V = np.concatenate([g @ A[list(t)] for t in trip])
    return V, lambda k: (lambda t, c: " + ".join(f"{g[c][u]} A{trip[t][u] + 1}" for u in range(3)))(*divmod(k, len(g)))

def simmy_text(name):
    """formula in terms of A_n -> the same formula with A_n = pi^(n/2)/Gamma(n/2) written exactly (SymPy), for Simmy"""
    import re, sympy as sp
    t = re.sub(r"\^\((-?\d+)/(\d+)\)", r"**(\1/\2)", name.replace("^-1", "**(-1)").replace("^-2", "**(-2)").replace("^2", "**2"))
    t = re.sub(r"\^\((-?\d+/\d+)\)", r"**(\1)", t).replace("^(", "**(")
    t = re.sub(r"\)\s*A", ")*A", re.sub(r"(\d)\s+A", r"\1*A", t)).replace(") (", ")*(").replace("+ -", "- ")
    t = re.sub(r"([\w)])\s+([A(])", r"\1*\2", t)
    t = re.sub(r"A(\d+)", lambda m: "(" + sp.sstr(sp.pi ** sp.Rational(int(m.group(1)), 2) / sp.gamma(sp.Rational(int(m.group(1)), 2))) + ")", t)
    e = sp.sympify(t, rational=True)
    return sp.sstr(e).replace("**", "^"), e


def main():
    r = np.random.default_rng(6); decoys = r.uniform(100, 200, 2000); out = {"data_bits": DATA_BITS, "families": {}}
    print(f"1/alpha = {T} +- {SIG}: {DATA_BITS:.2f} bits in (0, 200)")
    best_all = []
    for name, fam in (("F1 one area", family1), ("F2 two areas", family2), ("F3 three-area sums", family3)):
        V, decode = fam(); V = V[np.isfinite(V)] if False else V
        box_bits = math.log2(len(V)); k = int(np.argmin(np.abs(V - T))); z = (V[k] - T) / SIG
        Vs = np.sort(V); i = np.clip(np.searchsorted(Vs, decoys), 1, len(Vs) - 1)
        dz = np.minimum(np.abs(Vs[i] - decoys), np.abs(Vs[i - 1] - decoys)) / SIG
        within2 = int(np.sum(np.abs(V - T) <= 2 * SIG)); pct = float(np.mean(dz <= abs(z)))
        out["families"][name] = dict(box=len(V), box_bits=box_bits, net_margin_bits_if_hit=DATA_BITS - box_bits, best=decode(k), best_value=float(V[k]),
                                     best_z=float(z), hits_within_2sigma=within2, decoys_with_hit_within_2sigma=float(np.mean(dz <= 2)),
                                     fraction_of_decoys_matched_at_least_as_well=pct, decoy_median_best_z=float(np.median(dz)))
        print(f"{name}: {len(V):,} formulas = {box_bits:.1f} bits (a hit would leave {DATA_BITS - box_bits:+.1f} bits)")
        print(f"   closest: {decode(k)} = {V[k]:.9f}, {z:+.0f} sigma; hits within 2 sigma: {within2}")
        print(f"   decoys: median closest {np.median(dz):.0f} sigma; {np.mean(dz <= 2):.1%} have a hit within 2 sigma; {pct:.0%} are matched at least as well as alpha")
        best_all.append((abs(z), decode(k), float(V[k])))
    wy = 16 * A[7] / 3 * (80 / A[9]) ** 0.25; s3 = 8 * A[5] + A[3] + A[1]
    out["wyler"] = dict(form="(16/3) A8 (80/A10)^(1/4)", value=float(wy), z=float((wy - T) / SIG))
    out["pi_sum"] = dict(form="8 A6 + A4 + A2 = 4 pi^3 + pi^2 + pi", value=float(s3), z=float((s3 - T) / SIG))
    print(f"Wyler 1971, 1/alpha = (16/3) A8 (80/A10)^(1/4) = {wy:.9f}, {(wy - T) / SIG:+.0f} sigma")
    print(f"8 A6 + A4 + A2 = 4 pi^3 + pi^2 + pi = {s3:.9f}, {(s3 - T) / SIG:+.0f} sigma")
    root = Path(os.environ.get("SIMMY_ROOT", Path.home() / "antigravity" / "simplification"))
    try:
        sys.path.insert(0, str(root / "python")); from sim_rs import SimSession
        out["simmy"] = []
        for _, f, v in sorted(best_all)[:3] + [(0, "(16/3) A8 (80/A10)^(1/4)", wy)]:
            txt, e = simmy_text(f); o = SimSession(include_ant=False).simplify(txt, steps=2000, replicas=6, seed=1)
            assert abs(float(e) - v) < 1e-9 * v, (f, float(e), v)
            out["simmy"].append(dict(formula=f, input=txt, simmy=o.plain, size=o.final_energy)); print(f"Simmy: {f}  ->  {o.plain}   (size {o.final_energy:.0f})")
    except Exception as e:
        print("Simmy not run:", e)
    Path(__file__).with_name("dialogC6_alpha_report.json").write_text(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
