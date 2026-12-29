"""Checks for Dialog C6.  Run: python3 dialogC6_checks.py [part ...]   (NumPy only; about a minute in all)

Parts (independent; run several at once to save time):
  sphere   the square-root map sends the simplex to a sphere and the Fisher metric to 4 x the round metric
  heads    one head is exact, a second head on the same copy is a coin flip (exact probabilities and sampling)
  cover    a classical memory of about 2 sqrt(n) signs serves every head; break-even number of heads
  classic  4-bit classical memories for 16 tokens: parity memories (exact, 5/6) and a search (0.85, with an explicit memory)
  joint    one copy, k heads at once: the eigenvalue bound, its value for n = 4 and 8, attained for n = 4
  npde     density at a point: classical samples against amplitude estimation (slopes -2/5 and -4/5 for d = 1)
  graph    4-bit classical memories when texts are graph states (the third hardware experiment)
  more     classical facts behind the bars of the fourth hardware experiment (32 and 64 tokens)
  ibm      reads dialogC6_ibm_results.json, if present, and compares with theory
"""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np

results = []
def chk(name, cond, detail=""):
    results.append(bool(cond)); print(" [%s] %s  %s" % ("PASS" if cond else "FAIL", name, detail), flush=True)

def memory(x):                       # |psi_x> = sum_i x_i |i> / sqrt(n), x_i = +-1
    return x / math.sqrt(len(x))

def head_law(psi, s):
    """Exact outcome law of head s: outcomes (i, i^s, d) with prob (psi_i +- psi_j)^2/2; d = 0 means 'equal signs'."""
    n = len(psi); i = np.arange(n); i = i[i < (i ^ s)]; j = i ^ s
    return i, j, (psi[i] + psi[j]) ** 2 / 2, (psi[i] - psi[j]) ** 2 / 2


def part_sphere():
    r = np.random.default_rng(0); worst = 0; worst_norm = 0
    for _ in range(200):
        k = r.integers(2, 12); p = r.dirichlet(np.ones(k)); v = r.normal(size=k); v -= v.mean()     # tangent: sum dp = 0
        fisher = np.sum(v ** 2 / p); u = v / (2 * np.sqrt(p))                                       # d sqrt(p) = dp / (2 sqrt p)
        worst = max(worst, abs(fisher - 4 * np.sum(u ** 2)) / fisher); worst_norm = max(worst_norm, abs(np.sum(np.sqrt(p) ** 2) - 1))
    chk("sqrt p lies on the unit sphere", worst_norm < 1e-12, f"max |sum (sqrt p)^2 - 1| = {worst_norm:.1e}")
    chk("Fisher metric = 4 x round metric of sqrt p", worst < 1e-12, f"max rel. diff {worst:.1e} over 200 random points")
    # the memory state uses signs: it is not the square root of any distribution unless all signs agree
    x = np.array([1, -1, 1, 1]); chk("memory state has negative amplitudes (leaves the positive orthant)", memory(x).min() < 0)
    # Born rule on the memory state returns the uniform distribution: the text sits in the signs only
    chk("Born probabilities of the memory are uniform", np.allclose(memory(x) ** 2, 0.25))


def part_heads():
    r = np.random.default_rng(1)
    for q in (4, 6, 10):
        n = 2 ** q; worst = 1
        for _ in range(5):
            x = 1 - 2 * r.integers(0, 2, n); psi = memory(x)
            for s in range(1, n):
                i, j, pe, po = head_law(psi, s); same = x[i] == x[j]
                worst = min(worst, np.sum(np.where(same, pe, po)))
        chk(f"one head, any head, exact: n = {n} on {q} qubits", abs(worst - 1) < 1e-12, f"worst success {worst:.12f}")
    n = 16; dev = 0
    for _ in range(5):
        x = 1 - 2 * r.integers(0, 2, n); psi = memory(x)
        for a in range(1, n):
            i, j, pe, po = head_law(psi, a)
            for m in range(len(i)):
                for d, pr in ((0, pe[m]), (1, po[m])):
                    if pr < 1e-15: continue
                    post = np.zeros(n); post[i[m]] = 1 / math.sqrt(2); post[j[m]] = (-1) ** d / math.sqrt(2)
                    for b in range(1, n):
                        if b == a: continue
                        k, l, qe, qo = head_law(post, b); same = x[k] == x[l]
                        dev = max(dev, abs(np.sum(np.where(same, qe, qo)) - 0.5))
    chk("second head on the same copy is right with probability exactly 1/2 (n = 16, every pair, every first outcome)", dev < 1e-12, f"max |P - 1/2| = {dev:.1e}")
    # sampled, as on hardware
    for q in (4, 8):
        n = 2 ** q; T = 3000; ok = [0, 0]
        for _ in range(T):
            x = 1 - 2 * r.integers(0, 2, n); psi = memory(x); a, b = r.choice(np.arange(1, n), 2, replace=False)
            i, j, pe, po = head_law(psi, a); p = np.concatenate([pe, po]); k = r.choice(len(p), p=p / p.sum()); m, d = k % len(i), int(k >= len(i))
            ok[0] += d == (x[i[m]] != x[j[m]])
            post = np.zeros(n); post[i[m]] = 1 / math.sqrt(2); post[j[m]] = (-1) ** d / math.sqrt(2)
            k2, l2, qe, qo = head_law(post, b); p = np.concatenate([qe, qo]); k = r.choice(len(p), p=p / p.sum()); m, d = k % len(k2), int(k >= len(k2))
            ok[1] += d == (x[k2[m]] != x[l2[m]])
        se = math.sqrt(0.25 / T)
        chk(f"sampled, n = {n}: first head {ok[0] / T:.3f}, second {ok[1] / T:.3f}", ok[0] == T and abs(ok[1] / T - 0.5) < 4 * se)


def part_cover():
    for q in range(2, 13):
        n = 2 ** q; h = q // 2; S = sorted({i for i in range(n) if i % 2 ** h == 0 or i >> h == 0})
        size = 2 ** h + 2 ** (q - h) - 1; diffs = {a ^ b for a in S for b in S}
        if len(S) != size or diffs != set(range(n)):
            chk(f"cover set for n = {n}", False); return
    chk("signs of tokens whose low or high half-address is 0 serve every head, n = 4 ... 4096", True, "|S| = 2^ceil(q/2) + 2^floor(q/2) - 1")
    lines = []
    for q in (4, 8, 10, 20, 30):
        bits = 2 ** (q // 2) + 2 ** (q - q // 2) - 1; lines.append(f"n=2^{q}: {bits} bits, {q} qubits/head, break-even {bits / q:.0f} heads")
    chk("break-even table", True, "; ".join(lines))
    # no smaller cover for n = 16: |S| = 6 is the least set with S xor S = everything (5 tokens give at most 10 of 15 heads)
    best5 = max(len({a ^ b for a, b in itertools.combinations(T, 2)}) for T in itertools.combinations(range(16), 5))
    chk("n = 16: 5 tokens serve at most 10 heads, 6 are needed for all 15", best5 == 10)


def part_classic():
    # parity memories: 4 parities answer head s with certainty iff some pair (i, i^s) has e_i + e_j in their span.
    # Pairs in a subspace form cliques; cliques of sizes k_1.. use dimension sum (k_i - 1) <= 4, so at most one 5-clique:
    best = 0
    for parts in [(5,), (4, 2), (3, 3), (3, 2, 2), (2, 2, 2, 2), (4,), (3, 2), (2, 2, 2), (3,), (2, 2), (2,)]:
        best = max(best, sum(c * (c - 1) // 2 for c in parts))
    chk("4 parity bits answer at most 10 of the 15 heads with certainty (one 5-clique)", best == 10, "mean success 1/2 + 10/30 = 5/6 = 0.8333")
    # general 4-bit memories: a memory is a partition of the 2^15 texts (x_0 = +1) into 16 cells; the reader of cell m picks
    # one signed pair per head. Search: local search over readers for one cell of size 2^11, then the 16 images of that
    # cell under x_i -> x_i (-1)^(a.i), which flip head s by (-1)^(a.s), give an explicit memory if they tile the texts.
    r = np.random.default_rng(0); n = 16
    X = 1 - 2 * ((np.arange(2 ** 15)[:, None] >> np.arange(15)) & 1).astype(np.int8); X = np.hstack([np.ones((2 ** 15, 1), np.int8), X])
    E = [[(i, i ^ s) for i in range(n) if i < i ^ s] for s in range(1, n)]
    V = np.array([[X[:, i] * X[:, j] for i, j in e] for e in E], dtype=np.int8)
    def top(Q, m=2 ** 11):
        c = np.bincount(Q + 15, minlength=31)[::-1]; v = np.arange(15, -16, -1)
        t = np.minimum(np.maximum(m - np.concatenate([[0], np.cumsum(c)[:-1]]), 0), c); return (t * v).sum() / m
    t0 = time.time(); found = (-1, None, None); runs = 0
    while time.time() - t0 < 12:
        runs += 1; g = r.integers(0, 8, 15); sg = np.ones(15, int); Q = sum(sg[s] * V[s, g[s]].astype(np.int64) for s in range(15)); b = top(Q); imp = True
        while imp:
            imp = False
            for s in r.permutation(15):
                Q0 = Q - sg[s] * V[s, g[s]]; c = max((top(Q0 + q * V[s, k]), k, q) for k in range(8) for q in (1, -1))
                if c[0] > b + 1e-9: b, g[s], sg[s] = c; Q = Q0 + sg[s] * V[s, g[s]]; imp = True
        if b > found[0]: found = (b, g.copy(), sg.copy())
    chk(f"search over readers ({runs} runs, 12 s): best equal-size cell gives mean success {0.5 + found[0] / 30:.4f}", abs(0.5 + found[0] / 30 - 0.85) < 1e-9,
        "a value for one cell, not yet a whole memory")
    # Explicit memories (Lloyd): give each text to the reader that does best on it, then give each cell its best reader.
    # Each step can only raise the success. Starts: the parity memory, and the best reader above under the 16 sign flips.
    Vf = V.reshape(15 * 8, -1).astype(np.float32); eidx = {(i, j): (s, k) for s in range(15) for k, (i, j) in enumerate(E[s])}
    def lloyd(cell, iters=25):
        for _ in range(iters):
            H = np.zeros((2 ** 15, 16), np.float32); H[np.arange(2 ** 15), cell] = 1
            Ssum = (Vf @ H).reshape(15, 8, 16); G = np.abs(Ssum).argmax(1).T
            SG = np.sign(np.take_along_axis(Ssum, G.T[:, None, :], 1)[:, 0, :]).T; SG[SG == 0] = 1
            val = 0.5 + np.abs(np.take_along_axis(Ssum, G.T[:, None, :], 1)).sum() / (2 * 15 * 2 ** 15)
            Qm = np.stack([sum(SG[m, s] * V[s, G[m, s]].astype(np.int32) for s in range(15)) for m in range(16)])
            new = Qm.argmax(0)
            if (new == cell).all(): break
            cell = new
        return val
    Tk = [0, 1, 2, 4, 8]; par = (((X[:, Tk[1:]] * X[:, [0]]) < 0).astype(int) << np.arange(4)).sum(1)
    v_par0 = lloyd(par, iters=1); v_par = lloyd(par)
    gb, sgb = found[1], found[2]; chars = np.array([[(-1) ** bin(a & i).count("1") for i in range(n)] for a in range(n)])
    Qf = np.stack([sum(sgb[s] * chars[a][E[s][gb[s]][0]] * chars[a][E[s][gb[s]][1]] * V[s, gb[s]].astype(np.int32) for s in range(15)) for a in range(16)])
    v_flip = lloyd(Qf.argmax(0)); best_mem = max(v_par, v_flip)
    chk(f"parity memory, evaluated exactly: {v_par0:.4f}", abs(v_par0 - 5 / 6) < 1e-12)
    chk(f"explicit 4-bit memories: from the parity memory {v_par:.4f}, from the flipped best reader {v_flip:.4f}", best_mem >= 5 / 6 - 1e-12,
        "exact over all 2^15 texts and 15 heads; a lower bound on the best 4-bit memory, not a proof of optimality")
    Path(__file__).with_name("dialogC6_classical.json").write_text(json.dumps({"parity_memory": 5 / 6, "best_cell": 0.5 + found[0] / 30, "best_explicit_memory": best_mem}))


def part_joint():
    stanley = lambda k: (math.sqrt(8 * k + 1) - 1) / 2
    for n in (4, 8):
        k = n - 1; E = [[(i, i ^ s) for i in range(n) if i < i ^ s] for s in range(1, n)]
        G = np.array(list(itertools.product(range(n // 2), repeat=k))); A = np.zeros((len(G), n, n))
        for s in range(k):
            e = np.array(E[s])[G[:, s]]; A[np.arange(len(G)), e[:, 0], e[:, 1]] = 1; A[np.arange(len(G)), e[:, 1], e[:, 0]] = 1
        lam = np.linalg.eigvalsh(A)[:, -1].max()
        chk(f"n = {n}, all {k} heads from one copy: max lambda over {len(G)} graphs = {lam:.6f} <= Stanley {stanley(k):.6f} < sqrt(2k) = {math.sqrt(2 * k):.6f}",
            lam <= stanley(k) + 1e-12 < math.sqrt(2 * k), f"mean success <= {0.5 + lam / (2 * k):.4f}")
        # random measurements never beat the bound (orthonormal bases, best answer per outcome, exact average over texts)
        r = np.random.default_rng(n); worst = 0
        Xs = np.array(list(itertools.product((1, -1), repeat=n - 1))); Xs = np.hstack([np.ones((len(Xs), 1)), Xs])
        for _ in range(40 if n == 4 else 10):
            U = np.linalg.qr(r.normal(size=(n, n)))[0]; P = (Xs @ U / math.sqrt(n)) ** 2          # P[x, o]
            bias = 0
            for o in range(n):
                for s in range(k):
                    bias += max(abs(np.sum(P[:, o] * Xs[:, i] * Xs[:, j])) for i, j in E[s]) / len(Xs)
            worst = max(worst, bias / lam)
        chk(f"n = {n}: random one-copy measurements stay under the bound", worst <= 1 + 1e-9, f"best ratio found {worst:.3f}")
    C = np.array([[1, 1, 1, 0], [1, -1, 0, 1], [1, 0, -1, -1], [0, 1, -1, 1]]) / math.sqrt(3)
    ok = np.zeros(4)
    for x in itertools.product((1, -1), repeat=4):
        x = np.array(x); p = (C @ x / 2) ** 2
        for v, pr in zip(C, p):
            for s in (1, 2, 3):
                for i in range(4):
                    j = i ^ s
                    if i < j and v[i] * v[j] != 0: ok[s] += pr * (np.sign(v[i] * v[j]) == x[i] * x[j]) / 16
    chk("n = 4: the conference-matrix basis answers all three heads at once, each with 5/6", np.allclose(C @ C.T, np.eye(4)) and np.allclose(ok[1:], 5 / 6), str(ok[1:].round(6)))


def part_npde():
    from math import erf
    r = np.random.default_rng(1); f0 = 1 / math.sqrt(2 * math.pi); reps = 9
    def ae(a, M, size):              # exact outcome law of amplitude estimation with M uses of the source
        w = math.asin(math.sqrt(a)) / math.pi; y = np.arange(M)
        F = lambda d: np.where(np.abs(np.sin(np.pi * d)) < 1e-12, 1.0, (np.sin(M * np.pi * d) / (M * np.sin(np.pi * d) + 1e-300)) ** 2)
        p = (F(y / M - w) + F(y / M + w)) / 2; return np.sin(np.pi * r.choice(M, size=size, p=p / p.sum()) / M) ** 2
    Ts = [2 ** k for k in range(9, 18, 2)]; C = []; Qe = []
    for T in Ts:
        h = 1.4 * T ** -0.2; c = r.binomial(T, erf(h / math.sqrt(2)), 4000) / T / (2 * h)
        M = T // reps; hq = 1.4 * M ** -0.4; q = np.median(ae(erf(hq / math.sqrt(2)), M, (4000, reps)), axis=1) / (2 * hq)
        C.append(np.sqrt(((c - f0) ** 2).mean())); Qe.append(np.sqrt(((q - f0) ** 2).mean()))
    sc = np.polyfit(np.log(Ts), np.log(C), 1)[0]; sq = np.polyfit(np.log(Ts), np.log(Qe), 1)[0]
    chk("classical histogram at a point: error ~ T^(-2/5)", abs(sc + 0.4) < 0.05, f"slope {sc:.3f}; rmse " + ", ".join(f"{v:.5f}" for v in C))
    chk("amplitude estimation with coherent access: error ~ T^(-4/5)", abs(sq + 0.8) < 0.08, f"slope {sq:.3f}; rmse " + ", ".join(f"{v:.5f}" for v in Qe))


def part_graph():
    r = np.random.default_rng(0); n = 16; pairs = list(itertools.combinations(range(4), 2))
    bits = np.array([[(i >> j) & 1 for j in range(4)] for i in range(n)]); X = []
    for a in itertools.product((0, 1), repeat=4):
        for b in itertools.product((0, 1), repeat=6):
            f = (bits @ np.array(a) + sum(bb * bits[:, p] * bits[:, q] for (p, q), bb in zip(pairs, b))) % 2; X.append(1 - 2 * f)
    X = np.array(X, np.int8); N = len(X); E = [[(i, i ^ s) for i in range(n) if i < i ^ s] for s in range(1, n)]
    V = np.array([[X[:, i] * X[:, j] for i, j in e] for e in E], np.int8); Vf = V.reshape(120, N).astype(np.float32)
    def value(cell):
        H = np.zeros((N, 16), np.float32); H[np.arange(N), cell] = 1; S = (Vf @ H).reshape(15, 8, 16); return 0.5 + np.abs(S).max(1).sum() / (2 * 15 * N), S
    def lloyd(cell, iters=60):
        best = 0
        for _ in range(iters):
            v, S = value(cell); best = max(best, v); G = np.abs(S).argmax(1).T; SG = np.sign(np.take_along_axis(S, G.T[:, None, :], 1)[:, 0, :]).T; SG[SG == 0] = 1
            Q = np.stack([sum(SG[m, s] * V[s, G[m, s]].astype(np.int32) for s in range(15)) for m in range(16)]); new = Q.argmax(0)
            if (new == cell).all(): break
            cell = new
        return best
    lin = (((X[:, [1, 2, 4, 8]] * X[:, [0]]) < 0).astype(int) << np.arange(4)).sum(1)
    chk("graph-state texts: the memory storing the linear part a answers 10 of 15 heads exactly, 5/6", abs(value(lin)[0] - 5 / 6) < 1e-12 and abs(lloyd(lin) - 5 / 6) < 1e-12)
    t0 = time.time(); best = 0; k = 0
    while time.time() - t0 < 12: k += 1; best = max(best, lloyd(r.integers(0, 16, N)))
    chk(f"graph-state texts: {k} random starts reach at most {best:.4f}", best <= 5 / 6 + 1e-12)
    def top(Q, m=N // 16): return np.sort(Q)[::-1][:m].mean()
    t0 = time.time(); bc = -99; runs = 0
    while time.time() - t0 < 12:
        runs += 1; g = r.integers(0, 8, 15); sg = 1 - 2 * r.integers(0, 2, 15); Q = sum(sg[s] * V[s, g[s]].astype(np.int64) for s in range(15)); b = top(Q); imp = True
        while imp:
            imp = False
            for s in r.permutation(15):
                Q0 = Q - sg[s] * V[s, g[s]]; c = max((top(Q0 + q * V[s, kk]), kk, q) for kk in range(8) for q in (1, -1))
                if c[0] > b + 1e-9: b, g[s], sg[s] = c; Q = Q0 + sg[s] * V[s, g[s]]; imp = True
        bc = max(bc, b)
    chk(f"graph-state texts: best single cell of 64 texts ({runs} searches) {0.5 + bc / 30:.4f}", abs(0.5 + bc / 30 - 0.85) < 1e-9, "the suggested ceiling, not a proof")


def part_more():
    S = [0, 1, 2, 4, 8, 16]; d = {a ^ b for a, b in itertools.combinations(S, 2)}
    chk("32 tokens, 5 parity bits: at most one 6-clique, and {0,1,2,4,8,16} gives 15 distinct heads of 31", len(d) == 15, f"parity memory 1/2 + 15/62 = {0.5 + 15 / 62:.4f}")
    for q, full in ((5, True), (6, False)):
        n = 2 ** q; pairs = list(itertools.combinations(range(q), 2)); nb = q + len(pairs); r = np.random.default_rng(q)
        codes = np.arange(2 ** nb) if full else r.choice(2 ** nb, 4096, replace=False)
        C = (codes[:, None] >> np.arange(nb)) & 1; bits = np.array([[(i >> j) & 1 for j in range(q)] for i in range(n)])
        F = (C[:, :q] @ bits.T + sum(C[:, [q + k]] * (bits[:, u] * bits[:, v])[None, :] for k, (u, v) in enumerate(pairs))) % 2; X = 1 - 2 * F
        sure = 0; zero = 0
        for s in range(1, n):
            w = [k for k in range(q) if s >> k & 1]
            if len(w) <= 2:   # pair {0, e_j} or {e_j, e_k}: product (-1)^(a_j (+ a_k)), known from the linear part
                i, j = (0, s) if len(w) == 1 else (1 << w[0], 1 << w[1])
                pred = np.prod([1 - 2 * C[:, k] for k in w], axis=0); sure += bool(np.all(X[:, i] * X[:, j] == pred))
            else:             # given the linear part, no pair of this head has a determined product
                ok = True
                for i in range(n):
                    j = i ^ s
                    if i < j:
                        cells = {}
                        for a_code, val in zip((codes & (2 ** q - 1)), X[:, i] * X[:, j]): cells.setdefault(int(a_code), []).append(val)
                        if full and any(abs(np.mean(v)) > 1e-12 for v in cells.values()): ok = False; break
                zero += ok
        heads_sure = q + len(pairs)
        chk(f"graph-state texts on {2 ** q} tokens: the linear part answers exactly the {heads_sure} heads with 1 or 2 bits" + (", and gives no bias on the others (all texts)" if full else " (4096 sampled texts)"),
            sure == heads_sure and (zero == n - 1 - heads_sure or not full), f"memory value 1/2 + {heads_sure}/{2 * (n - 1)} = {0.5 + heads_sure / (2 * (n - 1)):.4f}")


def part_ibm():
    p = Path(__file__).with_name("dialogC6_ibm_results.json")
    if not p.exists(): print(" (no IBM results file)"); return
    d = json.loads(p.read_text()); q = Path(__file__).with_name("dialogC6_classical.json")
    cl = json.loads(q.read_text())["best_explicit_memory"] if q.exists() else None
    for key in ("ideal_more", "simulated_noise_more", "real_more"):
        if key in d and "R5" in d[key]:
            for fam, label in (("R5", "random, 32 tokens"), ("G5", "graph states, 32 tokens"), ("G6", "graph states, 64 tokens")):
                v = d[key][fam]; gap = (v["mean"] - v["bar"]) / max(v["se_over_texts"], 1e-12)
                print(f" [RESULT] {key} {fam} ({label}): {v['mean']:.4f} +- {v['se_over_texts']:.4f}, bar {v['bar']}: "
                      + ("above (no sampling error)" if v["se_over_texts"] == 0 else f"{gap:+.1f} se; criterion (> 3 se) {'met' if gap > 3 else 'not met'}"))
    for key in ("ideal_graph", "simulated_noise_graph", "real_graph"):
        if key in d and "G_mean" in d[key]:
            v = d[key]; gap = (v["G_mean"] - 0.85) / max(v["G_se_over_texts"], 1e-12)
            print(f" [RESULT] {key}: graph-state texts, one head {v['G_mean']:.4f} +- {v['G_se_over_texts']:.4f} against 5/6 (best memory built) and 0.85 (suggested ceiling): "
                  + ("above (no sampling error)" if v["G_se_over_texts"] == 0 else f"{gap:+.1f} se from 0.85; criterion (> 3 se) {'met' if gap > 3 else 'not met'}"))
    for key in ("ideal", "simulated_noise", "real", "real_suppressed"):
        if key not in d or "A_mean" not in d[key]: continue
        v = d[key]; z = (v["B_second"] - 0.5) / v["B_second_se"]
        chk(f"{key} ({v.get('machine')}): second head {v['B_second']:.4f} consistent with 1/2", abs(z) < 3, f"z = {z:.2f}")
        chk(f"{key}: three heads at once {v['C_mean']:.4f} (theory 5/6 = 0.8333) above 2/3", v["C_mean"] > 2 / 3 + 3 * v["C_se_over_texts"], f"se {v['C_se_over_texts']:.4f}")
        if cl is not None and "A_mean" in v:   # an outcome, not a check of the code
            gap = (v["A_mean"] - cl) / max(v["A_se_over_texts"], 1e-12)
            print(f" [RESULT] {key}: one head {v['A_mean']:.4f} +- {v['A_se_over_texts']:.4f} against the best 4-bit memory found {cl:.4f}: "
                  + ("above (no sampling error)" if v["A_se_over_texts"] == 0 else f"above by {gap:.1f} se" if gap > 3 else f"not clearly above ({gap:+.1f} se)"))


PARTS = dict(sphere=part_sphere, heads=part_heads, cover=part_cover, classic=part_classic, graph=part_graph, more=part_more, joint=part_joint, npde=part_npde, ibm=part_ibm)
if __name__ == "__main__":
    for name in (sys.argv[1:] or PARTS):
        print(f"== {name}", flush=True); PARTS[name]()
    print(f"{sum(results)}/{len(results)} checks passed"); sys.exit(0 if all(results) else 1)
