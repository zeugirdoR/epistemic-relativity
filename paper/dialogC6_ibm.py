"""Dialog C6 on a quantum computer: attention heads as measurements of one small memory.

  python dialogC6_ibm.py             simulate a noisy IBM machine on this computer (no account needed)
  python dialogC6_ibm.py --real      run on a real machine (Open Plan only; under a minute of free time)
  python dialogC6_ibm.py --job ID    fetch an earlier real run
  python dialogC6_ibm.py --ideal     noiseless simulation (checks the scoring)
  python dialogC6_ibm.py --real --suppress --backend ibm_kingston
                                     the second real run (results under "real_suppressed")
  python dialogC6_ibm.py --graph [--ideal | --real --backend ibm_kingston]
                                     the third experiment, graph-state texts (results under "..._graph")
  python dialogC6_ibm.py --more [--ideal | --real --backend ibm_kingston]
                                     the fourth experiment, more tokens (results under "..._more")

Second run, fixed before it was made: the same circuits, compiled the same way (same transpiler seed; the layout
can differ if the calibration changed), on the same machine as the first run, ibm_kingston, with dynamical decoupling (XY4) and Pauli twirling of gates and measurements switched on.
Nothing else changes. Both runs are reported.

Third run, fixed before it was made (G, shallow writing): texts whose signs are a quadratic function of the address,
x_i = (-1)^(a.i + sum_{j<k} b_jk i_j i_k), i.e. graph states, written by Hadamards, Z gates and at most six CZ gates.
16 random texts (a, b uniform, seed 29122026). Layout: the 4 physical qubits the transpiler picks for a probe circuit
with CZ on all six pairs; per text, the order of the qubits on them that minimises (two-qubit cost of writing) +
(mean over the 15 heads of the cost of reading), estimated from distances on the chip, so the choice does not depend
on which head is asked. All 15 heads; 256 shots each; no error suppression; ibm_kingston.
Classical comparison for this family (dialogC6_checks.py, part graph): 5/6 for the memory that stores the linear
part a (the best memory constructed) and 0.85 for the best single cell (a suggested ceiling, not proved).
An advantage for this family is claimed only if the mean success exceeds 0.85 by more than 3 standard errors over
texts. Graph-state texts carry 10 bits, not 16: for large n a classical memory of about (log2 n)^2 / 2 bits holds a
whole quadratic text, so for this family the separation is at most polynomial, unlike hidden matching.

Fourth run, fixed before it was made (more tokens), one job on ibm_kingston, no error suppression, 256 shots:
  R5  random texts of 32 tokens on 5 qubits, 6 texts (seed 20261229), all 31 heads; writer = the best of
      transpiler seeds 0-3 by (two-qubit gates of writing) + (estimated mean cost of reading over heads).
      Expected to fail: writing needs about 38 two-qubit gates (most random texts need about n of them).
  G5  graph-state texts of 32 tokens on 5 qubits, 6 texts, all 31 heads; layout as in G.
  G6  graph-state texts of 64 tokens on 6 qubits, 4 texts, all 63 heads; layout as in G.
Classical bars (best values found by the searches of this dialog, q-bit memories, q = number of qubits):
  R5 0.805  (parity memory 15/31 heads = 0.742 exactly; best memory found 0.768; best single cell 0.805, sampled)
  G5 0.802  (linear-part memory 0.742 exactly, also the best memory found; best single cell 0.802, all texts)
  G6 0.78   (linear-part memory 21/63 heads = 0.667 exactly; best memory found 0.711; best single cell 0.763 after
             a short search, rounded up to 0.78)
An advantage for a family is claimed only if its mean success exceeds its bar by more than 3 standard errors over texts.

Fixed before the first real run:
  A  one head.    8 random texts of 16 tokens, 4 qubits, all 15 heads, 256 shots each. Compare the mean success
                  with 0.8333 (best 4-bit memory made of parities) and 0.85 (limit suggested by a search over 4-bit memories).
  B  second head. The same copy is asked a second head after the first: 15 pairs of heads, 4 texts. Theory: 1/2.
  C  three heads at once. 4 tokens, 2 qubits, one measurement answers all three heads. Theory: 5/6, against 2/3
                  for one sharp answer and two guesses. (Two classical bits answer all three exactly: C is about
                  measurements on one copy, not about memory.) All 8 texts (up to a global sign), 4 x 256 shots each.
The text is written first, on qubits chosen without knowing the head; a barrier separates writing from reading.
Head s: for some pair of tokens (i, i xor s), chosen by the state, are the signs equal?
"""
import argparse, itertools, json, sys
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit.library import DiagonalGate, UnitaryGate
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

ACCOUNT = "droplet-open"
OUT = Path(__file__).with_name("dialogC6_ibm_results.json")
C4 = np.array([[1, 1, 1, 0], [1, -1, 0, 1], [1, 0, -1, -1], [0, 1, -1, 1]]) / np.sqrt(3)
r = np.random.default_rng(2026)
TEXTS = r.integers(0, 2, (8, 16))
PAIRS = [(a, int(r.choice([b for b in range(1, 16) if b != a]))) for a in range(1, 16)]
TEXTS4 = [(0,) + t for t in itertools.product((0, 1), repeat=3)]
GPAIRS = list(itertools.combinations(range(4), 2))
rg = np.random.default_rng(29122026)
GRAPHS = [(rg.integers(0, 2, 4), rg.integers(0, 2, 6)) for _ in range(16)]


def graph_bits(a, b):
    return np.array([(sum(int(a[j]) * (i >> j & 1) for j in range(4)) + sum(int(bb) * (i >> p & 1) * (i >> q & 1) for (p, q), bb in zip(GPAIRS, b))) % 2 for i in range(16)])


TEXTS_G = [graph_bits(a, b) for a, b in GRAPHS]
rm = np.random.default_rng(20261229)
MORE = {"R5": (5, [np.concatenate([[0], rm.integers(0, 2, 31)]) for _ in range(6)])}
for fam, q_, T_ in (("G5", 5, 6), ("G6", 6, 4)):
    gp = list(itertools.combinations(range(q_), 2)); gl = []
    for _ in range(T_):
        ga, gb = rm.integers(0, 2, q_), rm.integers(0, 2, len(gp))
        gl.append(((ga, gb), np.array([(sum(int(ga[j]) * (i >> j & 1) for j in range(q_)) + sum(int(e) * (i >> u & 1) * (i >> v & 1) for (u, v), e in zip(gp, gb))) % 2 for i in range(2 ** q_)])))
    MORE[fam] = (q_, gl)
BARS = {"R5": 0.805, "G5": 0.802, "G6": 0.78}


def read_q(q_, s):
    qr = QuantumRegister(q_); cr = ClassicalRegister(q_, "head0"); c = QuantumCircuit(qr, cr); b = [k for k in range(q_) if s >> k & 1]
    for k in b[1:]: c.cx(qr[b[0]], qr[k])
    c.h(qr[b[0]]); c.measure(qr, cr); return c


def more_text(fam, t):
    q_, L = MORE[fam]; return L[t] if fam == "R5" else L[t][1]


def write_graph(a, b):
    c = QuantumCircuit(4); c.h(range(4))
    for j in range(4):
        if a[j]: c.z(j)
    for (p, q), bb in zip(GPAIRS, b):
        if bb: c.cz(p, q)
    return c


def write(x):
    q = int(np.log2(len(x))); c = QuantumCircuit(q); c.h(range(q)); c.append(DiagonalGate([(-1.0) ** int(b) for b in x]), range(q)); return c


def rotate(c, q, s, back=False):
    bits = [k for k in range(4) if s >> k & 1]; p = bits[0]
    if back: c.h(q[p])
    for k in (bits[1:][::-1] if back else bits[1:]): c.cx(q[p], q[k])
    if not back: c.h(q[p])


def read(heads):
    q = QuantumRegister(4); regs = [ClassicalRegister(4, f"head{k}") for k in range(len(heads))]; c = QuantumCircuit(q, *regs)
    for k, s in enumerate(heads):
        if k: rotate(c, q, heads[k - 1], back=True); c.barrier()
        rotate(c, q, s); c.measure(q, regs[k])
    return c


def right(x, s, out):
    p = (s & -s).bit_length() - 1; d = out >> p & 1; i = out & ~(1 << p)
    return d == x[i] ^ x[i ^ s]


def twoq(c):
    return sum(1 for i in c.data if i.operation.num_qubits == 2 and i.operation.name != "barrier")


def jobs(backend, graph=False):
    pm = lambda layout=None, seed=7: generate_preset_pass_manager(optimization_level=3, backend=backend, initial_layout=layout, seed_transpiler=seed)
    def join(w, reader):
        layout = w.layout.final_index_layout(); rd = pm(layout).run(reader); full = rd.copy_empty_like()
        full.compose(w, qubits=range(w.num_qubits), inplace=True); full.barrier(layout)
        full.compose(rd, qubits=range(rd.num_qubits), clbits=range(rd.num_clbits), inplace=True); return full
    if graph == "more":
        dist = np.asarray(backend.coupling_map.distance_matrix); c2 = lambda u, v: 1 + 3 * (dist[u, v] - 1); out = []
        for fam in ("R5", "G5", "G6"):
            q_, L = MORE[fam]; n_ = 2 ** q_; gp = list(itertools.combinations(range(q_), 2))
            rd = lambda pr: np.mean([sum(c2(pr[(s & -s).bit_length() - 1], pr[k]) for k in range(q_) if s >> k & 1 and k != (s & -s).bit_length() - 1) for s in range(1, n_)])
            if fam != "R5":
                probe = QuantumCircuit(q_)
                for u, v in gp: probe.cz(u, v)
                phys = pm().run(probe).layout.initial_index_layout(filter_ancillas=True)
            for t in range(len(L)):
                if fam == "R5":
                    w = min((pm(seed=sd).run(write(L[t])) for sd in range(4)), key=lambda c: twoq(c) + rd(c.layout.final_index_layout()))
                else:
                    (ga, gb), _ = L[t]; c = QuantumCircuit(q_); c.h(range(q_))
                    for j in range(q_):
                        if ga[j]: c.z(j)
                    for (u, v), e in zip(gp, gb):
                        if e: c.cz(u, v)
                    perm = min(itertools.permutations(phys), key=lambda pr: sum(c2(pr[u], pr[v]) for (u, v), e in zip(gp, gb) if e) + rd(pr))
                    w = pm(list(perm)).run(c)
                for s in range(1, n_): out.append(((fam, t, s), join(w, read_q(q_, s)), 256))
        return out
    if graph:
        dist = np.asarray(backend.coupling_map.distance_matrix)
        probe = QuantumCircuit(4)
        for p_, q_ in GPAIRS: probe.cz(p_, q_)
        phys = pm().run(probe).layout.initial_index_layout(filter_ancillas=True)
        cost2 = lambda u, v: 1 + 3 * (dist[u, v] - 1)
        def cost(perm, gb):
            wr = sum(cost2(perm[p_], perm[q_]) for (p_, q_), bb in zip(GPAIRS, gb) if bb)
            rd = np.mean([sum(cost2(perm[(s & -s).bit_length() - 1], perm[k]) for k in range(4) if s >> k & 1 and k != (s & -s).bit_length() - 1) for s in range(1, 16)])
            return wr + rd
        out = []
        for t, (ga, gb) in enumerate(GRAPHS):
            perm = min(itertools.permutations(phys), key=lambda pr: cost(pr, gb)); w = pm(list(perm)).run(write_graph(ga, gb))
            for s in range(1, 16): out.append((("G", t, s), join(w, read([s])), 256))
        return out
    W = [pm().run(write(x)) for x in TEXTS]; out = []
    for t in range(8):
        for s in range(1, 16): out.append((("A", t, s), join(W[t], read([s])), 256))
    for t in range(4):
        for a, b in PAIRS: out.append((("B", t, a, b), join(W[t], read([a, b])), 256))
    m = QuantumCircuit(2, 2); m.append(UnitaryGate(C4), [0, 1]); m.measure([0, 1], [0, 1])
    for t, x in enumerate(TEXTS4): out += [(("C", t), join(pm().run(write(x)), m), 256)] * 4
    return out


def score(tags, result):
    A = np.zeros((8, 16)); B1 = []; B2 = []; C = np.zeros((8, 4)); G = np.zeros((16, 16)); seen = set(); MR = {}
    for tag, pub in zip(tags, result):
        regs = [getattr(pub.data, n) for n in pub.data]; tag = list(tag); seen.add(tag[0])
        if tag[0] in MORE:
            c = regs[0].get_int_counts(); x = more_text(tag[0], tag[1]); MR.setdefault(tag[0], {}).setdefault(tag[1], {})[tag[2]] = sum(v for o, v in c.items() if right(x, tag[2], o)) / sum(c.values())
        elif tag[0] == "G":
            c = regs[0].get_int_counts(); x = TEXTS_G[tag[1]]; G[tag[1], tag[2]] = sum(v for o, v in c.items() if right(x, tag[2], o)) / sum(c.values())
        elif tag[0] == "A":
            c = regs[0].get_int_counts(); x = TEXTS[tag[1]]; A[tag[1], tag[2]] = sum(v for o, v in c.items() if right(x, tag[2], o)) / sum(c.values())
        elif tag[0] == "B":
            x = TEXTS[tag[1]]
            for reg, s, L in ((pub.data.head0, tag[2], B1), (pub.data.head1, tag[3], B2)):
                c = reg.get_int_counts(); L.append(sum(v for o, v in c.items() if right(x, s, o)) / sum(c.values()))
        else:
            x = TEXTS4[tag[1]]; c = regs[0].get_int_counts(); n = sum(c.values())
            for o, v in c.items():
                sup = [i for i in range(4) if C4[o, i] != 0]
                for i, j in itertools.combinations(sup, 2): C[tag[1], i ^ j] += v / n / 4 * ((C4[o, i] * C4[o, j] < 0) == (x[i] != x[j]))
    A = A[:, 1:]; C = C[:, 1:]; G = G[:, 1:]; se = lambda v: float(np.std(v, ddof=1) / np.sqrt(len(v)))
    if seen and seen <= set(MORE):
        out = {}
        for fam, D_ in MR.items():
            M_ = np.array([[D_[t][s] for s in sorted(D_[t])] for t in sorted(D_)]); q_ = MORE[fam][0]
            w_ = [bin(s).count("1") for s in range(1, 2 ** q_)]
            out[fam] = {"mean": float(M_.mean()), "se_over_texts": se(M_.mean(1)), "by_text": M_.mean(1).round(4).tolist(), "bar": BARS[fam],
                        "by_bits_of_s": [round(float(np.mean([M_.mean(0)[s - 1] for s in range(1, 2 ** q_) if w_[s - 1] == k])), 4) for k in range(1, q_ + 1)]}
        return out
    if seen == {"G"}:
        return {"G_mean": float(G.mean()), "G_se_over_texts": se(G.mean(1)), "G_by_text": G.mean(1).round(4).tolist(), "G_by_head": G.mean(0).round(4).tolist(),
                "G_worst_cell": float(G.min())}
    return {"A_mean": float(A.mean()), "A_se_over_texts": se(A.mean(1)), "A_by_text": A.mean(1).round(4).tolist(), "A_by_head": A.mean(0).round(4).tolist(),
            "A_worst_cell": float(A.min()), "B_first": float(np.mean(B1)), "B_second": float(np.mean(B2)), "B_second_se": se(B2),
            "C_mean": float(C.mean()), "C_se_over_texts": se(C.mean(1)), "C_by_head": C.mean(0).round(4).tolist()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(); g.add_argument("--real", action="store_true"); g.add_argument("--job"); g.add_argument("--ideal", action="store_true")
    ap.add_argument("--suppress", action="store_true"); ap.add_argument("--backend"); ap.add_argument("--graph", action="store_true"); ap.add_argument("--more", action="store_true"); a = ap.parse_args()
    RK = "real_more" if a.more else ("real_graph" if a.graph else ("real_suppressed" if a.suppress else "real")); SUF = "_more" if a.more else ("_graph" if a.graph else "")
    if a.real or a.job:
        service = QiskitRuntimeService(name=ACCOUNT); act = service.active_instance()
        if [i["plan"] for i in service.instances() if i["crn"] == act] != ["open"]: sys.exit("Not on the free Open Plan. Stopping.")
    if a.job:
        job = service.job(a.job); backend = job.backend(); tags = json.loads(OUT.read_text())[RK]["tags"] if OUT.exists() else None
    else:
        if a.real: backend = service.backend(a.backend) if a.backend else service.least_busy(operational=True, simulator=False)
        else:
            from qiskit_ibm_runtime.fake_provider import FakeFez
            backend = FakeFez()
        J = jobs(backend, graph="more" if a.more else a.graph)
        tags = [list(j[0]) for j in J]; two = [twoq(j[1]) for j in J]
        gates = {f: float(np.mean([t_ for (tg, _, _), t_ in zip(J, two) if tg[0] == f])) for f in ("R5", "G5", "G6")} if a.more else {"G": float(np.mean(two))} if a.graph else {"A": float(np.mean(two[:120])), "B": float(np.mean(two[120:180])), "C": float(np.mean(two[180:]))}
        print(f"{backend.name}: {len(J)} circuits, {sum(j[2] for j in J)} shots; mean two-qubit gates per circuit {gates}", flush=True)
        if a.real:
            sampler = SamplerV2(mode=backend); sampler.options.max_execution_time = 120
            if a.suppress:
                sampler.options.dynamical_decoupling.enable = True; sampler.options.dynamical_decoupling.sequence_type = "XY4"
                sampler.options.twirling.enable_gates = True; sampler.options.twirling.enable_measure = True
        else:  # one noise model for all circuits (the runtime sampler would rebuild it per circuit)
            from qiskit.primitives import BackendSamplerV2
            from qiskit_aer import AerSimulator
            sampler = BackendSamplerV2(backend=AerSimulator() if a.ideal else AerSimulator.from_backend(backend), options={"seed_simulator": 1})
        job = sampler.run([c for _, c, _ in J], shots=256)
        info = {"machine": "noiseless" if a.ideal else backend.name, "suppression": "DD XY4 + gate and measurement twirling" if a.suppress else "none", "two_qubit_gates": gates}
        if a.real:
            info.update(job=job.job_id(), tags=tags); d = json.loads(OUT.read_text()) if OUT.exists() else {}; d[RK] = info; OUT.write_text(json.dumps(d, indent=1))
            print("Job sent:", job.job_id(), flush=True)
    res = score(tags, job.result()); d = json.loads(OUT.read_text()) if OUT.exists() else {}
    key = RK if (a.real or a.job) else ("ideal" if a.ideal else "simulated_noise") + SUF; d.setdefault(key, {}); d[key].update(info if not a.job else {}); d[key].update(res)
    if key.startswith("real"):
        try:
            m = job.metrics(); u = m.get("usage", {}); d[key]["quantum_seconds"] = u.get("quantum_seconds", u.get("qpu_charge_time_seconds")); d[key]["date"] = str(job.creation_date)[:10]
        except Exception as e:
            print("could not read the job metrics:", e)
    OUT.write_text(json.dumps(d, indent=1)); print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
