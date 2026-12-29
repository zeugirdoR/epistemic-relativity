"""Dialog C6 on a quantum computer: attention heads as measurements of one small memory.

  python dialogC6_ibm.py             simulate a noisy IBM machine on this computer (no account needed)
  python dialogC6_ibm.py --real      run on a real machine (Open Plan only; under a minute of free time)
  python dialogC6_ibm.py --job ID    fetch an earlier real run
  python dialogC6_ibm.py --ideal     noiseless simulation (checks the scoring)
  python dialogC6_ibm.py --real --suppress --backend ibm_kingston
                                     the second real run (results under "real_suppressed")

Second run, fixed before it was made: the same circuits, compiled the same way (same transpiler seed; the layout
can differ if the calibration changed), on the same machine as the first run, ibm_kingston, with dynamical decoupling (XY4) and Pauli twirling of gates and measurements switched on.
Nothing else changes. Both runs are reported.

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


def jobs(backend):
    pm = lambda layout=None: generate_preset_pass_manager(optimization_level=3, backend=backend, initial_layout=layout, seed_transpiler=7)
    def join(w, reader):
        layout = w.layout.final_index_layout(); rd = pm(layout).run(reader); full = rd.copy_empty_like()
        full.compose(w, qubits=range(w.num_qubits), inplace=True); full.barrier(layout)
        full.compose(rd, qubits=range(rd.num_qubits), clbits=range(rd.num_clbits), inplace=True); return full
    W = [pm().run(write(x)) for x in TEXTS]; out = []
    for t in range(8):
        for s in range(1, 16): out.append((("A", t, s), join(W[t], read([s])), 256))
    for t in range(4):
        for a, b in PAIRS: out.append((("B", t, a, b), join(W[t], read([a, b])), 256))
    m = QuantumCircuit(2, 2); m.append(UnitaryGate(C4), [0, 1]); m.measure([0, 1], [0, 1])
    for t, x in enumerate(TEXTS4): out += [(("C", t), join(pm().run(write(x)), m), 256)] * 4
    return out


def score(tags, result):
    A = np.zeros((8, 16)); B1 = []; B2 = []; C = np.zeros((8, 4))
    for tag, pub in zip(tags, result):
        regs = [getattr(pub.data, n) for n in pub.data]; tag = list(tag)
        if tag[0] == "A":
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
    A = A[:, 1:]; C = C[:, 1:]; se = lambda v: float(np.std(v, ddof=1) / np.sqrt(len(v)))
    return {"A_mean": float(A.mean()), "A_se_over_texts": se(A.mean(1)), "A_by_text": A.mean(1).round(4).tolist(), "A_by_head": A.mean(0).round(4).tolist(),
            "A_worst_cell": float(A.min()), "B_first": float(np.mean(B1)), "B_second": float(np.mean(B2)), "B_second_se": se(B2),
            "C_mean": float(C.mean()), "C_se_over_texts": se(C.mean(1)), "C_by_head": C.mean(0).round(4).tolist()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(); g.add_argument("--real", action="store_true"); g.add_argument("--job"); g.add_argument("--ideal", action="store_true")
    ap.add_argument("--suppress", action="store_true"); ap.add_argument("--backend"); a = ap.parse_args()
    RK = "real_suppressed" if a.suppress else "real"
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
        J = jobs(backend)
        tags = [list(j[0]) for j in J]; two = [sum(1 for i in j[1].data if i.operation.num_qubits == 2 and i.operation.name != "barrier") for j in J]
        print(f"{backend.name}: {len(J)} circuits, {sum(j[2] for j in J)} shots; two-qubit gates A {np.mean(two[:120]):.1f}, B {np.mean(two[120:180]):.1f}, C {np.mean(two[180:]):.1f}", flush=True)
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
        info = {"machine": "noiseless" if a.ideal else backend.name, "suppression": "DD XY4 + gate and measurement twirling" if a.suppress else "none", "two_qubit_gates_ABC": [float(np.mean(two[:120])), float(np.mean(two[120:180])), float(np.mean(two[180:]))]}
        if a.real:
            info.update(job=job.job_id(), tags=tags); d = json.loads(OUT.read_text()) if OUT.exists() else {}; d[RK] = info; OUT.write_text(json.dumps(d, indent=1))
            print("Job sent:", job.job_id(), flush=True)
    res = score(tags, job.result()); d = json.loads(OUT.read_text()) if OUT.exists() else {}
    key = RK if (a.real or a.job) else ("ideal" if a.ideal else "simulated_noise"); d.setdefault(key, {}); d[key].update(info if not a.job else {}); d[key].update(res)
    if key in ("real", "real_suppressed"):
        try:
            m = job.metrics(); u = m.get("usage", {}); d[key]["quantum_seconds"] = u.get("quantum_seconds", u.get("qpu_charge_time_seconds")); d[key]["date"] = str(job.creation_date)[:10]
        except Exception as e:
            print("could not read the job metrics:", e)
    OUT.write_text(json.dumps(d, indent=1)); print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
