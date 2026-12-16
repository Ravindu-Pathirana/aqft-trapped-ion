from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator

def test_bell_smoke():
    qc = QuantumCircuit(2)
    qc.h(0)
    qc.cx(0, 1)
    qc.measure_all()

    counts = AerSimulator().run(qc, shots=1000, seed_simulator=2026).result().get_counts()
    assert set(counts.keys()).issubset({"00", "11"})
    assert sum(counts.values()) == 1000
