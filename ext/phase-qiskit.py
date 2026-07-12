import matplotlib.pyplot as plt
import numpy as np
import math
from qiskit import QuantumCircuit, ClassicalRegister, QuantumRegister
from qiskit.primitives import StatevectorSampler
from qiskit.visualization import plot_histogram
from qiskit.circuit.library import QFT
from qiskit.quantum_info import Statevector

# Qiskit uses little-endian for both classical bit ordering
# and qubit ordering. Qibo uses big-endian. So the circuit is
# reversed relative to Qibo
def phase_encoding(period, n):
    qpe = QuantumCircuit(n, n-1)

    for j in range(n-1):
        qpe.h(j)

    qpe.x(n-1)

    angle = 2*math.pi/period
    repetitions = 1
    for j in range(n-1):
        for i in range(repetitions):
            qpe.cp(angle, j, n-1)
        repetitions *= 2

    return qpe

# 1/10
period = 10
n = 6

# Perform phase encoding.
qpe = phase_encoding(period, n)
qpe.draw('mpl', filename="qpe.png")

# check on periodicity of encoded state vector
sv = [Statevector(qpe)[i] for i in range(2**(n-1), 2**(n))]
plt.figure(6)
plt.bar(range(len(sv)), sv)
plt.xlabel("|x⟩")
plt.ylabel("Amplitude (real part)")
plt.savefig("qpe_sv.png")

# transform from QFT basis with iQFT
# qpe = qpe.compose(QFT(5, inverse=True), [0,1,2,3,4])
qpe.compose(QFT(5, inverse=True).decompose(), [0,1,2,3,4], inplace=True)
for j in range(n-1):
    qpe.measure(j,j)
qpe.draw('mpl', filename="qpe2.png")

# run simulation and recover period
nshots = 4096
sampler = StatevectorSampler()
result = sampler.run([qpe], shots=nshots).result()
counts = result[0].data.c.get_counts()
counts = {k: (v / nshots )  for (k, v) in counts.items() }
plot_histogram(counts, filename="h_qpe.png")