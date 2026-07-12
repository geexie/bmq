import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import StatePreparation

from qiskit.transpiler.preset_passmanagers import generate_preset_pass_manager
from qiskit_aer import AerSimulator
from qiskit import transpile

target_state = [17/60, 0, 0, 1/3,  0, -1/np.sqrt(8), 1/10, 0,  1/4, 0, 0, -1/2,  0, -1/3, 1/2, 0]
state_prep_gate = StatePreparation(target_state)
num_qubits = 4
qc = QuantumCircuit(num_qubits)
qc.append(state_prep_gate, range(num_qubits))
print(qc.draw(output='text'))

for i in range(0, 20):
    qc = qc.decompose()
    # print(qc.draw(output='text'))

qc.draw('mpl', filename="prep.png")
# print ("transpiled")

# this decompose Toffoli
# target_basis = ['s', 't', 'h', 'cx', 'x', 'tdg']
target_basis = ['y', 'z', 'cz', 'cx', 'x', 'cy', 'h', 'rx', 'ry', 'rz']
decomposed_qc2 = transpile(qc,
                       basis_gates=target_basis,
                       optimization_level=0)  # 0 for no optimization, 3 is max gives same circuit

# backend = AerSimulator()
# pm = generate_preset_pass_manager(backend=backend, optimization_level=3)
# ac = pm.run(qc)
# print(qc_optimized.draw(output='text'))

decomposed_qc2.draw('mpl', filename="prep2.png")