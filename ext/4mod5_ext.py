import matplotlib.pyplot as plt
from qibo import Circuit, gates
from qibo.ui import plot_circuit

import networkx as nx
import math, os
import numpy as np
import itertools

import qumib

from qiskit.quantum_info import Operator, Statevector, partial_trace
from qiskit import QuantumCircuit
from qiskit.primitives import StatevectorSampler
from qiskit.visualization import plot_state_qsphere
from qiskit.circuit.library import XGate
from qiskit import transpile

def qubit_state(state, sub):
    return np.diagonal(partial_trace(state, sub))

def add_x_mod_y_unitary(x, y):
    N = 2 ** int(math.ceil(math.log(y, 2)))
    u = np.zeros(shape = (N,N))
    x_mod_y = x % y

    # Make basis permutations for i < y
    permutation = 0
    for i in range(x_mod_y, (y + x_mod_y)):
        # print (i % y, permutation)
        u[i % y][permutation] = 1
        permutation += 1

    # Do nothing with the rest to keep it unitary
    for r in range(y,N):
        u[r][r] = 1

    return Operator(u)

# Generate test unitary for 4 mod 5
x = 4
y = 5

U = add_x_mod_y_unitary(x = x, y = y)
print(U.data.real)

# Check State Vector for each basis state
for i in ["".join(seq) for seq in itertools.product("01", repeat=3)]:
    cu = QuantumCircuit(3,3)
    cu.unitary(U, [0,1,2], label="4mod5")
    sv_prepare = Statevector.from_label(i)
    new_sv_prepare = sv_prepare.evolve(cu)
    r = list(new_sv_prepare.data.real).index(1.)
    print(i, new_sv_prepare.data.real, "result", r, "expected",
          (int(i, 2) + x) % y if int(i, 2) < y else int(i, 2))


# Load truncated 4mod5.qasm circuit
circuit = QuantumCircuit.from_qasm_file("4mod5.qasm")
# circuit.draw('mpl', filename="4mod5.png")

U2 = Operator(circuit)
print(np.array_str(U2.data.real, precision=2, suppress_small=True))

# Check State Vector for each basis state
for i in ["".join(seq) for seq in itertools.product("01", repeat=3)]:

    sv = Statevector.from_label(i)
    sv = sv.evolve(circuit)

    r = np.absolute(sv.data.real-1.0).argmin()
    print(i, np.array_str(sv.data.real, precision=2, suppress_small=True), "result", r, "expected",
          (int(i, 2) + x) % y if int(i, 2) < y else int(i, 2))

# Check by hand constructed (x+y) mod 4
# y is allowed to be (0, 1, 2, 3) since U should be reversible, y require 2q
# (x+y) mod 4 = (x mod 4) + (y mod 4) => x is also require 2q
# Let's simplify it even more; let 𝑥=|𝑎𝑏⟩ and 𝑦=|𝑐𝑑⟩ where 𝑎,𝑏,𝑐,𝑑∈{0,1};
# 𝑐 and 𝑑 are also our output qbits. We have the following observations:
# When 𝑏=𝑑=1, we want to flip 𝑐 (since addition of 𝑏 and 𝑑 overflows). This is a Toffoli gate.
# When 𝑏=1, we want to flip 𝑑. For this we use a CNOT.
# When 𝑎=1, we want to flip 𝑐. For this we again use a CNOT.
xymod4 = Circuit(4)
xymod4.add(gates.X(2).controlled_by(*(1,3)))
xymod4.add(gates.CNOT(1, 3))
xymod4.add(gates.CNOT(0, 2))

for i in ["".join(seq) for seq in itertools.product("01", repeat=4)]:
    # Qiskit
    cu = QuantumCircuit(4)

    # Qibo
    init = Circuit(4)
    for j, c in filter(lambda x: int(x[1]) == 1, enumerate(i)):
        init.add(gates.X(j))

    init = init + xymod4

    cu.ccx(1, 3, 2)
    cu.cx(1, 3)
    cu.cx(0, 2)
    # print (cu)

    sv = Statevector.from_label(i[::-1])
    sv1 = sv.evolve(cu)
    # sv = partial_trace(sv, [2,3])

    # r = list(sv.data.real).index(1.)
    print(i, sv1.data.real,
        #   0 if qubit_state(sv1, [1, 2, 3])[0].real == 1 else 1,
        #   0 if qubit_state(sv1, [0, 2, 3])[0].real == 1 else 1,
          str(0 if qubit_state(sv1, [0, 1, 3])[0].real == 1 else 1)+
          str(0 if qubit_state(sv1, [0, 1, 2])[0].real == 1 else 1))#, "result", r, "expected")

    init.add(gates.M(*range(2,4)))
    # print (init)
    result = init(nshots=4096)
    print(i, result, list(result.frequencies(binary=True).keys())[0])

### manual encoding

# Qiskit
nccircuit = QuantumCircuit(3)

nccircuit.ccx(0, 1, 2)
nccircuit.cx(0, 1)
nccircuit.cx(1, 0)
nccircuit.cx(2, 0)
nccircuit.ccx(2, 1, 0)

# nccircuit.draw('mpl', filename="nccircuit.png")

matrix = Operator(nccircuit)
print(np.array_str(matrix.data.real, precision=2, suppress_small=True))

# Qiskit
qc = QuantumCircuit(3)
nnx = XGate().control(2, ctrl_state='00')
ncx = XGate().control(2, ctrl_state='01')
nx = XGate().control(1, ctrl_state='0')

# Append the anti-controlled X gate to the circuit
qc.append(nnx, [0, 1, 2])
qc.append(nx, [2, 0])
qc.append(ncx, [0, 2, 1])

# qc.draw('mpl', filename="my4mod5.png")
U4mod5 = Operator(qc)
print("my")
print(np.array_str(U4mod5.data.real, precision=2, suppress_small=True))

# This decomposes only negative conditions
decomposed_qc = qc.decompose()
# decomposed_qc.draw('mpl', filename="my4mod5_dec.png")

# this decompose Toffoli
target_basis = ['s', 't', 'h', 'cx', 'x', 'tdg']
decomposed_qc2 = transpile(qc,
                       basis_gates=target_basis,
                       optimization_level=0)  # 0 for no optimization, 3 is max gives same circuit
# decomposed_qc2.draw('mpl', filename="my4mod5_dec.png")

for i in ["".join(seq) for seq in itertools.product("01", repeat=3)]:
    sv = Statevector.from_label(i)
    sv = sv.evolve(qc)
    r = np.absolute(sv.data.real-1.0).argmin()
    print(i, np.array_str(sv.data.real, precision=2, suppress_small=True), "result", r, "expected",
          (int(i, 2) + x) % y if int(i, 2) < y else int(i, 2))

### algorithmic decomposition
