import matplotlib.pyplot as plt
from qibo import Circuit, gates
from qibo.ui import plot_circuit
from qibo.transpiler import (
    NativeGates,
    Passes,
    Unroller,
    Preprocessing,
    Sabre
)

import networkx as nx
import math

import qumib

def get_diffuser(len_element):
    # names = ["x", "y"]
    # d = QuantumRegister(len_element, 'd')
    # m = QuantumRegister(1, 'm')

    diffuser = Circuit(5)

    for i in range(len_element):
        diffuser.add(gates.H(i))
        diffuser.add(gates.X(i))

    diffuser.add(gates.Z(4).controlled_by(*(0,1)))

    # reverse
    for i in range(len_element):
        diffuser.add(gates.X(i))
        diffuser.add(gates.H(i))

    return diffuser

## SAT solver for (x ∨ y) ∧ ¬y with a single solution
def get_oracle(n_var, steps):
    # x = QuantumRegister(n_var, 'x')
    # w = QuantumRegister(len(steps)-1, 'w')
    # m = QuantumRegister(1, 'marker')

    # oracle = QuantumCircuit(x, w, m, name='oracle')
    oracle = Circuit(5)

    #step: w0 = (¬x_0 ∧ ¬x_1)
    oracle.add(gates.X(0))
    oracle.add(gates.X(1))
    oracle.add(gates.X(2).controlled_by(*(0,1)))
    # oracle.barrier()

    # #step: w1 = ¬x_1
    oracle.add(gates.X(3).controlled_by(1))
    # oracle.barrier()

    #step: w2 = ¬(¬x_0 ∧ ¬x_1) ∧ ¬x_1
    oracle.add(gates.X(2))
    oracle.add(gates.Z(4).controlled_by(*(2, 3)))
    oracle.add(gates.X(2))
    # oracle.barrier()

    #reverse step: w1 = ¬x_1
    oracle.add(gates.X(3).controlled_by(1))
    # oracle.barrier()

    #reverse step: w0 = (¬x_0 ∧ ¬x_1)
    oracle.add(gates.X(2).controlled_by(*(0,1)))
    oracle.add(gates.X(0))
    oracle.add(gates.X(1))
    # oracle.barrier()

    return oracle

filename = "grover"
verbose = False
#number of variables
n = 2
steps = ['00', '0', '10']

sat_solver = Circuit(5)

# Setup all possible assignments
sat_solver.add(gates.H(0))
sat_solver.add(gates.H(1))

# Set marker set to 1
sat_solver.add(gates.X(4))

# Repeat with estimate from original paper
repetitions = math.floor(math.pi/4 * math.sqrt(2**n))
for i in range(repetitions):
    sat_solver += get_oracle(n, steps)
    sat_solver += get_diffuser(n)

# Measure the SAT assignment
sat_solver.add(gates.M(0, register_name="X"))
sat_solver.add(gates.M(1, register_name="Y"))

# Transpile for QPU
cg = nx.Graph(qumib.get_crystal_20(reduced=True))
sat_solver.wire_names = list(cg.nodes)[:sat_solver.nqubits]
transpiled_circuit, _ = qumib.get_sabre_transpiler(qumib.get_crystal_20(reduced=True), unroll_twice=True)(sat_solver)
if verbose:
    plot_circuit(transpiled_circuit)
    plt.title("Transpiled SAT (x V y) ^ - y Grover")
    plt.savefig(filename+"_sabre.png")

# Run and reinterpret the returns
result = transpiled_circuit(nshots=4096)
print("SAT assignment: ", max(result.frequencies(), key=result.frequencies().get))

if verbose:
    r = result.frequencies(binary=True)
    keys = list(r.keys())
    values = list(r.values())
    plt.figure()
    plt.bar(keys, values)
    plt.xlabel('Encoded value')
    plt.ylabel('Probability')
    backend = 'iqm' if 'sinq-20' in str(result.backend) else "sim"
    plt.title('SAT (x V y) ^ - y Grover on ' + backend)
    plt.savefig(filename+"_h_sabre_" + backend + ".png")

# Print circut statistics
print(transpiled_circuit.summary())