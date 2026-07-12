import matplotlib.pyplot as plt
from qibo import Circuit, gates, get_backend
from qibo.ui import plot_circuit

import networkx as nx
import math
import numpy as np
import itertools

import qumib

# from qiskit.quantum_info import Operator, Statevector, partial_trace
from qiskit import QuantumCircuit
# from qiskit.primitives import StatevectorSampler
# from qiskit.visualization import plot_state_qsphere
# from qiskit.circuit.library import XGate
from qiskit import transpile

def add_x_mod_y_unitary(x, y):
    N = 2 ** int(math.ceil(math.log(y, 2)))
    u = np.zeros(shape = (N,N))
    x_mod_y = x % y

    permutation = 0
    for i in range(x_mod_y, (y + x_mod_y)):
        u[i % y][permutation] = 1
        permutation += 1

    for r in range(y,N):
        u[r][r] = 1

    return u

def get_xmody_u(x, y):
    # Generate test unitary for 4 mod 5 and check it does exactly x + 4 mod 5
    U = add_x_mod_y_unitary(x, y)
    print (U)
    for i in ["".join(seq) for seq in itertools.product("01", repeat=3)]:
        cu = Circuit(3)
        for j, c in filter(lambda x: int(x[1]) == 1, enumerate(i)):
            cu.add(gates.X(j))
        cu.add(gates.Unitary(U, *([0,1,2])))
        cu.add(gates.M(*range(0,3)))
        result = cu(nshots=1)

        r = list(result.frequencies(binary=True).keys())[0]
        print(i, "result", int(r,2), "expected",
            (int(i, 2) + x) % y if int(i, 2) < y else int(i, 2))
    return U

def decompose_u(U):
    cu = QuantumCircuit(3,3)
    cu.unitary(U, [0,1,2], label="4mod5")
    print(cu.draw(output='text'))

    for i in range(0, 4):
        cu = cu.decompose()

    target_basis = ['s', 't', 'h', 'cx', 'x', 'tdg']
    cu = transpile(cu, basis_gates=target_basis, optimization_level=0)
    print(cu.draw(output='text'))

def construct_circuit(ops):
    cu = Circuit(3)

    for op in ops:
        if op[0] == 'toffoli':
            for k in range(0, 2):
                if not op[2][k]:
                    cu.add(gates.X(op[1][k]))
            cu.add(gates.X(op[1][2]).controlled_by(op[1][0], op[1][1]))
            for k in range(0, 2):
                if not op[2][k]:
                    cu.add(gates.X(op[1][k]))
        elif op[0] == 'cnot':
            if not op[2][0]:
                cu.add(gates.X(op[1][0]))
            cu.add(gates.X(op[1][1]).controlled_by(op[1][0]))
            if not op[2][0]:
                cu.add(gates.X(op[1][0]))
    return cu

def load_inplace_4mod5(verbose = False):
    with open('qasm/4mod5.qasm', 'r') as file:
        content = file.read()
        c = Circuit.from_qasm(content)
        c.add(gates.M(*range(0,3)))
        qumib.save_circuit(c, 'x + 4 mod 5', "4mod5.png")

        # hack to help Qibo to make wire mapping
        cg = nx.Graph(qumib.get_crystal_20(reduced=True))
        c.wire_names = list(cg.nodes)[:c.nqubits]
        tc, fp = qumib.get_sabre_transpiler(qumib.get_crystal_20(reduced=True))(c)
        qumib.save_circuit(tc, 'x + 4 mod 5', "4mod5_t.png")
        print('4mod5.qasm', tc.summary())

        if verbose:
            result = tc(nshots=4096)
            print("Result: ", max(result.frequencies(), key=result.frequencies().get))
            r = result.frequencies(binary=True)
            keys = list(r.keys())
            values = list(r.values())
            plt.figure()
            plt.bar(keys, values)
            plt.xlabel('Encoded value')
            plt.ylabel('Probability')
            backend = 'iqm' if 'sinq-20' in str(result.backend) else "sim"
            plt.title('original x + 4 mod 5 (reduced) on ' + backend)
            plt.savefig("orig_reduced_4mod5_h_sabre_" + backend + ".png")

### Handcrafted encoding
def gen_4mod5(verbose = False):
    qc = Circuit(3)

    qc.add(gates.X(2))
    qc.add(gates.X(1))
    qc.add(gates.X(0).controlled_by(*(1,2)))
    qc.add(gates.X(2))
    qc.add(gates.X(1))

    qc.add(gates.X(0))
    qc.add(gates.X(2).controlled_by(0))
    # qc.add(gates.X(0))

    # qc.add(gates.X(0))
    qc.add(gates.X(1).controlled_by(*(0,2)))
    qc.add(gates.X(0))

    qc.add(gates.M(*range(0,3)))
    if verbose:
        qumib.save_circuit(qc, 'my x + 4 mod 5', "my4mod5.png")

    U = qc.unitary()
    print (np.array_str(U.real, precision=2, suppress_small=True))

    # hack to help Qibo to make wire mapping
    cg = nx.Graph(qumib.get_crystal_20(reduced=True))
    qc.wire_names = list(cg.nodes)[:qc.nqubits]
    tqc, fqp = qumib.get_sabre_transpiler(qumib.get_crystal_20(reduced=True), unroll_twice=True)(qc)
    qumib.save_circuit(tqc, 'x + 4 mod 5', "my4mod5_t.png")
    print ('Correct 4 mod 5', tqc.summary())

    # Run and reinterpret the returns
    result = tqc(nshots=4096)
    print("Result: ", max(result.frequencies(), key=result.frequencies().get))

    if verbose:
        r = result.frequencies(binary=True)
        keys = list(r.keys())
        values = list(r.values())
        plt.figure()
        plt.bar(keys, values)
        plt.xlabel('Encoded value')
        plt.ylabel('Probability')
        backend = 'iqm' if 'sinq-20' in str(result.backend) else "sim"
        plt.title('my x + 4 mod 5 on ' + backend)
        plt.savefig("my_4mod5_h_sabre_" + backend + ".png")

# brute force optima check
# we know that we can construct this permutation with 2 toffoli and 1 cnot,
# can it be shorter?
def proof_optimal(U):
    # Permutations of a list
    data = [0, 1, 2]
    ops = []
    # all possible cnots
    for p in itertools.permutations(data, 2):
        ops.append(('cnot', p, [True]))
        ops.append(('cnot', p, [False]))
    # all possible toffoli
    for p in itertools.permutations(data):
        for x in ["".join(seq) for seq in itertools.product("01", repeat=2)]:
            ops.append(('toffoli', p, [x[0]=='1', x[1]=='1']))

    comb = []
    # all possible combination of 3
    for p in itertools.permutations(ops, 3):
        comb.append(p)

    elem = ( ('toffoli', (1, 2, 0), [False, False]), ('cnot', (0, 2), [False]), ('toffoli', (0, 2, 1), [False, True] ) )
    if elem in comb:
        print('original circuit', elem, "is in!!!")

    # construct circuit for all possible combinations
    print ("searching for 3 gate version")
    N = 0
    for y in comb:
        pqc = construct_circuit(y)
        pU = pqc.unitary()
        if np.allclose(U, pU):
            print(y)
            plot_circuit(pqc)
            plt.savefig("4mod5_"+str(N)+".png")
            N = N + 1


    print ("searching for 2 gate version")
    comb = []
    for p in itertools.permutations(ops, 2):
        comb.append(p)

    # construct circuit for all possible combinations
    for y in comb:
        pqc = construct_circuit(y)
        pU = pqc.unitary()
        if np.allclose(U, pU):
            print(y)
            print(pqc)
            print (np.array_str(pU.real, precision=2, suppress_small=True))

    print ("done")

# Setup
x = 4
y = 5

if 'sinq-20' not in str(get_backend()):
    U = get_xmody_u(x, y)
    proof_optimal(U)
    # result is suboptimal till insane, no point in running
    # decompose_u(U)

# loads 4 mod 5 from benchmark which gives incorrect result
load_inplace_4mod5()
# builds correct 4 mod 5 manually
gen_4mod5()