from qibo import Circuit, gates
from qibo.ui import plot_circuit

import matplotlib.pyplot as plt
import networkx as nx
import math
import numpy as np

import qumib
import algo

filename = "qft"
verbose = False

# Define a circuit for the benchmark
p = Circuit(3)

# encode 5
p.add(gates.X(0))
p.add(gates.X(2))

# Z->QFT
qft = algo.get_qft(0,3)
if verbose:
    plot_circuit(qft)
    plt.title("QFT")
    plt.savefig(filename+".png")

# QFT->Z
iqft = algo.get_iqft(0,3)
if verbose:
    plot_circuit(iqft)
    plt.title("iQFT")
    plt.savefig("i"+filename+".png")

# Compose pipeline
p = p + qft + iqft
p.add(gates.M(0, 1, 2))
if verbose:
    plot_circuit(p)
    plt.title("QFT^{-1}QFT")
    plt.savefig("full_"+filename+".png")

# Transpile for QPU
cg = nx.Graph(qumib.get_crystal_20(reduced=True))
p.wire_names = list(cg.nodes)[:p.nqubits]
transpiled_circuit, final_qubit_map = qumib.get_sabre_transpiler(qumib.get_crystal_20(reduced=True))(p)
if verbose:
    plot_circuit(transpiled_circuit)
    plt.title("Transpiled QFT^{-1}QFT")
    plt.savefig(filename+"_sabre.png")

# Run and reinterpret the returns
result = transpiled_circuit(nshots=4096)
print("encodded value ", int(max(result.frequencies(), key=result.frequencies().get),2))
if verbose:
    r = result.frequencies(binary=True)
    keys = list(r.keys())
    values = list(r.values())
    plt.figure()
    plt.bar(keys, values)
    plt.xlabel('Encoded value')
    plt.ylabel('Probability')
    backend = 'iqm' if 'sinq-20' in str(result.backend) else "sim"
    plt.title('QFT^{-1}QFT on ' + backend)
    plt.savefig(filename+"_h_sabre_" + backend + ".png")

# Print circut statistics
print(transpiled_circuit.summary())
