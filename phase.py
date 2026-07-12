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
import numpy as np

import qumib
import algo

filename = "qpe"

# 1/10
period = 10
n = 5
verbose = False

# Encode periodic function with a period `period`
p = algo.phase_encoding(period, n)
if verbose:
    plot_circuit(p)
    plt.title("Original Preparation Circuit")
    plt.savefig(filename+"_prep.png")

qft = algo.get_iqft(1, n-1)
if verbose:
    plot_circuit(qft)
    plt.title("Inversed QFT Circuit")
    plt.savefig(filename+"iQFT.png")

# plot amplitude of encodded function
if verbose:
    result = p.execute()
    y = result.state()[2**(n-1):]
    amp = []
    for i in range(len(y)):
        amp.append(y[i].get())

    plt.figure()
    plt.bar(range(len(y)), amp)
    plt.xlabel("|x⟩")
    plt.ylabel("Amplitude (real part)")
    plt.savefig(filename+"_sv.png")

# Compose pipeline
p = p+qft
if verbose:
    plot_circuit(p)
    plt.title("QPE Circuit")
    plt.savefig("full_"+filename+".png")

p.add(gates.M(*range(1,n)))

# Transpile for QPU
cg = nx.Graph(qumib.get_crystal_20(reduced=True))
p.wire_names = list(cg.nodes)[:p.nqubits]
transpiled_circuit, final_qubit_map = qumib.get_sabre_transpiler(qumib.get_crystal_20(reduced=True))(p)
if verbose:
    plot_circuit(transpiled_circuit)
    plt.title("Transpiled QPE")
    plt.savefig(filename+"_sabre.png")

# Run and reinterpret the returns
result = transpiled_circuit(nshots=4096)
print("estimated phase ", int(max(result.frequencies(), key=result.frequencies().get),2)/2**(n-1), " encoded phase ", 1/period)

if verbose:
    r = result.frequencies(binary=True)
    keys = [str(int(x, 2)/2**(n-1)) for x in list(r.keys())]
    values = list(r.values())
    plt.figure()
    plt.bar(keys, values)
    plt.xlabel('Encoded value')
    plt.ylabel('Probability')
    backend = 'iqm' if 'sinq-20' in str(result.backend) else "sim"
    plt.title('QPE ' + str(1/period) + ' on ' + backend)
    plt.savefig(filename+"_h_sabre_" + backend + ".png")

# Print circuit statistics
print(transpiled_circuit.summary())
