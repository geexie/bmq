import matplotlib.pyplot as plt
from qibo import Circuit, gates
from qibo.ui import plot_circuit

import networkx as nx
import math, os
import numpy as np

import qumib

benchmarks = {
    'small': ['4gt13_92.qasm','4mod5-v1_22.qasm','alu-v0_27.qasm',
              'decod24-v2_43.qasm','mod5mils_65.qasm'],
    'sim': ['ising_model_10.qasm', 'ising_model_13.qasm', 'ising_model_16.qasm'],
    'qft': ['qft_10.qasm', 'qft_16.qasm'],
    'large': ['9symml_195.qasm', 'adr4_197.qasm', 'co14_215.qasm',
              'cycle10_2_110.qasm', 'misex1_241.qasm', 'radd_250.qasm',
              'rd73_252.qasm', 'rd84_142.qasm', 'rd84_253.qasm',
              'sqn_258.qasm', 'square_root_7.qasm', 'sym6_145.qasm',
              'sym9_193.qasm', 'z4_268.qasm' ]
}

with open('benchmark.csv','wb') as summary:
    for group in benchmarks.keys():
        for name in benchmarks[group]:
            file_name = "./qasm/"+group+"/"+name
            print(file_name)
            summary.write(os.path.basename(file_name).split('.')[0].encode())
            summary.write(','.encode())
            try:
                with open(file_name, 'r') as file:
                    content = file.read()
                    c = Circuit.from_qasm(content)
                    # print(c.summary())
                    cc = c.summary().splitlines()[:3]
                    for l in cc:
                        summary.write(l.split("=")[1].encode())
                        summary.write(','.encode())

                    t, _ = qumib.get_static_transpiler()(c)
                    # print(t.summary())
                    cc = t.summary().splitlines()[:3]
                    for l in cc:
                        summary.write(l.split("=")[1].encode())
                        summary.write(','.encode())

                    # hack to help Qibo to make wire mapping
                    c.wire_names =list(range(0, c.nqubits))
                    t, _ = qumib.get_sabre_transpiler(qumib.get_crystal_20())(c)
                    # print(t.summary())
                    cc = t.summary().splitlines()[:3]
                    for l in cc:
                        summary.write(l.split("=")[1].encode())
                        summary.write(','.encode())

                    stat = {}
                    for part in t.summary().splitlines()[4:]:
                        key, value = part.split(':')
                        stat[key.strip()] = value.strip()

                    summary.write(stat['gpi2'].encode())
                    summary.write(','.encode())
                    summary.write(stat['cz'].encode())

                    # plot_circuit(t)
                    # plt.title(file.name)
                    # plt.savefig(os.path.basename(file_name).split('.')[0]+"_t.png")
            except FileNotFoundError:
                print("Error: The file '"+ file_name + "' was not found.")
            summary.write('\n'.encode())
            print(file_name, " done")