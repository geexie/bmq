# functions to use across the benchamk
import networkx as nx
import matplotlib.pyplot as plt
from qibo import gates
from qibo.ui import plot_circuit
from qibo.transpiler import NativeGates, Unroller, Sabre, Preprocessing, Passes

# Crystal QPU architecture used by IQM
def get_crystal_20(reduced = False):
    connectivity = [
        (0, 1),
        (0, 3),
        (1, 4),
        (2, 3),
        (2, 7),

        (3, 4),
        (3, 8),
        (4, 5),
        (4, 9),
        (5, 6),

        (5, 10),
        (6, 11),
        (7, 8),
        (7, 12),
        (8, 9),

        (8, 13),
        (9, 10),
        (9, 14),
        (10, 11),
        (10, 15),

        (11, 16),
        (12, 13),
        (13, 14),
        (13, 17),
        (14, 15),

        (14, 18),
        (15, 16),
        (15, 19),
        (17, 18),
        (18, 19)
    ]

    # 5 qubit subgraph
    reduced_connectivity = [
        (0, 1),
        (0, 3),
        (1, 4),
        (3, 4),
        (4, 5)
    ]

    reduced_connectivity = [
        (0, 1),
        (0, 3),
        (1, 4),
        (2, 3),
        # (2, 7),

        (3, 4),
        (3, 8),
        (4, 5),
        (4, 9),
        (5, 6),

        # (5, 10),
        # (6, 11),
        # (7, 8),
        # (7, 12),
        (8, 9),

        (8, 13),
        # (9, 10),
        # (9, 14),
        # (10, 11),
        # (10, 15),

        # (11, 16),
        # (12, 13),
        # (13, 14),
        (13, 17),
        # (14, 15),

        (14, 18),
        # (15, 16),
        (15, 19),
        (17, 18),
        (18, 19)
    ]

    # 6 qubits connected in pairs
    reduced_connectivity = [
        # (0, 1),
        # (0, 3),
        # (1, 4),
        # (2, 3),
        # (2, 7),

        # (3, 4),
        # (3, 8),
        # (4, 5),
        # (4, 9),
        # (5, 6),

        # (5, 10),
        # (6, 11),
        # (7, 8),
        # (7, 12),
        # (8, 9),

        (8, 13),
        # (9, 10),
        # (9, 14),
        # (10, 11),
        # (10, 15), //

        # (11, 16),
        # (12, 13),
        # (13, 14), //
        # (13, 17), //
        # (14, 15), //

        # (14, 18), //
        # (15, 16), //
        (15, 19),
        (17, 18),
        # (18, 19) //
    ]

    # 9 qubits connected in pairs
    reduced_connectivity = [
        # (0, 1),
        # (0, 3),
        # (1, 4),
        # (2, 3),
        # (2, 7),

        # (3, 4),
        # (3, 8),
        # (4, 5),
        (4, 9),
        # (5, 6),

        # (5, 10),
        # (6, 11),
        # (7, 8),
        # (7, 12),
        (8, 9),

        (8, 13),
        # (9, 10),
        # (9, 14),
        # (10, 11),
        # (10, 15), //

        # (11, 16),
        # (12, 13),
        # (13, 14), //
        (13, 17),
        # (14, 15), //

        (14, 18),
        # (15, 16), //
        (15, 19),
        (17, 18),
        (18, 19)
    ]

    return connectivity if not reduced else reduced_connectivity

def get_static_transpiler(glist = [gates.GPI2, gates.RZ, gates.Z, gates.CZ]):
    return Passes([Unroller(native_gates=NativeGates(0).from_gatelist(glist))])

def get_sabre_transpiler(connectivity, glist = [gates.GPI2, gates.RZ, gates.Z, gates.CZ], unroll_twice = False):
    cg = nx.Graph(connectivity)
    natives = NativeGates(0).from_gatelist(glist)
    passes = [Preprocessing(), Sabre(), Unroller(native_gates=natives)]
    # WA for multi-control gates to be decomposed before SABRE, however slows don't transpilation
    if unroll_twice:
        passes = [Preprocessing(), Unroller(native_gates=natives), Sabre(), Unroller(native_gates=natives)]
    return Passes(connectivity=cg, passes=passes)

def save_circuit(c, title, filename):
    plot_circuit(c)
    plt.title(title)
    plt.savefig(filename)