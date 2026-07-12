from qibo import Circuit, gates
import math
import networkx as nx
import matplotlib.pyplot as plt

# build QFT for chosen size
def get_qft(a, n):
    qft = Circuit(a+n)

    for j in range(a, a+n):
        qft.add(gates.H(j))
        n_ent = max(a, a + n - j)
        for k in range(j + 1, j + n_ent):
            theta = math.pi / (2 ** (k - j))
            qft.add(gates.CU1(k, j, theta))

    for i in range(n // 2):
        qft.add(gates.SWAP(a+i, a+n - i - 1))

    return qft

# build iQFT for chosen size
def get_iqft(a, n):
    qft = Circuit(a+n)

    for i in range(n // 2):
        qft.add(gates.SWAP(a+i, a+n - i - 1))

    for j in reversed(range(a, a+n)):
        n_ent = max(a, a + n - j)
        for k in reversed(range(j + 1, j + n_ent)):
            theta = math.pi / (2 ** (k - j))
            qft.add(gates.CU1(k, j, -theta))
        qft.add(gates.H(j))
    return qft

# encode input into QFT basis
def phase_encoding(period, n):
    qpe = Circuit(n)

    for j in range(1,n):
        qpe.add(gates.H(j))

    qpe.add(gates.X(0))

    angle = 2*math.pi/period
    repetitions = 1
    for j in range(n-1,0, -1):
        for i in range(repetitions):
            qpe.add(gates.CU1(j, 0, angle))
        repetitions *= 2

    return qpe
