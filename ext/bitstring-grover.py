import numpy as np
import matplotlib.pyplot as plt
import networkx as nx
import math
import itertools

from qiskit import *
from qiskit_aer import Aer
from qiskit.visualization import plot_histogram
from qiskit.circuit.library import RYGate, XGate, ZGate, HGate
from qiskit.compiler import transpile
from qiskit.quantum_info import Statevector
from qiskit.circuit.library import QFT

# Given a qubit in |0⟩ state and a denominator N,
# transform the qubit to state sqrt((N-1) / N) |0⟩ + sqrt(1/N) |1⟩.
def FractionSuperposition(denominator, q, circ, reverse):
    if denominator == 1:
        circ.x(q)
    else:
        #represent the target state as cos(theta) * |0⟩ + sin(theta) * |1⟩, as in task 1.3
        denom = denominator
        num = denom - 1.0
        theta = math.acos(math.sqrt(num / denom)) if not reverse else -math.acos(math.sqrt(num / denom))
        circ.ry(2.0 * theta, q)

# Same as before but apply the operation conditionally.
def FractionSuperpositionC(denominator, q, circ, c, m, reverse):
    if denominator == 1:
        cx = XGate().control(len(c), ctrl_state=''.join(itertools.repeat(m, len(c))))
        circ.append(cx, c + [q])
    else:
        #represent the target state as cos(theta) * |0⟩ + sin(theta) * |1⟩, as in task 1.3
        denom = denominator
        num = denom - 1.0
        theta = math.acos(math.sqrt(num / denom)) if not reverse else -math.acos(math.sqrt(num / denom))
        cry = RYGate(2.0 * theta).control(len(c), ctrl_state=''.join(itertools.repeat(m, len(c))))
        circ.append(cry, c + [q])

def WState_Arbitrary_Iterative(qs, circ):
    N = len(qs)
    FractionSuperposition(N, qs[0], circ, False)
    for i in range(1, N):
        FractionSuperpositionC(N-i, qs[i], circ, qs[0:i], '0', False)

def WState_Arbitrary_Iterative_r(qs, circ):
    N = len(qs)
    for i in range(N-1, 0, -1):
        FractionSuperpositionC(N-i, qs[i], circ, qs[0:i], '0', True)
    FractionSuperposition(N, qs[0], circ, True)

# Get number of marked elements.
def get_m(freq, t, n, k, use_w_state):
    theta = math.pi * int(freq,2)/(2**t)
    print("get_m::theta", theta, math.pi/2)
    if use_w_state:
        return k**n * (1-math.sin(theta)**2)
    else:
        return 2**(k*n) * (1-math.sin(theta)**2)

# Get theta from known number of marked elements
def get_theta(m, t, n, k, use_w_state):
    theta = math.asin(math.sqrt(1-m/(k**n))) if use_w_state else math.asin(math.sqrt(1-m/(2**(k*n))))
    print("rev theta", theta, format(int(theta*(2**t)/math.pi), "0"+str(t)+"b" ))
    return theta

# Get number of iterations for a given problem size and number of marked elements
def get_iterations(n, m, k, use_w_state):
    if use_w_state:
        return math.pi/4*math.sqrt(k**(n)/m)
    else:
        return math.pi/4*math.sqrt(2**(k*n)/m)

# defining a general Uf
def Uf(a,qc,q):
    for i in range(len(a)):
        if a[i]=='0':
            qc.x(q[len(a)-1-i])

    qc.append(XGate().control(len(list(range(0,q.size-1)))), list(range(0,q.size)))

    for i in range(len(a)):
        if a[i]=='0':
            qc.x(q[len(a)-1-i])

# Multiple solution "oracle"
def U(qc, q, num):
    for i in num:
        Uf(i,qc,q)

def nk_U(qc, q, edge_list, N, K):
    # 2. Marking solutions where arch have different colors on their ends
    for i, e in enumerate(edge_list):
        for j in range(0, K):
            qc0 = e[0]*K+j
            qc1 = e[1]*K+j
            qt  = N*K+i
            # print (qc0, qc1)
            qc.ccx(qc0, qc1, qt)
        # qc.barrier()

    # 3. Set marker for amplification
    for i, e in enumerate(edge_list):
        qc.x(N*K+i)

    cx = XGate().control(len(edge_list))
    qc.append(cx, list(range(N*K, N*K+len(edge_list)+1)))

    # 4. Set marker for amplification
    for i, e in enumerate(edge_list):
        qc.x(N*K+i)
    # qc.barrier()

    # 5. Revert marking solutions where arch have different colors on their ends
    for i, e in enumerate(reversed(edge_list)):
        i = len(edge_list) - 1 - i
        for j in reversed(range(K)):
            qc0 = e[0]*K+j
            qc1 = e[1]*K+j
            qt  = N*K+i
            qc.ccx(qc0, qc1, qt)
        # qc.barrier()

# defining W ("diffuser")
def W(qc, q, n, p, use_w_state = True):

    if use_w_state:
        for j in range(0, n):
            WState_Arbitrary_Iterative_r(list(range(j*p, j*p+p)), qc)
    else:
        for i in range(q.size-1):
            qc.h(q[i])

    for i in range(n*p):
        # qc.h(q[i])
        qc.x(q[i])

    qc.h(q[n*p-1])
    qc.append(XGate().control(len(list(range(0,(n*p)-1)))), list(range(0,n*p)))
    qc.h(q[n*p-1])

    for i in range(n*p):
        qc.x(q[i])
        # qc.h(q[i])

    if use_w_state:
        for j in range(0, n):
            WState_Arbitrary_Iterative(list(range(j*p, j*p+p)), qc)
    else:
        for i in range(q.size-1):
            qc.h(q[i])

# Controlled Grover operator
def cu(n, power, num, p, edge_list, use_w_state = True):
    print (n, "controlled ", 2**power, " grover iterations")
    q=QuantumRegister(n+1+len(edge_list))
    test = QuantumCircuit(q)

    # constructing the Grover operator to a power
    for i in range(2**power):
        # U(test, q, num)
        nk_U(test, q, edge_list, int(n/p), p)
        W(test, q, int(n/p), p, use_w_state)
        # test.barrier()

    # c_q = test.to_gate().control()
    filename = ("nk" if len(edge_list) != 0 else( "w" if use_w_state else "h")) + "_G_"+str(power)+".png"
    test.draw(output="mpl", filename=filename)
    # plt.show()
    # return c_q
    return test.control()

# Grover search.
def bitstring_grover(num, n, iterations, p, edge_list, use_w_state = True):
    # create the quantum circuit
    qreg1 = QuantumRegister(n+1+len(edge_list))
    creg1 = ClassicalRegister(n)
    qcircuit = QuantumCircuit(qreg1,creg1)

    # initialize the one state in the ancillary qubit
    qcircuit.x(qreg1[qreg1.size-1])

    # put all the qubits in superposition (changes ancillary to minus state)
    # qcircuit.h(qreg1)
    if use_w_state:
        for j in range(0, int(n/p)):
            WState_Arbitrary_Iterative(list(range(j*p, j*p+p)), qcircuit)
        qcircuit.h(qreg1[qreg1.size-1])
    else:
        qcircuit.h(qreg1)

    # number of Grover's search iterations
    for i in range(math.floor(iterations)):
        # U(qcircuit, qreg1, num)
        nk_U(qcircuit, qreg1, edge_list, int(n/p), p)
        qcircuit.barrier()
        W(qcircuit, qreg1, int(n/p), p, use_w_state)
        qcircuit.barrier()

    qcircuit.measure(qreg1[0:n],creg1)

    filename = ("nk" if len(edge_list) != 0 else( "w" if use_w_state else "h")) + "_bitstring_search_"+str(math.floor(iterations))+".png"
    qcircuit.draw(output="mpl", filename=filename)

    simulator = Aer.get_backend("qasm_simulator")
    qcircuit = transpile(qcircuit, simulator)
    job = simulator.run(qcircuit, shots = 1024*4)
    counts = job.result().get_counts()
    print(counts)

    filename = ("nk" if len(edge_list) != 0 else( "w" if use_w_state else "h")) + "_bitstring_search_"+str(math.floor(iterations))+"_h.png"
    plot_histogram(counts, filename=filename)
    solutions = dict(sorted(counts.items(), key=lambda item: item[1], reverse=True))
    threshold = int(round(list(solutions.values())[0]*0.15))
    filtered_solutions = {key: value for key, value in solutions.items() if value > threshold}
    return filtered_solutions

# Quantum counting
def bitstring_counting(num, n, t, p, edge_list, use_w_state = True):
    # making the quantum circuit
    q=QuantumRegister(n+t+1+len(edge_list))
    creg = ClassicalRegister(t)
    qc = QuantumCircuit(q,creg)

    # setting up the eigenvector, which is the initial state of the input register in Grover's search
    # setting up the Hadamards on the ancilla qubits in QPE
    qc.x(q[q.size-1])
    # qc.h(q[0:q.size])
    qc.h(q[0:t])

    if use_w_state:
        for j in range(0, int(n/p)):
            print (j, t+j*p, t+j*p+p)
            WState_Arbitrary_Iterative(list(range(t+j*p, t+j*p+p)), qc)
        qc.h(q[q.size-1])
    else:
        qc.h(q[t:q.size])

    # adding the control gates
    for i in range(t):
        index_list = [i]
        index_list+=list(range(t,q.size))
        # print(index_list)
        qc.compose(cu(n,i, num, p, edge_list, use_w_state), index_list, inplace=True)
        # qc.append(cu(i),index_list)

    # inverse quantum fourier transform
    qc.append(QFT(t).inverse(), q[0:t])
    qc.measure(q[0:t],creg)

    filename = ("nk" if len(edge_list) != 0 else( "w" if use_w_state else "h")) + "_bitstring_counting.png"
    qc.draw(output="mpl", filename=filename)

    simulator = Aer.get_backend("qasm_simulator")
    qc = transpile(qc, simulator)
    job = simulator.run(qc, shots = 1024)
    result = job.result()
    counts1 = result.get_counts(qc)
    print(counts1)

    filename = ("nk" if len(edge_list) != 0 else( "w" if use_w_state else "h")) + "_bitstring_counting_h.png"
    plot_histogram(counts1, filename=filename)

    # Gets the most frequent value from counts1, which is the j that QPE returns

    counts1 = dict(sorted(counts1.items(), key=lambda item: item[1], reverse=True))
    m = get_m(list(counts1.keys())[0], t, n/p, p, use_w_state)
    exp_m = len(num)
    print("num of solutions found", m, "expected", exp_m)

    k = get_iterations(n/p, m, p, use_w_state)
    exp_theta = get_theta(exp_m, t, n/p, p, use_w_state)
    print("num of iterations", k, get_iterations(n/p, exp_m, p, use_w_state))

    return k

# Run experiment which searches solutions for G3_3_3 coloring problem.
def run_G3_3_3(extended = False):
    # number of bits in a bitstring
    n = 9
    # number of colors (packets) to split string with
    p = 3
    num = [
        '100001010', # 2 0 1
        '010001100', # 1 0 2
        '001010100', # 0 1 2
        '100010001', # 2 1 0
        '001100010', # 0 2 1
        '010100001'  # 1 2 0
    ]

    edge_list = [(0, 1), (1, 2), (0, 2)]

    # number of ancillary qubits for QPE
    t = n-1#7#5

    # Search over all 2^n strings
    # k = bitstring_counting(num, n, t, p, [], False)
    # print ("k =", k, math.floor(k))
    # bitstring_grover(num, n, k, p, [], False)

    # Search over all p^(n/p) strings
    # k = bitstring_counting(num, n, t, p, [], True)
    # print ("k =", k, math.floor(k))
    # bitstring_grover(num, n, k, p, [], True)

    # Search for a valid coloring
    k = bitstring_counting(num, n, t, p, edge_list, True)
    print ("k =", k, math.floor(k))
    bitstring_grover(num, n, k, p, edge_list, True)

    if extended:
        for k in range(1, 12):
            bitstring_grover(num, n, k, p, edge_list, True)

        # for k in range(1, 12):
        #     bitstring_grover(num, n, k, p, False)

run_G3_3_3()

# Run experiment which searches solutions for G3_2_2 coloring problem.
def run_G3_2_2(extended = False):
    # number of bits in a bitstring
    n = 6
    # number of colors (packets) to split string with
    p = 2
    num = [
        '100110', # 1 0 1
        '011001', # 0 1 0
    ]

    edge_list = [(0, 1), (1, 2)]

    # number of ancillary qubits for QPE
    t = n-1#7#5

    # # Search over all 2^n strings
    # k = bitstring_counting(num, n, t, p, False)
    # print ("k =", k, math.floor(k))
    # bitstring_grover(num, n, k, p, False)

    # Search over all p^(n/p) strings

    # Search for a valid coloring
    k = bitstring_counting(num, n, t, p, edge_list, True)
    print ("k =", k, math.floor(k))
    bitstring_grover(num, n, k, p, edge_list, True)

    if extended:
        for k in range(1, 12):
            bitstring_grover(num, n, k, p, edge_list, True)

        # for k in range(1, 12):
        #     bitstring_grover(num, n, k, p, [], False)

# run_G3_2_2()

# Run experiment which searches solutions for G5_5_3 coloring problem.
def run_G5_5_3(extended = False):
    # number of bits in a bitstring
    n = 5*3
    # number of colors (packets) to split string with
    p = 3

    num = [
        '001100010100010',
        '010001100010001',
        '001010100001010',
        '100001010001010',
        '001010100001100',
        '001100010001100',
        '001010100010100',
        '001100010100001',
        '010001100010100',
        '100001010100001',
        '100010001010100',
        '001010100010001',
        '100010001010001',
        '010001100001010',
        '010100001010001',
        '100001010001100',
        '001100010001010',
        '100010001100010',
        '010100001100010',
        '010001100001100',
        '010100001100001',
        '100010001100001',
        '100001010100010',
        '010100001010100'
    ]

    edge_list = [(0, 1), (1, 2), (2, 3), (2, 4), (3, 4)]

    # number of ancillary qubits for QPE
    # reduced to get simulation finish in some meaningful time
    t = 5#n-1#7#5

    # # Search over all 2^n strings
    # k = bitstring_counting(num, n, t, p, False)
    # print ("k =", k, math.floor(k))
    # bitstring_grover(num, n, k, p, False)

    # Search over all p^(n/p) strings

    # Search for a valid coloring
    k = bitstring_counting(num, n, t, p, edge_list, True)
    print ("k =", k, math.floor(k))
    bitstring_grover(num, n, k, p, edge_list, True)

    if extended:
        for k in range(1, 12):
            bitstring_grover(num, n, k, p, edge_list, True)

        # for k in range(1, 12):
        #     bitstring_grover(num, n, k, p, [], False)

# run_G5_5_3()

# Run experiment which searches solutions for G3_2_2 coloring problem.
def run_G5_8_4(extended = False):
    # number of bits in a bitstring
    n = 5*4
    # number of colors (packets) to split string with
    p = 4

    num = [
        '10000010010000010010',
        '01000010000100101000',
        '00101000000101001000',
        '00101000000110000100',
        '00010100100000100100',
        '00010010010000101000',
        '10000100001000010100',
        '00100100100000010100',
        '01000001100000010010',
        '10000100000101000010',
        '00010010100001000010',
        '00010100100001000010',
        '01001000000100101000',
        '10000001001000010100',
        '00010010010010000010',
        '01000001001010000001',
        '00100001100001000001',
        '10000100001001000001',
        '01001000001000011000',
        '01000001001000011000',
        '01001000000110000010',
        '00101000010000011000',
        '00010100001001001000',
        '00011000001010000100',
        '10000001010000010010',
        '01000010100000010010',
        '10000010000101000010',
        '10000100000100100100',
        '10000001001001000001',
        '10000010010000100001',
        '00100001010010000001',
        '00100100100001000001',
        '01001000001010000001',
        '00010010100000100100',
        '00011000010000101000',
        '01000010000110000010',
        '00011000010010000010',
        '00101000010010000001',
        '00100001100000010100',
        '00011000001001001000',
        '00010100001010000100',
        '01000010100000100001',
        '01000001100000100001',
        '10000001010000100001',
        '00100100000110000100',
        '00100001010000011000',
        '10000010000100100100',
        '00100100000101001000'
    ]

    edge_list = [(0, 1), (0, 2), (0, 4), (1, 2), (1, 4), (2, 3), (2, 4), (3, 4)]

    # number of ancillary qubits for QPE
    # reduced to get simulation finish in some meaningful time
    t = 5#n-1#7#5

    # # Search over all 2^n strings
    # k = bitstring_counting(num, n, t, p, False)
    # print ("k =", k, math.floor(k))
    # bitstring_grover(num, n, k, p, False)

    # Search over all p^(n/p) strings

    # Search for a valid coloring
    # counting requires 34 qubits and cannot be simulated on my laptop
    k = 3# bitstring_counting(num, n, t, p, edge_list, True)
    print ("k =", k, math.floor(k))
    bitstring_grover(num, n, k, p, edge_list, True)

    if extended:
        for k in range(1, 12):
            bitstring_grover(num, n, k, p, edge_list, True)

        # for k in range(1, 12):
        #     bitstring_grover(num, n, k, p, [], False)

# run_G5_8_4()