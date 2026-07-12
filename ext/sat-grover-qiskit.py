from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister
from qiskit.circuit.library import MCXGate, HGate, XGate, ZGate
from qiskit.visualization import plot_histogram
from qiskit.compiler import transpile
from qiskit_aer import AerSimulator

import math

def get_diffuser(len_element):
    d = QuantumRegister(len_element, 'd')
    m = QuantumRegister(1, 'm')

    diffuser = QuantumCircuit(d, m, name='diffuser')

    for i in range(len(d)):
        diffuser.append(HGate(), [d[i]])
        diffuser.append(XGate(), [d[i]])

    MCZGate = ZGate().control(len(d))
    diffuser.append(MCZGate, d[0:]+[m])

    # reverse
    for i in range(len(d)):
        diffuser.append(XGate(), [d[i]])
        diffuser.append(HGate(), [d[i]])

    return diffuser

## SAT solver for (x ∨ y) ∧ ¬y with a single solution
def get_oracle(n_var, steps):
    x = QuantumRegister(n_var, 'x')
    w = QuantumRegister(len(steps)-1, 'w')
    m = QuantumRegister(1, 'marker')

    oracle = QuantumCircuit(x, w, m, name='oracle')

    #step: w0 = (¬x_0 ∧ ¬x_1)
    oracle.append(MCXGate(len(steps[0]), label=steps[0], ctrl_state=steps[0]), [x[0]]+[x[1]]+[w[0]])
    oracle.barrier()

    #step: w1 = ¬x_1
    oracle.append(MCXGate(len(steps[1]), label=steps[1], ctrl_state=steps[1]), [x[1]]+[w[1]])
    oracle.barrier()

    #step: w2 = ¬(¬x_0 ∧ ¬x_1) ∧ ¬x_1
    MCZGate = ZGate().control(num_ctrl_qubits=len(steps[2]), label=steps[2], ctrl_state=steps[2])
    oracle.append(MCZGate, w[0:]+[m[0]])
    oracle.barrier()

    #reverse step: w1 = ¬x_1
    oracle.append(MCXGate(len(steps[1]), label=steps[1], ctrl_state=steps[1]), [x[1]]+[w[1]])
    oracle.barrier()

    #reverse step: w0 = (¬x_0 ∧ ¬x_1)
    oracle.append(MCXGate(len(steps[0]), label=steps[0], ctrl_state=steps[0]), [x[0]]+[x[1]]+[w[0]])
    oracle.barrier()

    return oracle

filename = "grover"
#number of variables
n = 2
steps = ['00', '0', '10']

# variable 1
q_x = QuantumRegister(1, 'x')
# variable 2
q_y = QuantumRegister(1, 'y')
#working qubits: for each clauses, 1 working qubit storing the result
q_w = QuantumRegister(len(steps)-1, 'w')
marker = QuantumRegister(1, 'marker')
c_res = ClassicalRegister(n, 'res')

sat_solver = QuantumCircuit(q_x, q_y, q_w, marker, c_res)

# all possible assignments
sat_solver.append(HGate(), [q_x])
sat_solver.append(HGate(), [q_y])

# marker set to 1
sat_solver.append(XGate(), [marker])

# estimate from original paper
repetitions = math.floor(math.pi/4 * math.sqrt(2**n))

for i in range(repetitions):
    sat_solver.append(get_oracle(n, steps), q_x[0:]+q_y[0:]+q_w[0:]+[marker])
    sat_solver.append(get_diffuser(n), q_x[0:]+q_y[0:]+[marker])

get_oracle(n, steps).draw(output='mpl', filename=filename+"_oracle.png")
get_diffuser(n).draw(output='mpl', filename=filename+"_diffuser.png")

sat_solver.measure(q_x[0],c_res[0])
sat_solver.measure(q_y[0],c_res[1])
sat_solver.draw('mpl', filename=filename+"_full.png")

simulator = AerSimulator()  # Create a simulator backend
transpiled_sat_solver = transpile(sat_solver, simulator)
result = simulator.run(transpiled_sat_solver, shots=4096).result()  # Run the circuit and get the result
counts = result.get_counts()

# (yx) = (01)
plot_histogram(counts, filename=filename+"_counts.png")