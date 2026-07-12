# bmq
Quantum algo collection used for benchmarking transpilers

## Benchmark list

1. $QFT^{-1}QFT |5\rangle$ (3 qubit) `qft.py`
2. $QPE$ for $\frac{1}{10}$ (4 qubit) `phase.py`
3. SAT via Grover (5 qubit) `sat-grover.py`
4. $(x + 4) \pmod 5$ arithmetics (3 qubit) `4mod5.py`

---

## Benchmark status

### 1. SAT Grover♻️

Complexity: Oracle O(log(N))  + Diffuser O(log(N))

1. Qiskit✔️cannot run on IQM❌
2. Qibo✔️IQM 5q⚛️

NP-complete (Cook Levin) circuit design, automatic theorem proofing. CUDA complexity: Predicate O(2^N/k) + Stream
compaction O(log(k))

#### Supplementary

1. [Grover explained](https://quantumzeitgeist.com/grovers-algorithm-an-intuitive-look/)
2. [Grover from pennylane](https://pennylane.ai/qml/demos/tutorial_grovers_algorithm)

### 2. FFT♻️

#### 2.1 QFT^-1 QFT

1. Qiskit✔️cannot run on IQM❌
2. Qibo✔️IQM 3q⚛️

#### 2.2 QPE

1. Qiskit✔️cannot run on IQM❌
2. Qibo✔️IQM 4q⚛️

FT, DFT, roots of unity, FFT (non continuous data access: butterfly/transpose, N = 2^n), QFT (rotation decomposition,
sequential gates (can rearrange, is it done in transpiler? it's easier than in classical due to infinite precision),
SWAPs, inverse order, ) cuFFT uses divide & conquer principal, should be bandwidth intense. What is the difference
In GPU and QPU schemes? What is the principal of AQFT?

### 3. (x + 4) (mod 5)♻️

1. Qiskit✔️cannot run on IQM❌
2. Qibo✔️IQM 3q⚛️

#### Supplementary

1. [x, y -> x, x+y mod 4](https://quantumcomputing.stackexchange.com/questions/5462/constructing-a-circuit-which-performs-the-transformation-x-y-rangle-to-x-x)
2. [Module math meaning](https://quantumcomputing.stackexchange.com/questions/28018/what-adding-modulo-to-register-means)
3. [Approach to generate 3q unitary](https://quantumcomputing.stackexchange.com/questions/13821/generate-a-3-qubit-swap-unitary-in-terms-of-elementary-gates)
4. [Procedures and intuition](https://quantumcomputing.stackexchange.com/questions/12439/procedures-and-intuition-for-designing-simple-quantum-circuits)

### 4. benchmarks from SABRE paper ♻️

1. Qiskit❌ have not tried
2. Qibo✔️