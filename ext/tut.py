from qutip import basis, sigmax, sigmay, sigmaz, mesolve
import matplotlib.pyplot as plt
import numpy as np

psi0 = basis(2, 0) # |0>
psi1 = basis(2, 1) # |1>
print(psi0)
print(psi1)

sx = sigmax()
sy = sigmay()
sz = sigmaz()

omega0 = 2 * np.pi * 5.0 # 5 GHz (arbitrary units)
H0 = 0.5 * omega0 * sz # (1/2) * omega0 * sigma_z

# Time grid
tlist = np.linspace(0.0, 1.0e-6, 1001) # 0 to 1 microsecond
# Initial state: |+> = (|0> + |1>)/sqrt(2)
psi_plus = (psi0 + psi1).unit()
# No collapse operators (closed system)
c_ops = []
# Observables: sigma_x, sigma_y, sigma_z
e_ops = [sx, sy, sz]

result = mesolve(H0, psi_plus, tlist, c_ops, e_ops)

sx_expect = result.expect[0]
sy_expect = result.expect[1]
sz_expect = result.expect[2]

plt.figure()
plt.plot(tlist * 1e6, sx_expect, label=r'<$\sigma_x$>')
plt.plot(tlist * 1e6, sy_expect, label=r'<$\sigma_y$>')
plt.plot(tlist * 1e6, sz_expect, label=r'<$\sigma_z$>')
plt.xlabel('Time (microseconds)')
plt.ylabel('Expectation value')
plt.legend()
plt.tight_layout()
# plt.show(block=True)

Delta = 0.0 # on resonance
Omega_R = 2 * np.pi * 5e6 # 5 MHz Rabi frequency
H_rabi = 0.5 * (Delta * sz + Omega_R * sx)
# Start in |0>
psi_init = psi0
tlist = np.linspace(0.0, 1.0e-6, 1001)
# No dissipation
c_ops = []
# Observable: projector onto |1>
P1_op = psi1 * psi1.dag()
result = mesolve(H_rabi, psi_init, tlist, c_ops, [P1_op])
P1 = result.expect[0]

plt.figure()
plt.plot(tlist * 1e6, P1)
plt.xlabel('Time (microseconds)')
plt.ylabel(r'$P_1(t)$')
plt.title('Rabi oscillations (on resonance)')
plt.tight_layout()
# plt.show(block=True)

T1 = 30e-6 # 30 microseconds
gamma1 = 1.0 / T1
sm = psi0 * psi1.dag() # sigma_- = |0><1|
c_ops = [np.sqrt(gamma1) * sm]
# Reuse H_rabi, psi_init, tlist from before
result = mesolve(H_rabi, psi_init, tlist, c_ops, [P1_op])
P1_relax = result.expect[0]

Tphi = 20e-6 # 20 microseconds
gamma_phi = 1.0 / Tphi
c_ops = [
    np.sqrt(gamma1) * sm, # relaxation
    np.sqrt(gamma_phi) * sz # pure dephasing
]
result = mesolve(H_rabi, psi_init, tlist, c_ops, [P1_op])
P1_decoh = result.expect[0]

plt.figure()
plt.plot(tlist * 1e6, P1, label='No dissipation')
plt.plot(tlist * 1e6, P1_relax, label='T1 only')
plt.plot(tlist * 1e6, P1_decoh, label='T1 + Tphi')
plt.xlabel('Time (microseconds)')
plt.ylabel(r'$P_1(t)$')
plt.legend()
plt.title('Effect of T1 and Tphi on Rabi oscillations')
plt.tight_layout()
# plt.show(block=True)

###########

# H = 2 * np.pi * 0.1 * sigmax()

omega0 = 2 * np.pi * 5.0 # 5 GHz (arbitrary units)
H = 0.5 * omega0 * sz # (1/2) * omega0 * sigma_z

# psi0 = basis(2, 0)
psi0 = (psi0 + psi1).unit()
times = np.linspace(0.0, 10.0, 100)
result = mesolve(H, psi0, times, [], [sigmax(), sigmay(), sigmaz()])
fig, ax = plt.subplots()
ax.plot(result.times, result.expect[0], label=r'<$\sigma_x$>')
ax.plot(result.times, result.expect[1], label=r'<$\sigma_y$>')
ax.plot(result.times, result.expect[2], label=r'<$\sigma_z$>')
ax.set_xlabel('Time')
plt.ylabel('Expectation value')
plt.legend()
plt.show(block=True)