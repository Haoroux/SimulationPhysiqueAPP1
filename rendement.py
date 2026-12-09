import numpy as np
import matplotlib.pyplot as plt

m = 2
g = 9.81

# t, x, y
data_ext = np.loadtxt("essai5.csv", delimiter=",", skiprows=1)
t = data_ext[:, 0]
x_ext = data_ext[:, 1]
y_ext = data_ext[:, 2] + 9.5

x_ext = np.flip(x_ext, 0)

pos = np.column_stack((x_ext, y_ext))

vel = np.gradient(pos, t, axis=0)
acc = np.gradient(vel, t, axis=0)

abs_vel = np.linalg.norm(vel, axis=1)
abs_accel = np.linalg.norm(acc, axis=1)

print(f"mgh_1 = {m*g*y_ext[0]}, y_ext[0]={y_ext[0]}")
pot_energy = m * g * y_ext
cin_energy = 0.5 * m * (abs_vel ** 2)
tot_energy = pot_energy + cin_energy

dE_k = cin_energy[1:] - cin_energy[:-1]
dE_p = pot_energy[1:] - pot_energy[:-1]
dE_p = abs(dE_p)

eta = np.full_like(dE_p, np.nan)
valid = ~np.isclose(dE_p, 0.0, atol=1e-9)
np.divide(-dE_k, dE_p, out=eta, where=valid)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# Left plot: Énergies
ax1.scatter(t, pot_energy, s=15, label="E. potentielle")
ax1.scatter(t, cin_energy, s=15, label="E. cinétique")
ax1.scatter(t, tot_energy, s=15, label="E. totale")
ax1.set_title("Énergies")
ax1.set_xlabel("t (s)")
ax1.set_ylabel("E (J)")
ax1.legend()

# Right plot: Rendement
ax2.scatter(t[1:], eta, s=15)
ax2.set_title("Rendement")
ax2.set_xlabel("t (s)")
ax2.set_ylabel(r"$\eta$")
ax2.set_ylim(0.0, 1.0)

plt.tight_layout()
plt.show()