import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Path to CSV from C++ solver
csv_path = Path(__file__).resolve().parent / "results.csv"

# Visual amplification of displacements
scale = 1.0

# Read CSV
data = np.genfromtxt(csv_path, delimiter=",", names=True)

# Grid size
nr = int(data["i"].max()) + 1
nz = int(data["j"].max()) + 1

# Sort by j first, then i
data = data[np.lexsort((data["i"], data["j"]))]

# Reshape fields into 2D arrays
r = data["r_m"].reshape(nz, nr)
z = data["z_m"].reshape(nz, nr)
v = data["v_m"].reshape(nz, nr)
w = data["w_m"].reshape(nz, nr)

# Initial mesh in mm
r0 = r * 1000.0
z0 = z * 1000.0

# Deformed mesh in mm
r1 = (r + scale * v) * 1000.0
z1 = (z + scale * w) * 1000.0

fig, ax = plt.subplots(figsize=(8, 10))

# Initial mesh: dim gray
for j in range(nz):
    ax.plot(r0[j, :], z0[j, :], color="gray", alpha=0.15, linewidth=0.5)
for i in range(nr):
    ax.plot(r0[:, i], z0[:, i], color="gray", alpha=0.15, linewidth=0.5)

# Deformed mesh: blue
for j in range(nz):
    ax.plot(r1[j, :], z1[j, :], color="blue", linewidth=0.8)
for i in range(nr):
    ax.plot(r1[:, i], z1[:, i], color="blue", linewidth=0.8)

# Legend
ax.plot([], [], color="gray", alpha=0.4, label="Initial mesh")
ax.plot([], [], color="blue", label=f"Deformed mesh (x{scale:g})")

ax.set_xlabel("r (mm)")
ax.set_ylabel("z (mm)")
ax.set_title("Initial and deformed mesh")
ax.legend()
ax.grid(False)

plt.tight_layout()
plt.savefig("mesh.png", dpi=200)
plt.show()
