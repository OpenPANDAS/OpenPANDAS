import re
import numpy as np
import matplotlib.pyplot as plt

# =========================================================
# LATEX AND PLOT STYLE
# =========================================================

plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "text.latex.preamble": r"\usepackage{amsmath}",
    "font.size": 14,
    "axes.titlesize": 14,
    "axes.labelsize": 14,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "axes.linewidth": 1.0,
    "lines.linewidth": 1.5,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

# =========================================================
# FILE PATH
# =========================================================

#file_path = "../out"
file_path = "out"

# =========================================================
# READ PANDAS OUTPUT
# =========================================================

with open(file_path, "r") as f:
    header = "".join(
        line for line in f if line.startswith("#")
    )

match = re.search(r"#\s*Outnode:\s*(\d+)", header)
node_number = match.group(1) if match else "unknown"

data = np.loadtxt(file_path, comments="#", ndmin=2)

# Columns for PANDAS output with pressure DOF
time  = data[:, 0]    # 01: t
uy    = data[:, 6]    # 07: u_y
p     = data[:, 8]    # 09: p
sig22 = data[:, 10]   # 11: SIG22
tse22 = data[:, 14]   # 15: TSE22

# =========================================================
# NORMALIZATION
# =========================================================

# Normalised time
time_ref = np.max(np.abs(time))

if time_ref == 0:
    time_norm = np.zeros_like(time)
else:
    time_norm = time / time_ref

# Common stress normalization factor
stress_ref = np.max(np.abs(sig22))

if stress_ref == 0:
    stress_ref = 1.0

# Sign convention:
# Pressure positive
# Compressive stresses plotted positive

p_norm     =  p / stress_ref
sig22_norm = -sig22 / stress_ref
tse22_norm = -tse22 / stress_ref

# =========================================================
# PLOT 1: NORMALISED STRESSES AND PRESSURE
# =========================================================

fig1, ax1 = plt.subplots(figsize=(9, 5.5))

ax1.plot(
    time_norm,
    tse22_norm,
    color="orange",
    linestyle="-",
    linewidth=3,
    label=r"$ \text{Effective stress} \, \hat{\mathbf{T}}^{S}_{E,22}$"
)

ax1.plot(
    time_norm,
    sig22_norm,
    color="black",
    linestyle="--",
    linewidth=3,
    label=r"$\text{Total stress} \, \hat{\boldsymbol{\sigma}}_{22}$"
)

ax1.plot(
    time_norm,
    p_norm,
    color="lightblue",
    linestyle="-",
    linewidth=3,
    label=r" \text{Pore pressure} \,  $\hat{p}$"
)

ax1.set_xlabel(r"Normalised time $\hat{t}$ [-]")
ax1.set_ylabel(r"Normalised stress  [-]")

ax1.set_title(rf"Node {node_number}")

ax1.legend(
    loc="best",
    frameon=False,
    fontsize=13
)

ax1.grid(
    True,
    linestyle=":",
    linewidth=0.6,
    alpha=0.5
)

ax1.tick_params(
    axis="both",
    which="both",
    direction="in",
    top=True,
    right=True
)

ax1.set_xlim(0, 1)
ax1.set_ylim(0, 1.05)

fig1.tight_layout()

# fig1.savefig(
#     f"node_{node_number}_normalised.pdf",
#     bbox_inches="tight"
# )

fig1.savefig(
    f"node_{node_number}_normalised.png",
    dpi=300,
    bbox_inches="tight"
)

# =========================================================
# PLOT 2: VERTICAL DISPLACEMENT
# =========================================================

# fig2, ax2 = plt.subplots(figsize=(9, 5.5))

# ax2.plot(
#     time_norm,
#     uy,
#     color="black",
#     linestyle="-",
#     linewidth=2,
#     label=r"$u_y$"
# )

# ax2.set_xlabel(r"Normalised time $\hat{t}$ [-]")
# ax2.set_ylabel(r"Vertical displacement $u_y$")

# ax2.set_title(rf"Node {node_number}")

# ax2.legend(
#     loc="best",
#     frameon=False,
#     fontsize=13
# )

# ax2.grid(
#     True,
#     linestyle=":",
#     linewidth=0.6,
#     alpha=0.5
# )

# ax2.tick_params(
#     axis="both",
#     which="both",
#     direction="in",
#     top=True,
#     right=True
# )

# ax2.set_xlim(0, 1)

# ax2.ticklabel_format(
#     axis="y",
#     style="sci",
#     scilimits=(0, 0)
# )

# fig2.tight_layout()

# fig2.savefig(
#     f"node_{node_number}_displacement.pdf",
#     bbox_inches="tight"
# )

# fig2.savefig(
#     f"node_{node_number}_displacement.png",
#     dpi=300,
#     bbox_inches="tight"
# )

# =========================================================
# SHOW FIGURES
# =========================================================

plt.show()
