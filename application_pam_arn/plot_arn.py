#!/usr/bin/env python3
import sys
import matplotlib.pyplot as plt

# Récupérer le nom de fichier passé en argument, sinon valeur par défaut
if len(sys.argv) >= 2:
    filename = sys.argv[1]
else:
    filename = "arnapp_results.csv"

# Listes cohérentes avec le script bash
N_VALUES = [10, 36, 180, 360, 500, 720, 1440, 2000, 2880]
P_VALUES = [1, 4, 9, 16]
K_VALUES = [4, 8, 10]
EPSILON_VALUES = [10, 30, 70, 80, 100, 150]

measurements = {}

# Lire le fichier
with open(filename) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue

        # Séparer les parties
        parts = line.split(";")
        rec = {}
        for part in parts:
            key, val = part.split("=")
            rec[key] = val

        # Récupérer n, k, epsilon, p et temps
        n = int(rec["n"])
        k = int(rec["k"])
        epsilon = int(rec["epsilon"])
        p = int(rec["nb_procs"])
        t = float(rec["time"])

        # Stocker (moyenne si plusieurs mesures)
        key = (n, k, epsilon, p)
        if key not in measurements:
            measurements[key] = []
        measurements[key].append(t)

# Calculer les moyennes
data = {}
for key, ts in measurements.items():
    data[key] = sum(ts) / len(ts)

# 4 graphiques
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
fig.suptitle("Analyse Temps d'exécution PAM (ARN)", fontsize=16)

colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]

# 1) Variation de p (n=2000, k=4, epsilon=70)
ax1 = axes[0, 0]
n_fix, k_fix, eps_fix = 2880, 4, 70
ps = []
times = []
for p in P_VALUES:
    key = (n_fix, k_fix, eps_fix, p)
    if key in data:
        ps.append(p)
        times.append(data[key])

if ps:
    ax1.plot(ps, times, marker="o", linewidth=2, markersize=8, color="tab:blue")
    ax1.set_xlabel("Nombre de processus (p)")
    ax1.set_ylabel("Temps (secondes)")
    ax1.set_title(f"Variation de p (n={n_fix}, k={k_fix}, ε={eps_fix})")
    ax1.grid(True)

# 2) Variation de k (n=2880, epsilon=70)
ax2 = axes[0, 1]
n_fix, eps_fix = 2880, 70
for i, p in enumerate(P_VALUES):
    ks = []
    times = []
    for k in K_VALUES:
        key = (n_fix, k, eps_fix, p)
        if key in data:
            ks.append(k)
            times.append(data[key])

    if ks:
        ax2.plot(
            ks,
            times,
            marker="o",
            linewidth=2,
            markersize=8,
            label=f"p={p}",
            color=colors[i],
        )

ax2.set_xlabel("Nombre de clusters (k)")
ax2.set_ylabel("Temps (secondes)")
ax2.set_title(f"Variation de k (n={n_fix}, ε={eps_fix})")
ax2.grid(True)
ax2.legend()

# 3) Variation de epsilon (n=2880, k=4)
ax3 = axes[1, 0]
n_fix, k_fix = 2880, 4
for i, p in enumerate(P_VALUES):
    epsilons = []
    times = []
    for epsilon in EPSILON_VALUES:
        key = (n_fix, k_fix, epsilon, p)
        if key in data:
            epsilons.append(epsilon)
            times.append(data[key])

    if epsilons:
        ax3.plot(
            epsilons,
            times,
            marker="o",
            linewidth=2,
            markersize=8,
            label=f"p={p}",
            color=colors[i],
        )

ax3.set_xlabel("Epsilon (ε)")
ax3.set_ylabel("Temps (secondes)")
ax3.set_title(f"Variation de ε (n={n_fix}, k={k_fix})")
ax3.grid(True)
ax3.legend()

# 4) Variation de n (k=4, epsilon=70)
ax4 = axes[1, 1]
k_fix, eps_fix = 4, 70
for i, p in enumerate(P_VALUES):
    ns = []
    times = []
    for n in N_VALUES:
        key = (n, k_fix, eps_fix, p)
        if key in data:
            ns.append(n)
            times.append(data[key])

    if ns:
        ax4.plot(
            ns,
            times,
            marker="o",
            linewidth=2,
            markersize=8,
            label=f"p={p}",
            color=colors[i],
        )

ax4.set_xlabel("Nombre de séquences (n)")
ax4.set_ylabel("Temps (secondes)")
ax4.set_title(f"Variation de n (k={k_fix}, ε={eps_fix})")
ax4.set_xscale("log")
ax4.set_yscale("log")
ax4.grid(True)
ax4.legend()

plt.tight_layout()
plt.savefig("arnapp_analyse.png", dpi=150)
plt.show()
plt.close()
