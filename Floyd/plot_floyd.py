import sys
import matplotlib.pyplot as plt

# Nom du fichier
filename = "floyd_results.csv"

# Pour stocker les données : measurements[(n,p)] = liste des temps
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
        
        # recuperer n, p et temps
        n = int(rec["n"])
        p = int(rec["nb_procs"])
        t = float(rec["time"])
        
        # Stocker dans le dictionnaire
        if (n, p) not in measurements:
            measurements[(n, p)] = []
        measurements[(n, p)].append(t)

# Organiser par n
data = {}
for (n, p), ts in measurements.items():
    avg_t = sum(ts) / len(ts)  # moyenne si plusieurs mesures
    if n not in data:
        data[n] = []
    data[n].append((p, avg_t))

#   figure avec 3 graphiques
fig, (ax_speedup, ax_eff, ax_time) = plt.subplots(1, 3, figsize=(15, 4))
fig.suptitle("Benchmark Floyd-Warshall Parallèle")

colors = ["tab:blue", "tab:red", "tab:green", "tab:orange", "tab:purple",
          "tab:brown", "tab:pink", "tab:gray", "tab:olive", "tab:cyan"]

ns_sorted = sorted(data.keys())
max_p = 0

for i, n in enumerate(ns_sorted):
    color = colors[i % len(colors)]
    pts = sorted(data[n])  # trier par nb_procs
    ps = [p for p, _ in pts]
    ts = [t for _, t in pts]
    
    # Si pas de version séquentielle, on skip
    if 1 not in ps:
        continue
    
    # Temps séquentiel
    t1 = ts[ps.index(1)]
    
    # Calcul speedup et efficacité
    speedups = [t1 / t for t in ts]
    efficiencies = [s / p for s, p in zip(speedups, ps)]
    
    max_p = max(max_p, max(ps))
    label = f"n={n}"
    
    # Tracer les courbes
    ax_speedup.plot(ps, speedups, marker="o", label=label, color=color)
    ax_eff.plot(ps, efficiencies, marker="o", label=label, color=color)
    ax_time.plot(ps, ts, marker="o", label=label, color=color)


if max_p > 0:
    ideal_ps = list(range(1, max_p + 1))
    ax_speedup.plot(ideal_ps, ideal_ps, linestyle="--", color="gray", label="Idéal")

#    idéale pour efficacite
ax_eff.axhline(1.0, linestyle="--", color="gray", label="Idéal")

# Configuration des axes
ax_speedup.set_xlabel("Nombre de processus")
ax_speedup.set_ylabel("Speedup (accélération)")
ax_speedup.set_title("Speedup")
ax_speedup.grid(True)
ax_speedup.legend()

ax_eff.set_xlabel("Nombre de processus")
ax_eff.set_ylabel("Efficacité")
ax_eff.set_title("Efficacité")
ax_eff.grid(True)
ax_eff.legend()

ax_time.set_xlabel("Nombre de processus")
ax_time.set_ylabel("Temps d'exécution (secondes)")
ax_time.set_title("Temps d'exécution MPI")
ax_time.set_yscale("log")
ax_time.grid(True)
ax_time.legend()

plt.tight_layout(rect=[0, 0.03, 1, 0.95])
plt.savefig("floyd_courbe.png", dpi=150)
plt.show()
plt.close()
exit(0)