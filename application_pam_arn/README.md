# Application complète **Floyd - k-médoides/PAM + Application aux séquences d’ARN** 

Implémentation parallèle de Floyd-Warshall et PAM pour le clustering de séquences ARN avec analyse de performance.

**Auteur :** Massinissa CHABANE  
**Formation :** M1 ARIAS, Université d'Orléans  

---
## Structure du projet
```
application_pam_arn/
.
├── arnapp_analyse.png
├── arnapp_results.csv
├── arnapp_results.sh
├── include
│   ├── floyd_mpi.hpp
│   ├── ForGraph.hpp
│   ├── pam_mpi.hpp
│   └── Utils.hpp
├── Makefile
├── plot_arn.py
├── README.md
└── src
    ├── floyd_mpi.cpp
    ├── ForGraph.cpp
    ├── main_arn_mpi.cpp
    ├── main_pam_mpi.cpp
    ├── pam_mpi.cpp
    └── Utils.cpp
```

---

## Compilation
```bash
make
make clean
```

**Prérequis :** Compilateur C++11, OpenMPI

---

## Utilisation

### Programme principal

**Mode normal :**
```bash
mpirun -np P ./bin/arn_mpi <fasta> [k] [epsilon]
```

**Mode CSV:**
```bash
mpirun -np P ./bin/arn_mpi <fasta> [k] [epsilon] csv
```

**Paramètres :**
- `P` : Nombre de processus MPI (carré parfait : 1, 4, 16)
- `fasta` : Fichier FASTA contenant les séquences ARN
- `k` : Nombre de clusters
- `epsilon` : Seuil de distance de Hamming (exemple epsilon:70)

**Exemples :**
```bash
mpirun -np 4 ./bin/arn_mpi data/dataset_100.fa 4 70
mpirun -np 16 ./bin/arn_mpi data/dataset_2000.fa 5 80 csv
```

## Analyse de résultat 

Le script `arnapp_results.sh` teste toutes les combinaisons de paramètres :
```bash
./arnapp_results.sh
```
**Paramètres testés :**
- `n` : 10, 20, 50, 100, 200, 500, 1000, 2000 séquences
- `p` : 1, 4, 16 processus
- `k` : 3, 4, 5 clusters
- `epsilon` : 10, 30, 70, 80, 100, 150
**Résultats :** `arnapp_results.csv`

---

## Visualisation des résultats

Le script `plot_pam.py` génère 4 graphiques d'analyse :
```bash
python3 plot_pam.py arnapp_results.csv
```

**Graphiques générés :**
1. Temps vs `p` (avec n=2000, k=4, ε=70 fixés)
2. Temps vs `k` (avec n=2000, ε=70 fixés, 3 courbes pour p=1,4,16)
3. Temps vs `ε` (avec n=2000, k=4 fixés, 3 courbes pour p=1,4,16)
4. Temps vs `n` (avec k=4, ε=70 fixés, 3 courbes pour p=1,4,16)

**Sortie :** `pam_temps_analysis.png`

---
## Principe de l'algorithme

Le programme effectue 3 étapes :

1. **Calcul de Hamming parallèle** : Calcul des distances de Hamming entre séquences ARN (réparti sur les processus)

2. **Floyd-Warshall MPI** : Calcul des plus courts chemins avec découpage en blocs (grille 2D de processus)

3. **PAM MPI** : Clustering par médoïdes avec phase BUILD puis SWAP parallélisée
---

## Contraintes
- `P` doit être un carré parfait (1, 4, 9, 16, 25...)
- `n` (nombre de séquences) doit être divisible par q où q = √P
- Les séquences ARN doivent avoir la même longueur

---
## Format de sortie CSV
```
algo=PAM;n=100;k=4;epsilon=70;nb_procs=4;time=0.123456
```


## Génération de la documentation Doxygen

```bash
cd ..  
./doc_gen.sh
```