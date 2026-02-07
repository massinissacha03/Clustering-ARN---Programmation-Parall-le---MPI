# Floyd-Warshall Parallèle avec MPI

Implémentation parallèle de l'algorithme de Floyd-Warshall pour calculer les plus courtes distances entre tous les sommets d'un graphe pondéré.

**Auteur :** Massinissa CHABANE
**Formation :** M1 ARIAS, Université d'Orléans  

---

## Structure du projet

```
Floyd/
├── courbes_floyd.png
├── courbe.sh
├── floyd_results.csv
├── include
│   ├── floyd_mpi.hpp
│   ├── ForGraph.hpp
│   └── Utils.hpp
├── Makefile
├── plot_floyd.py
├── readme.md
└── src
    ├── floyd_mpi.cpp
    ├── ForGraph.cpp
    ├── main_mpi.cpp
    ├── main_seq.cpp
    └── Utils.cpp

```

--- 

## Compilation

```bash
make              
make clean        
```

**Prérequis :** Compilateur C++11, OpenMPI, Graphviz (libcgraph) 

**Exécutables générés :**
- `floyd_mpi` : Version parallèle avec MPI
- `floyd_seq` : Version séquentielle

---

## Utilisation

### Version parallèle (MPI)

**Mode fichier :**
```bash
mpirun -np <nb_processus> ./floyd_mpi <fichier.dot> [csv]
```

**Mode aléatoire :**
```bash
mpirun -np <nb_processus> ./floyd_mpi random <n> [densite] [csv]
```

**Paramètres :**
- `nb_processus` : nombre de processus
- `fichier.dot` : Fichier graphe
- `n` : Taille du graphe à générer
- `densite` : Densité du graphe (0.0 à 1.0, défaut: 0.5)
- `csv` : option pour sortie en format csv (utilisé pour tracer des courbes avec pthon ensuite)

**Exemples :**
```bash
mpirun -np 4 ./floyd_mpi random 100 0.5
mpirun -np 16 ./floyd_mpi random 1024 0.3
mpirun -np 4 ./floyd_mpi graph.dot
```

### Version séquentielle

```bash
./floyd_seq <mode> <paramètres> [csv]
```

**Exemples :**
```bash
./floyd_seq random 100 0.5
./floyd_seq graph.dot
./floyd_seq random 100 0.5 csv
```

---

## Sortie

**Mode normal :**
```
Matrice d'adjacence
....
Matrice des distances
....
[INFO] n=100, b=50, p=4  ->  Temps MPI (calcul) = 0.002345 s
```

**Mode CSV :**
```
algo=Floyd;n=100;b=50;nb_procs=4;time=0.002345
```

---

## Principe de parallélisation

- **Découpage :** Matrice divisée en blocs b×b
- **Grille 2D :** Processus organisés en grille q×q où q = √p
- **3 phases par itération :**
  1. Mise à jour du bloc diagonal D[k,k]
  2. Mise à jour de la ligne k et colonne k
  3. Mise à jour parallèle des autres blocs D[i,j]

---

## Contraintes

- n doit être divisible par b (taille de bloc)
- Nombre de processus = q² (carré parfait)
- Le programme calcule automatiquement b = n / q

---

## Analyse de performance

### Script .sh pour lancer plusieurs test et lancer ensuite le programme python qui dessine la courbe 

Le script `courbe.sh` automatise les tests de performance sur différentes tailles de graphes et nombres de processus.

**Lancement :**
```bash
./courbe.sh
```
Le script :
- Génère des graphes aléatoires de différentes tailles (32 à 4096 noeuds)
- Teste avec 1 (en séquentiel), 4 9 et 16 (en -- oversubscribe) processus
- Enregistre les résultats en CSV dans `floyd_results.csv`
- Lance automatiquement le script Python pour générer les graphiques

### Visualisation des résultats

Le script `plot_floyd.py` génère automatiquement 3 graphiques à l'aide de `matplotlib`:
- **Speedup** : Accélération par rapport à la version séquentielle 
- **Efficacité** : Efficacité parallèle (speedup / nb_processus)
- **Temps d'exécution** : Temps en fonction du nombre de processus (échelle log)

**Lancement manuel :**
```bash
python3 plot_floyd.py floyd_results.csv
```

**Sortie :** `floyd_courbe.png`

---
 

## Génération de la documentation Doxygen

```bash
cd ..  
./doc_gen.sh
```

## Ressources externes

### Algorithme Floyd-Warshall
- **Cours 5 Floyd-Warshall L3** - Algorithmes des graphes, Université Gustave Eiffel
- Vidéo explicative : [Floyd-Warshall Algorithm](https://www.youtube.com/watch?v=Gc4mWrmJBsw)
- Tutoriel : [All Pairs Shortest Path](https://www.youtube.com/watch?v=1IxUMDD-LXo)

### Parallélisation
- Article de recherche : [Efficiency for the parallel part of Floyd algorithm](https://www.researchgate.net/figure/Efficiency-for-the-parallel-part-of-Floyd-algorithm_fig3_220698388)
