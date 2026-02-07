# Projet de Calcul Parallèle - M1 Informatique

**Auteur :** Massinissa CHABANE  
**Formation :** M1 Informatique - ARIAS  
**Université :** Université d'Orléans  
**Cours :** Programmation Parallèle

## Vue d'ensemble

Ce projet regroupe plusieurs implémentations d'algorithmes en calcul parallèle utilisant MPI (Message Passing Interface). Il comprend trois applications principales démontrant différentes techniques de parallélisation.

## Structure du projet

```
.
├── Floyd/                    # Algorithme Floyd-Warshall parallèle
├── application_pam_arn/      # Clustering de séquences ARN avec PAM
├── data/                     # Jeux de données (séquences FASTA)
├── graphs/                   # Graphes de test (format DOT)
├── Question4-8.py            # Projet MOGRAL (Hopcroft-Karp)
├── graphe_test/              # Tests pour MOGRAL
├── Rapport.pdf               # Rapport complet du projet
├── Doxyfile                  # Configuration Doxygen
└── doc_gen.sh                # Script de génération de documentation
```

## Projets contenus

### 1. Floyd-Warshall Parallèle (`Floyd/`)

Implémentation parallèle de l'algorithme de Floyd-Warshall pour calculer les plus courtes distances entre tous les sommets d'un graphe pondéré.

**Caractéristiques :**
- Parallélisation avec MPI
- Découpage matriciel en blocs
- Organisation en grille 2D de processus
- Analyse de performance (speedup, efficacité)

**Documentation :** Voir [`Floyd/readme.md`](Floyd/readme.md)

**Compilation :**
```bash
cd Floyd
make
```

**Utilisation :**
```bash
mpirun -np 4 ./floyd_mpi random 100 0.5
```

---

### 2. Application PAM pour séquences ARN (`application_pam_arn/`)

Implémentation complète combinant Floyd-Warshall et l'algorithme PAM (Partitioning Around Medoids) pour le clustering de séquences d'ARN.

**Pipeline :**
1. Calcul des distances de Hamming entre séquences
2. Algorithme Floyd-Warshall MPI pour les plus courts chemins
3. Clustering PAM parallélisé

**Documentation :** Voir [`application_pam_arn/README.md`](application_pam_arn/README.md)

**Compilation :**
```bash
cd application_pam_arn
make
```

**Utilisation :**
```bash
mpirun -np 4 ./bin/arn_mpi data/dataset_100.fa 4 70
```

---

### 3. Projet MOGRAL - Hopcroft-Karp

Implémentation de l'algorithme de Hopcroft-Karp pour résoudre le problème du plateau d'échecs mutilé (couplage maximum dans un graphe biparti).

**Fichiers :**
- `Question4.py` : Construction du graphe GM
- `Question5.py` : Calcul des niveaux (BFS)
- `Question6.py` : Recherche de chemins augmentants (DFS)
- `Question7.py` : Une itération de Hopcroft-Karp
- `Question8.py` : Algorithme complet
- `main.py` : Programme principal

**Utilisation :**
```bash
python3 main.py graphe_test/test1ok.txt
```

**Tests automatiques :**
```bash
./lance_test.sh
```

---

## Données de test

### Séquences ARN (`data/`)
Fichiers au format FASTA contenant des séquences d'ARN de différentes tailles (10 à 2880 séquences).

### Graphes (`graphs/`)
Graphes au format DOT pour tester l'algorithme Floyd-Warshall (de 64 à 4096 sommets).

---

## Prérequis

- **Compilateur C++11** (g++ ou clang++)
- **OpenMPI** (pour les programmes parallèles)
- **Python 3** (pour les scripts d'analyse et le projet MOGRAL)
- **Bibliothèques Python :**
  - `matplotlib` (visualisation)
  - `numpy` (calculs)
- **Graphviz** (libcgraph) pour la lecture de fichiers DOT
- **Doxygen** (optionnel, pour générer la documentation)

### Installation des dépendances (Ubuntu/Debian)

```bash
# Compilateur et MPI
sudo apt install build-essential openmpi-bin libopenmpi-dev

# Graphviz
sudo apt install libgraphviz-dev

# Python et bibliothèques
sudo apt install python3 python3-pip
pip3 install matplotlib numpy

# Doxygen (optionnel)
sudo apt install doxygen
```

---

## Documentation technique

### Générer la documentation Doxygen

```bash
./doc_gen.sh
```

La documentation HTML sera générée dans le dossier `docs/html/`.

### Rapport complet

Le fichier [`Rapport.pdf`](Rapport.pdf) contient :
- Description détaillée des algorithmes
- Analyse théorique de la complexité
- Résultats expérimentaux
- Graphiques de performance
- Conclusions et perspectives

---

## Analyse de performance

Chaque sous-projet inclut des scripts pour l'analyse de performance :

- **Floyd :** `Floyd/courbe.sh` → génère `floyd_courbe.png`
- **PAM/ARN :** `application_pam_arn/arnapp_results.sh` → génère `arnapp_analyse.png`

Ces scripts testent automatiquement différentes configurations (taille de données, nombre de processus) et produisent des graphiques d'analyse.

---

## Auteur

**Massinissa CHABANE**  
M1 Informatique  
Université d'Orléans

## Année universitaire

2025 - 2026

---

## Licence

Projet académique réalisé dans le cadre du cours de Programmation Parallèle de M1 Informatique.